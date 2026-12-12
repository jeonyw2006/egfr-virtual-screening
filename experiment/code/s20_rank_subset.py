"""통합 파이프라인 5단계 — 용해도 통과분에 EGFR 삼중변이 활성 모델을 적용한다.

앞 단계(Ro5 → 골격 대표 → 용해도)는 표적과 무관한 물성 필터다. 이 단계에서
처음으로 **표적 정보가 들어간다.**

모델
  XGBoost (GPU). L858R/T790M 계열 4,180건으로 사전학습한 뒤 L858R/T790M/C797S
  삼중변이 512건으로 미세조정한 전이학습 모델. 야생형 EGFR 모델을 함께 학습해
  선택성을 같이 본다.

출력
  pred_triple   삼중변이 예측 pAct (= -log10(IC50[M]), 클수록 강함)
  pred_wt       야생형 예측 pAct
  selectivity   pred_triple - pred_wt (클수록 변이 선택적)
  rank_score    pred_triple - 0.5 * max(0, -selectivity)

Run:  python experiment/code/s20_rank_subset.py --top 20000
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
sys.path.insert(0, str(ROOT / "experiment" / "code"))

import s05_rank_library as R  # featurise / fit_transfer / xgb 재사용

OUT = ROOT / "experiment" / "10_unified"
OUT.mkdir(parents=True, exist_ok=True)

SOL = ROOT / "experiment" / "08_solubility" / "solubility.parquet"
ACT = ROOT / "experiment" / "02_activity" / "activity_clean.parquet"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=20000)
    ap.add_argument("--batch", type=int, default=50000)
    args = ap.parse_args()

    t0 = time.time()
    print(f"GPU={R.GPU}")

    sol = pd.read_parquet(SOL)
    keep = sol[sol["keep_logS_ge_neg4"] == 1].reset_index(drop=True)
    print(f"입력: 용해도 통과 {len(keep):,}개")

    df = pd.read_parquet(ACT)
    print("전이학습 모델 학습 중 ...", flush=True)
    m_tri, n_pre, n_tgt = R.fit_transfer(df, R.TRIPLE, R.PRETRAIN)
    wt = df[df["variant"] == R.WT]
    m_wt = R.xgb(1500)
    m_wt.fit(R.featurise(wt["canonical_smiles"]), wt["pact"].to_numpy("float32"))
    print(f"  삼중변이: 사전학습 {n_pre:,} -> 미세조정 {n_tgt:,} | 야생형 {len(wt):,}")

    tri, wtp = [], []
    for i in range(0, len(keep), args.batch):
        X = R.featurise(keep["smiles"].iloc[i:i + args.batch])
        tri.append(m_tri.predict(X))
        wtp.append(m_wt.predict(X))
        print(f"  {min(i + args.batch, len(keep)):>8,}/{len(keep):,}"
              f"  {time.time() - t0:6.0f}s", flush=True)

    keep["pred_triple"] = np.concatenate(tri)
    keep["pred_wt"] = np.concatenate(wtp)
    keep["selectivity"] = keep["pred_triple"] - keep["pred_wt"]
    keep["rank_score"] = keep["pred_triple"] - 0.5 * np.clip(-keep["selectivity"], 0, None)

    keep.rename(columns={"id": "chembl_id"}, inplace=True)
    keep.to_parquet(OUT / "scored_solubility_passed.parquet", index=False)

    top = keep.nlargest(args.top, "rank_score").reset_index(drop=True)
    top.to_parquet(OUT / "activity_top.parquet", index=False)
    top.head(2000).to_csv(OUT / "activity_top_preview.csv", index=False,
                          encoding="utf-8-sig")

    counts = pd.DataFrame([
        dict(step=5, stage="EGFR 삼중변이 활성 예측 상위 선별",
             input=len(keep), passed=len(top), excluded=len(keep) - len(top),
             exclude_reason=f"rank_score_below_top{args.top}")
    ])
    counts.to_csv(OUT / "counts_activity.csv", index=False, encoding="utf-8-sig")

    (OUT / "activity_meta.json").write_text(json.dumps({
        "model": "XGBoost (GPU) transfer: L858R/T790M -> L858R/T790M/C797S",
        "n_pretrain": int(n_pre), "n_finetune": int(n_tgt), "n_wt": int(len(wt)),
        "input_n": int(len(keep)), "top_n": int(len(top)),
        "pred_triple_range": [float(top["pred_triple"].min()),
                              float(top["pred_triple"].max())],
        "cutoff_rank_score": float(top["rank_score"].min()),
        "elapsed_s": round(time.time() - t0, 1),
        "note": "pAct 는 예측값이며 실험 측정값이 아니다.",
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\n상위 {len(top):,}개 선별 ({time.time() - t0:.0f}s)")
    print(f"  pred_triple  {top['pred_triple'].min():.2f} ~ "
          f"{top['pred_triple'].max():.2f}  (중앙값 {top['pred_triple'].median():.2f})")
    print(f"  selectivity  중앙값 {top['selectivity'].median():+.2f}")
    print(f"-> {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
