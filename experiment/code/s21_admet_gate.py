"""통합 파이프라인 6단계 — 보정된 ADMET 게이트.

게이트 설계 근거 (s19_calibrate_admet.py 결과)
  승인·임상 단계 EGFR 저해제 12종을 ADMET-AI로 예측한 결과, hERG 예측은
  최솟값 0.740 / 중앙값 0.932, 간독성(DILI)은 최솟값 0.890이었다. 즉 이 두
  엔드포인트는 EGFR 저해제 계열 전체가 높게 나와 **변별력이 없다.**
  hERG < 0.70 같은 통상 기준을 쓰면 gefitinib·osimertinib·BLU-945를 포함한
  참조 약물 12종이 모두 탈락한다.

  따라서
    * hERG, DILI 는 **게이트에서 제외**하고 값만 기록해 보고한다.
    * 참조 약물이 실제로 낮은 값을 보인 엔드포인트만 게이트로 쓰고,
      임계값은 참조 약물의 최댓값(또는 최솟값)에 여유 0.05를 준 값으로 둔다.

Run:  .venv-admet\Scripts\python.exe experiment/code/s21_admet_gate.py --n 20000
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

os.environ.setdefault("PYTHONIOENCODING", "utf-8")

import pandas as pd


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
OUT = ROOT / "experiment" / "10_unified"
OUT.mkdir(parents=True, exist_ok=True)
CALIB = ROOT / "experiment" / "03_admet" / "gates_calibrated.json"

# 게이트에서 빼지만 값은 기록하는 엔드포인트 (계열 전체가 높아 변별력 없음)
REPORT_ONLY = ["hERG", "DILI"]


def load_gates() -> list[dict]:
    if not CALIB.exists():
        raise SystemExit(f"보정 파일 없음: {CALIB}  (s19 를 먼저 실행하라)")
    data = json.loads(CALIB.read_text(encoding="utf-8"))
    gates = []
    for g in data["gates"]:
        if g["column"] in REPORT_ONLY:
            continue
        # 임계값이 1.0(또는 0.0)으로 수렴하면 변별력이 없다는 뜻이므로 버린다
        if g["direction"] == "high_is_bad" and g["threshold"] >= 0.999:
            continue
        if g["direction"] == "low_is_bad" and g["threshold"] <= 0.001:
            continue
        gates.append(g)
    return gates


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=str(OUT / "activity_top.parquet"))
    ap.add_argument("--n", type=int, default=20000)
    ap.add_argument("--batch", type=int, default=10000)
    ap.add_argument("--device", choices=["cpu", "gpu"], default="cpu",
                    help="ADMET-AI 는 모델이 작아 GPU 가 오히려 느리다. 측정값은 "
                         "아래 주석 참조.")
    args = ap.parse_args()

    # 실측 (RTX 4070 SUPER / Ryzen 5 7600, Windows):
    #   GPU(cu126), batch 2000 : 2,000개당 약 8분 38초  -> 20,000개 약 91분
    #   CPU,        batch 2000 : 25,000개 전체 429초    -> 약 15배 빠름
    # 원인은 연산량이 아니라 배치마다 Lightning Trainer 와 DataLoader 워커를
    # 새로 spawn 하면서 CUDA 컨텍스트를 매번 재생성하는 오버헤드다.
    # 따라서 기본값을 CPU + num_workers=0 + 큰 배치로 둔다.
    if args.device == "cpu":
        os.environ["CUDA_VISIBLE_DEVICES"] = ""

    gates = load_gates()
    print("적용할 게이트")
    for g in gates:
        op = "<" if g["direction"] == "high_is_bad" else ">"
        print(f"  {g['label']:<14} {g['column']:<22} {op} {g['threshold']}")
    print(f"게이트 제외(값만 기록): {', '.join(REPORT_ONLY)}\n")

    df = pd.read_parquet(args.input)
    if "rank_score" in df.columns:
        df = df.sort_values("rank_score", ascending=False)
    df = df.head(args.n).reset_index(drop=True)
    smiles = df["smiles"].tolist()
    print(f"ADMET 입력 {len(smiles):,}개", flush=True)

    from admet_ai import ADMETModel
    # num_workers=0 이면 배치마다 워커를 spawn 하지 않아 Windows 에서 훨씬 빠르다.
    model = ADMETModel(num_workers=0)
    print(f"장치: {args.device}, 배치 {args.batch:,}, num_workers=0\n", flush=True)

    t0 = time.time()
    chunks = []
    for i in range(0, len(smiles), args.batch):
        res = model.predict(smiles=smiles[i:i + args.batch])
        chunks.append(res.reset_index().rename(columns={"index": "smiles"}))
        print(f"  {min(i + args.batch, len(smiles)):>7,}/{len(smiles):,}"
              f"  {time.time() - t0:6.0f}s", flush=True)
    adm = pd.concat(chunks, ignore_index=True).drop_duplicates("smiles")

    merged = df.merge(adm, on="smiles", how="left", suffixes=("", "_admet"))

    rows, keep = [], pd.Series(True, index=merged.index)
    rows.append(dict(stage="ADMET 입력", n=int(keep.sum()), removed=0,
                     threshold=""))
    for g in gates:
        col = g["column"]
        if col not in merged.columns:
            rows.append(dict(stage=f"{g['label']} (컬럼 없음)",
                             n=int(keep.sum()), removed=0, threshold=""))
            continue
        v = pd.to_numeric(merged[col], errors="coerce")
        ok = (v < g["threshold"]) if g["direction"] == "high_is_bad" else (v > g["threshold"])
        ok = ok.fillna(False)
        before = int(keep.sum())
        keep &= ok
        op = "<" if g["direction"] == "high_is_bad" else ">"
        rows.append(dict(stage=g["label"], n=int(keep.sum()),
                         removed=before - int(keep.sum()),
                         threshold=f"{op} {g['threshold']}"))

    merged["admet_pass"] = keep.astype(int)
    merged.to_parquet(OUT / "admet_predictions.parquet", index=False)
    passed = merged[keep].reset_index(drop=True)
    passed.to_parquet(OUT / "admet_passed.parquet", index=False)

    funnel = pd.DataFrame(rows)
    funnel.to_csv(OUT / "admet_funnel.csv", index=False, encoding="utf-8-sig")

    counts = pd.DataFrame([
        dict(step=6, stage="ADMET 게이트 통과 (참조 약물로 보정)",
             input=len(merged), passed=int(keep.sum()),
             excluded=len(merged) - int(keep.sum()),
             exclude_reason="admet_gate_failed")
    ])
    counts.to_csv(OUT / "counts_admet.csv", index=False, encoding="utf-8-sig")

    rep = {c: dict(median=float(pd.to_numeric(merged[c], errors="coerce").median()),
                   min=float(pd.to_numeric(merged[c], errors="coerce").min()),
                   max=float(pd.to_numeric(merged[c], errors="coerce").max()))
           for c in REPORT_ONLY if c in merged.columns}
    (OUT / "admet_meta.json").write_text(json.dumps({
        "gates_applied": gates,
        "gates_excluded_report_only": REPORT_ONLY,
        "reason_excluded": ("승인·임상 EGFR 저해제 12종 전부가 hERG>=0.74, "
                            "DILI>=0.89 로 나와 계열 내 변별력이 없다. "
                            "통상 기준(0.70)을 쓰면 참조 약물 12/12 가 탈락한다."),
        "report_only_distribution": rep,
        "n_input": int(len(merged)), "n_passed": int(keep.sum()),
        "elapsed_s": round(time.time() - t0, 1),
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\n{funnel.to_string(index=False)}")
    print(f"\n통과 {int(keep.sum()):,} / {len(merged):,} "
          f"({keep.sum() / len(merged) * 100:.1f}%)  {time.time() - t0:.0f}s")
    print(f"-> {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
