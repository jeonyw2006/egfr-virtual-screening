"""Aqueous solubility model (ESOL / Delaney) and logS >= -4 gate.

MODEL CARD
==========
목적        수용성이 지나치게 낮아 경구 개발이 어려운 화합물을 1차로 거른다.
학습 데이터 ESOL (Delaney 2004), delaney-processed.csv, 1,128 화합물의 실측
            수용성. 라벨 컬럼 = "measured log solubility in mols per litre".
입력 (6개)  SMILES에서 RDKit으로 계산한 분자 특성
              1 MW    분자량 (Da)
              2 cLogP Crippen 옥탄올/물 분배계수
              3 HBD   수소결합 공여체 수
              4 HBA   수소결합 수용체 수
              5 TPSA  위상학적 극성 표면적 (Å^2)
              6 RotB  회전 가능 결합 수
출력        pred_logS — 예측 수용성, 단위 log10(mol/L)
읽는 법     logS = log10(몰 농도). 값이 클수록 잘 녹는다.
              logS  0  = 1 mol/L      (매우 잘 녹음)
              logS -2 = 10 mmol/L     (양호)
              logS -4 = 0.1 mmol/L    (경계 — 본 과제의 기준선)
              logS -6 = 1 umol/L      (사실상 불용)
            1 단위 차이는 용해도 10배 차이다.
구조        MLPRegressor(hidden_layer_sizes=(32, 16)), 표준화 후 학습.
평가        Bemis-Murcko 골격 그룹 단위 분할. 같은 골격이 학습/평가에 동시에
            들어가지 않으므로 외삽 성능을 본다. 지표는 MAE (log 단위).
판정        pred_logS >= -4 이면 유지(keep=1), 아니면 제외(keep=0).

한계 — 반드시 같이 읽을 것
  * 이 모델은 **수용성만** 예측한다. EGFR 결합이나 약효와는 무관하다.
  * 통과한 화합물이 EGFR에 결합한다는 뜻이 전혀 아니다. 결합 예측은 별도의
    활성 모델과 도킹이 담당한다.
  * 예측값이며 실험 측정값이 아니다.
  * 학습 데이터가 1,128개로 작고 ESOL의 화학공간에 치우쳐 있다.

Run:
  python experiment/code/s14_solubility.py                    # 본 선별 집합
  python experiment/code/s14_solubility.py --validate-w13     # 실습 예제 재현 검증
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.model_selection import GroupKFold, GroupShuffleSplit
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")

try:
    import psutil
except ImportError:
    psutil = None


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
OUT = ROOT / "experiment" / "08_solubility"
OUT.mkdir(parents=True, exist_ok=True)

ESOL = OUT / "delaney-processed.csv"
LABEL = "measured log solubility in mols per litre"
SELECTED = ROOT / "experiment" / "07_ro5_scaffold" / "selected.parquet"

KEEP_THRESHOLD = -4.0
HIDDEN = (32, 16)
SEED = 13          # W13 실습과 동일한 시드 (재현 검증용)
FEATURES = ["MW", "cLogP", "HBD", "HBA", "TPSA", "RotB"]


def feats(smi: str):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    return [Descriptors.MolWt(m), Crippen.MolLogP(m), Lipinski.NumHDonors(m),
            Lipinski.NumHAcceptors(m), Descriptors.TPSA(m),
            Lipinski.NumRotatableBonds(m)]


def feats_and_scaffold(smi: str):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None, None
    f = [Descriptors.MolWt(m), Crippen.MolLogP(m), Lipinski.NumHDonors(m),
         Lipinski.NumHAcceptors(m), Descriptors.TPSA(m),
         Lipinski.NumRotatableBonds(m)]
    return f, (MurckoScaffold.MurckoScaffoldSmiles(mol=m) or "(acyclic)")


def _init():
    if psutil is not None:
        try:
            psutil.Process().nice(
                psutil.BELOW_NORMAL_PRIORITY_CLASS if os.name == "nt" else 10)
        except Exception:
            pass


def build_model() -> object:
    return make_pipeline(
        StandardScaler(),
        MLPRegressor(hidden_layer_sizes=HIDDEN, early_stopping=True,
                     max_iter=1000, random_state=SEED))


def train_and_report() -> tuple[object, dict]:
    df = pd.read_csv(ESOL)
    rows = [(f, s, y) for f, s, y in
            ((*feats_and_scaffold(smi), y)
             for smi, y in zip(df["smiles"], df[LABEL]))
            if f is not None]
    X = np.asarray([r[0] for r in rows], dtype=float)
    groups = np.asarray([r[1] for r in rows])
    y = np.asarray([r[2] for r in rows], dtype=float)
    print(f"ESOL 학습 데이터 : {len(y):,} 화합물 / 고유 골격 {len(set(groups)):,}개")

    # (a) W13 실습과 동일한 단일 분할 — 재현 비교용
    tr, te = next(GroupShuffleSplit(n_splits=1, test_size=0.2,
                                    random_state=SEED).split(X, y, groups))
    m1 = build_model().fit(X[tr], y[tr])
    p1 = m1.predict(X[te])
    holdout = dict(n_train=int(len(tr)), n_test=int(len(te)),
                   mae=float(mean_absolute_error(y[te], p1)),
                   rmse=float(np.sqrt(np.mean((y[te] - p1) ** 2))),
                   r2=float(r2_score(y[te], p1)))
    print(f"  [골격 홀드아웃 20%]  학습 {holdout['n_train']:,} / 평가 "
          f"{holdout['n_test']:,}  MAE {holdout['mae']:.3f}  R² {holdout['r2']:.3f}")

    # (b) 골격 그룹 5-fold 교차검증 — 더 안정적인 추정
    oof = np.full(len(y), np.nan)
    fold_rows = []
    for k, (a, b) in enumerate(GroupKFold(n_splits=5).split(X, y, groups)):
        mk = build_model().fit(X[a], y[a])
        pk = mk.predict(X[b])
        oof[b] = pk
        fold_rows.append(dict(fold=k, n_train=len(a), n_test=len(b),
                              mae=float(mean_absolute_error(y[b], pk)),
                              r2=float(r2_score(y[b], pk))))
    cv = dict(mae=float(mean_absolute_error(y, oof)),
              rmse=float(np.sqrt(np.mean((y - oof) ** 2))),
              r2=float(r2_score(y, oof)),
              fold_mae_mean=float(np.mean([f["mae"] for f in fold_rows])),
              fold_mae_std=float(np.std([f["mae"] for f in fold_rows])))
    print(f"  [골격 5-fold CV]     MAE {cv['mae']:.3f} "
          f"(fold별 {cv['fold_mae_mean']:.3f} ± {cv['fold_mae_std']:.3f})  "
          f"R² {cv['r2']:.3f}")

    pd.DataFrame(fold_rows).round(4).to_csv(
        OUT / "model_cv_folds.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(dict(y_true=y, y_pred_oof=oof, scaffold=groups)).to_csv(
        OUT / "model_oof_predictions.csv", index=False, encoding="utf-8-sig")

    # 본 실행에는 전체 데이터로 재학습한 모델을 쓴다.
    # m1(80% 학습분)은 W13 실습 재현 검증 전용이다. 실습 코드가 홀드아웃 모델로
    # 바로 예측하므로, 같은 절차를 써야 숫자가 비교 가능하다.
    final = build_model().fit(X, y)
    return final, m1, dict(holdout=holdout, cv=cv, n_train_total=int(len(y)),
                           n_scaffolds=int(len(set(groups))))


def predict_table(model, ids, smiles, workers: int) -> pd.DataFrame:
    t0 = time.time()
    if workers > 1 and len(smiles) > 20000:
        with mp.Pool(workers, initializer=_init) as pool:
            F = pool.map(feats, smiles, chunksize=2000)
    else:
        F = [feats(s) for s in smiles]
    ok = [i for i, f in enumerate(F) if f is not None]
    X = np.asarray([F[i] for i in ok], dtype=float)
    pred = model.predict(X)
    print(f"  예측 {len(ok):,}건  {time.time() - t0:.0f}s")
    out = pd.DataFrame({
        "id": [ids[i] for i in ok],
        "smiles": [smiles[i] for i in ok],
        "pred_logS": np.round(pred, 4),
    })
    out["keep_logS_ge_neg4"] = (out["pred_logS"] >= KEEP_THRESHOLD).astype(int)
    out["decision"] = np.where(out["keep_logS_ge_neg4"] == 1, "유지", "제외")
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--validate-w13", action="store_true",
                    help="W13 실습 예제(442개)를 재현해 121개가 나오는지 확인")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) // 2))
    args = ap.parse_args()
    _init()

    print("=" * 64)
    print("용해도 예측 모델 (ESOL / Delaney)")
    print("=" * 64)
    model, holdout_model, metrics = train_and_report()
    print()

    if args.validate_w13:
        ref_audit = OUT / "w13_audit_reference.csv"
        ref_sol = OUT / "w13_solubility_reference.csv"
        if not ref_audit.exists():
            raise SystemExit(f"없음: {ref_audit}")
        a = pd.read_csv(ref_audit, encoding="utf-8-sig")
        reps = a[a["status"] == "representative"]
        print(f"[검증] W13 실습 대표 {len(reps)}개로 재현 시도 "
              f"(실습과 동일하게 80% 홀드아웃 모델 사용)")
        out = predict_table(holdout_model, reps["id"].tolist(),
                            reps["smiles"].tolist(), args.workers)
        n_keep = int(out["keep_logS_ge_neg4"].sum())
        print(f"  입력 {len(out)}개 -> 유지 {n_keep}개")
        if ref_sol.exists():
            ref = pd.read_csv(ref_sol, encoding="utf-8-sig")
            n_ref = int(pd.to_numeric(ref["keep_logS_ge_neg4"]).sum())
            same = out.merge(ref[["id", "keep_logS_ge_neg4"]], on="id",
                             suffixes=("", "_ref"))
            agree = int((same["keep_logS_ge_neg4"] ==
                         same["keep_logS_ge_neg4_ref"]).sum())
            print(f"  실습 파일 기준 : {len(ref)}개 -> 유지 {n_ref}개")
            print(f"  판정 일치      : {agree}/{len(same)} "
                  f"({agree / len(same) * 100:.1f}%)")
        out.to_csv(OUT / "solubility_w13_validation.csv", index=False,
                   encoding="utf-8-sig")
        print()

    # ---- 본 선별 집합 -------------------------------------------------------
    sel = pd.read_parquet(SELECTED, columns=["chembl_id", "smiles"])
    print(f"[본 실행] 입력 {len(sel):,}개 (07_ro5_scaffold/selected)")
    out = predict_table(model, sel["chembl_id"].tolist(), sel["smiles"].tolist(),
                        args.workers)

    n_in, n_keep = len(out), int(out["keep_logS_ge_neg4"].sum())
    out.to_csv(OUT / "solubility.csv", index=False, encoding="utf-8-sig")
    out.to_parquet(OUT / "solubility.parquet", index=False)

    counts = pd.DataFrame([
        dict(step=1, stage="스캐폴드 대표 입력", input=n_in, passed=n_in,
             excluded=0, exclude_reason=""),
        dict(step=2, stage=f"예측 logS >= {KEEP_THRESHOLD}", input=n_in,
             passed=n_keep, excluded=n_in - n_keep,
             exclude_reason="pred_logS_lt_-4"),
    ])
    counts.to_csv(OUT / "counts.csv", index=False, encoding="utf-8-sig")

    (OUT / "model_card.json").write_text(json.dumps({
        "name": "ESOL solubility MLP",
        "training_data": "delaney-processed.csv (ESOL, Delaney 2004)",
        "label": LABEL,
        "inputs": FEATURES,
        "output": "pred_logS",
        "output_units": "log10(mol/L)",
        "interpretation": "값이 클수록 잘 녹는다. 1 단위 = 용해도 10배.",
        "architecture": f"MLPRegressor(hidden_layer_sizes={HIDDEN}, early_stopping=True)",
        "preprocessing": "StandardScaler",
        "evaluation": "Bemis-Murcko 골격 그룹 분할",
        "metrics": metrics,
        "gate": f"pred_logS >= {KEEP_THRESHOLD}",
        "n_input": n_in, "n_kept": n_keep,
        "NOT_a_binding_model": ("이 모델은 수용성만 예측한다. 통과 화합물이 EGFR에 "
                                "결합한다는 의미가 전혀 아니다."),
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\n  유지 {n_keep:,} / {n_in:,}  ({n_keep / n_in * 100:.1f}%)")
    print(f"  pred_logS  중앙값 {out['pred_logS'].median():.2f}  "
          f"범위 {out['pred_logS'].min():.2f} ~ {out['pred_logS'].max():.2f}")
    print(f"\nwrote -> {OUT.relative_to(ROOT)}")
    print("\n주의: 이 단계는 수용성 필터일 뿐이다. 통과한 화합물이 EGFR에 "
          "결합한다는 결론은 내릴 수 없다.")


if __name__ == "__main__":
    main()
