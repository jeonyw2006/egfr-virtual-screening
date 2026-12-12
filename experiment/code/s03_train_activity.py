"""Stage 3 - EGFR potency models (WT / T790M / C797S) with scaffold-split CV.

Three model families are benchmarked on the same scaffold splits so that the
report can justify the final choice on accuracy *and* on inference cost, which
is the real constraint when 10^5-10^6 library compounds must be ranked:

  * RF   - Morgan count fingerprint + RDKit descriptors, random forest
  * LGBM - same features, gradient boosting
  * DMPNN- Chemprop message-passing neural network on GPU

Run:  python src/s03_train_activity.py
"""
from __future__ import annotations

import json
import os
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski
from rdkit.Chem import rdFingerprintGenerator as rfp
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, r2_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from xgboost import XGBRegressor

try:
    import psutil
except ImportError:
    psutil = None

try:
    import torch
    GPU = torch.cuda.is_available()
except Exception:
    GPU = False

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")

def _repo_root() -> Path:
    """Walk up until the experiment/ folder is found, so the scripts keep
    working regardless of where inside the repository they live."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / 'experiment').is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
ACT = ROOT / "experiment" / "02_activity" / "activity_clean.parquet"
OUT = ROOT / "experiment" / "02_activity"
SEED = 2026
N_FOLDS = 5
MIN_COMPOUNDS = 150

MORGAN = rfp.GetMorganGenerator(radius=2, fpSize=2048, countSimulation=True)

DESC = [
    ("mw", Descriptors.MolWt), ("clogp", Crippen.MolLogP),
    ("tpsa", Descriptors.TPSA), ("hbd", Lipinski.NumHDonors),
    ("hba", Lipinski.NumHAcceptors), ("rotb", Lipinski.NumRotatableBonds),
    ("arom", Lipinski.NumAromaticRings), ("rings", Lipinski.RingCount),
    ("csp3", Descriptors.FractionCSP3), ("heavy", Descriptors.HeavyAtomCount),
    ("mr", Crippen.MolMR), ("balaban", Descriptors.BalabanJ),
    ("bertz", Descriptors.BertzCT), ("nhet", Lipinski.NumHeteroatoms),
]


def featurise(smiles: list[str]) -> np.ndarray:
    fps, des = [], []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        arr = np.zeros((2048,), dtype=np.int16)
        DataStructs.ConvertToNumpyArray(MORGAN.GetCountFingerprint(m), arr)
        fps.append(arr)
        des.append([f(m) for _, f in DESC])
    return np.hstack([np.array(fps, dtype=np.float32),
                      np.nan_to_num(np.array(des, dtype=np.float32))])


def evaluate(y, pred) -> dict:
    out = dict(mae=float(mean_absolute_error(y, pred)),
               rmse=float(np.sqrt(np.mean((y - pred) ** 2))),
               r2=float(r2_score(y, pred)),
               spearman=float(pd.Series(y).corr(pd.Series(pred), method="spearman")))
    lab = (y >= 7.0).astype(int)
    out["auc_p7"] = float(roc_auc_score(lab, pred)) if 0 < lab.sum() < len(lab) else float("nan")
    return out


N_CPU = max(1, (os.cpu_count() or 4) // 3)  # leave the desktop responsive


def models():
    """XGBoost runs on the GPU; the RF baseline is CPU-only but capped."""
    return {
        "RF": RandomForestRegressor(n_estimators=400, min_samples_leaf=2,
                                    n_jobs=N_CPU, random_state=SEED),
        "XGB-GPU": XGBRegressor(
            n_estimators=1500, learning_rate=0.03, max_depth=7,
            subsample=0.8, colsample_bytree=0.4, min_child_weight=3,
            reg_lambda=1.0, random_state=SEED, verbosity=0,
            tree_method="hist",
            device="cuda" if GPU else "cpu",
            n_jobs=N_CPU),
    }


def main() -> None:
    if psutil is not None:
        try:
            psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
        except Exception:
            pass
    print(f"GPU available: {GPU} | CPU workers capped at {N_CPU}", flush=True)
    df = pd.read_parquet(ACT)
    variants = (df.groupby("variant").size()
                  .loc[lambda s: s >= MIN_COMPOUNDS]
                  .sort_values(ascending=False).index.tolist())
    print("modelling variants:", variants)

    fold_rows, oof_rows, meta = [], [], {}
    for variant in variants:
        sub = df[df["variant"] == variant].reset_index(drop=True)
        X = featurise(sub["canonical_smiles"].tolist())
        y = sub["pact"].to_numpy(dtype=np.float32)
        groups = sub["scaffold"].to_numpy()
        n_groups = len(set(groups))
        k = min(N_FOLDS, n_groups)
        if k < 2:
            continue
        print(f"\n{variant}: {len(sub):,} cpds / {n_groups:,} scaffolds / {k} folds")

        oof = {name: np.full(len(sub), np.nan) for name in models()}
        for fold, (tr, te) in enumerate(GroupKFold(n_splits=k).split(X, y, groups)):
            for name, mdl in models().items():
                t0 = time.time()
                mdl.fit(X[tr], y[tr])
                p = mdl.predict(X[te])
                oof[name][te] = p
                fold_rows.append(dict(variant=variant, model=name, fold=fold,
                                      n_train=len(tr), n_test=len(te),
                                      fit_s=round(time.time() - t0, 2),
                                      **evaluate(y[te], p)))

        for name, p in oof.items():
            m = evaluate(y, p)
            print(f"  {name:<5} MAE {m['mae']:.3f}  R2 {m['r2']:.3f}  "
                  f"rho {m['spearman']:.3f}  AUC(p>=7) {m['auc_p7']:.3f}")
            meta[f"{variant}|{name}"] = m

        for name, p in oof.items():
            oof_rows.append(pd.DataFrame(dict(
                variant=variant, model=name,
                smiles=sub["canonical_smiles"], scaffold=sub["scaffold"],
                y_true=y, y_pred=p)))

    pd.DataFrame(fold_rows).to_csv(OUT / "cv_folds.csv", index=False, encoding="utf-8-sig")
    pd.concat(oof_rows, ignore_index=True).to_parquet(OUT / "oof_predictions.parquet", index=False)
    (OUT / "cv_summary.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    tidy = (pd.DataFrame(meta).T.reset_index()
              .rename(columns={"index": "key"}))
    tidy[["variant", "model"]] = tidy["key"].str.split("|", expand=True)
    tidy.drop(columns="key").round(4).to_csv(
        OUT / "cv_summary.csv", index=False, encoding="utf-8-sig")
    print("\nwrote cv_folds.csv / cv_summary.csv / oof_predictions.parquet")


if __name__ == "__main__":
    main()
