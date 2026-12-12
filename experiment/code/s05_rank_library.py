"""Stage 5 - rank the filtered ChEMBL library with the mutant-selectivity model.

Two XGBoost-GPU models are trained on the full ChEMBL activity data:

  * triple  - EGFR L858R/T790M/C797S potency  (the objective)
  * wt      - EGFR wild-type potency          (the anti-target)

Because the triple-mutant set is small (512 cpds), it is trained with transfer
learning: the model is first fit on the much larger L858R/T790M series and then
boosted further on the triple-mutant data, which is the approach used in the
published 4th-generation EGFR QSAR literature.

Ranking score = pred_triple - 0.5 * max(0, pred_wt - pred_triple)
i.e. potency against the resistant mutant, penalised when the compound is
predicted to be just as potent on wild-type EGFR (a known toxicity driver).

Run:  python src/s05_rank_library.py --top 25000
"""
from __future__ import annotations

import argparse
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
from sklearn.model_selection import GroupKFold
from xgboost import XGBRegressor

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")

try:
    import psutil
except ImportError:
    psutil = None

try:
    import torch
    GPU = torch.cuda.is_available()
except Exception:
    GPU = False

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
LIB = ROOT / "experiment" / "01_library" / "library_filtered.parquet"
OUT = ROOT / "experiment" / "02_activity"
SEED = 2026

TRIPLE = "L858R/T790M/C797S"
PRETRAIN = ["L858R/T790M", "T790M", "T790M/C797S", "C797S", "L858R"]
WT = "WT"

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


def featurise(smiles) -> np.ndarray:
    fps, des = [], []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        if m is None:
            fps.append(np.zeros(2048, dtype=np.int16))
            des.append([0.0] * len(DESC))
            continue
        arr = np.zeros((2048,), dtype=np.int16)
        DataStructs.ConvertToNumpyArray(MORGAN.GetCountFingerprint(m), arr)
        fps.append(arr)
        des.append([f(m) for _, f in DESC])
    return np.hstack([np.array(fps, dtype=np.float32),
                      np.nan_to_num(np.array(des, dtype=np.float32))])


def xgb(n_estimators=1500, **kw) -> XGBRegressor:
    return XGBRegressor(
        n_estimators=n_estimators, learning_rate=0.03, max_depth=7,
        subsample=0.8, colsample_bytree=0.4, min_child_weight=3,
        random_state=SEED, verbosity=0, tree_method="hist",
        device="cuda" if GPU else "cpu", **kw)


def fit_transfer(df: pd.DataFrame, target: str, pretrain: list[str]):
    """Pre-train on related variants, then continue boosting on the target."""
    pre = df[df["variant"].isin(pretrain)]
    tgt = df[df["variant"] == target]
    base = xgb(1200)
    base.fit(featurise(pre["canonical_smiles"]), pre["pact"].to_numpy("float32"))
    tuned = xgb(600)
    tuned.fit(featurise(tgt["canonical_smiles"]), tgt["pact"].to_numpy("float32"),
              xgb_model=base.get_booster())
    return tuned, len(pre), len(tgt)


def cv_report(df: pd.DataFrame, target: str, pretrain: list[str]) -> dict:
    """Scaffold-grouped CV of the transfer model, so the gain is auditable."""
    tgt = df[df["variant"] == target].reset_index(drop=True)
    pre = df[df["variant"].isin(pretrain)]
    Xp = featurise(pre["canonical_smiles"]); yp = pre["pact"].to_numpy("float32")
    Xt = featurise(tgt["canonical_smiles"]); yt = tgt["pact"].to_numpy("float32")
    groups = tgt["scaffold"].to_numpy()
    k = min(5, len(set(groups)))
    oof_plain = np.full(len(tgt), np.nan)
    oof_tx = np.full(len(tgt), np.nan)
    for tr, te in GroupKFold(n_splits=k).split(Xt, yt, groups):
        plain = xgb(1500); plain.fit(Xt[tr], yt[tr]); oof_plain[te] = plain.predict(Xt[te])
        base = xgb(1200); base.fit(Xp, yp)
        tx = xgb(600); tx.fit(Xt[tr], yt[tr], xgb_model=base.get_booster())
        oof_tx[te] = tx.predict(Xt[te])

    def m(p):
        return dict(mae=float(np.mean(np.abs(yt - p))),
                    r2=float(1 - np.sum((yt - p) ** 2) / np.sum((yt - yt.mean()) ** 2)),
                    spearman=float(pd.Series(yt).corr(pd.Series(p), method="spearman")))
    return {"target_only": m(oof_plain), "transfer": m(oof_tx), "n": int(len(tgt))}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=25000)
    ap.add_argument("--batch", type=int, default=100_000)
    args = ap.parse_args()

    if psutil is not None:
        try:
            psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
        except Exception:
            pass

    t0 = time.time()
    print(f"GPU={GPU}", flush=True)
    df = pd.read_parquet(ACT)

    print("CV: transfer vs target-only ...", flush=True)
    cv = cv_report(df, TRIPLE, PRETRAIN)
    print(json.dumps(cv, indent=2))
    (OUT / "transfer_cv.json").write_text(json.dumps(cv, indent=2), encoding="utf-8")

    print("fitting final models ...", flush=True)
    m_tri, n_pre, n_tgt = fit_transfer(df, TRIPLE, PRETRAIN)
    wt = df[df["variant"] == WT]
    m_wt = xgb(1500)
    m_wt.fit(featurise(wt["canonical_smiles"]), wt["pact"].to_numpy("float32"))
    print(f"  triple: pretrain {n_pre:,} -> finetune {n_tgt:,} | WT: {len(wt):,}")

    lib = pd.read_parquet(LIB)
    print(f"scoring library: {len(lib):,} compounds", flush=True)
    tri_pred, wt_pred = [], []
    for i in range(0, len(lib), args.batch):
        X = featurise(lib["smiles"].iloc[i:i + args.batch])
        tri_pred.append(m_tri.predict(X))
        wt_pred.append(m_wt.predict(X))
        print(f"  {min(i + args.batch, len(lib)):>9,}/{len(lib):,}"
              f"  {time.time() - t0:6.0f}s", flush=True)
    lib["pred_triple"] = np.concatenate(tri_pred)
    lib["pred_wt"] = np.concatenate(wt_pred)
    lib["selectivity"] = lib["pred_triple"] - lib["pred_wt"]
    lib["pred_pact"] = lib["pred_triple"] - 0.5 * np.clip(-lib["selectivity"], 0, None)

    lib.to_parquet(OUT / "library_scored.parquet", index=False)
    top = lib.nlargest(args.top, "pred_pact").reset_index(drop=True)
    top.to_parquet(OUT / "ranked_library.parquet", index=False)

    # reference inhibitors scored by the same model, as an internal sanity check
    refs = {
        "Osimertinib": "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
        "Gefitinib": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
        "Erlotinib": "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1",
        "Afatinib": "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1",
        "Lazertinib": "C=CC(=O)Nc1cc(Nc2nccc(-n3cc(CN(C)C)c(-c4ccccc4)n3)n2)c(OC)cc1N1CCOCC1",
        "BLU-945": "CO[C@@H]1CCN(c2nccc(Nc3cc4c(C(C)C)ccc(N5C[C@H](CS(C)(=O)=O)[C@H]5C)c4cn3)n2)C[C@@H]1F",
        "CH7233163": "CC(C)n1c2cc(Nc3ccnc(-c4cnn(S(=O)(=O)C5CC5)c4)n3)ncc2c2c(OCC(F)(F)F)cc(N3CCN(C)CC3)cc21",
        "EAI045": "O=C(Nc1nccs1)[C@@H](c1cc(F)ccc1O)N1Cc2ccccc2C1=O",
        "Brigatinib": "COc1cc(N2CCC(N3CCN(C)CC3)CC2)ccc1Nc1ncc(Cl)c(Nc2ccccc2P(C)(C)=O)n1",
    }
    Xr = featurise(list(refs.values()))
    ref_df = pd.DataFrame(dict(name=list(refs), smiles=list(refs.values()),
                               pred_triple=m_tri.predict(Xr),
                               pred_wt=m_wt.predict(Xr)))
    ref_df["selectivity"] = ref_df["pred_triple"] - ref_df["pred_wt"]
    ref_df["library_percentile"] = [
        float((lib["pred_triple"] < v).mean() * 100) for v in ref_df["pred_triple"]]
    ref_df.round(3).to_csv(OUT / "reference_scores.csv", index=False, encoding="utf-8-sig")

    pd.DataFrame([
        dict(stage="필터링 통과 라이브러리", n=len(lib)),
        dict(stage=f"예측 pAct 상위 {args.top:,}", n=len(top)),
    ]).to_csv(OUT / "ranking_funnel.csv", index=False, encoding="utf-8-sig")

    print(f"\ndone in {time.time() - t0:.0f}s")
    print(f"  top pred_triple: {top['pred_triple'].max():.2f} / "
          f"median {top['pred_triple'].median():.2f}")
    print(ref_df.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
