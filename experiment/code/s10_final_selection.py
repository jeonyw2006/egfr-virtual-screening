"""Stage 10 - consensus ranking and final candidate selection.

Combines the three orthogonal evidence streams into one auditable decision:

  * ligand-based  : XGBoost transfer model, triple-mutant pAct and WT selectivity
  * property/ADMET: ADMET-AI gate (already applied) plus QED and lead-likeness
  * structure     : docking score on 6LUD and the 6JXT wild-type counterscreen

Compounds are then diversified by Murcko scaffold so the final list is not eight
analogues of one chemotype, and each survivor gets a one-line rationale.

Run:  python src/s10_final_selection.py --n 8
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED
from rdkit.Chem import rdFingerprintGenerator as rfp
from rdkit.Chem.Scaffolds import MurckoScaffold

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
EXP = ROOT / "experiment"
OUT = EXP / "06_final"
OUT.mkdir(parents=True, exist_ok=True)

MORGAN = rfp.GetMorganGenerator(radius=2, fpSize=2048)

KNOWN = {
    "Osimertinib": "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
    "Gefitinib": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
    "Afatinib": "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1",
    "BLU-945": "CO[C@@H]1CCN(c2nccc(Nc3cc4c(C(C)C)ccc(N5C[C@H](CS(C)(=O)=O)[C@H]5C)c4cn3)n2)C[C@@H]1F",
    "CH7233163": "CC(C)n1c2cc(Nc3ccnc(-c4cnn(S(=O)(=O)C5CC5)c4)n3)ncc2c2c(OCC(F)(F)F)cc(N3CCN(C)CC3)cc21",
    "Lazertinib": "C=CC(=O)Nc1cc(Nc2nccc(-n3cc(CN(C)C)c(-c4ccccc4)n3)n2)c(OC)cc1N1CCOCC1",
}


def zscore(s: pd.Series) -> pd.Series:
    sd = s.std(ddof=0)
    return (s - s.mean()) / sd if sd and np.isfinite(sd) else s * 0.0


def novelty(smiles: list[str]) -> list[float]:
    ref = [MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in KNOWN.values()]
    out = []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        if m is None:
            out.append(np.nan)
            continue
        fp = MORGAN.GetFingerprint(m)
        out.append(round(max(DataStructs.BulkTanimotoSimilarity(fp, ref)), 4))
    return out


def describe(smi: str) -> dict:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return {}
    return dict(
        mw=round(Descriptors.MolWt(m), 1),
        clogp=round(Crippen.MolLogP(m), 2),
        tpsa=round(Descriptors.TPSA(m), 1),
        hbd=Lipinski.NumHDonors(m), hba=Lipinski.NumHAcceptors(m),
        rotb=Lipinski.NumRotatableBonds(m),
        qed=round(QED.qed(m), 3),
        scaffold=MurckoScaffold.MurckoScaffoldSmiles(mol=m) or "(acyclic)",
    )


def rationale(r: pd.Series) -> str:
    bits = []
    if pd.notna(r.get("pred_triple")):
        bits.append(f"삼중변이 예측 pAct {r['pred_triple']:.2f}")
    if pd.notna(r.get("selectivity")):
        bits.append(f"WT 대비 선택성 {r['selectivity']:+.2f}")
    for col, label in (("cnn_affinity_primary", "GNINA CNN"),
                       ("vina_affinity_primary", "Vina")):
        if pd.notna(r.get(col)):
            bits.append(f"{label} {r[col]:.2f}")
    if pd.notna(r.get("dock_selectivity")):
        bits.append(f"도킹 선택성 {r['dock_selectivity']:+.2f}")
    if pd.notna(r.get("qed")):
        bits.append(f"QED {r['qed']:.2f}")
    if pd.notna(r.get("max_sim_to_known")):
        bits.append(f"기존약 최대 유사도 {r['max_sim_to_known']:.2f}")
    return " · ".join(bits)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--pool", type=int, default=400)
    ap.add_argument("--max-sim-known", type=float, default=0.85)
    args = ap.parse_args()

    dock_p = EXP / "04_docking" / "docking_results.parquet"
    adm_p = EXP / "03_admet" / "admet_passed.parquet"
    rank_p = EXP / "02_activity" / "ranked_library.parquet"
    src = next((p for p in (dock_p, adm_p, rank_p) if p.exists()), None)
    if src is None:
        raise SystemExit("no upstream results found")
    df = pd.read_parquet(src).copy()
    print(f"source: {src.relative_to(ROOT)}  ({len(df):,} rows)")

    # ---- consensus score ---------------------------------------------------
    terms, weights, used = [], [], []
    if "pred_triple" in df:
        terms.append(zscore(df["pred_triple"])); weights.append(1.0); used.append("pred_triple")
    if "selectivity" in df:
        terms.append(zscore(df["selectivity"].clip(-3, 3))); weights.append(0.6); used.append("selectivity")
    if "cnn_affinity_primary" in df and df["cnn_affinity_primary"].notna().any():
        terms.append(zscore(df["cnn_affinity_primary"])); weights.append(1.0); used.append("cnn_affinity_primary")
    elif "vina_affinity_primary" in df and df["vina_affinity_primary"].notna().any():
        terms.append(zscore(-df["vina_affinity_primary"])); weights.append(1.0); used.append("vina_affinity_primary")
    if "dock_selectivity" in df and df["dock_selectivity"].notna().any():
        terms.append(zscore(df["dock_selectivity"])); weights.append(0.5); used.append("dock_selectivity")
    if "qed" in df:
        terms.append(zscore(df["qed"])); weights.append(0.3); used.append("qed")

    mat = pd.concat(terms, axis=1).fillna(0.0).to_numpy()
    df["consensus"] = (mat * np.asarray(weights)).sum(axis=1) / sum(weights)
    print(f"consensus terms: {used}")

    pool = df.nlargest(min(args.pool, len(df)), "consensus").reset_index(drop=True)
    pool["max_sim_to_known"] = novelty(pool["smiles"].tolist())
    desc = pd.DataFrame([describe(s) for s in pool["smiles"]])
    for c in desc.columns:
        if c not in pool.columns:
            pool[c] = desc[c]
        else:
            pool[c] = pool[c].fillna(desc[c])

    pool = pool[pool["max_sim_to_known"] <= args.max_sim_known]
    print(f"pool after novelty filter (<= {args.max_sim_known}): {len(pool):,}")

    # ---- scaffold-diverse pick --------------------------------------------
    picked, seen = [], set()
    for _, r in pool.sort_values("consensus", ascending=False).iterrows():
        sc = r.get("scaffold") or "(acyclic)"
        if sc in seen:
            continue
        seen.add(sc)
        picked.append(r)
        if len(picked) >= args.n:
            break
    final = pd.DataFrame(picked).reset_index(drop=True)
    final["rank"] = np.arange(1, len(final) + 1)
    final["rationale"] = final.apply(rationale, axis=1)

    keep = ["rank", "chembl_id", "smiles", "scaffold", "consensus",
            "pred_triple", "pred_wt", "selectivity",
            "cnn_affinity_primary", "cnn_score_primary", "vina_affinity_primary",
            "dock_selectivity", "mw", "clogp", "tpsa", "hbd", "hba", "rotb",
            "qed", "max_sim_to_known", "source", "rationale"]
    cols = [c for c in keep if c in final.columns]
    final[cols].round(4).to_csv(OUT / "final_candidates.csv", index=False,
                                encoding="utf-8-sig")
    pool.round(4).to_csv(OUT / "candidate_pool.csv", index=False, encoding="utf-8-sig")

    (OUT / "selection_meta.json").write_text(json.dumps({
        "source": str(src.relative_to(ROOT)),
        "consensus_terms": used,
        "weights": weights,
        "pool_size": int(len(pool)),
        "max_sim_to_known": args.max_sim_known,
        "n_final": int(len(final)),
        "n_scaffolds": int(final["scaffold"].nunique()) if len(final) else 0,
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\nfinal {len(final)} candidates across {final['scaffold'].nunique()} scaffolds")
    show = [c for c in ("rank", "chembl_id", "pred_triple", "selectivity",
                        "cnn_affinity_primary", "vina_affinity_primary",
                        "qed", "max_sim_to_known") if c in final.columns]
    print(final[show].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
