"""Stage 2 - pull EGFR bioactivity data from the ChEMBL web service.

ChEMBL stores EGFR point mutants under the single wild-type target CHEMBL203
and records the mutation on the *assay* (`variant_sequence.mutation`), not on a
separate target id. This script therefore builds an assay -> mutation map first,
then joins it onto the activity records so that WT / T790M / C797S series can be
modelled separately.

Run:  python src/s02_fetch_activity.py
"""
from __future__ import annotations

import json
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize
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
OUT = ROOT / "experiment" / "02_activity"
OUT.mkdir(parents=True, exist_ok=True)

BASE = "https://www.ebi.ac.uk/chembl/api/data"
TARGET = "CHEMBL203"  # Homo sapiens Epidermal growth factor receptor (erbB1)

SESSION = requests.Session()
SESSION.headers["Accept"] = "application/json"

MUT_TOKENS = ["T790M", "C797S", "L858R", "L861Q", "G719S", "G719A", "G719C",
              "D761Y", "L792", "G796", "V948R", "DEL19", "DELE746", "E746",
              "EXON19", "INS", "T854A", "S768I"]


def get(path: str, **params) -> dict:
    params.setdefault("format", "json")
    last = None
    for attempt in range(6):
        try:
            r = SESSION.get(f"{BASE}/{path}", params=params, timeout=120)
            if r.status_code == 200:
                return r.json()
            last = f"HTTP {r.status_code}"
        except requests.RequestException as e:
            last = str(e)
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"{path} failed: {last}")


def paged(path: str, key: str, limit: int = 1000, **params):
    offset = 0
    while True:
        data = get(path, offset=offset, limit=limit, **params)
        items = data.get(key, [])
        if not items:
            return
        yield from items
        if not data.get("page_meta", {}).get("next"):
            return
        offset += len(items)


def fetch_assay_map() -> pd.DataFrame:
    rows = []
    for a in paged("assay", "assays", target_chembl_id=TARGET):
        vs = a.get("variant_sequence") or {}
        rows.append(dict(
            assay_chembl_id=a["assay_chembl_id"],
            assay_type=a.get("assay_type"),
            description=(a.get("description") or "")[:400],
            mutation=vs.get("mutation"),
            variant_accession=vs.get("accession"),
            confidence=a.get("confidence_score"),
            organism=a.get("assay_organism"),
        ))
    df = pd.DataFrame(rows)
    df.to_parquet(OUT / "assay_map.parquet", index=False)
    return df


def fetch_activities() -> pd.DataFrame:
    rows = []
    for a in paged("activity", "activities",
                   target_chembl_id=TARGET,
                   standard_type__in="IC50,Ki,Kd",
                   standard_relation="="):
        if not a.get("canonical_smiles") or a.get("standard_value") is None:
            continue
        rows.append(dict(
            molecule_chembl_id=a["molecule_chembl_id"],
            smiles=a["canonical_smiles"],
            assay_chembl_id=a.get("assay_chembl_id"),
            standard_type=a["standard_type"],
            standard_value=float(a["standard_value"]),
            standard_units=a.get("standard_units"),
            pchembl=a.get("pchembl_value"),
        ))
        if len(rows) % 20000 == 0:
            print(f"    {len(rows):,} activities ...", flush=True)
    return pd.DataFrame(rows)


def norm_variant(mutation, description) -> str:
    """Collapse free-text mutation strings into analysis-ready variant labels."""
    text = f"{mutation or ''} {description or ''}".upper().replace("-", "").replace(" ", "")
    found = {t for t in MUT_TOKENS if t in text}
    del19 = bool(found & {"DEL19", "DELE746", "E746", "EXON19"})
    if "C797S" in found and "T790M" in found and "L858R" in found:
        return "L858R/T790M/C797S"
    if "C797S" in found and "T790M" in found:
        return "T790M/C797S"
    if "C797S" in found:
        return "C797S"
    if "T790M" in found and "L858R" in found:
        return "L858R/T790M"
    if "T790M" in found and del19:
        return "del19/T790M"
    if "T790M" in found:
        return "T790M"
    if "L858R" in found:
        return "L858R"
    if del19:
        return "del19"
    if found:
        return "other mutant"
    return "WT"


_chooser = rdMolStandardize.LargestFragmentChooser()
_uncharger = rdMolStandardize.Uncharger()


def standardise(smi: str):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None, None
    try:
        m = _uncharger.uncharge(_chooser.choose(m))
        Chem.SanitizeMol(m)
    except Exception:
        return None, None
    return Chem.MolToSmiles(m), MurckoScaffold.MurckoScaffoldSmiles(mol=m) or "(acyclic)"


def main() -> None:
    t0 = time.time()
    print("1/4 assays ...", flush=True)
    assays = fetch_assay_map()
    n_var = int(assays["mutation"].notna().sum())
    print(f"    {len(assays):,} assays ({n_var:,} with annotated variant)")

    print("2/4 activities ...", flush=True)
    raw = fetch_activities()
    raw.to_parquet(OUT / "activity_raw.parquet", index=False)
    print(f"    {len(raw):,} raw IC50/Ki/Kd records")

    print("3/4 joining + cleaning ...", flush=True)
    df = raw.merge(assays[["assay_chembl_id", "mutation", "description", "assay_type"]],
                   on="assay_chembl_id", how="left")
    df["variant"] = [norm_variant(m, d)
                     for m, d in zip(df["mutation"], df["description"])]

    df = df[df["standard_units"] == "nM"]
    df = df[(df["standard_value"] > 0) & (df["standard_value"] < 1e7)].copy()
    df["pact"] = np.where(
        df["pchembl"].notna(),
        pd.to_numeric(df["pchembl"], errors="coerce"),
        9.0 - np.log10(df["standard_value"]))
    df = df[df["pact"].between(2.0, 12.0)]

    print("4/4 standardising structures ...", flush=True)
    uniq = pd.Series(df["smiles"].unique())
    std = {s: standardise(s) for s in uniq}
    df["canonical_smiles"] = df["smiles"].map(lambda s: std[s][0])
    df["scaffold"] = df["smiles"].map(lambda s: std[s][1])
    df = df[df["canonical_smiles"].notna()]

    agg = (df.groupby(["canonical_smiles", "variant"], as_index=False)
             .agg(pact=("pact", "median"),
                  pact_std=("pact", "std"),
                  n_records=("pact", "size"),
                  scaffold=("scaffold", "first"),
                  molecule_chembl_id=("molecule_chembl_id", "first")))
    agg["pact_std"] = agg["pact_std"].fillna(0.0)
    agg.to_parquet(OUT / "activity_clean.parquet", index=False)

    summary = (agg.groupby("variant")
                  .agg(n_compounds=("pact", "size"),
                       n_scaffolds=("scaffold", "nunique"),
                       median_pact=("pact", "median"),
                       n_active_p7=("pact", lambda s: int((s >= 7).sum())),
                       n_active_p8=("pact", lambda s: int((s >= 8).sum())))
                  .reset_index().sort_values("n_compounds", ascending=False))
    summary["median_pact"] = summary["median_pact"].round(2)
    summary.to_csv(OUT / "variant_summary.csv", index=False, encoding="utf-8-sig")

    (OUT / "fetch_meta.json").write_text(json.dumps({
        "target_chembl_id": TARGET,
        "n_assays": int(len(assays)),
        "n_assays_with_variant": n_var,
        "raw_records": int(len(raw)),
        "clean_compound_variant_pairs": int(len(agg)),
        "unique_compounds": int(agg["canonical_smiles"].nunique()),
        "elapsed_s": round(time.time() - t0, 1),
        "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }, indent=2), encoding="utf-8")

    print(f"\ndone in {time.time() - t0:.0f}s\n")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
