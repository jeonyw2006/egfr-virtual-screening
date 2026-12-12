"""Stage 8 - expand the chemical space around the virtual-screening hits.

Three complementary REINVENT 4 generators are run from the top docked hits, so
the report can show how far beyond ChEMBL the search reached and at what cost:

  * mol2mol   - similarity-constrained analogues of each hit (safest, keeps SAR)
  * libinvent - keeps the hit Murcko scaffold, re-decorates the R-groups
  * denovo    - unconstrained sampling from the PubChem prior (widest, noisiest)

Everything generated is pushed back through the same activity / ADMET filters
as the ChEMBL library, so generated and catalogue compounds stay comparable.

Run:  python src/s08_generate.py --n-seeds 20 --n-per-seed 200
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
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
OUT = ROOT / "experiment" / "05_generative"
RUN = OUT / "runs"
for d in (OUT, RUN):
    d.mkdir(parents=True, exist_ok=True)

PRIORS = ROOT / "tools" / "priors"
PY = ROOT / ".venv-reinvent" / "Scripts" / "python.exe"

MOL2MOL = PRIORS / "pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior"
LIBINVENT = PRIORS / "libinvent.prior"
DENOVO = PRIORS / "reinvent_pubchem.prior"

MORGAN = rfp.GetMorganGenerator(radius=2, fpSize=2048)


def toml_sampling(name: str, model: Path, out_csv: Path, n: int,
                  smiles_file: Path | None, extra: str = "") -> Path:
    cfg = RUN / f"{name}.toml"
    lines = [
        'run_type = "sampling"',
        'device = "cuda:0"',
        "",
        "[parameters]",
        f'model_file = "{model.as_posix()}"',
        f'output_file = "{out_csv.as_posix()}"',
        f"num_smiles = {n}",
        'unique_molecules = true',
        'randomize_smiles = true',
    ]
    if smiles_file is not None:
        lines.append(f'smiles_file = "{smiles_file.as_posix()}"')
    if extra:
        lines.append(extra)
    cfg.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return cfg


def run_reinvent(cfg: Path, log: Path) -> bool:
    t0 = time.time()
    res = subprocess.run([str(PY), "-m", "reinvent.Reinvent", str(cfg)],
                         capture_output=True, text=True)
    log.write_text((res.stdout or "") + "\n--- STDERR ---\n" + (res.stderr or ""),
                   encoding="utf-8")
    ok = res.returncode == 0
    print(f"    {cfg.stem}: {'ok' if ok else 'FAILED'} in {time.time() - t0:.0f}s",
          flush=True)
    if not ok:
        print("      " + (res.stderr or "")[-400:].replace("\n", "\n      "))
    return ok


def read_generated(path: Path) -> list[str]:
    if not path.exists():
        return []
    df = pd.read_csv(path)
    for col in ("SMILES", "smiles", "Output_SMILES", "output_smiles"):
        if col in df.columns:
            return df[col].dropna().astype(str).tolist()
    return df.iloc[:, 0].dropna().astype(str).tolist()


def canonical(smi: str):
    m = Chem.MolFromSmiles(smi)
    if m is None or m.GetNumHeavyAtoms() < 12:
        return None, None, None
    return (Chem.MolToSmiles(m), m,
            MurckoScaffold.MurckoScaffoldSmiles(mol=m) or "(acyclic)")


def attachment_scaffold(smi: str) -> str | None:
    """Turn a hit into a LibInvent scaffold by cutting terminal R-groups."""
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    core = MurckoScaffold.GetScaffoldForMol(m)
    if core is None or core.GetNumAtoms() < 8:
        return None
    rw = Chem.RWMol(core)
    idx = [a.GetIdx() for a in rw.GetAtoms()
           if a.GetIsAromatic() and a.GetTotalNumHs() > 0]
    if not idx:
        return None
    for i in idx[:2]:
        star = rw.AddAtom(Chem.Atom(0))
        rw.AddBond(i, star, Chem.BondType.SINGLE)
    try:
        out = Chem.MolToSmiles(rw.GetMol())
        Chem.MolFromSmiles(out)
        return out
    except Exception:
        return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--hits", default=str(ROOT / "experiment" / "04_docking" / "docking_results.parquet"))
    ap.add_argument("--fallback", default=str(ROOT / "experiment" / "02_activity" / "ranked_library.parquet"))
    ap.add_argument("--n-seeds", type=int, default=20)
    ap.add_argument("--n-per-seed", type=int, default=200)
    ap.add_argument("--n-denovo", type=int, default=5000)
    args = ap.parse_args()

    src = Path(args.hits)
    if not src.exists():
        src = Path(args.fallback)
        print(f"docking results absent, seeding from {src.name}")
    hits = pd.read_parquet(src)
    sort_col = next((c for c in ("cnn_affinity_primary", "vina_affinity_primary",
                                 "pred_pact") if c in hits.columns), None)
    asc = sort_col == "vina_affinity_primary"
    hits = hits.sort_values(sort_col, ascending=asc).head(args.n_seeds)
    seeds = hits["smiles"].dropna().unique().tolist()
    print(f"{len(seeds)} seed structures (ranked by {sort_col})", flush=True)

    seed_file = RUN / "seeds.smi"
    seed_file.write_text("\n".join(seeds) + "\n", encoding="utf-8")

    records: list[dict] = []
    meta: dict = {}

    # 1) mol2mol analogues ---------------------------------------------------
    out_csv = RUN / "mol2mol.csv"
    cfg = toml_sampling("mol2mol", MOL2MOL, out_csv,
                        args.n_per_seed * len(seeds), seed_file,
                        extra='sample_strategy = "beamsearch"\ntemperature = 1.0')
    if run_reinvent(cfg, RUN / "mol2mol.log"):
        for s in read_generated(out_csv):
            records.append(dict(source="mol2mol", smiles=s))

    # 2) libinvent scaffold decoration --------------------------------------
    scaffolds = [s for s in (attachment_scaffold(x) for x in seeds) if s]
    if scaffolds:
        scaf_file = RUN / "scaffolds.smi"
        scaf_file.write_text("\n".join(scaffolds) + "\n", encoding="utf-8")
        out_csv = RUN / "libinvent.csv"
        cfg = toml_sampling("libinvent", LIBINVENT, out_csv,
                            args.n_per_seed * len(scaffolds), scaf_file)
        if run_reinvent(cfg, RUN / "libinvent.log"):
            for s in read_generated(out_csv):
                records.append(dict(source="libinvent", smiles=s))
        meta["n_scaffolds"] = len(scaffolds)

    # 3) de novo -------------------------------------------------------------
    out_csv = RUN / "denovo.csv"
    cfg = toml_sampling("denovo", DENOVO, out_csv, args.n_denovo, None)
    if run_reinvent(cfg, RUN / "denovo.log"):
        for s in read_generated(out_csv):
            records.append(dict(source="denovo", smiles=s))

    if not records:
        sys.exit("no molecules generated - check experiment/05_generative/runs/*.log")

    gen = pd.DataFrame(records)
    seen_lib = set()
    lib_path = ROOT / "experiment" / "01_library" / "library_filtered.parquet"
    if lib_path.exists():
        seen_lib = set(pd.read_parquet(lib_path, columns=["smiles"])["smiles"])

    seed_fps = [MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in seeds]
    rows = []
    for src_name, smi in zip(gen["source"], gen["smiles"]):
        canon, mol, scaf = canonical(smi)
        if canon is None:
            continue
        fp = MORGAN.GetFingerprint(mol)
        sim = max(DataStructs.BulkTanimotoSimilarity(fp, seed_fps))
        rows.append(dict(source=src_name, smiles=canon, scaffold=scaf,
                         max_sim_to_seed=round(sim, 4),
                         in_chembl_library=int(canon in seen_lib)))
    out = pd.DataFrame(rows).drop_duplicates("smiles").reset_index(drop=True)
    out["chembl_id"] = [f"GEN{i:07d}" for i in range(len(out))]
    out.to_parquet(OUT / "generated.parquet", index=False)

    summary = (out.groupby("source")
                  .agg(n=("smiles", "size"),
                       n_scaffolds=("scaffold", "nunique"),
                       novel_vs_chembl=("in_chembl_library", lambda s: int((s == 0).sum())),
                       median_sim=("max_sim_to_seed", "median"))
                  .reset_index())
    summary.to_csv(OUT / "generation_summary.csv", index=False, encoding="utf-8-sig")

    meta.update(dict(n_seeds=len(seeds), seed_source=src.name,
                     total_generated=int(len(gen)), unique_valid=int(len(out)),
                     finished_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())))
    (OUT / "generation_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    print("\n" + summary.to_string(index=False))


if __name__ == "__main__":
    main()
