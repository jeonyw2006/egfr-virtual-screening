"""Stage 1 - ChEMBL 37 full library -> drug-like, lead-like screening set.

Streams the 2.9M-compound ChEMBL SMILES dump through RDKit with a process pool,
standardises each structure, computes physicochemical descriptors and structural
alerts, and records a stage-by-stage funnel used for the report figures.

Run:  python src/s01_build_library.py
"""
from __future__ import annotations

import argparse
import csv
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

try:
    import psutil
except ImportError:  # optional, only used to stay out of the way of the desktop
    psutil = None

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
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
SRC = ROOT.parent / "chembl_37_id_smiles.txt"
OUT = ROOT / "experiment" / "01_library"
OUT.mkdir(parents=True, exist_ok=True)

MW = (250.0, 550.0)
CLOGP = (-1.0, 5.5)
TPSA = (20.0, 140.0)
HEAVY = (16, 40)
HBD_MAX, HBA_MAX, ROTB_MAX = 5, 10, 10

STAGES = [
    "ChEMBL 37 전체",
    "RDKit 파싱 성공",
    "표준화·탈염 후 고유 구조",
    "원소/크기 제한 통과",
    "물리화학 필터 통과",
    "구조 알림(PAINS/Brenk) 통과",
]

ALLOWED = {"C", "N", "O", "S", "F", "Cl", "Br", "I", "P", "H"}

_chooser = None
_uncharger = None
_pains = None
_brenk = None


def _be_polite() -> None:
    """Drop to below-normal priority so the interactive desktop stays smooth."""
    if psutil is None:
        return
    try:
        p = psutil.Process()
        p.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS if os.name == "nt" else 10)
    except Exception:
        pass


def _init() -> None:
    global _chooser, _uncharger, _pains, _brenk
    _be_polite()
    _chooser = rdMolStandardize.LargestFragmentChooser()
    _uncharger = rdMolStandardize.Uncharger()
    p = FilterCatalogParams()
    p.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    _pains = FilterCatalog(p)
    b = FilterCatalogParams()
    b.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
    _brenk = FilterCatalog(b)


def process(rec: tuple[str, str]):
    """Return (stage_reached, row_or_None). stage_reached indexes STAGES."""
    cid, smi = rec
    mol = Chem.MolFromSmiles(smi)
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        return 0, None

    mol = _chooser.choose(mol)
    try:
        mol = _uncharger.uncharge(mol)
        Chem.SanitizeMol(mol)
    except Exception:
        return 0, None
    canon = Chem.MolToSmiles(mol)
    if not canon:
        return 0, None

    heavy = mol.GetNumHeavyAtoms()
    syms = {a.GetSymbol() for a in mol.GetAtoms()}
    if not syms <= ALLOWED or not (HEAVY[0] <= heavy <= HEAVY[1]):
        return 2, (cid, canon, None)

    mw = Descriptors.MolWt(mol)
    clogp = Crippen.MolLogP(mol)
    tpsa = Descriptors.TPSA(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    rotb = Lipinski.NumRotatableBonds(mol)
    rings = Lipinski.RingCount(mol)
    arom = Lipinski.NumAromaticRings(mol)
    frac_csp3 = Descriptors.FractionCSP3(mol)
    qed = QED.qed(mol)

    ok_phys = (
        MW[0] <= mw <= MW[1]
        and CLOGP[0] <= clogp <= CLOGP[1]
        and TPSA[0] <= tpsa <= TPSA[1]
        and hbd <= HBD_MAX
        and hba <= HBA_MAX
        and rotb <= ROTB_MAX
        and rings >= 1
    )
    row = dict(
        chembl_id=cid, smiles=canon, mw=round(mw, 2), clogp=round(clogp, 3),
        tpsa=round(tpsa, 2), hbd=hbd, hba=hba, rotb=rotb, rings=rings,
        arom_rings=arom, heavy=heavy, frac_csp3=round(frac_csp3, 3),
        qed=round(qed, 4),
    )
    if not ok_phys:
        return 3, (cid, canon, row)

    pains_hit = _pains.HasMatch(mol)
    brenk_hit = _brenk.HasMatch(mol)
    row["pains"] = int(pains_hit)
    row["brenk"] = int(brenk_hit)
    if pains_hit or brenk_hit:
        return 4, (cid, canon, row)

    row["scaffold"] = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "(acyclic)"
    return 5, (cid, canon, row)


def reader():
    with SRC.open("r", encoding="utf-8", newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        next(rd, None)
        for parts in rd:
            if len(parts) >= 2 and parts[1]:
                yield parts[0], parts[1]


LOG = OUT / "stage1.log"


def log(msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) // 3),
                    help="worker processes (default: ~1/3 of logical cores)")
    ap.add_argument("--limit", type=int, default=0, help="debug: stop after N rows")
    args = ap.parse_args()

    if not SRC.exists():
        sys.exit(f"missing input: {SRC}")
    LOG.write_text("", encoding="utf-8")
    _be_polite()

    counts = [0] * len(STAGES)
    seen: set[str] = set()
    passed: list[dict] = []
    rejected_phys: list[dict] = []
    shards: list[Path] = []
    t0 = time.time()

    def flush_shard() -> None:
        if not passed:
            return
        p = OUT / f"_shard_{len(shards):03d}.parquet"
        pd.DataFrame(passed).to_parquet(p, index=False)
        shards.append(p)
        passed.clear()
        log(f"  shard {p.name} written")

    log(f"start: {SRC.name} ({SRC.stat().st_size / 1e6:.0f} MB), "
        f"{args.workers} workers @ below-normal priority")

    src_iter = reader()
    if args.limit:
        import itertools
        src_iter = itertools.islice(src_iter, args.limit)

    with mp.Pool(processes=args.workers, initializer=_init) as pool:
        for stage, payload in pool.imap_unordered(process, src_iter, chunksize=1000):
            counts[0] += 1
            if counts[0] % 200_000 == 0:
                log(f"  {counts[0]:>9,} read | {counts[5]:>8,} kept | "
                    f"{time.time() - t0:6.0f}s")
            if payload is None:
                continue
            counts[1] += 1
            cid, canon, row = payload
            if canon in seen:
                continue
            seen.add(canon)
            counts[2] += 1
            if stage < 3:
                continue
            counts[3] += 1
            if stage == 3:
                if len(rejected_phys) < 200_000:
                    rejected_phys.append(row)
                continue
            counts[4] += 1
            if stage == 4:
                continue
            counts[5] += 1
            passed.append(row)
            if len(passed) >= 250_000:
                flush_shard()

    flush_shard()
    log(f"merging {len(shards)} shards")
    df = pd.concat([pd.read_parquet(p) for p in shards], ignore_index=True)
    df.to_parquet(OUT / "library_filtered.parquet", index=False)
    for p in shards:
        p.unlink(missing_ok=True)
    pd.DataFrame(rejected_phys).to_parquet(OUT / "sample_rejected.parquet", index=False)
    pd.DataFrame({"stage": STAGES, "n": counts}).to_csv(
        OUT / "funnel_counts.csv", index=False, encoding="utf-8-sig")

    sc = df["scaffold"].value_counts()
    sc.head(300).rename_axis("scaffold").reset_index(name="n").to_csv(
        OUT / "top_scaffolds.csv", index=False, encoding="utf-8-sig")

    print(f"\ndone in {time.time() - t0:.0f}s")
    for s, n in zip(STAGES, counts):
        print(f"  {s:<28} {n:>10,}")
    print(f"  unique Murcko scaffolds      {sc.size:>10,}")


if __name__ == "__main__":
    main()
