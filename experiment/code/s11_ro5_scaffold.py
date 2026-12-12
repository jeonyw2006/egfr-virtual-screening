"""Lipinski Ro5 filtering + Bemis-Murcko scaffold representative selection.

Procedure (fixed, auditable):

  1. Parse every ChEMBL SMILES with RDKit.
  2. Count Lipinski Rule-of-5 violations: MW > 500, cLogP > 5, HBD > 5, HBA > 10.
     Keep compounds with <= 1 violation.
  3. Group survivors by Bemis-Murcko scaffold.
  4. Within each scaffold group pick up to 3 representatives using a fixed,
     deterministic rule:
         (a) fewest Ro5 violations first
         (b) ties broken by ascending numeric ChEMBL ID
     Groups with 1 or 2 members contribute all of their members.

Every compound's fate is written to audit.csv with an explicit exclusion reason,
and the stage-by-stage input/pass/exclude counts go to counts.csv.

Run:  python experiment/code/s11_ro5_scaffold.py --workers 6
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import multiprocessing as mp
import os
import shutil
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski
from rdkit.Chem.Scaffolds import MurckoScaffold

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
OUT = ROOT / "experiment" / "07_ro5_scaffold"
OUT.mkdir(parents=True, exist_ok=True)

MAX_VIOLATIONS = 1
PER_SCAFFOLD = 3
MEMBER_NAME = "chembl_37_id_smiles.txt"

SELECTION_RULE = (
    "스캐폴드 그룹 내 정렬: (1) Ro5 위반 수 오름차순, "
    "(2) 동률이면 ChEMBL ID 숫자 오름차순. 상위 최대 3개를 대표로 선택."
)


def find_input(explicit: str | None) -> Path:
    if explicit:
        p = Path(explicit)
        if not p.exists():
            sys.exit(f"input not found: {p}")
        return p
    for cand in (ROOT.parent / "chembl_37_id_smiles.zip",
                 ROOT.parent / MEMBER_NAME,
                 ROOT / "data" / "chembl_37_id_smiles.zip",
                 ROOT / "data" / MEMBER_NAME):
        if cand.exists():
            return cand
    sys.exit("chembl_37_id_smiles.zip / .txt not found")


def rows(src: Path):
    """Yield (chembl_id, smiles) from either the ZIP or the plain TSV."""
    if src.suffix.lower() == ".zip":
        with zipfile.ZipFile(src) as z:
            name = next((n for n in z.namelist() if n.endswith(".txt")), None)
            if name is None:
                sys.exit(f"no .txt member inside {src.name}")
            with z.open(name) as fh:
                rd = csv.reader(io.TextIOWrapper(fh, encoding="utf-8"), delimiter="\t")
                next(rd, None)
                for r in rd:
                    if len(r) >= 2 and r[1]:
                        yield r[0], r[1]
    else:
        with src.open("r", encoding="utf-8", newline="") as fh:
            rd = csv.reader(fh, delimiter="\t")
            next(rd, None)
            for r in rd:
                if len(r) >= 2 and r[1]:
                    yield r[0], r[1]


def h64(text: str) -> int:
    """Stable 63-bit hash, used so 2.9M SMILES/scaffold strings never have to
    be held in memory at once."""
    return int.from_bytes(hashlib.blake2b(text.encode(), digest_size=8).digest(),
                          "big") >> 1


def _init() -> None:
    if psutil is not None:
        try:
            psutil.Process().nice(
                psutil.BELOW_NORMAL_PRIORITY_CLASS if os.name == "nt" else 10)
        except Exception:
            pass


def process(rec):
    """-> (cid, ok, canon_hash, scaffold_hash, mw, logp, hbd, hba, violations,
           smiles, scaffold)"""
    cid, smi = rec
    mol = Chem.MolFromSmiles(smi)
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        return cid, 0, 0, 0, 0.0, 0.0, 0, 0, -1, smi, ""
    try:
        canon = Chem.MolToSmiles(mol)
        mw = Descriptors.MolWt(mol)
        logp = Crippen.MolLogP(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        v = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
        scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "(acyclic)"
    except Exception:
        return cid, 0, 0, 0, 0.0, 0.0, 0, 0, -1, smi, ""
    # mw/logp 는 반올림하지 않는다. 반올림하면 임계값(500, 5) 바로 위에 있는
    # 화합물이 감사 로그에서 임계값과 같아져 ro5_violations 를 재현할 수 없다.
    return cid, 1, h64(canon), h64(scaf), mw, logp, hbd, hba, v, smi, scaf


def numeric_id(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series.str.removeprefix("CHEMBL"), errors="coerce").fillna(
        np.int64(2**62)).astype("int64")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=None)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) // 2))
    ap.add_argument("--per-scaffold", type=int, default=PER_SCAFFOLD)
    ap.add_argument("--max-violations", type=int, default=MAX_VIOLATIONS)
    args = ap.parse_args()
    _init()

    src = find_input(args.input)
    t0 = time.time()
    print(f"input   : {src}")
    print(f"workers : {args.workers}\n")

    # ---- pass 1: descriptors ------------------------------------------------
    cols = {k: [] for k in ("cid", "ok", "canon", "scaf", "mw", "logp",
                            "hbd", "hba", "viol", "smiles", "scaffold")}
    n_read = 0
    with mp.Pool(args.workers, initializer=_init) as pool:
        for rec in pool.imap(process, rows(src), chunksize=2000):
            n_read += 1
            for k, v in zip(cols, rec):
                cols[k].append(v)
            if n_read % 400_000 == 0:
                print(f"  parsed {n_read:>9,}  {time.time() - t0:6.0f}s", flush=True)

    df = pd.DataFrame({
        "chembl_id": pd.array(cols["cid"], dtype="string"),
        "ok": np.asarray(cols["ok"], dtype=np.int8),
        "canon": np.asarray(cols["canon"], dtype=np.int64),
        "scaffold_hash": np.asarray(cols["scaf"], dtype=np.int64),
        "mw": np.asarray(cols["mw"], dtype=np.float64),
        "logp": np.asarray(cols["logp"], dtype=np.float64),
        "hbd": np.asarray(cols["hbd"], dtype=np.int16),
        "hba": np.asarray(cols["hba"], dtype=np.int16),
        "ro5_violations": np.asarray(cols["viol"], dtype=np.int8),
        "smiles": pd.array(cols["smiles"], dtype="string"),
        "scaffold": pd.array(cols["scaffold"], dtype="string"),
    })
    del cols
    print(f"\nparsed {len(df):,} rows in {time.time() - t0:.0f}s")

    # ---- stage bookkeeping --------------------------------------------------
    df["status"] = "selected"
    df["exclude_reason"] = ""

    bad = df["ok"] == 0
    df.loc[bad, ["status", "exclude_reason"]] = ["excluded", "invalid_smiles"]
    n_valid = int((~bad).sum())

    dup = (~bad) & df.duplicated("canon", keep="first")
    df.loc[dup, ["status", "exclude_reason"]] = ["excluded", "duplicate_structure"]
    n_unique = int(n_valid - dup.sum())

    live = df["status"] == "selected"
    fail_ro5 = live & (df["ro5_violations"] > args.max_violations)
    df.loc[fail_ro5, ["status", "exclude_reason"]] = [
        "excluded", f"ro5_violations_gt_{args.max_violations}"]
    n_ro5 = int(n_unique - fail_ro5.sum())

    # ---- scaffold grouping + representative selection -----------------------
    live = df["status"] == "selected"
    sub = df.loc[live, ["chembl_id", "scaffold_hash", "ro5_violations"]].copy()
    sub["id_num"] = numeric_id(sub["chembl_id"])
    sub = sub.sort_values(["scaffold_hash", "ro5_violations", "id_num"],
                          kind="mergesort")
    grp = sub.groupby("scaffold_hash", sort=False)
    sub["rank_in_group"] = grp.cumcount() + 1
    sub["group_size"] = grp["chembl_id"].transform("size")

    df["rank_in_group"] = pd.NA
    df["group_size"] = pd.NA
    df.loc[sub.index, "rank_in_group"] = sub["rank_in_group"].values
    df.loc[sub.index, "group_size"] = sub["group_size"].values

    over = sub.index[sub["rank_in_group"] > args.per_scaffold]
    df.loc[over, ["status", "exclude_reason"]] = [
        "excluded", f"not_top{args.per_scaffold}_in_scaffold_group"]

    n_scaffolds = int(sub["scaffold_hash"].nunique())
    n_selected = int((df["status"] == "selected").sum())
    print(f"scaffold groups : {n_scaffolds:,}")
    print(f"selected        : {n_selected:,}")

    # ---- pass 2: recover SMILES + scaffold text for the selected set --------
    keep = set(df.loc[df["status"] == "selected", "chembl_id"].tolist())
    smiles_map = {}
    for cid, smi in rows(src):
        if cid in keep:
            smiles_map[cid] = smi
    sel = df[df["status"] == "selected"].copy()
    sel["smiles"] = sel["chembl_id"].map(smiles_map)
    sel["scaffold"] = [
        (MurckoScaffold.MurckoScaffoldSmiles(mol=m) or "(acyclic)")
        if (m := Chem.MolFromSmiles(s)) is not None else ""
        for s in sel["smiles"]
    ]

    out_cols = ["chembl_id", "smiles", "scaffold", "mw", "logp", "hbd", "hba",
                "ro5_violations", "scaffold_hash", "group_size", "rank_in_group"]
    sel[out_cols].to_csv(OUT / "selected.csv", index=False, encoding="utf-8-sig")
    sel[out_cols].to_parquet(OUT / "selected.parquet", index=False)

    # ---- audit --------------------------------------------------------------
    audit = df[["chembl_id", "smiles", "ro5_violations", "mw", "logp", "hbd", "hba",
                "scaffold", "scaffold_hash", "group_size", "rank_in_group",
                "status", "exclude_reason"]]
    audit.to_parquet(OUT / "audit.parquet", index=False)
    audit_csv = OUT / "audit.csv"
    audit.to_csv(audit_csv, index=False, encoding="utf-8-sig")
    size_mb = audit_csv.stat().st_size / 1e6
    if size_mb > 95:  # GitHub blocks files over 100 MB
        with audit_csv.open("rb") as fi, gzip.open(f"{audit_csv}.gz", "wb") as fo:
            shutil.copyfileobj(fi, fo, 1024 * 1024)
        gz_mb = Path(f"{audit_csv}.gz").stat().st_size / 1e6
        print(f"audit.csv {size_mb:.0f} MB -> audit.csv.gz {gz_mb:.0f} MB 도 생성")

    # ---- counts -------------------------------------------------------------
    counts = pd.DataFrame([
        dict(step=1, stage="ChEMBL 37 입력 전체", input=n_read, passed=n_read,
             excluded=0, exclude_reason=""),
        dict(step=2, stage="RDKit 파싱 성공", input=n_read, passed=n_valid,
             excluded=n_read - n_valid, exclude_reason="invalid_smiles"),
        dict(step=3, stage="고유 구조 (정규 SMILES 중복 제거)", input=n_valid,
             passed=n_unique, excluded=n_valid - n_unique,
             exclude_reason="duplicate_structure"),
        dict(step=4, stage=f"Lipinski Ro5 위반 ≤ {args.max_violations}",
             input=n_unique, passed=n_ro5, excluded=n_unique - n_ro5,
             exclude_reason=f"ro5_violations_gt_{args.max_violations}"),
        dict(step=5, stage=f"스캐폴드 그룹당 최대 {args.per_scaffold}개 대표",
             input=n_ro5, passed=n_selected, excluded=n_ro5 - n_selected,
             exclude_reason=f"not_top{args.per_scaffold}_in_scaffold_group"),
    ])
    counts.to_csv(OUT / "counts.csv", index=False, encoding="utf-8-sig")

    # ---- supporting tables --------------------------------------------------
    vt = (df.loc[df["ok"] == 1, "ro5_violations"].value_counts().sort_index()
            .rename_axis("ro5_violations").reset_index(name="n"))
    vt.to_csv(OUT / "violation_distribution.csv", index=False, encoding="utf-8-sig")

    gs = (sub.drop_duplicates("scaffold_hash")["group_size"]
            .value_counts().sort_index()
            .rename_axis("group_size").reset_index(name="n_scaffold_groups"))
    gs.to_csv(OUT / "scaffold_group_sizes.csv", index=False, encoding="utf-8-sig")

    (OUT / "selection_rule.txt").write_text(
        "선택 규칙\n"
        "=========\n"
        f"{SELECTION_RULE}\n\n"
        f"Ro5 기준      : MW > 500, cLogP > 5, HBD > 5, HBA > 10\n"
        f"통과 조건     : 위반 수 <= {args.max_violations}\n"
        f"스캐폴드 정의 : Bemis-Murcko (RDKit MurckoScaffoldSmiles)\n"
        f"그룹당 대표   : 최대 {args.per_scaffold}개 "
        f"(구성원이 1~2개인 그룹은 전원 선택)\n"
        f"입력 파일     : {src.name}\n"
        f"재현성        : 정렬 기준이 결정적이므로 난수 없음\n",
        encoding="utf-8")

    print(f"\n{counts.to_string(index=False)}")
    print(f"\nwrote -> {OUT.relative_to(ROOT)}")
    print(f"총 소요 {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
