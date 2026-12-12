"""Stage 7 - structure-based docking against the prepared EGFR receptors.

Supports two engines behind one interface so the pipeline is not blocked by the
availability of either:

  * gnina  - CNN-rescored docking, run through the official Docker image on GPU
  * vina   - AutoDock Vina 1.2.5 native Windows binary, CPU

Ligands are embedded in 3D with ETKDGv3 and MMFF-minimised once, then reused for
every receptor so that the cross-docking and wild-type counterscreen are
directly comparable.

Run:
  python src/s07_dock.py --engine auto --n 3000 --roles primary wt_counter
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

try:
    import psutil
except ImportError:
    psutil = None

def _repo_root() -> Path:
    """Walk up until the experiment/ folder is found, so the scripts keep
    working regardless of where inside the repository they live."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / 'experiment').is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
DOCK = ROOT / "experiment" / "04_docking"
REC = DOCK / "receptors"
LIGS = DOCK / "ligands"
POSES = DOCK / "poses"
for d in (LIGS, POSES):
    d.mkdir(parents=True, exist_ok=True)

VINA = ROOT / "tools" / "bin" / "vina.exe"
DOCKER_IMAGE = "gnina/gnina"


def docker_exe() -> str | None:
    exe = shutil.which("docker")
    if exe:
        return exe
    for cand in (
        Path(os.environ.get("LOCALAPPDATA", "")) / "Programs" / "DockerDesktop"
        / "resources" / "bin" / "docker.exe",
        Path(os.environ.get("ProgramFiles", r"C:\Program Files")) / "Docker"
        / "Docker" / "resources" / "bin" / "docker.exe",
    ):
        if cand.exists():
            return str(cand)
    return None


def gnina_ready() -> bool:
    exe = docker_exe()
    if not exe:
        return False
    r = subprocess.run([exe, "image", "inspect", DOCKER_IMAGE],
                       capture_output=True, text=True)
    return r.returncode == 0


# --------------------------------------------------------------------------- #
# ligand preparation
# --------------------------------------------------------------------------- #

def embed(args) -> tuple[str, str | None]:
    """ETKDGv3 embedding + MMFF minimisation -> single-molecule SDF block."""
    cid, smi = args
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return cid, None
    mol = Chem.AddHs(mol)
    p = AllChem.ETKDGv3()
    p.randomSeed = 2026
    p.useSmallRingTorsions = True
    if AllChem.EmbedMolecule(mol, p) != 0:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, p) != 0:
            return cid, None
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass
    mol.SetProp("_Name", cid)
    return cid, Chem.MolToMolBlock(mol)


def prepare_ligands(df: pd.DataFrame, workers: int) -> Path:
    sdf = LIGS / "ligands_3d.sdf"
    if sdf.exists() and sdf.stat().st_size > 1000:
        print(f"  reusing {sdf.name}")
        return sdf
    t0 = time.time()
    items = list(zip(df["chembl_id"].astype(str), df["smiles"]))
    ok = 0
    with sdf.open("w", encoding="utf-8") as fh, \
            ProcessPoolExecutor(max_workers=workers) as ex:
        for i, (cid, block) in enumerate(ex.map(embed, items, chunksize=50), 1):
            if block:
                fh.write(block)
                fh.write("$$$$\n")
                ok += 1
            if i % 500 == 0:
                print(f"    embedded {i:,}/{len(items):,} "
                      f"({ok:,} ok)  {time.time() - t0:5.0f}s", flush=True)
    print(f"  3D ligands: {ok:,}/{len(items):,} in {time.time() - t0:.0f}s")
    return sdf


def sdf_to_pdbqt_dir(sdf: Path) -> Path:
    """Vina needs one PDBQT per ligand; produced with Meeko."""
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    out = LIGS / "pdbqt"
    out.mkdir(exist_ok=True)
    prep = MoleculePreparation()
    n = 0
    for mol in Chem.SDMolSupplier(str(sdf), removeHs=False):
        if mol is None:
            continue
        name = mol.GetProp("_Name")
        target = out / f"{name}.pdbqt"
        if target.exists():
            n += 1
            continue
        try:
            setup = prep.prepare(mol)[0]
            txt, ok, _ = PDBQTWriterLegacy.write_string(setup)
            if ok:
                target.write_text(txt, encoding="utf-8")
                n += 1
        except Exception:
            continue
    print(f"  PDBQT ligands: {n:,}")
    return out


# --------------------------------------------------------------------------- #
# engines
# --------------------------------------------------------------------------- #

def run_gnina(box: dict, sdf: Path, out_sdf: Path, exhaustiveness: int,
              cnn: str) -> str:
    exe = docker_exe()
    mount = DOCK.resolve()
    rel = lambda p: "/work/" + str(Path(p).resolve().relative_to(mount)).replace("\\", "/")
    cmd = [exe, "run", "--rm", "--gpus", "all",
           "-v", f"{mount}:/work", DOCKER_IMAGE, "gnina",
           "-r", rel(REC / box["receptor_pdbqt"]),
           "-l", rel(sdf),
           "-o", rel(out_sdf),
           "--center_x", str(box["center_x"]),
           "--center_y", str(box["center_y"]),
           "--center_z", str(box["center_z"]),
           "--size_x", str(box["size"]),
           "--size_y", str(box["size"]),
           "--size_z", str(box["size"]),
           "--exhaustiveness", str(exhaustiveness),
           "--num_modes", "3",
           "--cnn_scoring", cnn,
           "--seed", "2026"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"gnina failed:\n{res.stderr[-1500:]}")
    return res.stdout


def parse_gnina(out_sdf: Path, role: str) -> pd.DataFrame:
    rows = []
    for mol in Chem.SDMolSupplier(str(out_sdf), removeHs=False):
        if mol is None:
            continue
        g = lambda k: float(mol.GetProp(k)) if mol.HasProp(k) else float("nan")
        rows.append(dict(
            chembl_id=mol.GetProp("_Name") if mol.HasProp("_Name") else "",
            role=role,
            vina_affinity=g("minimizedAffinity"),
            cnn_score=g("CNNscore"),
            cnn_affinity=g("CNNaffinity"),
        ))
    df = pd.DataFrame(rows)
    if len(df):
        df = df.sort_values("cnn_affinity", ascending=False).drop_duplicates("chembl_id")
    return df


def run_vina_one(job) -> dict | None:
    lig, box, exhaustiveness = job
    out = POSES / f"{box['role']}_{lig.stem}.pdbqt"
    cmd = [str(VINA),
           "--receptor", str(REC / box["receptor_pdbqt"]),
           "--ligand", str(lig),
           "--out", str(out),
           "--center_x", str(box["center_x"]),
           "--center_y", str(box["center_y"]),
           "--center_z", str(box["center_z"]),
           "--size_x", str(box["size"]),
           "--size_y", str(box["size"]),
           "--size_z", str(box["size"]),
           "--exhaustiveness", str(exhaustiveness),
           "--num_modes", "3",
           "--seed", "2026", "--cpu", "1"]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    except subprocess.TimeoutExpired:
        return None
    if res.returncode != 0 or not out.exists():
        return None
    best = None
    for line in out.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("REMARK VINA RESULT"):
            best = float(line.split()[3])
            break
    if best is None:
        return None
    return dict(chembl_id=lig.stem, role=box["role"], vina_affinity=best)


# --------------------------------------------------------------------------- #

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", choices=["auto", "gnina", "vina"], default="auto")
    ap.add_argument("--input", default=str(ROOT / "experiment" / "03_admet" / "admet_passed.parquet"))
    ap.add_argument("--n", type=int, default=3000)
    ap.add_argument("--roles", nargs="+", default=["primary", "wt_counter"])
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--cnn", default="rescore", choices=["none", "rescore", "refinement"])
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) - 2))
    args = ap.parse_args()

    if psutil is not None:
        try:
            psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
        except Exception:
            pass

    engine = args.engine
    if engine == "auto":
        engine = "gnina" if gnina_ready() else "vina"
    print(f"engine = {engine}", flush=True)

    boxes = json.loads((DOCK / "boxes.json").read_text(encoding="utf-8"))
    src = Path(args.input)
    df = pd.read_parquet(src) if src.suffix == ".parquet" else pd.read_csv(src)
    if "pred_pact" in df.columns:
        df = df.sort_values("pred_pact", ascending=False)
    df = df.head(args.n).reset_index(drop=True)
    print(f"docking {len(df):,} ligands from {src.name} "
          f"against {args.roles}", flush=True)

    sdf = prepare_ligands(df, args.workers)

    results = []
    for role in args.roles:
        box = boxes[role]
        t0 = time.time()
        print(f"\n[{role}] {box['pdb_id']} ...", flush=True)
        if engine == "gnina":
            out_sdf = POSES / f"{role}_docked.sdf"
            log = run_gnina(box, sdf, out_sdf, args.exhaustiveness, args.cnn)
            (POSES / f"{role}_gnina.log").write_text(log, encoding="utf-8")
            res = parse_gnina(out_sdf, role)
        else:
            pdbqt_dir = sdf_to_pdbqt_dir(sdf)
            jobs = [(p, box, args.exhaustiveness) for p in sorted(pdbqt_dir.glob("*.pdbqt"))]
            rows = []
            with ProcessPoolExecutor(max_workers=args.workers) as ex:
                for i, r in enumerate(ex.map(run_vina_one, jobs, chunksize=4), 1):
                    if r:
                        rows.append(r)
                    if i % 200 == 0:
                        print(f"    {i:,}/{len(jobs):,}  {time.time() - t0:5.0f}s",
                              flush=True)
            res = pd.DataFrame(rows)
        res.to_csv(DOCK / f"scores_{role}.csv", index=False, encoding="utf-8-sig")
        print(f"  {len(res):,} scored in {time.time() - t0:.0f}s")
        results.append(res)

    allres = pd.concat(results, ignore_index=True)
    wide = allres.pivot_table(index="chembl_id", columns="role").reset_index()
    wide.columns = ["chembl_id"] + [f"{a}_{b}" for a, b in wide.columns[1:]]
    merged = df.merge(wide, on="chembl_id", how="left")

    aff = "cnn_affinity" if engine == "gnina" else "vina_affinity"
    if f"{aff}_primary" in merged and f"{aff}_wt_counter" in merged:
        sign = 1 if engine == "gnina" else -1
        merged["dock_selectivity"] = sign * (
            merged[f"{aff}_primary"] - merged[f"{aff}_wt_counter"])

    merged.to_parquet(DOCK / "docking_results.parquet", index=False)
    (DOCK / "docking_meta.json").write_text(json.dumps({
        "engine": engine, "n_input": int(len(df)), "roles": args.roles,
        "exhaustiveness": args.exhaustiveness, "cnn_scoring": args.cnn,
        "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }, indent=2), encoding="utf-8")
    print(f"\nwrote experiment/04_docking/docking_results.parquet")


if __name__ == "__main__":
    main()
