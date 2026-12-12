"""Stage 6 - fetch and prepare the EGFR receptor structures for docking.

Downloads the PDB entries chosen in experiment/00_target/target_selection.md,
splits out the co-crystal ligand, strips waters/ions/other heteroatoms, adds
hydrogens at pH 7.4 and writes PDBQT receptors plus the docking box definition
derived from the co-crystal ligand centroid.

Run:  python src/s06_prep_receptor.py
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

def _repo_root() -> Path:
    """Walk up until the experiment/ folder is found, so the scripts keep
    working regardless of where inside the repository they live."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / 'experiment').is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
OUT = ROOT / "experiment" / "04_docking"
REC = OUT / "receptors"
for d in (OUT, REC):
    d.mkdir(parents=True, exist_ok=True)

# role -> (pdb id, ligand comp_id used to define the box, chain)
TARGETS = {
    "primary":      ("6LUD", "YY3", "A"),   # L858R/T790M/C797S + osimertinib, 2.05 A
    "cross1":       ("9D3V", "A1A5V", "A"), # same triple mutant, AUR-3418
    "cross2":       ("6JRX", "9JO", "A"),   # T790M/C797S
    "wt_counter":   ("6JXT", "YY3", "A"),   # wild-type counterscreen
    "allosteric":   ("7JXQ", "VNS", "A"),   # aC-out allosteric pocket
    "validation":   ("5HG8", "634", "A"),   # 1.42 A, redocking protocol check
}

BOX = 22.0
BOX_ALLOSTERIC = 18.0
DROP_HET = {"HOH", "DOD", "SO4", "PO4", "GOL", "EDO", "CL", "NA", "MG", "ZN",
            "ACT", "DMS", "PEG", "TRS", "IPA", "MPD", "FMT", "CA", "K"}


def fetch(pdb_id: str) -> Path:
    """Legacy PDB where available, otherwise mmCIF converted with gemmi.

    Entries deposited after the PDB format was frozen (e.g. 9D3V) are only
    distributed as mmCIF, so the converter path is required, not optional.
    """
    raw = REC / f"{pdb_id}.pdb"
    if raw.exists() and raw.stat().st_size > 10_000:
        return raw

    r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.pdb", timeout=120)
    if r.status_code == 200:
        raw.write_bytes(r.content)
        return raw

    cif = REC / f"{pdb_id}.cif"
    r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=180)
    r.raise_for_status()
    cif.write_bytes(r.content)

    import gemmi
    st = gemmi.read_structure(str(cif))
    st.setup_entities()
    st.shorten_chain_names()
    st.write_pdb(str(raw))
    print(f"  {pdb_id}: mmCIF -> PDB via gemmi", flush=True)
    return raw


def source_file(pdb_id: str) -> Path:
    """Prefer mmCIF: it preserves 5-character ligand codes such as A1A5V."""
    cif = REC / f"{pdb_id}.cif"
    if cif.exists():
        return cif
    r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=180)
    r.raise_for_status()
    cif.write_bytes(r.content)
    return cif


def parse(pdb_id: str, lig: str, chain: str, out_prot: Path, out_lig: Path):
    """Split the structure into a clean protein file and the reference ligand."""
    import gemmi

    st = gemmi.read_structure(str(source_file(pdb_id)))
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    model = st[0]

    sub = None
    for ch in model:
        if ch.name != chain:
            continue
        for res in ch:
            if res.name == lig:
                sub = res
                break
        if sub is not None:
            break
    if sub is None:  # ligand may sit in its own auth chain
        for ch in model:
            for res in ch:
                if res.name == lig:
                    sub, chain = res, ch.name
                    break
            if sub is not None:
                break
    if sub is None:
        raise RuntimeError(f"ligand {lig} not found in {pdb_id}")

    centre = np.mean([[a.pos.x, a.pos.y, a.pos.z] for a in sub], axis=0)

    lig_st = gemmi.Structure()
    lig_model = gemmi.Model("1")
    lig_chain = gemmi.Chain("A")
    lig_chain.add_residue(sub)
    lig_model.add_chain(lig_chain)
    lig_st.add_model(lig_model)
    lig_st.setup_entities()
    lig_st.write_pdb(str(out_lig))

    prot_st = gemmi.Structure()
    prot_model = gemmi.Model("1")
    prot_chain = gemmi.Chain(chain)
    n_atoms = 0
    for ch in model:
        if ch.name != chain:
            continue
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            if info is None or not info.is_amino_acid():
                continue
            prot_chain.add_residue(res)
            n_atoms += len(res)
    prot_model.add_chain(prot_chain)
    prot_st.add_model(prot_model)
    prot_st.setup_entities()
    prot_st.write_pdb(str(out_prot))

    return n_atoms, len(sub), centre


def obabel(args: list[str]) -> None:
    exe = Path(sys.executable).parent / "obabel.exe"
    cmd = [str(exe) if exe.exists() else "obabel", *args]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"obabel failed: {' '.join(cmd)}\n{res.stderr[-800:]}")


def main() -> None:
    rows = []
    for role, (pdb_id, lig, chain) in TARGETS.items():
        t0 = time.time()
        clean = REC / f"{pdb_id}_protein.pdb"
        ligf = REC / f"{pdb_id}_{lig}.pdb"
        n_prot, n_lig, centre = parse(pdb_id, lig, chain, clean, ligf)

        rec_pdbqt = REC / f"{pdb_id}_receptor.pdbqt"
        obabel(["-ipdb", str(clean), "-opdbqt", "-O", str(rec_pdbqt),
                "-xr", "-p", "7.4", "--partialcharge", "gasteiger"])

        lig_pdbqt = REC / f"{pdb_id}_{lig}_ref.pdbqt"
        obabel(["-ipdb", str(ligf), "-opdbqt", "-O", str(lig_pdbqt), "-h"])

        size = BOX_ALLOSTERIC if role == "allosteric" else BOX
        rows.append(dict(
            role=role, pdb_id=pdb_id, ligand=lig, chain=chain,
            n_protein_atoms=n_prot, n_ligand_atoms=n_lig,
            center_x=round(float(centre[0]), 3),
            center_y=round(float(centre[1]), 3),
            center_z=round(float(centre[2]), 3),
            size=size,
            receptor_pdbqt=rec_pdbqt.name,
            ref_ligand_pdbqt=lig_pdbqt.name,
            prep_s=round(time.time() - t0, 1)))
        print(f"{role:<11} {pdb_id}  {lig:<6} centre "
              f"({centre[0]:8.2f},{centre[1]:8.2f},{centre[2]:8.2f})  "
              f"{n_prot:,} atoms", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "receptors.csv", index=False, encoding="utf-8-sig")
    (OUT / "boxes.json").write_text(
        json.dumps({r["role"]: r for r in rows}, indent=2), encoding="utf-8")
    print("\nwrote experiment/04_docking/receptors.csv")


if __name__ == "__main__":
    main()
