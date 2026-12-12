"""Draw 3 representative compounds with their Bemis-Murcko scaffold highlighted.

For each compound two panels are produced side by side:
  left  - the original structure, scaffold atoms/bonds highlighted
  right - the scaffold that RDKit extracted

The script also re-derives the scaffold independently and checks it against
both records written by s11_ro5_scaffold.py:
  * the `scaffold` SMILES column in selected.csv
  * the `scaffold_hash` column in audit.csv

Run:  python experiment/code/s12_draw_scaffolds.py
"""
from __future__ import annotations

import hashlib
import io
from pathlib import Path

import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem, RDLogger
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
SRC = ROOT / "experiment" / "07_ro5_scaffold"
FIG = ROOT / "experiment" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

PANEL = (420, 330)
HEADER = 34
FOOTER = 56
HL_ATOM = (0.00, 0.62, 0.55, 0.42)   # teal, scaffold atoms
HL_BOND = (0.00, 0.52, 0.47, 0.55)

# 선택 규칙
#   1) audit.csv 에서 status=selected 이고 rank_in_group=1 인 그룹 대표만 본다.
#   2) 골격이 그림으로 의미를 갖도록 스캐폴드 중원자 >= MIN_SCAFFOLD_ATOMS 이고
#      고리 >= MIN_RINGS 인 것만 남긴다. (벤젠·피리딘·비고리 같은 자명한 골격 제외)
#   3) 남은 것 중 구성원이 가장 많은 스캐폴드 그룹 순으로 3개를 고르고,
#      동률은 ChEMBL ID 숫자 오름차순으로 깬다 (s11 과 동일한 결정적 규칙).
N_SHOW = 3
MIN_SCAFFOLD_ATOMS = 14
MIN_RINGS = 2
CANDIDATE_POOL = 4000


def h64(text: str) -> int:
    return int.from_bytes(hashlib.blake2b(text.encode(), digest_size=8).digest(),
                          "big") >> 1


def font(size: int):
    for name in ("malgun.ttf", "malgunsl.ttf", "arial.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default()


def read_audit() -> pd.DataFrame:
    p = SRC / "audit.parquet"
    if p.exists():
        return pd.read_parquet(p)
    gz = SRC / "audit.csv.gz"
    if gz.exists():
        return pd.read_csv(gz, compression="gzip")
    return pd.read_csv(SRC / "audit.csv")


def read_selected() -> pd.DataFrame:
    for p, kw in ((SRC / "selected.parquet", {}),
                  (SRC / "selected.csv.gz", {"compression": "gzip"}),
                  (SRC / "selected.csv", {})):
        if p.exists():
            return pd.read_parquet(p) if p.suffix == ".parquet" else pd.read_csv(p, **kw)
    raise SystemExit("selected table not found")


def render(mol, highlight=None, size=PANEL) -> Image.Image:
    mol = Chem.Mol(mol)
    rdMolDraw2D.PrepareMolForDrawing(mol)
    d = rdMolDraw2D.MolDraw2DCairo(*size)
    opts = d.drawOptions()
    opts.clearBackground = True
    opts.bondLineWidth = 2
    if highlight:
        atoms, bonds = highlight
        d.DrawMolecule(mol, highlightAtoms=atoms, highlightBonds=bonds,
                       highlightAtomColors={a: HL_ATOM for a in atoms},
                       highlightBondColors={b: HL_BOND for b in bonds})
    else:
        d.DrawMolecule(mol)
    d.FinishDrawing()
    return Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB")


def main() -> None:
    audit = read_audit()
    sel = read_selected()

    reps = audit[(audit["status"] == "selected") & (audit["rank_in_group"] == 1)].copy()
    reps["id_num"] = pd.to_numeric(
        reps["chembl_id"].astype(str).str.removeprefix("CHEMBL"), errors="coerce")
    reps = reps.sort_values(["group_size", "id_num"], ascending=[False, True])

    pool = reps.head(CANDIDATE_POOL).merge(
        sel[["chembl_id", "smiles", "scaffold"]], on="chembl_id", how="left")
    pool = pool[pool["smiles"].notna()]

    def informative(scaf: str) -> bool:
        """자명한 골격(벤젠·피리딘 단일고리, 비고리)을 제외한다."""
        if not isinstance(scaf, str) or scaf == "(acyclic)":
            return False
        m = Chem.MolFromSmiles(scaf)
        if m is None:
            return False
        return (m.GetNumHeavyAtoms() >= MIN_SCAFFOLD_ATOMS
                and m.GetRingInfo().NumRings() >= MIN_RINGS)

    merged = pool[pool["scaffold"].map(informative)].head(N_SHOW)
    if len(merged) < N_SHOW:  # 안전망: 조건을 못 채우면 원래 순서로 보충
        merged = pd.concat([merged, pool.head(N_SHOW)]).drop_duplicates(
            "chembl_id").head(N_SHOW)
    print(f"대표 {len(merged)}개 선정 "
          f"(스캐폴드 중원자 ≥ {MIN_SCAFFOLD_ATOMS}, 고리 ≥ {MIN_RINGS}, "
          f"그룹 크기 내림차순)\n")

    rows, checks = [], []
    for _, r in merged.iterrows():
        mol = Chem.MolFromSmiles(r["smiles"])
        core = MurckoScaffold.GetScaffoldForMol(mol)

        # s11 과 동일한 함수로 재계산해야 사과 대 사과 비교가 된다.
        # MurckoScaffoldSmiles() 는 includeChirality=False 가 기본이라 입체화학을
        # 버리고, GetScaffoldForMol()+MolToSmiles() 는 보존한다. 두 값을 모두 남겨
        # 차이가 저장 오류가 아니라 함수 기본값 차이임을 보이도록 한다.
        recomputed = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "(acyclic)"
        core_with_stereo = Chem.MolToSmiles(core) if core.GetNumAtoms() else "(acyclic)"

        match = mol.GetSubstructMatch(core) if core.GetNumAtoms() else ()
        atoms = list(match)
        aset = set(atoms)
        bonds = [b.GetIdx() for b in mol.GetBonds()
                 if b.GetBeginAtomIdx() in aset and b.GetEndAtomIdx() in aset]

        ok_smiles = (recomputed == r["scaffold"])
        ok_hash = (h64(recomputed) == int(r["scaffold_hash"]))
        checks.append(dict(
            chembl_id=r["chembl_id"],
            scaffold_in_selected_csv=r["scaffold"],
            scaffold_recomputed=recomputed,
            scaffold_with_stereo=core_with_stereo,
            stereo_differs=(core_with_stereo != recomputed),
            smiles_match=ok_smiles,
            hash_in_audit=int(r["scaffold_hash"]),
            hash_recomputed=h64(recomputed),
            hash_match=ok_hash,
            group_size=int(r["group_size"]),
            ro5_violations=int(r["ro5_violations"]),
            n_scaffold_atoms=core.GetNumAtoms(),
            n_mol_atoms=mol.GetNumAtoms(),
        ))
        print(f"{r['chembl_id']}  그룹 {int(r['group_size']):,}개  "
              f"위반 {int(r['ro5_violations'])}  "
              f"SMILES일치={ok_smiles}  해시일치={ok_hash}")
        print(f"   audit/selected : {r['scaffold']}")
        print(f"   재계산          : {recomputed}\n")
        rows.append((r, mol, (atoms, bonds), core, recomputed, ok_smiles, ok_hash))

    chk = pd.DataFrame(checks)
    chk.to_csv(SRC / "scaffold_verification.csv", index=False, encoding="utf-8-sig")

    # ---- compose the figure -------------------------------------------------
    W = PANEL[0] * 2 + 30
    H = HEADER + (PANEL[1] + FOOTER) * len(rows) + 10
    canvas = Image.new("RGB", (W, H), "white")
    drw = ImageDraw.Draw(canvas)
    f_title, f_lab, f_small = font(17), font(15), font(12)

    drw.text((12, 8), "대표 화합물의 Bemis–Murcko 스캐폴드 추출 검증",
             fill=(20, 40, 60), font=f_title)

    y = HEADER
    for r, mol, hl, core, recomputed, ok_s, ok_h in rows:
        canvas.paste(render(mol, hl), (10, y))
        canvas.paste(render(core), (PANEL[0] + 20, y))
        drw.line([(PANEL[0] + 15, y + 6), (PANEL[0] + 15, y + PANEL[1] - 6)],
                 fill=(200, 208, 214), width=1)

        ty = y + PANEL[1] + 4
        drw.text((12, ty), f"{r['chembl_id']}  (원 구조, 스캐폴드 강조)",
                 fill=(11, 110, 110), font=f_lab)
        drw.text((PANEL[0] + 22, ty), "추출된 스캐폴드", fill=(11, 110, 110), font=f_lab)

        mark = "일치" if (ok_s and ok_h) else "불일치"
        col = (11, 110, 110) if (ok_s and ok_h) else (209, 73, 91)
        drw.text((12, ty + 19),
                 f"그룹 {int(r['group_size']):,}개 · Ro5 위반 {int(r['ro5_violations'])} · "
                 f"원자 {mol.GetNumAtoms()}→{core.GetNumAtoms()}",
                 fill=(70, 90, 105), font=f_small)
        drw.text((12, ty + 35),
                 f"검증: selected.csv SMILES {mark} · audit.csv scaffold_hash {mark}",
                 fill=col, font=f_small)
        y += PANEL[1] + FOOTER

    out = FIG / "fig11_scaffold_highlight.png"
    canvas.save(out, dpi=(300, 300))
    print(f"wrote {out.relative_to(ROOT)}")
    print(f"wrote {(SRC / 'scaffold_verification.csv').relative_to(ROOT)}")
    print(f"\n검증 결과: SMILES {int(chk['smiles_match'].sum())}/{len(chk)} 일치, "
          f"해시 {int(chk['hash_match'].sum())}/{len(chk)} 일치")


if __name__ == "__main__":
    main()
