"""GNINA docking against EGFR 1M17, with native-ligand redocking as control.

절차
  1. 1M17에서 단백질과 공결정 리간드 AQ4(erlotinib)를 분리한다.
  2. AQ4를 기준으로 포켓 상자를 잡는다 (--autobox_ligand).
  3. **재도킹 검증**: AQ4를 다시 도킹해 결정 구조의 자세와 겹치는지 RMSD로 본다.
     통상 RMSD <= 2.0 A 이면 프로토콜이 포켓을 올바로 재현한다고 본다.
  4. 용해도 게이트를 통과한 후보 소수를 3D로 만들어 SDF로 준비하고 도킹한다.
  5. 후보별 affinity(kcal/mol, 낮을수록 선호)와 CNN pose score(0~1, 높을수록
     선호)를 기록하고, 실패한 ID도 남긴다.

점수 읽는 법
  affinity (kcal/mol)  Vina 계열 점수. **낮을수록(더 음수일수록) 선호.**
  CNNscore   (0~1)     자세가 그럴듯한지에 대한 CNN 확률. 높을수록 선호.
  CNNaffinity          CNN이 추정한 결합력. 높을수록 선호.

한계 — 보고서에 반드시 적을 것
  * affinity 는 **계산 점수이며 실험 결합력(Kd/Ki/IC50)이 아니다.**
    단위가 kcal/mol 이라 자유에너지처럼 보이지만 실측값으로 해석하면 안 된다.
  * 도킹 점수는 순위를 매기는 용도이지 절대적 결합 세기를 말하지 않는다.
  * 1M17은 야생형 구조다. 여기서 좋은 점수가 나와도 L858R/T790M/C797S
    삼중변이에 대한 활성을 뜻하지 않는다.

Run:  python experiment/code/s15_gnina_1m17.py --n 2
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

RDLogger.DisableLog("rdApp.*")


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
WORK = ROOT / "experiment" / "09_gnina_1m17"
WORK.mkdir(parents=True, exist_ok=True)

PDB_ID = "1M17"
LIG = "AQ4"
CHAIN = "A"
IMAGE = "gnina/gnina"
RMSD_PASS = 2.0


def docker_exe() -> str | None:
    exe = shutil.which("docker")
    if exe:
        return exe
    for c in (Path(os.environ.get("LOCALAPPDATA", "")) / "Programs" / "DockerDesktop"
              / "resources" / "bin" / "docker.exe",
              Path(os.environ.get("ProgramFiles", "")) / "Docker" / "Docker"
              / "resources" / "bin" / "docker.exe"):
        if c.exists():
            return str(c)
    return None


def ensure_image(exe: str) -> None:
    r = subprocess.run([exe, "image", "inspect", IMAGE],
                       capture_output=True, text=True)
    if r.returncode == 0:
        print(f"docker 이미지 확인: {IMAGE} 존재")
        return
    raise SystemExit(
        f"\ndocker 이미지 {IMAGE} 가 없다.\n"
        f"아래 명령을 직접 실행한 뒤 이 스크립트를 다시 돌려라:\n\n"
        f"    docker pull {IMAGE}\n")


def obabel(args: list[str]) -> None:
    import sys
    exe = Path(sys.executable).parent / "obabel.exe"
    cmd = [str(exe) if exe.exists() else "obabel", *args]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"obabel 실패: {' '.join(cmd)}\n{r.stderr[-600:]}")


def prepare_structure() -> tuple[Path, Path, object]:
    """1M17 -> 단백질 PDB + 리간드 SDF, 그리고 결정 구조 좌표."""
    import gemmi
    import requests

    cif = WORK / f"{PDB_ID}.cif"
    if not cif.exists():
        cif.write_bytes(requests.get(
            f"https://files.rcsb.org/download/{PDB_ID}.cif", timeout=120).content)

    st = gemmi.read_structure(str(cif))
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    model = st[0]

    lig_res, chain_name = None, CHAIN
    for ch in model:
        for res in ch:
            if res.name == LIG:
                lig_res, chain_name = res, ch.name
                break
        if lig_res:
            break
    if lig_res is None:
        raise SystemExit(f"{PDB_ID}에 {LIG}가 없다")

    xtal = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lig_res])

    prot = gemmi.Structure()
    m2 = gemmi.Model("1")
    c2 = gemmi.Chain(chain_name)
    for ch in model:
        if ch.name != chain_name:
            continue
        for res in ch:
            info = gemmi.find_tabulated_residue(res.name)
            if info and info.is_amino_acid():
                c2.add_residue(res)
    m2.add_chain(c2)
    prot.add_model(m2)
    prot.setup_entities()
    prot_pdb = WORK / f"{PDB_ID}_protein.pdb"
    prot.write_pdb(str(prot_pdb))

    ligs = gemmi.Structure()
    m3 = gemmi.Model("1")
    c3 = gemmi.Chain("A")
    c3.add_residue(lig_res)
    m3.add_chain(c3)
    ligs.add_model(m3)
    ligs.setup_entities()
    lig_pdb = WORK / f"{PDB_ID}_{LIG}.pdb"
    ligs.write_pdb(str(lig_pdb))

    lig_sdf = WORK / f"{PDB_ID}_{LIG}.sdf"
    obabel(["-ipdb", str(lig_pdb), "-osdf", "-O", str(lig_sdf), "-h"])

    centre = xtal.mean(axis=0)
    print(f"{PDB_ID}: 단백질 {sum(1 for _ in c2)} 잔기, {LIG} {len(xtal)} 원자")
    print(f"포켓 중심 (AQ4 기하중심): "
          f"x={centre[0]:.3f} y={centre[1]:.3f} z={centre[2]:.3f}")
    ref_mol = Chem.SDMolSupplier(str(lig_sdf), removeHs=False, sanitize=False)[0]
    if ref_mol is not None:
        try:
            Chem.SanitizeMol(ref_mol)
        except Exception:
            pass
    return prot_pdb, lig_sdf, ref_mol


def run_gnina(exe: str, receptor: Path, ligand: Path, autobox: Path,
              out_sdf: Path, log: Path, exhaustiveness: int,
              num_modes: int, extra: list[str] | None = None) -> bool:
    mount = WORK.resolve()
    rel = lambda p: "/work/" + Path(p).resolve().relative_to(mount).as_posix()
    cmd = [exe, "run", "--rm", "--gpus", "all", "-v", f"{mount}:/work", IMAGE,
           "gnina",
           "-r", rel(receptor), "-l", rel(ligand),
           "--autobox_ligand", rel(autobox), "--autobox_add", "4",
           "-o", rel(out_sdf),
           "--exhaustiveness", str(exhaustiveness),
           "--num_modes", str(num_modes),
           "--seed", "2026", *(extra or [])]
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    log.write_text((r.stdout or "") + "\n--- STDERR ---\n" + (r.stderr or ""),
                   encoding="utf-8")
    print(f"  gnina {'성공' if r.returncode == 0 else '실패'} "
          f"({time.time() - t0:.0f}s)")
    if r.returncode != 0:
        print("   " + (r.stderr or "")[-500:].replace("\n", "\n   "))
    return r.returncode == 0


def read_poses(sdf: Path) -> list[dict]:
    rows = []
    if not sdf.exists():
        return rows
    for i, mol in enumerate(Chem.SDMolSupplier(str(sdf), removeHs=False,
                                               sanitize=False)):
        if mol is None:
            continue
        g = lambda k: (float(mol.GetProp(k)) if mol.HasProp(k) else np.nan)
        rows.append(dict(
            pose=i + 1,
            name=mol.GetProp("_Name") if mol.HasProp("_Name") else "",
            affinity=g("minimizedAffinity"),
            cnn_score=g("CNNscore"),
            cnn_affinity=g("CNNaffinity"),
            mol=mol))
    return rows


def heavy_rmsd(pose_mol, ref_mol) -> float:
    """결정 구조 자세에 대한 중원자 RMSD.

    rdMolAlign.CalcRMS 는 포즈를 겹쳐 놓지 않고(superposition 없이) 제자리에서
    RMSD를 계산하며, 분자의 대칭(동등한 원자 교환)을 고려한다. 재도킹 검증은
    "같은 자리에 같은 방향으로 들어갔는가"를 보는 것이므로 정렬을 하면 안 된다.
    원자 순서가 달라도 부분구조 매칭으로 올바른 대응을 찾는다.
    """
    probe = Chem.RemoveHs(Chem.Mol(pose_mol))
    ref = Chem.RemoveHs(Chem.Mol(ref_mol))
    try:
        return float(rdMolAlign.CalcRMS(probe, ref))
    except Exception:
        # 그래프가 어긋나면 중원자 좌표 집합 간 최근접 대응으로 보수적 추정
        pc = probe.GetConformer()
        rc = ref.GetConformer()
        P = np.array([list(pc.GetAtomPosition(i)) for i in range(probe.GetNumAtoms())])
        R = np.array([list(rc.GetAtomPosition(i)) for i in range(ref.GetNumAtoms())])
        d = np.linalg.norm(P[:, None, :] - R[None, :, :], axis=2)
        return float(np.sqrt((d.min(axis=1) ** 2).mean()))


def pick_candidates(n: int) -> pd.DataFrame:
    """용해도 게이트 통과분 중에서 결정적으로 n개를 고른다.

    가능하면 삼중변이 활성 예측이 높은 쪽을 고르고, 두 단계의 ID가 겹치지
    않으면 예측 logS 가 높은 순으로 대체한다.
    """
    sol = pd.read_parquet(ROOT / "experiment" / "08_solubility" / "solubility.parquet")
    keep = sol[sol["keep_logS_ge_neg4"] == 1].copy()
    scored_p = ROOT / "experiment" / "02_activity" / "library_scored.parquet"
    if scored_p.exists():
        sc = pd.read_parquet(scored_p, columns=["chembl_id", "pred_triple"])
        m = keep.merge(sc, left_on="id", right_on="chembl_id", how="inner")
        if len(m):
            out = m.sort_values(["pred_triple", "id"], ascending=[False, True]).head(n)
            out["selection_basis"] = "pred_triple 내림차순 (용해도 통과분 중)"
            return out[["id", "smiles", "pred_logS", "pred_triple", "selection_basis"]]
    out = keep.sort_values(["pred_logS", "id"], ascending=[False, True]).head(n)
    out["pred_triple"] = np.nan
    out["selection_basis"] = "pred_logS 내림차순 (활성 예측과 ID 교집합 없음)"
    return out[["id", "smiles", "pred_logS", "pred_triple", "selection_basis"]]


def build_sdf(df: pd.DataFrame, path: Path) -> tuple[list[str], list[dict]]:
    ok, failed = [], []
    w = Chem.SDWriter(str(path))
    for _, r in df.iterrows():
        mol = Chem.MolFromSmiles(r["smiles"])
        if mol is None:
            failed.append(dict(id=r["id"], stage="3D 생성", reason="SMILES 파싱 실패"))
            continue
        mol = Chem.AddHs(mol)
        p = AllChem.ETKDGv3()
        p.randomSeed = 2026
        if AllChem.EmbedMolecule(mol, p) != 0:
            p.useRandomCoords = True
            if AllChem.EmbedMolecule(mol, p) != 0:
                failed.append(dict(id=r["id"], stage="3D 생성",
                                   reason="ETKDG 임베딩 실패"))
                continue
        try:
            AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        except Exception:
            pass
        mol.SetProp("_Name", str(r["id"]))
        w.write(mol)
        ok.append(str(r["id"]))
    w.close()
    return ok, failed


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=2)
    ap.add_argument("--exhaustiveness", type=int, default=16)
    args = ap.parse_args()

    exe = docker_exe()
    if exe is None:
        raise SystemExit("docker 실행 파일을 찾지 못했다")
    ensure_image(exe)
    print()

    prot, lig_sdf, ref_mol = prepare_structure()
    print()

    # ---- 1. 재도킹 검증 ----------------------------------------------------
    print("[1] 공결정 리간드 AQ4 재도킹 (프로토콜 검증)")
    redock_sdf = WORK / "redock_AQ4.sdf"
    ok = run_gnina(exe, prot, lig_sdf, lig_sdf, redock_sdf,
                   WORK / "redock_AQ4.log", args.exhaustiveness, 5)
    redock_rows = []
    rmsd_best = np.nan
    if ok:
        poses = read_poses(redock_sdf)
        for p in poses:
            r = heavy_rmsd(p["mol"], ref_mol)
            redock_rows.append(dict(pose=p["pose"], affinity=p["affinity"],
                                    cnn_score=p["cnn_score"],
                                    cnn_affinity=p["cnn_affinity"],
                                    rmsd_to_crystal=round(r, 3)))
        if redock_rows:
            rmsd_best = min(r["rmsd_to_crystal"] for r in redock_rows)
            df = pd.DataFrame(redock_rows)
            df.to_csv(WORK / "redock_validation.csv", index=False,
                      encoding="utf-8-sig")
            print(df.to_string(index=False))
            verdict = "통과" if rmsd_best <= RMSD_PASS else "미통과"
            print(f"  최소 RMSD {rmsd_best:.2f} A  (기준 <= {RMSD_PASS} A) -> {verdict}")
    print()

    # ---- 2. 후보 도킹 ------------------------------------------------------
    cand = pick_candidates(args.n)
    print(f"[2] 후보 {len(cand)}개 도킹  근거: {cand['selection_basis'].iloc[0]}")
    for _, r in cand.iterrows():
        print(f"   {r['id']}  logS {r['pred_logS']:.2f}" +
              (f"  pred_triple {r['pred_triple']:.2f}"
               if pd.notna(r["pred_triple"]) else ""))

    cand_sdf = WORK / "candidates.sdf"
    prepared, failed = build_sdf(cand, cand_sdf)
    print(f"  3D 준비 성공 {len(prepared)} / 실패 {len(failed)}")

    out_sdf = WORK / "candidates_docked.sdf"
    results = []
    if prepared:
        ok2 = run_gnina(exe, prot, cand_sdf, lig_sdf, out_sdf,
                        WORK / "candidates.log", args.exhaustiveness, 3)
        if ok2:
            got = {}
            for p in read_poses(out_sdf):
                nm = p["name"]
                if nm not in got or p["cnn_score"] > got[nm]["cnn_score"]:
                    got[nm] = p
            for cid in prepared:
                if cid in got:
                    p = got[cid]
                    results.append(dict(id=cid, status="성공",
                                        affinity=p["affinity"],
                                        cnn_score=p["cnn_score"],
                                        cnn_affinity=p["cnn_affinity"]))
                else:
                    failed.append(dict(id=cid, stage="도킹",
                                       reason="출력 SDF에 포즈 없음"))
        else:
            for cid in prepared:
                failed.append(dict(id=cid, stage="도킹", reason="gnina 실행 실패"))

    res = pd.DataFrame(results)
    if len(res):
        res = res.merge(cand[["id", "pred_logS", "pred_triple"]], on="id", how="left")
        res.round(4).to_csv(WORK / "docking_results.csv", index=False,
                            encoding="utf-8-sig")
        print("\n결과 (affinity 낮을수록 선호 / CNNscore 높을수록 선호)")
        print(res.round(3).to_string(index=False))
    pd.DataFrame(failed).to_csv(WORK / "failed_ids.csv", index=False,
                                encoding="utf-8-sig")
    print(f"\n실패 {len(failed)}건 -> failed_ids.csv")

    (WORK / "run_meta.json").write_text(json.dumps({
        "engine": "gnina (docker gnina/gnina, GPU)",
        "receptor": f"{PDB_ID} chain {CHAIN} (wild type)",
        "box": f"--autobox_ligand {LIG} --autobox_add 4",
        "exhaustiveness": args.exhaustiveness,
        "redock_best_rmsd": None if np.isnan(rmsd_best) else round(float(rmsd_best), 3),
        "redock_pass_threshold": RMSD_PASS,
        "redock_passed": None if np.isnan(rmsd_best) else bool(rmsd_best <= RMSD_PASS),
        "n_candidates": int(len(cand)),
        "n_success": int(len(res)),
        "n_failed": int(len(failed)),
        "score_reading": {
            "affinity": "kcal/mol, 낮을수록 선호 (계산 점수, 실험 결합력 아님)",
            "CNNscore": "0~1, 자세의 그럴듯함, 높을수록 선호",
            "CNNaffinity": "CNN 추정 결합력, 높을수록 선호",
        },
        "limitation": ("affinity 는 실험 결합력(Kd/Ki/IC50)이 아니다. "
                       "또한 1M17은 야생형 구조이므로 삼중변이 활성을 말하지 않는다."),
    }, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"wrote -> {WORK.relative_to(ROOT)}")


if __name__ == "__main__":
    main()

