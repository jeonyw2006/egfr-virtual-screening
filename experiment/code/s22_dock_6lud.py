"""통합 파이프라인 7단계 — 삼중변이 구조(6LUD)에 대한 GNINA 도킹.

앞 단계(s15)에서는 야생형 1M17로 프로토콜을 검증했다. 본 스크리닝은 실제 표적인
L858R/T790M/C797S 삼중변이 구조 **6LUD**에 대해 수행하고, 야생형 **6JXT**를
카운터스크린으로 함께 돌려 선택성을 본다.

  selectivity_dock = CNNaffinity(6LUD) - CNNaffinity(6JXT)
  값이 클수록 야생형보다 변이체에 더 잘 맞는다고 예측된다는 뜻이다.

점수 읽는 법
  affinity (kcal/mol)  낮을수록 선호. 계산 점수이며 실험 결합력이 아니다.
  CNNscore (0~1)       자세의 그럴듯함. 높을수록 선호.
  CNNaffinity          CNN 추정 결합력. 높을수록 선호.

Run:  python experiment/code/s22_dock_6lud.py --n 1000
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
OUT = ROOT / "experiment" / "10_unified"
WORK = OUT / "docking"
WORK.mkdir(parents=True, exist_ok=True)
REC_SRC = ROOT / "experiment" / "04_docking" / "receptors"
BOXES = ROOT / "experiment" / "04_docking" / "boxes.json"
IMAGE = "gnina/gnina"

TARGETS = {
    "triple": "primary",      # 6LUD  L858R/T790M/C797S
    "wt": "wt_counter",       # 6JXT  wild type counterscreen
}


def docker_exe() -> str | None:
    exe = shutil.which("docker")
    if exe:
        return exe
    for c in (Path(os.environ.get("LOCALAPPDATA", "")) / "Programs" / "DockerDesktop"
              / "resources" / "bin" / "docker.exe",):
        if c.exists():
            return str(c)
    return None


def embed(rec):
    cid, smi = rec
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return cid, None
    mol = Chem.AddHs(mol)
    p = AllChem.ETKDGv3()
    p.randomSeed = 2026
    if AllChem.EmbedMolecule(mol, p) != 0:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, p) != 0:
            return cid, None
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=400)
    except Exception:
        pass
    mol.SetProp("_Name", cid)
    return cid, Chem.MolToMolBlock(mol)


def build_sdf(df: pd.DataFrame, path: Path, workers: int):
    ok, failed = [], []
    items = list(zip(df["chembl_id"].astype(str), df["smiles"]))
    t0 = time.time()
    with path.open("w", encoding="utf-8") as fh, \
            ProcessPoolExecutor(max_workers=workers) as ex:
        for i, (cid, block) in enumerate(ex.map(embed, items, chunksize=25), 1):
            if block:
                fh.write(block + "$$$$\n")
                ok.append(cid)
            else:
                failed.append(dict(chembl_id=cid, stage="3D 생성",
                                   reason="ETKDG 임베딩 실패"))
            if i % 200 == 0:
                print(f"    3D {i:,}/{len(items):,}  {time.time() - t0:5.0f}s",
                      flush=True)
    return ok, failed


def run_gnina(exe, box, sdf: Path, out_sdf: Path, log: Path,
              exhaustiveness: int, cpu: int | None = None) -> bool:
    mount = WORK.resolve()
    rel = lambda p: "/work/" + Path(p).resolve().relative_to(mount).as_posix()
    cmd = [exe, "run", "--rm", "--gpus", "all", "-v", f"{mount}:/work", IMAGE,
           "gnina",
           "-r", rel(WORK / box["receptor_pdbqt"]),
           "-l", rel(sdf), "-o", rel(out_sdf),
           "--center_x", str(box["center_x"]),
           "--center_y", str(box["center_y"]),
           "--center_z", str(box["center_z"]),
           "--size_x", str(box["size"]), "--size_y", str(box["size"]),
           "--size_z", str(box["size"]),
           "--exhaustiveness", str(exhaustiveness),
           "--num_modes", "3", "--cnn_scoring", "rescore", "--seed", "2026"]
    if cpu:
        # 지정하지 않으면 gnina 가 코어 수를 자체 판단해 일부만 쓴다.
        # 실측: 미지정 시 12코어 중 약 9개(컨테이너 CPU 892%)만 사용.
        cmd += ["--cpu", str(cpu)]
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    log.write_text((r.stdout or "") + "\n--- STDERR ---\n" + (r.stderr or ""),
                   encoding="utf-8")
    print(f"    gnina {'성공' if r.returncode == 0 else '실패'} "
          f"({time.time() - t0:.0f}s)")
    if r.returncode != 0:
        print("     " + (r.stderr or "")[-400:].replace("\n", "\n     "))
    return r.returncode == 0


def parse(out_sdf: Path, tag: str) -> pd.DataFrame:
    rows = {}
    if not out_sdf.exists():
        return pd.DataFrame()
    for mol in Chem.SDMolSupplier(str(out_sdf), removeHs=False, sanitize=False):
        if mol is None or not mol.HasProp("_Name"):
            continue
        g = lambda k: float(mol.GetProp(k)) if mol.HasProp(k) else np.nan
        cid = mol.GetProp("_Name")
        rec = dict(chembl_id=cid,
                   **{f"affinity_{tag}": g("minimizedAffinity"),
                      f"cnn_score_{tag}": g("CNNscore"),
                      f"cnn_affinity_{tag}": g("CNNaffinity")})
        prev = rows.get(cid)
        if prev is None or rec[f"cnn_score_{tag}"] > prev[f"cnn_score_{tag}"]:
            rows[cid] = rec
    return pd.DataFrame(rows.values())


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=str(OUT / "admet_passed.parquet"))
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--cpu", type=int, default=os.cpu_count() or 8,
                    help="gnina 가 쓸 코어 수 (기본: 전체 논리 코어)")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) // 2))
    args = ap.parse_args()

    exe = docker_exe()
    if exe is None:
        raise SystemExit("docker 를 찾지 못했다")
    if subprocess.run([exe, "image", "inspect", IMAGE],
                      capture_output=True).returncode != 0:
        raise SystemExit(f"이미지 없음. 먼저 실행하라:\n\n    docker pull {IMAGE}\n")

    boxes = json.loads(BOXES.read_text(encoding="utf-8"))
    for role in TARGETS.values():
        src = REC_SRC / boxes[role]["receptor_pdbqt"]
        if not src.exists():
            raise SystemExit(f"수용체 없음: {src}")
        shutil.copyfile(src, WORK / boxes[role]["receptor_pdbqt"])

    src_p = Path(args.input)
    if not src_p.exists():
        raise SystemExit(f"입력 없음: {src_p}  (s21 을 먼저 실행하라)")
    df = pd.read_parquet(src_p)
    if "rank_score" in df.columns:
        df = df.sort_values("rank_score", ascending=False)
    df = df.head(args.n).reset_index(drop=True)
    print(f"도킹 입력 {len(df):,}개  (출처 {src_p.name})")

    sdf = WORK / "ligands.sdf"
    prepared, failed = build_sdf(df, sdf, args.workers)
    print(f"  3D 준비 {len(prepared):,} 성공 / {len(failed)} 실패")

    frames = []
    for tag, role in TARGETS.items():
        box = boxes[role]
        print(f"\n[{tag}] {box['pdb_id']} 도킹 ...", flush=True)
        out_sdf = WORK / f"docked_{tag}.sdf"
        if run_gnina(exe, box, sdf, out_sdf, WORK / f"{tag}.log",
                     args.exhaustiveness, args.cpu):
            res = parse(out_sdf, tag)
            print(f"    포즈 확보 {len(res):,}개")
            frames.append(res)
        else:
            for cid in prepared:
                failed.append(dict(chembl_id=cid, stage=f"도킹({tag})",
                                   reason="gnina 실행 실패"))

    merged = df[["chembl_id", "smiles", "pred_triple", "pred_wt", "selectivity",
                 "rank_score", "pred_logS"]].copy()
    for f in frames:
        if len(f):
            merged = merged.merge(f, on="chembl_id", how="left")

    if {"cnn_affinity_triple", "cnn_affinity_wt"} <= set(merged.columns):
        merged["selectivity_dock"] = (merged["cnn_affinity_triple"]
                                      - merged["cnn_affinity_wt"])

    ok_mask = merged.get("cnn_affinity_triple", pd.Series(np.nan)).notna()
    for cid in merged.loc[~ok_mask, "chembl_id"]:
        if cid in prepared:
            failed.append(dict(chembl_id=cid, stage="도킹(triple)",
                               reason="출력에 포즈 없음"))

    merged.to_parquet(WORK / "docking_full.parquet", index=False)
    succ = merged[ok_mask].copy()
    succ["dock_status"] = "성공"
    succ.round(4).to_csv(WORK / "docking.csv", index=False, encoding="utf-8-sig")
    fail_df = pd.DataFrame(failed, columns=["chembl_id", "stage", "reason"])
    fail_df.to_csv(WORK / "docking_failed.csv", index=False, encoding="utf-8-sig")

    counts = pd.DataFrame([
        dict(step=7, stage="GNINA 도킹 성공 (6LUD 삼중변이 + 6JXT 야생형)",
             input=len(df), passed=int(ok_mask.sum()),
             excluded=len(df) - int(ok_mask.sum()),
             exclude_reason="docking_failed")
    ])
    counts.to_csv(OUT / "counts_docking.csv", index=False, encoding="utf-8-sig")

    (WORK / "docking_meta.json").write_text(json.dumps({
        "engine": "gnina (CNN rescoring, GPU via Docker)",
        "receptor_target": f"{boxes['primary']['pdb_id']} (L858R/T790M/C797S)",
        "receptor_counterscreen": f"{boxes['wt_counter']['pdb_id']} (wild type)",
        "exhaustiveness": args.exhaustiveness,
        "n_input": int(len(df)), "n_success": int(ok_mask.sum()),
        "n_failed": int(len(fail_df)),
        "score_reading": {
            "affinity": "kcal/mol, 낮을수록 선호 (계산 점수, 실험 결합력 아님)",
            "CNNscore": "0~1, 자세의 그럴듯함, 높을수록 선호",
            "CNNaffinity": "CNN 추정 결합력, 높을수록 선호",
            "selectivity_dock": "CNNaffinity(6LUD) - CNNaffinity(6JXT)",
        },
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\n성공 {int(ok_mask.sum()):,} / 입력 {len(df):,}  실패 {len(fail_df):,}")
    if int(ok_mask.sum()):
        s = succ.nlargest(5, "cnn_affinity_triple")
        cols = [c for c in ["chembl_id", "affinity_triple", "cnn_score_triple",
                            "cnn_affinity_triple", "selectivity_dock",
                            "pred_triple"] if c in s.columns]
        print("\n상위 5개")
        print(s[cols].round(3).to_string(index=False))
    print(f"-> {WORK.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
