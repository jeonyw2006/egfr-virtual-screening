"""보고서 작성용 통합 파일을 experiment/ 루트에 만든다.

Solar Pro 4 가 SKILL.md 를 읽고 보고서를 쓸 때 참조하는 정식 입구다.
하위 폴더에 흩어진 결과를 모아 다음을 생성한다.

  experiment/counts.csv          전체 → Ro5 → 골격대표 → 용해도 → 도킹 (5단계)
  experiment/docking.csv         ID별 affinity · CNN pose score · 성공/실패
  experiment/audit_summary.csv   제외 사유별 집계 (전체 감사 로그의 요약)
  experiment/solubility_summary.csv  용해도 판정 집계와 분포
  experiment/model_cards.csv     모델별 입력 · 출력 · 판정 기준
  experiment/report_facts.json   보고서가 인용할 핵심 수치 모음

원본 대용량 파일(audit.csv, solubility.csv)은 그대로 두고 경로만 기록한다.

Run:  python experiment/code/s17_report_bundle.py
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import pandas as pd


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
EXP = ROOT / "experiment"
RO5 = EXP / "07_ro5_scaffold"
SOL = EXP / "08_solubility"
DOCK = EXP / "09_gnina_1m17"
UNI = EXP / "10_unified"
TGT = EXP / "00_target"

# SKILL.md 가 읽는 정식 경로. 하위 폴더의 결과를 여기에 모아 둔다.
AUDIT_COLS = ["chembl_id", "smiles", "ro5_violations", "mw", "logp", "hbd",
              "hba", "scaffold", "group_size", "rank_in_group",
              "status", "exclude_reason"]

missing: list[str] = []


def pick(folder: Path, stem: str):
    for suf, kw in ((".parquet", {}), (".csv.gz", {"compression": "gzip"}),
                    (".csv", {})):
        p = folder / f"{stem}{suf}"
        if p.exists():
            df = pd.read_parquet(p) if suf == ".parquet" else pd.read_csv(
                p, encoding="utf-8-sig", **kw)
            return df, p
    missing.append(str((folder / stem).relative_to(ROOT)))
    return None, None


def main() -> None:
    print("보고서용 통합 파일 생성\n")

    c_ro5, p_ro5 = pick(RO5, "counts")
    c_sol, p_sol = pick(SOL, "counts")
    audit, p_audit = pick(RO5, "audit")
    sol, p_sol_tab = pick(SOL, "solubility")
    dock_res = DOCK / "docking_results.csv"
    dock_fail = DOCK / "docking_failed.csv"

    if c_ro5 is None or c_sol is None:
        raise SystemExit(f"counts 원본 없음: {missing}")

    # ---- 1. 통합 counts.csv ------------------------------------------------
    ro5_pass = int(c_ro5[c_ro5["exclude_reason"].astype(str)
                         .str.contains("ro5", na=False)].iloc[0]["passed"])
    scaf_pass = int(c_ro5.iloc[-1]["passed"])
    total = int(c_ro5.iloc[0]["input"])
    sol_pass = int(c_sol.iloc[-1]["passed"])

    n_dock_in = n_dock_ok = n_dock_fail = 0
    if dock_res.exists():
        d = pd.read_csv(dock_res, encoding="utf-8-sig")
        n_dock_ok = len(d)
    else:
        missing.append(str(dock_res.relative_to(ROOT)))
    if dock_fail.exists():
        n_dock_fail = len(pd.read_csv(dock_fail, encoding="utf-8-sig"))
    n_dock_in = n_dock_ok + n_dock_fail

    counts = pd.DataFrame([
        dict(step=1, stage="ChEMBL 37 전체",
             input=total, passed=total, excluded=0, exclude_reason="",
             source=str(p_ro5.relative_to(ROOT))),
        dict(step=2, stage="Lipinski Ro5 위반 ≤ 1 통과",
             input=total, passed=ro5_pass, excluded=total - ro5_pass,
             exclude_reason="invalid_smiles / duplicate_structure / ro5_violations_gt_1",
             source=str(p_ro5.relative_to(ROOT))),
        dict(step=3, stage="Bemis-Murcko 골격별 대표 (그룹당 최대 3)",
             input=ro5_pass, passed=scaf_pass, excluded=ro5_pass - scaf_pass,
             exclude_reason="not_top3_in_scaffold_group",
             source=str(p_ro5.relative_to(ROOT))),
        dict(step=4, stage="용해도 통과 (예측 logS ≥ -4)",
             input=scaf_pass, passed=sol_pass, excluded=scaf_pass - sol_pass,
             exclude_reason="pred_logS_lt_-4",
             source=str(p_sol.relative_to(ROOT))),
    ])

    # 통합 파이프라인(10_unified)의 5~8단계를 이어 붙인다.
    for fname in ("counts_activity.csv", "counts_admet.csv",
                  "counts_docking.csv", "counts_final.csv"):
        p = UNI / fname
        if not p.exists():
            missing.append(str(p.relative_to(ROOT)))
            continue
        extra = pd.read_csv(p, encoding="utf-8-sig")
        extra["source"] = str(p.relative_to(ROOT))
        counts = pd.concat([counts, extra], ignore_index=True)

    # 통합 결과가 없으면 야생형 1M17 예비 도킹을 마지막 단계로 둔다.
    if not (UNI / "counts_docking.csv").exists() and dock_res.exists():
        counts = pd.concat([counts, pd.DataFrame([
            dict(step=5, stage="GNINA 예비 도킹 (1M17 야생형)",
                 input=n_dock_in, passed=n_dock_ok, excluded=n_dock_fail,
                 exclude_reason="docking_failed",
                 source=str(dock_res.relative_to(ROOT)))])], ignore_index=True)

    counts = counts.drop_duplicates("step", keep="last").sort_values("step")
    counts.to_csv(EXP / "counts.csv", index=False, encoding="utf-8-sig")
    print("counts.csv")
    print(counts[["step", "stage", "input", "passed", "excluded"]].to_string(index=False))

    # ---- 2. docking.csv ----------------------------------------------------
    if (DOCK / "docking.csv").exists():
        shutil.copyfile(DOCK / "docking.csv", EXP / "docking.csv")
        print("\ndocking.csv 복사 완료")
    elif dock_res.exists():
        shutil.copyfile(dock_res, EXP / "docking.csv")
        print("\ndocking.csv 생성 (docking_results.csv 기반)")

    # ---- 3. audit 요약 ------------------------------------------------------
    if audit is not None:
        summ = (audit.groupby(["status", "exclude_reason"], dropna=False)
                     .size().reset_index(name="n")
                     .sort_values("n", ascending=False))
        summ["ratio_pct"] = (summ["n"] / len(audit) * 100).round(3)
        summ.to_csv(EXP / "audit_summary.csv", index=False, encoding="utf-8-sig")
        has_smiles = "smiles" in audit.columns
        has_scaf = "scaffold" in audit.columns
        print(f"\naudit_summary.csv  (원본 {len(audit):,} 행, "
              f"smiles={'O' if has_smiles else 'X'}, "
              f"scaffold={'O' if has_scaf else 'X'})")
        print(summ.head(8).to_string(index=False))
    else:
        has_smiles = has_scaf = False

    # ---- 4. 용해도 요약 -----------------------------------------------------
    if sol is not None:
        bins = pd.cut(sol["pred_logS"], [-99, -8, -6, -4, -2, 99],
                      labels=["< -8", "-8 ~ -6", "-6 ~ -4", "-4 ~ -2", "> -2"])
        dist = bins.value_counts().sort_index().rename_axis("pred_logS 구간") \
                   .reset_index(name="n")
        dist["ratio_pct"] = (dist["n"] / len(sol) * 100).round(2)
        dist.to_csv(EXP / "solubility_summary.csv", index=False,
                    encoding="utf-8-sig")
        print(f"\nsolubility_summary.csv  (원본 {len(sol):,} 행)")
        print(dist.to_string(index=False))

    # ---- 5. 모델 카드 -------------------------------------------------------
    cards = pd.DataFrame([
        dict(단계="1차 선별", 모델="RDKit 기술자 + Lipinski Ro5 규칙",
             입력="SMILES", 출력="MW, cLogP, HBD, HBA (위반 수 0~4)",
             판정기준="위반 수 ≤ 1 유지", 연산="CPU",
             근거파일="experiment/07_ro5_scaffold/"),
        dict(단계="2차 선별", 모델="Bemis-Murcko 골격 그룹화",
             입력="SMILES", 출력="골격 SMILES",
             판정기준="그룹당 최대 3개 (위반 수 ↑, ID 숫자 ↑ 순)", 연산="CPU",
             근거파일="experiment/07_ro5_scaffold/selection_rule.txt"),
        dict(단계="용해도", 모델="MLPRegressor(32, 16) / ESOL 학습",
             입력="MW, cLogP, HBD, HBA, TPSA, RotB (6개)",
             출력="pred_logS (log10 mol/L, 클수록 잘 녹음)",
             판정기준="pred_logS ≥ -4 유지", 연산="CPU",
             근거파일="experiment/08_solubility/model_card.json"),
        dict(단계="도킹", 모델="GNINA (CNN rescoring)",
             입력="수용체 PDB + 리간드 3D SDF",
             출력="affinity (kcal/mol, 낮을수록 선호) / CNNscore (0~1, 높을수록 선호)",
             판정기준="순위용 점수, 고정 임계값 없음", 연산="GPU (Docker)",
             근거파일="experiment/09_gnina_1m17/run_meta.json"),
    ])
    cards.to_csv(EXP / "model_cards.csv", index=False, encoding="utf-8-sig")
    print("\nmodel_cards.csv 생성")

    # ---- 5b. SKILL.md 가 읽는 정식 경로 채우기 -----------------------------
    # experiment/audit.csv, experiment/solubility.csv 를 루트에 둔다.
    # 전체 행을 그대로 복사하면 수백 MB가 되므로, 보고서가 실제로 쓰는 컬럼만
    # 남긴다. 행은 하나도 빼지 않는다 (검산이 성립해야 한다).
    if audit is not None:
        cols = [c for c in AUDIT_COLS if c in audit.columns]
        slim = audit[cols]
        slim.to_csv(EXP / "audit.csv", index=False, encoding="utf-8-sig")
        mb = (EXP / "audit.csv").stat().st_size / 1e6
        n_rep = int((audit["status"] == "selected").sum())
        print(f"\naudit.csv 생성  {len(slim):,} 행 × {len(cols)} 컬럼  "
              f"{mb:.0f} MB  (대표 행 {n_rep:,})")

    if sol is not None:
        keep_cols = [c for c in ["id", "smiles", "pred_logS",
                                 "keep_logS_ge_neg4", "decision"]
                     if c in sol.columns]
        sol[keep_cols].to_csv(EXP / "solubility.csv", index=False,
                              encoding="utf-8-sig")
        mb = (EXP / "solubility.csv").stat().st_size / 1e6
        n_keep = int(sol["keep_logS_ge_neg4"].sum()) if "keep_logS_ge_neg4" in sol else -1
        print(f"solubility.csv 생성  {len(sol):,} 행  {mb:.0f} MB  "
              f"(유지 {n_keep:,})")

    # 통합 파이프라인 도킹 결과가 있으면 그쪽을 정식 docking.csv 로 쓴다.
    uni_dock = UNI / "docking" / "docking.csv"
    if uni_dock.exists():
        shutil.copyfile(uni_dock, EXP / "docking.csv")
        n = len(pd.read_csv(uni_dock, encoding="utf-8-sig"))
        print(f"docking.csv 갱신  {n:,} 행  (출처 10_unified/docking)")

    # ---- 6. 핵심 수치 -------------------------------------------------------
    facts: dict = {
        "disease": "비소세포폐암 (NSCLC) / 폐선암",
        "target_protein": "EGFR (UniProt P00533)",
        "target_variant": "L858R/T790M/C797S 삼중변이",
        "opentargets_url":
            "https://platform.opentargets.org/evidence/ENSG00000146648/MONDO_0005233",
        "uniprot_url": "https://www.uniprot.org/uniprotkb/P00533/entry",
        "nci_erlotinib_url":
            "https://www.cancer.gov/publications/dictionaries/cancer-drug/def/"
            "erlotinib-hydrochloride",
        "stages": {
            "total": total, "ro5_pass": ro5_pass, "scaffold_pass": scaf_pass,
            "solubility_pass": sol_pass, "docking_success": n_dock_ok,
            "docking_failed": n_dock_fail,
        },
        "audit_has_smiles": bool(has_smiles),
        "audit_has_scaffold": bool(has_scaf),
        "large_files": {
            "audit": str(p_audit.relative_to(ROOT)) if p_audit else None,
            "solubility": str(p_sol_tab.relative_to(ROOT)) if p_sol_tab else None,
        },
        "missing_files": list(dict.fromkeys(missing)),
    }

    for name, path in (("docking", DOCK / "run_meta.json"),
                       ("solubility_model", SOL / "model_card.json")):
        if path.exists():
            facts[name + "_meta"] = json.loads(path.read_text(encoding="utf-8"))

    rv = DOCK / "redock_validation.csv"
    if rv.exists():
        r = pd.read_csv(rv, encoding="utf-8-sig")
        facts["redock_best_rmsd"] = float(r["rmsd_to_crystal"].min())
        facts["redock_n_poses"] = int(len(r))

    (EXP / "report_facts.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False), encoding="utf-8")
    print("report_facts.json 생성")

    if missing:
        print("\n없는 파일 (생성하지 않음):")
        for m in dict.fromkeys(missing):
            print(f"  - {m}")
    print(f"\n-> {EXP.relative_to(ROOT)}/ 에 통합 파일 생성 완료")


if __name__ == "__main__":
    main()
