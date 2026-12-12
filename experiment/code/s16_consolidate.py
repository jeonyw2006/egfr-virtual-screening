"""experiment/ 결과 파일 정리 및 정합성 점검.

점검 항목
  1  counts.csv 가 전체 → Ro5 통과 → 골격별 대표 → 용해도 통과 → 도킹 성공
     다섯 단계를 모두 담고 있는지
  2  audit.csv 에 ID별 입력 SMILES, Ro5 위반 수, scaffold, 제외 이유가 있는지
  3  GNINA 결과를 ID 기준 docking.csv 로 정리하고 실패 ID를 분리
  4  도킹 입력 ID 집합 == 성공 ID + 실패 ID 인지 (누락·중복 검사)

원칙: 없는 원본 파일은 만들지 않는다. 무엇이 없는지 보고만 한다.
3번의 docking.csv 만 기존 결과에서 파생해 생성한다.

Run:  python experiment/code/s16_consolidate.py
"""
from __future__ import annotations

import json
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

REQUIRED_STAGES = [
    ("전체", "ChEMBL 전체 입력"),
    ("ro5", "Ro5 위반 ≤ 1 통과"),
    ("scaffold", "골격별 대표"),
    ("solubility", "용해도 통과"),
    ("docking", "도킹 성공"),
]
AUDIT_REQUIRED = {
    "chembl_id": "ID",
    "smiles": "입력 SMILES",
    "ro5_violations": "Ro5 위반 수",
    "scaffold": "scaffold",
    "exclude_reason": "제외 이유",
}

missing_files: list[str] = []
problems: list[str] = []


def need(p: Path) -> Path | None:
    if p.exists():
        return p
    missing_files.append(str(p.relative_to(ROOT)))
    return None


def read_any(folder: Path, stem: str):
    for suf, kw in ((".parquet", {}), (".csv.gz", {"compression": "gzip"}),
                    (".csv", {})):
        p = folder / f"{stem}{suf}"
        if p.exists():
            df = pd.read_parquet(p) if suf == ".parquet" else pd.read_csv(
                p, encoding="utf-8-sig", **kw)
            return df, p
    missing_files.append(str((folder / f"{stem}.csv").relative_to(ROOT)))
    return None, None


def main() -> None:
    print("=" * 70)
    print("1) counts.csv 단계 커버리지")
    print("=" * 70)

    stage_numbers: dict[str, dict] = {}

    c_ro5, p_ro5 = read_any(RO5, "counts")
    if c_ro5 is not None:
        print(f"  {p_ro5.relative_to(ROOT)}")
        last = c_ro5.iloc[-1]
        stage_numbers["전체"] = dict(n=int(c_ro5.iloc[0]["input"]), src=str(p_ro5.name))
        row_ro5 = c_ro5[c_ro5["exclude_reason"].astype(str).str.contains("ro5", na=False)]
        if len(row_ro5):
            stage_numbers["ro5"] = dict(n=int(row_ro5.iloc[0]["passed"]), src=str(p_ro5.name))
        stage_numbers["scaffold"] = dict(n=int(last["passed"]), src=str(p_ro5.name))

    c_sol, p_sol = read_any(SOL, "counts")
    if c_sol is not None:
        print(f"  {p_sol.relative_to(ROOT)}")
        stage_numbers["solubility"] = dict(n=int(c_sol.iloc[-1]["passed"]),
                                           src=str(p_sol.name))

    d_res, p_res = (None, None)
    if (DOCK / "docking_results.csv").exists():
        d_res = pd.read_csv(DOCK / "docking_results.csv", encoding="utf-8-sig")
        p_res = DOCK / "docking_results.csv"
        print(f"  {p_res.relative_to(ROOT)}")
        stage_numbers["docking"] = dict(n=int(len(d_res)), src=p_res.name)
    else:
        missing_files.append(str((DOCK / "docking_results.csv").relative_to(ROOT)))

    print()
    rows = []
    for key, label in REQUIRED_STAGES:
        got = stage_numbers.get(key)
        rows.append(dict(단계=label,
                         값=f"{got['n']:,}" if got else "없음",
                         출처=got["src"] if got else "-",
                         상태="OK" if got else "누락"))
    cov = pd.DataFrame(rows)
    print(cov.to_string(index=False))

    absent = [r["단계"] for r in rows if r["상태"] == "누락"]
    if absent:
        problems.append(f"counts 단계 누락: {', '.join(absent)}")
    unified = (
        "통합 counts.csv 없음 — 단계가 07_ro5_scaffold/counts.csv 와 "
        "08_solubility/counts.csv 로 나뉘어 있고, 도킹 단계는 어떤 counts.csv "
        "에도 기록되어 있지 않다."
    )
    problems.append(unified)
    print(f"\n  [!] {unified}")

    print()
    print("=" * 70)
    print("2) audit.csv 컬럼 점검")
    print("=" * 70)
    a_df, a_p = read_any(RO5, "audit")
    if a_df is not None:
        print(f"  파일: {a_p.relative_to(ROOT)}  ({len(a_df):,} 행)")
        print(f"  컬럼: {list(a_df.columns)}\n")
        crow = []
        for col, label in AUDIT_REQUIRED.items():
            ok = col in a_df.columns
            crow.append(dict(요구컬럼=col, 의미=label, 상태="OK" if ok else "없음"))
        cdf = pd.DataFrame(crow)
        print(cdf.to_string(index=False))
        lacking = [r["요구컬럼"] for r in crow if r["상태"] == "없음"]
        if lacking:
            note = (f"audit 에 없는 컬럼: {', '.join(lacking)}. "
                    f"scaffold 는 scaffold_hash(64비트 해시)로만 있고 SMILES 문자열은 "
                    f"selected 테이블에만 있다. 입력 SMILES 도 audit 에는 없다.")
            problems.append(note)
            print(f"\n  [!] {note}")

    print()
    print("=" * 70)
    print("3) GNINA 결과 → docking.csv")
    print("=" * 70)
    if d_res is None:
        print("  docking_results.csv 가 없어 docking.csv 를 만들 수 없다.")
    else:
        f_p = DOCK / "failed_ids.csv"
        failed = pd.DataFrame(columns=["id", "stage", "reason"])
        if f_p.exists() and f_p.stat().st_size > 10:
            failed = pd.read_csv(f_p, encoding="utf-8-sig")
        elif f_p.exists():
            problems.append("failed_ids.csv 가 헤더 없이 비어 있다 "
                            "(실패 0건이지만 컬럼 정의가 없음).")
            print("  [!] failed_ids.csv 가 비어 있고 헤더도 없다 (실패 0건).")

        ok = d_res.rename(columns={"id": "chembl_id"}).copy()
        ok["dock_status"] = "성공"
        keep = [c for c in ["chembl_id", "dock_status", "affinity", "cnn_score",
                            "cnn_affinity", "pred_logS", "pred_triple"]
                if c in ok.columns]
        ok = ok[keep]

        if len(failed):
            fl = failed.rename(columns={"id": "chembl_id"}).copy()
            fl["dock_status"] = "실패"
            fl = fl[[c for c in ["chembl_id", "dock_status", "stage", "reason"]
                     if c in fl.columns]]
        else:
            fl = pd.DataFrame(columns=["chembl_id", "dock_status", "stage", "reason"])

        docking = pd.concat([ok, fl], ignore_index=True)
        docking.insert(1, "receptor", "1M17 (wild type)")
        docking.insert(2, "engine", "gnina (CNN rescoring, GPU)")
        docking.to_csv(DOCK / "docking.csv", index=False, encoding="utf-8-sig")
        fl.to_csv(DOCK / "docking_failed.csv", index=False, encoding="utf-8-sig")
        print(f"  생성: {(DOCK / 'docking.csv').relative_to(ROOT)}  ({len(docking)} 행)")
        print(f"  생성: {(DOCK / 'docking_failed.csv').relative_to(ROOT)}  ({len(fl)} 행)")
        print()
        print(docking.to_string(index=False))

        print()
        print("=" * 70)
        print("4) 도킹 입력 ID 집합 == 성공 + 실패 ?")
        print("=" * 70)
        sdf = DOCK / "candidates.sdf"
        if not sdf.exists():
            missing_files.append(str(sdf.relative_to(ROOT)))
            print("  candidates.sdf 가 없어 입력 집합을 확인할 수 없다.")
        else:
            names = []
            from rdkit import Chem, RDLogger
            RDLogger.DisableLog("rdApp.*")
            for m in Chem.SDMolSupplier(str(sdf), removeHs=False, sanitize=False):
                if m is not None and m.HasProp("_Name"):
                    names.append(m.GetProp("_Name"))
            inp = pd.Series(names)
            s_ok = set(ok["chembl_id"].astype(str))
            s_fl = set(fl["chembl_id"].astype(str)) if len(fl) else set()
            s_in = set(inp)

            dup_in = inp[inp.duplicated()].unique().tolist()
            overlap = sorted(s_ok & s_fl)
            missing = sorted(s_in - (s_ok | s_fl))
            extra = sorted((s_ok | s_fl) - s_in)

            print(f"  입력 {len(inp)}건 (고유 {len(s_in)}) / 성공 {len(s_ok)} / 실패 {len(s_fl)}")
            checks = [
                ("입력 내 중복 ID", dup_in),
                ("성공·실패 양쪽에 있는 ID", overlap),
                ("입력에 있으나 결과에 없는 ID", missing),
                ("결과에 있으나 입력에 없는 ID", extra),
            ]
            for label, lst in checks:
                mark = "OK" if not lst else f"문제 {len(lst)}건: {lst[:10]}"
                print(f"   - {label:28} {mark}")
                if lst:
                    problems.append(f"{label}: {lst[:10]}")
            if not any(l for _, l in checks):
                print("\n  판정: 입력 집합 == 성공 + 실패. 누락·중복 없음.")

    print()
    print("=" * 70)
    print("보고")
    print("=" * 70)
    if missing_files:
        print("없는 파일 (생성하지 않음):")
        for f in dict.fromkeys(missing_files):
            print(f"  - {f}")
    else:
        print("없는 파일: 없음")
    print()
    if problems:
        print("확인이 필요한 사항:")
        for i, p in enumerate(dict.fromkeys(problems), 1):
            print(f"  {i}. {p}")
    else:
        print("확인이 필요한 사항: 없음")

    (EXP / "consolidation_report.json").write_text(json.dumps({
        "stage_coverage": {k: v for k, v in stage_numbers.items()},
        "missing_files": list(dict.fromkeys(missing_files)),
        "problems": list(dict.fromkeys(problems)),
    }, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n-> {(EXP / 'consolidation_report.json').relative_to(ROOT)}")


if __name__ == "__main__":
    main()
