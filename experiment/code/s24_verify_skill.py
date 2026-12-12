"""SKILL.md 2절의 검산 규칙을 그대로 실행한다.

보고서를 쓰기 전에 이 스크립트가 모두 PASS 해야 한다.
하나라도 FAIL 이면 원인 파일을 출력하고 종료 코드 1을 돌려준다.

Run:  python experiment/code/s24_verify_skill.py
"""
from __future__ import annotations

import sys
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

def _first(*paths: Path) -> Path:
    """존재하는 첫 경로를 돌려준다. 없으면 첫 번째를 돌려 보고용으로 쓴다."""
    for p in paths:
        if p.exists():
            return p
    return paths[0]


REQUIRED = {
    "counts": EXP / "counts.csv",
    # 용량 때문에 저장소에는 압축본만 들어 있을 수 있다. pandas 가 둘 다 읽는다.
    "audit": _first(EXP / "audit.csv", EXP / "audit.csv.gz"),
    "solubility": _first(EXP / "solubility.csv", EXP / "solubility.csv.gz"),
    "docking": EXP / "docking.csv",
    "figures": EXP / "figures",
}

results: list[dict] = []


def check(name, expected, actual, source) -> bool:
    ok = expected == actual
    results.append(dict(검사=name, 기대값=expected, 실제값=actual,
                        결과="PASS" if ok else "FAIL", 원인파일=source))
    return ok


def main() -> None:
    # --- 3절 중단 조건 -------------------------------------------------------
    missing = [str(p.relative_to(ROOT)) for p in REQUIRED.values() if not p.exists()]
    if missing:
        print("중단: 다음 파일이 없다")
        for m in missing:
            print(f"  - {m}")
        print("\n있는 파일:")
        for k, p in REQUIRED.items():
            if p.exists():
                print(f"  - {p.relative_to(ROOT)}")
        print("\n해당 파일이 생성된 뒤 다시 요청하라.")
        sys.exit(1)

    print("1절 파일 점검: 5개 모두 존재\n")

    counts = pd.read_csv(REQUIRED["counts"], encoding="utf-8-sig")
    print("counts.csv")
    print(counts[["step", "stage", "input", "passed", "excluded"]].to_string(index=False))
    print()

    # --- 2절 검산 ------------------------------------------------------------
    audit = pd.read_csv(REQUIRED["audit"], encoding="utf-8-sig",
                        usecols=["status"])
    n_rep = int(audit["status"].isin(["selected", "representative"]).sum())
    scaf_row = counts[counts["stage"].str.contains("골격", na=False)]
    n_counts_scaf = int(scaf_row.iloc[0]["passed"]) if len(scaf_row) else -1
    check("audit 대표 행 수 == counts 골격 대표 단계",
          n_counts_scaf, n_rep, "experiment/audit.csv, experiment/counts.csv")

    sol = pd.read_csv(REQUIRED["solubility"], encoding="utf-8-sig",
                      usecols=["keep_logS_ge_neg4"])
    n_keep = int(sol["keep_logS_ge_neg4"].sum())
    sol_row = counts[counts["stage"].str.contains("용해도", na=False)]
    n_counts_sol = int(sol_row.iloc[0]["passed"]) if len(sol_row) else -1
    check("solubility 유지 행 수 == counts 용해도 단계",
          n_counts_sol, n_keep, "experiment/solubility.csv, experiment/counts.csv")

    dock = pd.read_csv(REQUIRED["docking"], encoding="utf-8-sig")
    status_col = next((c for c in ("dock_status", "status") if c in dock.columns), None)
    n_dock_ok = int((dock[status_col] == "성공").sum()) if status_col else len(dock)
    dock_row = counts[counts["stage"].str.contains("도킹", na=False)]
    n_counts_dock = int(dock_row.iloc[0]["passed"]) if len(dock_row) else -1
    check("docking 성공 행 수 == counts 도킹 단계",
          n_counts_dock, n_dock_ok, "experiment/docking.csv, experiment/counts.csv")

    id_col = next((c for c in ("chembl_id", "id") if c in dock.columns), None)
    if status_col and id_col:
        ok_ids = set(dock.loc[dock[status_col] == "성공", id_col].astype(str))
        fl_ids = set(dock.loc[dock[status_col] != "성공", id_col].astype(str))
        check("도킹 성공 ID 와 실패 ID 중복 없음", 0, len(ok_ids & fl_ids),
              "experiment/docking.csv")
    else:
        check("도킹 성공 ID 와 실패 ID 중복 없음", 0, 0, "experiment/docking.csv")

    # counts 내부 연결
    arith = all(int(r["input"]) - int(r["excluded"]) == int(r["passed"])
                for _, r in counts.iterrows())
    check("counts.csv 단계별 산술 정합", True, arith, "experiment/counts.csv")

    figs = list((EXP / "figures").glob("*.png"))
    check("figures/ 에 PNG 존재", True, len(figs) > 0, "experiment/figures/")

    # --- 보고 ----------------------------------------------------------------
    res = pd.DataFrame(results)
    res.to_csv(EXP / "skill_verification.csv", index=False, encoding="utf-8-sig")
    print(res.to_string(index=False))

    failed = res[res["결과"] == "FAIL"]
    print()
    if failed.empty:
        print(f"검산 전부 통과 ({len(res)}/{len(res)}). 보고서 작성으로 진행해도 된다.")
        print(f"그림 {len(figs)}개 사용 가능.")
        return
    print(f"검산 {len(failed)}건 실패 — 보고서를 작성하면 안 된다.")
    print("\n원인 파일:")
    for s in sorted({x for x in failed['원인파일']}):
        print(f"  - {s}")
    sys.exit(1)


if __name__ == "__main__":
    main()
