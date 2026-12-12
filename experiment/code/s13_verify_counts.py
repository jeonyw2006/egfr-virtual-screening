"""Cross-check counts.csv against audit.csv row by row.

Nothing downstream (figures, report) should run if these two disagree, so this
script exits with a non-zero status and names the offending file when any check
fails.

Checks performed
  1  audit row count            == counts step 1 input
  2..5  per-stage exclusion counts recomputed from audit.exclude_reason
  6  audit `selected` row count == counts last stage `passed`
  7  stage arithmetic inside counts.csv (passed = input - excluded, and the
     next stage's input equals this stage's passed)
  8  ro5_violations column re-derived from mw/logp/hbd/hba
  9  every selected row has rank_in_group <= PER_SCAFFOLD
 10  selected.csv row count     == counts last stage `passed`

Run:  python experiment/code/s13_verify_counts.py
      python experiment/code/s13_verify_counts.py --dir <other folder>
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
DEFAULT = ROOT / "experiment" / "07_ro5_scaffold"

OK, BAD = "PASS", "FAIL"
results: list[dict] = []


def check(name: str, expected, actual, source: str) -> bool:
    ok = (expected == actual)
    results.append(dict(check=name, expected=expected, actual=actual,
                        result=OK if ok else BAD, source=source))
    return ok


def load_audit(d: Path) -> tuple[pd.DataFrame, str]:
    for p, kw in ((d / "audit.parquet", {}),
                  (d / "audit.csv.gz", {"compression": "gzip"}),
                  (d / "audit.csv", {})):
        if p.exists():
            df = pd.read_parquet(p) if p.suffix == ".parquet" else pd.read_csv(p, **kw)
            return df, p.name
    sys.exit(f"audit table not found in {d}")


def load_selected(d: Path):
    for p, kw in ((d / "selected.parquet", {}),
                  (d / "selected.csv.gz", {"compression": "gzip"}),
                  (d / "selected.csv", {})):
        if p.exists():
            df = pd.read_parquet(p) if p.suffix == ".parquet" else pd.read_csv(p, **kw)
            return df, p.name
    return None, None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=str(DEFAULT))
    ap.add_argument("--per-scaffold", type=int, default=3)
    args = ap.parse_args()

    d = Path(args.dir)
    counts = pd.read_csv(d / "counts.csv", encoding="utf-8-sig")
    audit, audit_name = load_audit(d)
    sel, sel_name = load_selected(d)

    print(f"폴더    : {d.relative_to(ROOT) if d.is_relative_to(ROOT) else d}")
    print(f"counts  : counts.csv  ({len(counts)} 단계)")
    print(f"audit   : {audit_name}  ({len(audit):,} 행)")
    print(f"selected: {sel_name}  ({len(sel):,} 행)" if sel is not None else "selected: 없음")
    print()
    print("단계별 기록 (counts.csv)")
    print(counts.to_string(index=False))
    print()

    reason = audit["exclude_reason"].fillna("")
    status = audit["status"]

    # 1 -------------------------------------------------------------------
    check("1. audit 전체 행 수 == counts 1단계 input",
          int(counts.loc[0, "input"]), len(audit), f"counts.csv / {audit_name}")

    # 2..5 ----------------------------------------------------------------
    for i in range(1, len(counts)):
        row = counts.iloc[i]
        tag = str(row["exclude_reason"])
        if not tag:
            continue
        check(f"{i + 1}. 제외 수 '{tag}'",
              int(row["excluded"]), int((reason == tag).sum()),
              f"counts.csv / {audit_name}")

    # 6 -------------------------------------------------------------------
    n_sel_audit = int((status == "selected").sum())
    check("6. audit status=selected 행 수 == counts 마지막 passed",
          int(counts.iloc[-1]["passed"]), n_sel_audit,
          f"counts.csv / {audit_name}")

    # 7 -------------------------------------------------------------------
    arith_ok = True
    for i, row in counts.iterrows():
        if int(row["input"]) - int(row["excluded"]) != int(row["passed"]):
            arith_ok = False
            print(f"  [!] {i + 1}단계 산술 불일치: "
                  f"{row['input']} - {row['excluded']} != {row['passed']}")
        if i + 1 < len(counts) and int(row["passed"]) != int(counts.iloc[i + 1]["input"]):
            arith_ok = False
            print(f"  [!] {i + 1}→{i + 2}단계 연결 불일치: "
                  f"passed {row['passed']} != 다음 input {counts.iloc[i + 1]['input']}")
    check("7. counts.csv 내부 산술/연결 정합성", True, arith_ok, "counts.csv")

    # 8 -------------------------------------------------------------------
    # 감사 로그에 적힌 물성만으로 ro5_violations 를 그대로 재현할 수 있어야 한다.
    # 재현되지 않는 행은 임계값(500 / 5) 경계에 놓인 부동소수점 사례와 진짜
    # 오류를 구분해서 보고한다.
    valid = audit["ro5_violations"] >= 0
    v = audit.loc[valid]
    recomputed = ((v["mw"] > 500).astype(int) + (v["logp"] > 5).astype(int)
                  + (v["hbd"] > 5).astype(int) + (v["hba"] > 10).astype(int))
    diff = recomputed.to_numpy() != v["ro5_violations"].to_numpy()
    n_bad = int(diff.sum())
    if n_bad:
        bad = v.loc[diff]
        on_edge = ((bad["mw"] - 500).abs() < 1e-6) | ((bad["logp"] - 5).abs() < 1e-6)
        n_edge = int(on_edge.sum())
        print(f"  [!] ro5_violations 재현 실패 {n_bad:,}행 "
              f"(임계값 경계 {n_edge:,}행, 그 외 {n_bad - n_edge:,}행)")
        bad.assign(recomputed=recomputed.loc[diff]).head(200).to_csv(
            d / "verification_ro5_mismatch.csv", index=False, encoding="utf-8-sig")
        print(f"      샘플 -> {(d / 'verification_ro5_mismatch.csv').name}")
    check("8. ro5_violations 열 재계산 불일치 행 수", 0, n_bad, audit_name)

    # 9 -------------------------------------------------------------------
    ranks = pd.to_numeric(audit.loc[status == "selected", "rank_in_group"],
                          errors="coerce")
    check(f"9. selected 행의 rank_in_group <= {args.per_scaffold}",
          0, int((ranks > args.per_scaffold).sum()), audit_name)

    # 10 ------------------------------------------------------------------
    if sel is not None:
        check("10. selected 테이블 행 수 == counts 마지막 passed",
              int(counts.iloc[-1]["passed"]), len(sel),
              f"counts.csv / {sel_name}")
        ids_audit = set(audit.loc[status == "selected", "chembl_id"].astype(str))
        ids_sel = set(sel["chembl_id"].astype(str))
        check("11. selected ID 집합이 audit의 selected와 동일",
              0, len(ids_audit ^ ids_sel), f"{audit_name} / {sel_name}")

    # ---- report ----------------------------------------------------------
    res = pd.DataFrame(results)
    res.to_csv(d / "verification_report.csv", index=False, encoding="utf-8-sig")

    print("검증 결과")
    print(res.to_string(index=False))

    failed = res[res["result"] == BAD]
    print()
    if failed.empty:
        print(f"모든 검사 통과 ({len(res)}/{len(res)}). 다음 단계로 진행해도 된다.")
        print(f"보고서 -> {(d / 'verification_report.csv').relative_to(ROOT)}")
        return

    print(f"검사 {len(failed)}건 실패 — 보고서 작성으로 넘어가면 안 된다.")
    print("\n원인 파일:")
    for f in sorted({s for s in failed["source"]}):
        print(f"  - {f}")
    print("\n실패 항목:")
    print(failed.to_string(index=False))
    sys.exit(1)


if __name__ == "__main__":
    main()
