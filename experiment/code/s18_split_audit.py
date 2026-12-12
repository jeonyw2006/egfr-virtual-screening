"""감사 로그를 GitHub 파일 크기 제한에 맞게 상태별로 분할한다.

audit.parquet 은 2,897,819행 × 13컬럼으로 어떤 압축을 써도 100 MB를 넘는다
(zstd-19 기준 107 MB). 임의로 조각내면 의미가 사라지므로 **판정 결과별로**
나눈다. 두 파일을 이어 붙이면 원본과 완전히 같다.

  audit_selected.parquet  status == selected  (선별 통과분)
  audit_excluded.parquet  status == excluded  (제외분, 제외 사유 포함)

Run:  python experiment/code/s18_split_audit.py
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
SRC = ROOT / "experiment" / "07_ro5_scaffold"
LIMIT_MB = 95
COMPRESSION = dict(compression="zstd", compression_level=19)


def main() -> None:
    audit = pd.read_parquet(SRC / "audit.parquet")
    print(f"원본 audit.parquet : {len(audit):,} 행 × {len(audit.columns)} 컬럼")

    parts = []
    for status, name in (("selected", "audit_selected.parquet"),
                         ("excluded", "audit_excluded.parquet")):
        sub = audit[audit["status"] == status]
        p = SRC / name
        sub.to_parquet(p, index=False, **COMPRESSION)
        mb = p.stat().st_size / 1e6
        parts.append((name, len(sub), mb))
        flag = "OK" if mb < LIMIT_MB else "초과"
        print(f"  {name:26} {len(sub):>10,} 행  {mb:6.1f} MB  {flag}")

    total_rows = sum(n for _, n, _ in parts)
    assert total_rows == len(audit), (
        f"분할 합계 {total_rows:,} != 원본 {len(audit):,}")
    print(f"\n분할 합계 {total_rows:,} 행 == 원본 {len(audit):,} 행  검증 통과")

    # 되읽어 원본과 동일한지 확인
    back = pd.concat([pd.read_parquet(SRC / n) for n, _, _ in parts],
                     ignore_index=True)
    same_rows = len(back) == len(audit)
    same_cols = list(back.columns) == list(audit.columns)
    ids_match = (set(back["chembl_id"]) == set(audit["chembl_id"]))
    print(f"되읽기 검증  행수={same_rows}  컬럼={same_cols}  ID집합={ids_match}")

    (SRC / "AUDIT_SPLIT.md").write_text(
        "# 감사 로그 분할 안내\n\n"
        f"`audit.parquet`({len(audit):,}행)은 어떤 압축을 써도 GitHub의 100 MB "
        "파일 제한을 넘는다. 그래서 **판정 결과별로** 두 파일로 나눠 커밋한다.\n\n"
        "| 파일 | 행 수 | 크기 |\n|---|---|---|\n"
        + "".join(f"| `{n}` | {r:,} | {m:.1f} MB |\n" for n, r, m in parts)
        + "\n## 원본과 동일하게 되돌리는 법\n\n"
        "```python\n"
        "import pandas as pd\n"
        "audit = pd.concat([\n"
        "    pd.read_parquet('audit_selected.parquet'),\n"
        "    pd.read_parquet('audit_excluded.parquet'),\n"
        "], ignore_index=True)\n"
        "```\n\n"
        "두 파일을 합치면 원본 `audit.parquet` 과 행 수·컬럼·ID 집합이 모두 "
        "같다는 것을 `s18_split_audit.py` 가 실행 시 검증한다.\n\n"
        "`audit.csv`(563 MB)와 `audit.csv.gz`(153 MB)는 저장소에 올리지 않는다. "
        "`experiment/code/s11_ro5_scaffold.py` 를 다시 돌리면 그대로 생성된다.\n",
        encoding="utf-8")
    print(f"\n-> {(SRC / 'AUDIT_SPLIT.md').relative_to(ROOT)}")


if __name__ == "__main__":
    main()
