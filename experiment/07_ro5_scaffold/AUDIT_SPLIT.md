# 감사 로그 분할 안내

`audit.parquet`(2,897,819행)은 어떤 압축을 써도 GitHub의 100 MB 파일 제한을 넘는다. 그래서 **판정 결과별로** 두 파일로 나눠 커밋한다.

| 파일 | 행 수 | 크기 |
|---|---|---|
| `audit_selected.parquet` | 1,160,395 | 43.8 MB |
| `audit_excluded.parquet` | 1,737,424 | 60.0 MB |

## 원본과 동일하게 되돌리는 법

```python
import pandas as pd
audit = pd.concat([
    pd.read_parquet('audit_selected.parquet'),
    pd.read_parquet('audit_excluded.parquet'),
], ignore_index=True)
```

두 파일을 합치면 원본 `audit.parquet` 과 행 수·컬럼·ID 집합이 모두 같다는 것을 `s18_split_audit.py` 가 실행 시 검증한다.

`audit.csv`(563 MB)와 `audit.csv.gz`(153 MB)는 저장소에 올리지 않는다. `experiment/code/s11_ro5_scaffold.py` 를 다시 돌리면 그대로 생성된다.
