# Lipinski Ro5 + Bemis-Murcko 스캐폴드 대표 선별

ChEMBL 37 전체 2,897,819 화합물을 대상으로 한 규칙 기반 1차 선별.

## 절차와 결과

| 단계 | 입력 | 통과 | 제외 | 제외 사유 |
|---|---|---|---|---|
| 1. ChEMBL 37 입력 전체 | 2,897,819 | 2,897,819 | 0 | — |
| 2. RDKit 파싱 성공 | 2,897,819 | 2,897,804 | 15 | `invalid_smiles` |
| 3. 고유 구조 (정규 SMILES 중복 제거) | 2,897,804 | 2,897,639 | 165 | `duplicate_structure` |
| 4. Lipinski Ro5 위반 ≤ 1 | 2,897,639 | **2,501,910** | 395,729 | `ro5_violations_gt_1` |
| 5. 스캐폴드 그룹당 최대 3개 대표 | 2,501,910 | **1,160,395** | 1,341,515 | `not_top3_in_scaffold_group` |

- Bemis-Murcko 스캐폴드 그룹 수: **738,583**
- 그룹당 평균 선택 수: 1.57
- 총 소요 746초 (6 workers)

### 해석 포인트
Ro5는 86.3 %를 통과시킨다. ChEMBL이 이미 약물 유사 화합물 데이터베이스이기
때문이며, 실제 축소를 만든 것은 **스캐폴드 대표 선택(53.6 % 제거)** 이다.

## Ro5 기준

| 항목 | 위반 조건 |
|---|---|
| 분자량 | MW > 500 |
| 지질친화도 | cLogP > 5 |
| 수소결합 공여체 | HBD > 5 |
| 수소결합 수용체 | HBA > 10 |

통과 조건: 위반 수 ≤ 1

## 대표 선택 규칙 (결정적, 난수 없음)

1. Ro5 **위반 수 오름차순**
2. 동률이면 **ChEMBL ID 숫자 오름차순**
3. 상위 **최대 3개** 선택 (구성원이 1~2개인 그룹은 전원 선택)

전문은 `selection_rule.txt` 참조.

## 파일 목록

| 파일 | 내용 | 커밋 |
|---|---|---|
| `counts.csv` | 단계별 입력/통과/제외/사유 | O |
| `selected.csv` | 최종 선별 1,160,395건 (SMILES·스캐폴드 포함) | O |
| `selected.parquet` | 동일 내용, 분석용 | O |
| `violation_distribution.csv` | 위반 수(0~4) 분포 | O |
| `scaffold_group_sizes.csv` | 스캐폴드 그룹 크기 분포 | O |
| `selection_rule.txt` | 선택 규칙 명문화 | O |
| **`audit.csv.gz`** | **화합물 2,897,819건 전수 판정 기록 (66 MB)** | **O** |
| `audit.csv` | 위 파일의 압축 해제본 (241 MB) | X (.gitignore) |
| `audit.parquet` | 동일 내용, 분석용 | X (.gitignore) |

`audit.csv`는 241 MB로 GitHub의 100 MB 파일 제한을 넘는다. 압축본만 커밋하고
원본은 `.gitignore` 처리했다.

### audit.csv.gz 사용법

```powershell
# PowerShell에서 압축 해제
python -c "import gzip,shutil; shutil.copyfileobj(gzip.open('audit.csv.gz','rb'), open('audit.csv','wb'))"
```

```python
# 압축을 풀지 않고 바로 읽기
import pandas as pd
audit = pd.read_csv("audit.csv.gz", compression="gzip")
```

### audit 컬럼

| 컬럼 | 설명 |
|---|---|
| `chembl_id` | ChEMBL 식별자 |
| `mw`, `logp`, `hbd`, `hba` | RDKit 계산 물성 |
| `ro5_violations` | Ro5 위반 수 (파싱 실패 시 −1) |
| `scaffold_hash` | Bemis-Murcko 스캐폴드의 64비트 해시 (그룹 식별자) |
| `group_size` | 해당 스캐폴드 그룹의 구성원 수 |
| `rank_in_group` | 선택 규칙에 따른 그룹 내 순위 |
| `status` | `selected` / `excluded` |
| `exclude_reason` | 제외 사유 (4종) |

## 재현

```powershell
python experiment\code\s11_ro5_scaffold.py --workers 6
```

입력 파일은 저장소 바깥의 `chembl_37_id_smiles.zip` 또는 `.txt`를 자동 탐색한다.
`--input` 으로 직접 지정할 수도 있다.
