# EGFR L858R/T790M/C797S 삼중변이 가상 스크리닝

비소세포폐암(NSCLC)의 4세대 EGFR 저해제 후보 발굴. 딥러닝 기말 프로젝트.

**ChEMBL 37 전체 2,897,819 화합물 → 8단계 선별 → 최종 후보 10종**

| 항목 | 내용 |
|---|---|
| 질병 | 비소세포폐암 / 폐선암 (Open Targets 연관 점수 1위) |
| 표적 | EGFR L858R/T790M/C797S 삼중변이 (UniProt P00533) |
| 선정 이유 | osimertinib 내성의 최빈 기전이며 **승인 약물이 0개** |
| 도킹 구조 | PDB 6LUD 2.05 Å (삼중변이) · 6JXT (야생형 카운터스크린) |

## 폴더 구조

```
experiment/   계산 결과물 (보고서의 모든 수치가 여기서 나온다)
skill/        보고서 작성 지침 (Solar Pro 4 가 읽는다)
report/       최종 보고서 final.docx
```

### experiment/ 바로 아래 파일 — 보고서가 참조하는 정식 입구

| 파일 | 내용 |
|---|---|
| `counts.csv` | 8단계 입력·통과·제외 수 |
| `audit.csv.gz` | 2,897,819행 ID별 판정 기록 (SMILES·scaffold 포함) |
| `solubility.csv` | ID별 예측 logS와 판정 |
| `docking.csv` | ID별 affinity · CNN pose score |
| `model_cards.csv` | 모델별 입력·출력·판정 기준 |
| `report_facts.json` | 근거 URL과 핵심 수치 |
| `figures/` | 그림 12종 + `figures_index.csv` |

단계별 원본은 `00_target/` ~ `10_unified/` 에 있고, 코드는 `code/` 에 있다.

## 선별 파이프라인

| 단계 | 내용 | 통과 수 | 사용 모델 |
|---|---|---|---|
| 1 | ChEMBL 37 전체 | 2,897,819 | — |
| 2 | Lipinski Ro5 위반 ≤ 1 | 2,501,910 | RDKit 기술자 |
| 3 | Bemis-Murcko 골격 대표 (≤3) | 1,160,395 | RDKit 골격 분해 |
| 4 | 용해도 logS ≥ −4 | 398,110 | **ESOL MLP (32,16)** |
| 5 | EGFR 삼중변이 활성 상위 | 20,000 | **XGBoost 전이학습 (GPU)** |
| 6 | ADMET 게이트 | 10,206 | **ADMET-AI (41 엔드포인트)** |
| 7 | GNINA 도킹 (6LUD + 6JXT) | 986 | **GNINA CNN (GPU)** |
| 8 | 컨센서스 + 골격 다양성 | **10** | — |

보조 실험으로 **REINVENT 4** 세 전략(mol2mol / LibInvent / de novo)으로
ChEMBL 바깥 화학공간을 탐색했다 (`experiment/05_generative/`).

### 설계상 짚은 점

- **ADMET 임계값을 참조 약물로 보정했다.** 승인·임상 EGFR 저해제 12종이
  hERG ≥ 0.74, DILI ≥ 0.89 로 나와 통상 기준(0.70)을 쓰면 12종 전부 탈락한다.
  두 엔드포인트는 게이트에서 빼고 값만 기록했다.
- **전이학습으로 데이터 부족을 보완했다.** 삼중변이 512개만으로는 부족해
  관련 변이 3,263개로 사전학습했다 (Spearman ρ 0.719 → 0.768).
- **계산 자원을 단계별로 배분했다.** 가장 비싼 도킹을 맨 마지막 1,000개에만 썼다.
  ADMET-AI 는 모델이 작아 GPU 가 CPU 보다 15배 느려 CPU 로 돌렸다.

## 재현

### 환경

| 환경 | 용도 | 비고 |
|---|---|---|
| `.venv` | 필터링·활성 예측·도킹·그림·보고서 | `requirements.txt` |
| `.venv-admet` | ADMET-AI | chemprop 버전 충돌로 분리 |
| `.venv-reinvent` | REINVENT 4 | torch 버전이 달라 분리 |
| Docker | GNINA | `docker pull gnina/gnina` |

### 실행 순서

```powershell
# 입력: 저장소 바깥의 chembl_37_id_smiles.txt (또는 .zip)
python experiment\code\s11_ro5_scaffold.py --workers 6      # 단계 1~3
python experiment\code\s14_solubility.py --workers 6        # 단계 4
python experiment\code\s20_rank_subset.py --top 20000       # 단계 5
.venv-admet\Scripts\python.exe experiment\code\s21_admet_gate.py --n 20000   # 단계 6
python experiment\code\s22_dock_6lud.py --n 1000            # 단계 7
python experiment\code\s23_final_select.py --n 10           # 단계 8
python experiment\code\s17_report_bundle.py                 # 통합 파일 생성
python experiment\code\s09_figures.py                       # 그림
python experiment\code\s24_verify_skill.py                  # 검산 (종료 코드 0 이면 통과)
```

`audit.csv` 는 408 MB 라 저장소에는 `audit.csv.gz`(82 MB)만 들어 있다.
pandas 는 압축 파일을 그대로 읽으므로 풀 필요가 없다.

### 보고서 생성

`skill/screening-report/SKILL.md` 를 Solar Pro 4 에게 읽히면 `report/final.docx`
가 생성된다. 자세한 절차는 `HANDOVER.md` 에 있다.

문체나 분량을 고치고 싶으면 **보고서를 직접 수정하지 말고 SKILL.md 를 고친 뒤
다시 생성한다.**

## 한계

모든 수치는 예측값이며 실험 측정값이 아니다. 도킹 affinity 는 계산 점수이고
실험 결합력(Kd/Ki/IC50)이 아니다. 도킹한 986개는 앞 단계 통과분 10,206개의
9.7% 이며 나머지로 확장하지 않았다. 자세한 내용은 보고서 8절에 있다.
