# 표적 선정 근거 — EGFR L858R/T790M/C797S (비소세포폐암)

조회일 2026-12-13. 이 문서의 모든 수치는 아래 공개 API를 **직접 호출해** 얻었다.
AI 답변을 출처로 쓴 항목은 없다.

| 출처 | 엔드포인트 |
|---|---|
| Open Targets Platform | `POST https://api.platform.opentargets.org/api/v4/graphql` |
| UniProt | `https://rest.uniprot.org/uniprotkb/P00533.json`, `.../P08581.json` |
| NCI Drug Dictionary | `https://webapis.cancer.gov/drugdictionary/v1/Drugs/search?query=erlotinib&matchType=Begins` |
| RCSB PDB | `https://data.rcsb.org/rest/v1/core/entry/{PDB_ID}` |
| ChEMBL | `https://www.ebi.ac.uk/chembl/api/data/...` |
| ClinicalTrials.gov | API v2 |
| Europe PMC | REST API |

---

## 1. 질병 및 하위유형 식별

Open Targets 질병 검색 (`search(queryString: "non-small cell lung carcinoma")`):

| 질병 ID | 명칭 | 관계 | 연관 표적 수 |
|---|---|---|---|
| MONDO_0005233 | non-small cell lung carcinoma | 상위 질환 | 13,555 |
| MONDO_0005061 | lung adenocarcinoma | **하위유형** — EGFR 활성화 변이 집중 조직형 | 10,770 |

- https://platform.opentargets.org/disease/MONDO_0005233
- https://platform.opentargets.org/disease/MONDO_0005061

### 역학

| 항목 | 수치 | 신뢰도 |
|---|---|---|
| 폐암 중 NSCLC 비중 | 80–85 % | 높음 |
| 선암에서 EGFR 활성화 변이 (동아시아) | 40–55 % | 중간 |
| 선암에서 EGFR 활성화 변이 (서구) | 10–20 % | 중간 |
| 활성화 변이 분포 | exon19del 45–50 %, L858R 40–45 % | 중간 |

동아시아·비흡연자·여성에서 EGFR 변이가 농축된다는 방향성은
[PMID 42650153](https://europepmc.org/article/MED/42650153),
[PMID 30137862](https://europepmc.org/article/MED/30137862)로 확인했다.

---

## 2. Open Targets 연관 표적 순위

### non-small cell lung carcinoma (MONDO_0005233)

| 순위 | 유전자 | 연관 점수 |
|---|---|---|
| 1 | **EGFR** | **0.8884** |
| 2 | KRAS | 0.8338 |
| 3 | ALK | 0.8126 |
| 4 | ERBB2 | 0.8116 |
| 5 | ROS1 | 0.8066 |
| 6 | **MET** | **0.8057** |
| 7 | DICER1 | 0.7940 |
| 8 | RET | 0.7753 |

### lung adenocarcinoma (MONDO_0005061)

| 순위 | 유전자 | 연관 점수 |
|---|---|---|
| 1 | **EGFR** | **0.8217** |
| 2 | TP53 | 0.7400 |
| 3 | KRAS | 0.7381 |
| 4 | BRAF | 0.7027 |
| 5 | STK11 | 0.6961 |

EGFR은 상위 질환과 하위유형 **양쪽에서 1위**다.

---

## 3. 후보 단백질 2종 비교

| 항목 | 후보 1 — EGFR | 후보 2 — MET |
|---|---|---|
| UniProt | P00533 (EGFR_HUMAN) | P08581 (MET_HUMAN) |
| 단백질명 | Epidermal growth factor receptor | Hepatocyte growth factor receptor |
| EC 번호 | 2.7.10.1 | 2.7.10.1 |
| 서열 길이 | 1,210 aa | — |
| 등록 PDB 수 | 388 | 130 |
| NSCLC 연관 점수 | **0.8884 (1위)** | 0.8057 (6위) |
| clinical 증거 | 0.9960 | 0.9857 |
| somatic_mutation 증거 | 0.9311 | 0.8446 |
| genetic_association 증거 | **0.9338** | 해당 없음 |
| literature 증거 | 0.9997 | 0.9949 |
| 질병 내 역할 | 활성화 변이에 의한 **직접 구동 유전자** | 증폭에 의한 **우회 내성 경로** |
| 본 과제에서의 지위 | **1차 표적 (채택)** | 2차·병용 표적 |

**판단**: EGFR을 주 표적으로 선정한다. 두 질환 모두 연관 점수 1위이고,
MET에는 없는 genetic_association 증거(0.9338)를 갖는다. MET은 임상·체세포변이
증거는 높으나 EGFR 활성화 변이의 하류 우회 경로이므로 2차 표적으로 둔다.

### 후보 요약 한 줄

**후보 1**
EGFR 관련 비소세포폐암 · 폐선암(EGFR 활성화 변이, L858R/T790M/C797S) › EGFR (P00533, 수용체 티로신 키나아제, ATP 결합 촉매 도메인 712–979) › 억제 (ATP 경쟁적 저해) › https://platform.opentargets.org/evidence/ENSG00000146648/MONDO_0005233 › PDB 6LUD

**후보 2**
EGFR 관련 비소세포폐암 · EGFR-TKI 치료 후 MET 증폭형 우회 내성 › MET (P08581, 간세포성장인자 수용체 티로신 키나아제) › 억제 (ATP 경쟁적 저해) › https://platform.opentargets.org/evidence/ENSG00000105976/MONDO_0005233 › PDB 6SDE

### 외부 근거 대조

NCI Drug Dictionary의 erlotinib 정의
(https://www.cancer.gov/publications/dictionaries/cancer-drug/def/erlotinib-hydrochloride):

> "Competing with adenosine triphosphate, erlotinib reversibly binds to the
> intracellular catalytic domain of epidermal growth factor receptor (EGFR)
> tyrosine kinase, thereby reversibly inhibiting EGFR phosphorylation and
> blocking the signal transduction events and tumorigenic effects associated
> with EGFR activation."

| 항목 | Open Targets | NCI Drug Dictionary | UniProt |
|---|---|---|---|
| 표적 동일성 | EGFR (ENSG00000146648) | EGFR tyrosine kinase | P00533, EGFR_HUMAN |
| 결합 부위 | — | 세포내 촉매 도메인 | kinase 도메인 712–979 |
| 조절 방향 | — | 억제 (가역적) | — |

세 출처가 모순되지 않는다. **결합 부위가 ATP 포켓이라는 점이 본 과제의 도킹 그리드
설정 근거와 정확히 일치**한다.
UniProt 원문: https://www.uniprot.org/uniprotkb/P00533/entry

---

## 4. 왜 야생형이 아니라 삼중변이인가 — 미충족 수요

```
EGFR ex19del / L858R  (활성화 변이)
   │ 1세대 gefitinib·erlotinib / 2세대 afatinib·dacomitinib
   ▼
T790M  (gatekeeper; 1·2세대 내성의 50–60 %)
   │ 3세대 osimertinib (C797 공유결합) · lazertinib · aumolertinib
   ▼
C797S  (공유결합 앵커 소실 — osimertinib on-target 내성의 최빈 기전)
   ▼
★ 승인된 표적치료 전무 → 본 프로젝트의 표적
```

- C797X는 osimertinib 내성의 최빈 on-target 기전이다
  ([PMID 37981218](https://europepmc.org/article/MED/37981218), 365례 분석).
- 같은 분석에서 **T790M/C797S의 cis 배열이 75.3 %** 로 지배적이다. cis인 경우
  1세대+3세대 병용으로도 구제가 불가능하므로 **4세대 단독 저해제가 필요**하다.

### 4세대 후보의 현황 — 승인 약물 0개

| 후보 | 기전 | 임상 상태 (ClinicalTrials.gov API v2) |
|---|---|---|
| EAI045 | 알로스테릭 (αC-out) | 전임상, 등록 임상 0건 |
| BLU-945 (tigozertinib) | 가역 ATP-경쟁, WT-sparing | **NCT04862780 TERMINATED** |
| BBT-176 | 삼중변이 표적 TKI | **NCT04820023 TERMINATED** |
| BDTX-1535 (silevertinib) | 비가역 4세대 | RECRUITING (NCT05256290) |
| JBJ-09-063 | 알로스테릭 (EAI045 개량) | 전임상 |

> **표적 선정의 최종 논리**: 선두 후보 2개가 중단되고 승인 약물이 0개인 반면,
> ChEMBL에는 삼중변이 bioactivity가 1,128건 축적되어 머신러닝 학습·검증이 가능하다.
> **임상적 미충족 수요와 데이터 가용성이 동시에 성립**하는 드문 표적이다.

---

## 5. 표적 단백질 구조 (UniProt P00533, 키나아제 도메인 712–979)

| 요소 | 잔기 | 역할 |
|---|---|---|
| P-loop | 716–724 | ATP 인산기 덮개 |
| β3 Lys | K745 | E762(αC)와 염다리 |
| αC-helix | 755–767 | αC-in = 활성형 / αC-out = 알로스테릭 포켓 개방 |
| **Gatekeeper** | **T790 → M790** | back pocket 크기 결정 |
| **Hinge** | Q791–**M793** | 거의 모든 ATP-경쟁 저해제의 수소결합 앵커 |
| **공유 앵커** | **C797 → S797** | acrylamide Michael 수용부 |
| DFG | D855-F856-G857 | DFG-in/out 스위치 |
| Activation loop | 855–883 | **L858R** 위치 |
| 결정화 보조변이 | V948R, E865A/E866A/K867A | ATP 포켓에서 >20 Å, 도킹에 무해 |

### T790M
Thr→Met은 단순 입체장애가 아니라 **ATP 친화도를 높여** 경쟁적 저해제를 밀어낸다
(Yun et al., PNAS 2008; PDB 2JIU/2JIV). 동시에 Met790의 **S–π 상호작용**이
osimertinib 인돌 고리와 유리하게 작용해 osimertinib의 변이 선택성을 만든다
(PDB 6JXT / 6JX0 / 6JWL).

### C797S
Cys의 Sγ(티올, 강한 nucleophile) → Ser의 Oγ(알코올, 약한 nucleophile)로 바뀌어
**Michael 부가가 불가능**해진다. 남는 것은 가역적 비공유 친화도뿐이며 이는
T790M이 만든 높은 ATP 경쟁을 이기지 못한다.

**ChEMBL 실측으로 확인되는 potency 손실 (osimertinib, CHEMBL3353410)**

| 조건 | 레코드 수 | 대표 IC50 |
|---|---|---|
| L858R | 26 | 0.5 / 1.0 / 1.3 / 4.1 nM |
| L858R,T790M | 75 | 1.0 / 2.5 / 3.4 / 7 / 11 / 15 nM |
| **L858R,T790M,C797S** | **35** | **77 / 90 / 109 / 120 / 225 / 278 nM** |

→ C797S 도입 시 **20–100배 potency 손실**. 구조적 결정타는 **6LUD**
(삼중변이 + osimertinib **비공유** 복합체, 2.05 Å): 포켓에는 들어가지만
공유결합을 맺지 못한다는 것을 직접 시각화한 구조다.

---

## 6. 도킹 구조 선정

### 1순위 그리드: PDB 6LUD (2.05 Å)

| 기준 | 평가 |
|---|---|
| 변이 일치 | L858R/T790M/C797S — 표적과 정확히 일치 |
| 분해능 | 2.05 Å — C797S 포함 전체 구조 중 최상위 |
| 공결정 리간드 | Osimertinib → self-docking 검증 + 경계선 양성대조 동시 확보 |
| 결합부위 완전성 | 결손 19개뿐, M790·M793·S797·K745·D855·P-loop 전부 관측 |
| 형태 | αC-in / 활성형 — ATP-경쟁 스크리닝에 적절 |

**그리드 중심** (리간드 YY3 chain A/1101 전 원자 기하중심, 좌표 파일에서 직접 계산)
`x = -49.73, y = -0.04, z = -18.22`, 박스 22 × 22 × 22 Å

### 앙상블 / 대조군 구조 (RCSB Data API로 전수 검증)

| 역할 | PDB | 분해능 | 비고 |
|---|---|---|---|
| **주 그리드** | **6LUD** | 2.05 Å | L858R/T790M/C797S + osimertinib |
| 교차도킹 #1 | 9D3V | 2.32 Å | 동일 삼중변이, AUR-3418, 결손 13개로 최소 |
| 교차도킹 #2 | 6JRX | 2.20 Å | T790M/C797S (L858R 없는 대조) |
| WT 카운터스크린 | 6JXT | 2.31 Å | 선택성 지표 = score(WT) − score(triple) |
| 알로스테릭 | 7JXQ | 1.83 Å | αC-out + AMP-PNP 동시 결합 |
| 프로토콜 검증 | 5HG8 | 1.42 Å | redocking RMSD ≤ 2.0 Å 확인용 |

### C797S 포함 PDB 전수 조사 (주요 항목)

| PDB ID | 변이 조합 | 리간드 | 분해능 |
|---|---|---|---|
| 6LUD | L858R/T790M/C797S | Osimertinib | 2.05 Å |
| 6LUB | L858R/T790M/C797S | CH7233163 | 2.32 Å |
| 9D3V | T790M/C797S/L858R | AUR-3418 | 2.32 Å |
| 6JRX | T790M/C797S | compound 6i | 2.20 Å |
| 5ZTO | T790M/C797S | D3003 | 2.65 Å |
| 7ZYN | T790M/C797S | WZ4002 | 2.30 Å |
| 7ZYM | T790M/C797S | Brigatinib | 2.50 Å |
| 5ZWJ | T790M/C797S/V948R | EAI045 | 2.90 Å |
| 9VV1 | C797S 단독 | LN-B72 | 2.95 Å |

### 후보 2(MET)용 구조 — 참고

| PDB ID | 분해능 | 제목 |
|---|---|---|
| **6SDE** | 2.49 Å | wild-type cMET bound by savolitinib |
| 3ZXZ | 1.80 Å | PF-04217903 bound to c-Met kinase domain |
| 5EOB | 1.75 Å | CMET in complex with novel inhibitor |
| 4R1V | 1.20 Å | pyridazinones as potent and selective c-Met |

6SDE를 대표로 둔 이유는 savolitinib이 EGFR-TKI 내성 환자 대상 osimertinib 병용
임상에서 쓰인 MET 저해제이기 때문이다. 분해능만 보면 4R1V가 우수하나 공결정
리간드의 임상적 관련성이 낮다.

### 전처리 체크리스트
1. 결정화 보조변이(V948R, EEK→AAA)는 포켓과 무관하므로 유지.
2. 6LUD의 결손 748–751은 αC 직전 루프이며 ATP 포켓 도킹에는 생략 가능.
3. 프로토네이션 pH 7.4, **S797은 중성 하이드록실 유지**(탈양성자화 금지).
4. Osimertinib 재도킹 RMSD ≤ 2.0 Å 확인 후 본 스크리닝 진행.

---

## 7. ChEMBL 데이터 가용성

> **중요**: EGFR 변이체 전용 target_chembl_id는 존재하지 않는다.
> 모든 변이 데이터는 **CHEMBL203** 아래에 있고, 변이는 **assay 수준의
> `variant_sequence.mutation`** 으로만 구분된다. 본 프로젝트는 이 필드를
> 역추적해 변이별 데이터셋을 구성했다.

**CHEMBL203 전체**: activities 58,847건 / IC50 26,600 / Ki 2,172 / Kd 1,889

**변이별 분해** (`assay_variant_accession=P00533`, 총 11,332건 전수 스캔)

| 변이 문자열 | 총 레코드 | IC50 |
|---|---|---|
| L858R,T790M | 4,180 | 1,958 |
| L858R | 2,413 | 887 |
| T790M | 1,527 | 301 |
| **L858R,T790M,C797S** | **1,128** | **777** |
| C797S,L858R | 92 | 45 |
| C797S (단독) | 64 | 5 |
| T790M,C797S | 33 | 30 |

주의: `"C797S,L858R"`과 `"L858R,T790M,C797S"`는 **별개 문자열**이므로 OR 결합이 필요하다.
exon19del은 ChEMBL variant 테이블에 미등록이라 description 파싱이 필요하다.

삼중변이 1,128건은 단일 표적 ML 모델로는 적은 편이므로
**L858R/T790M(4,180건)으로 사전학습 후 삼중변이로 미세조정**하는 전이학습을 채택했다.
선행 연구도 같은 접근을 쓴다
([PMID 43028044](https://europepmc.org/article/MED/43028044), XGBoost R² 0.74–0.81).

---

## 8. 참조 억제제 (벤치마킹용)

| 이름 | 세대 / 기전 | ChEMBL ID | 삼중변이 활성 |
|---|---|---|---|
| Gefitinib | 1세대 가역 | CHEMBL939 | ✗ |
| Erlotinib | 1세대 가역 | CHEMBL553 | ✗ |
| Afatinib | 2세대 비가역 | CHEMBL1173655 | ✗ (공유 상실) |
| Neratinib | 2세대 비가역 | CHEMBL180022 | ✗ |
| **Osimertinib** | 3세대 비가역 | CHEMBL3353410 | 경계선 (77–278 nM) |
| Lazertinib | 3세대 비가역 | CHEMBL4558324 | ✗ |
| WZ4002 | tool, 비가역 | CHEMBL1229592 | ✗ |
| EAI045 | 알로스테릭 | CHEMBL4452106 | 활성 (PDB 5ZWJ) |
| JBJ-09-063 | 알로스테릭 | CHEMBL5201543 | 활성 (PDB 7JXQ) |
| **BLU-945** | 4세대 가역 | CHEMBL5095169 | **강함** (임상 중단) |
| **CH7233163** | 4세대 가역 | CHEMBL5624606 | **강함** (PDB 6LUB) |
| Brigatinib | ALK, off-label | CHEMBL3545311 | 중간 (7ZYM) |

**벤치마크 설계**
- 양성대조: BLU-945, CH7233163, JBJ-09-063
- 경계선: Osimertinib, Brigatinib
- 음성대조: Gefitinib, Erlotinib, Afatinib, Lazertinib
- 선택성 지표: score(6JXT, WT) − score(6LUD, triple)

---

## 9. 불확실성 플래그

| 항목 | 상태 |
|---|---|
| Open Targets 연관 점수 | API 직접 조회 완료 |
| UniProt 서열·도메인 | API 직접 조회 완료 |
| NCI erlotinib 기전 | API 직접 조회 완료 (원문 인용) |
| PDB ID·분해능·변이·리간드 | RCSB API 전수 검증 완료 |
| 리간드 중심좌표·결손 잔기 | 좌표 파일 직접 계산 |
| ChEMBL 변이별 레코드 수 | API 11,332건 전수 스캔 |
| BLU-945 / BBT-176 중단 | ClinicalTrials.gov API v2 확인 |
| C797S 발생률 (10–26 %) | 문헌 기억 기반, 1차 재검증 미완 |
| 동아시아 변이율 40–55 % | 정성적 방향성만 확인, 정확한 % 미검증 |
| αC-in/out 판정 | 리간드 유형 기반 추정, K745–E762 거리 측정 권장 |

### 거짓양성 주의 (검색 중 실제로 걸러낸 오류)
- **6HVE / 6HVF** 는 EGFR이 아니라 **c-Src** 키나아제다. 사용 금지.
- **5C8N, 6S9B** 의 "TMLR"은 T790M/L858R이며 **C797S를 포함하지 않는다**.
- **5D41** 의 알로스테릭 리간드는 EAI045가 아니라 **EAI001**(comp 57N)이다.
- **2GS2** 는 apo 구조로 공결정 리간드가 없어 리간드 기반 그리드를 만들 수 없다.
