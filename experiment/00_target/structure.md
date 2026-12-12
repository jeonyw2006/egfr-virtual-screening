# 2단계 — EGFR 구조 확인: RCSB PDB 1M17

조회일 2026-12-13. 모든 값은 RCSB Data API와 좌표 파일을 **직접 조회·계산**해 얻었다.

| 출처 | 주소 |
|---|---|
| 구조 요약 | https://www.rcsb.org/structure/1M17 |
| Entry API | https://data.rcsb.org/rest/v1/core/entry/1M17 |
| Polymer entity API | https://data.rcsb.org/rest/v1/core/polymer_entity/1M17/1 |
| 리간드 AQ4 | https://www.rcsb.org/ligand/AQ4 |
| 좌표 파일 | https://files.rcsb.org/download/1M17.pdb |
| UniProt | https://www.uniprot.org/uniprotkb/P00533/entry |

---

## 1. 구조 기본 정보

| 항목 | 값 |
|---|---|
| **구조 ID** | **1M17** |
| 제목 | Epidermal Growth Factor Receptor tyrosine kinase domain with 4-anilinoquinazoline inhibitor erlotinib |
| 실험 방법 | X-RAY DIFFRACTION |
| 분해능 | **2.6 Å** |
| 최초 공개 | 2002-09-04 |
| 원논문 | Stamos et al., *J Biol Chem* — DOI [10.1074/jbc.M207135200](https://doi.org/10.1074/jbc.M207135200) |
| 폴리머 엔티티 | 1개 (chain A) |
| 비폴리머 엔티티 | AQ4 1분자, HOH 20분자 |

## 2. 사람 EGFR 여부 — 확인됨

| 항목 | 값 | 판정 |
|---|---|---|
| `rcsb_polymer_entity.pdbx_description` | epidermal growth factor receptor | EGFR 맞음 |
| `ncbi_scientific_name` | **Homo sapiens** | 사람 맞음 |
| `ncbi_taxonomy_id` | **9606** | 사람 맞음 |
| UniProt 참조 | **P00533** (EGFR_HUMAN) | 1단계 표적과 동일 |
| 모델링된 잔기 | chain A, **672–995** (레거시 번호), 312 잔기 | 키나아제 도메인 |

## 3. 변이 여부 — **wild type**

| 항목 | 값 |
|---|---|
| `rcsb_polymer_entity.pdbx_mutation` | **비어 있음 (null)** |
| 해석 | 점돌연변이가 등재되어 있지 않다 = **야생형(wild type)** |

구조 내에 T790M, C797S, L858R 중 **어느 것도 존재하지 않는다.**
해당 위치는 모두 야생형 잔기(Thr, Cys, Leu)로 관측된다 (5절 표 참조).

## 4. 결합 리간드 — AQ4 = erlotinib

| 항목 | 값 |
|---|---|
| **리간드 ID** | **AQ4** |
| 화학명 | [6,7-BIS(2-METHOXY-ETHOXY)QUINAZOLINE-4-YL]-(3-ETHYNYLPHENYL)AMINE |
| 분자식 | C22 H23 N3 O4 |
| 분자량 | 393.436 Da |
| SMILES | `COCCOc1cc2c(cc1OCCOC)ncnc2Nc3cccc(c3)C#C` |
| 위치 | chain A, residue 999 |
| 원자 수 | 29 (수소 제외) |

AQ4는 **erlotinib 유리염기**다. 임상에서 쓰이는 erlotinib hydrochloride(Tarceva)의
염을 제거한 형태로, 골격(4-anilinoquinazoline + 3-ethynylaniline + 2개의
2-methoxyethoxy 측쇄)이 완전히 일치한다.

NCI Drug Dictionary의 작용 기전 서술과 대조:
> "Competing with adenosine triphosphate, erlotinib reversibly binds to the
> intracellular catalytic domain of EGFR tyrosine kinase..."
> — https://www.cancer.gov/publications/dictionaries/cancer-drug/def/erlotinib-hydrochloride

이 구조는 **ATP 경쟁적·가역적 결합**이라는 서술을 좌표 수준에서 뒷받침한다.
공유결합 원자쌍이 없고, 리간드가 ATP 포켓을 점유한다.

## 5. 결합 좌표 (포켓 기준)

### 리간드 기하중심 — 도킹 박스 중심으로 사용 가능

```
center_x = 22.014
center_y =  0.253
center_z = 52.794
```

(AQ4 29개 원자 전체의 산술 평균, 1M17.pdb 좌표계)

| 항목 | x | y | z |
|---|---|---|---|
| 최소 | 13.84 | −2.04 | 48.54 |
| 최대 | 29.55 | 2.64 | 55.64 |
| 길이 | 15.71 | 4.68 | 7.10 |

리간드 자체의 최대 변이 15.7 Å에 측쇄 유연성과 용매 노출부를 더해
**박스 크기 22 × 22 × 22 Å** 를 권장한다.

### 포켓 구성 잔기 (리간드 4.5 Å 이내, 17개)

| 1M17 번호 | 잔기 | 최단거리 (Å) |
|---|---|---|
| 694 | LEU | 3.27 |
| 702 | VAL | 4.19 |
| 719 | ALA | 3.31 |
| 721 | LYS | 3.70 |
| 738 | GLU | 3.81 |
| 764 | LEU | 3.43 |
| 765 | ILE | 4.45 |
| **766** | **THR** | **3.41** |
| 767 | GLN | 3.15 |
| 768 | LEU | 3.50 |
| **769** | **MET** | **2.70** |
| 770 | PRO | 3.11 |
| 771 | PHE | 3.45 |
| 772 | GLY | 3.24 |
| 820 | LEU | 3.45 |
| 830 | THR | 3.65 |
| 831 | ASP | 3.11 |

최단 접촉은 **MET 769의 2.70 Å** 로, 힌지 영역 수소결합에 해당한다.

### ⚠ 번호 체계 주의 — 1M17은 현재 표기보다 24 작다

1M17은 신호펩타이드 24잔기를 제외한 성숙 단백질 번호를 쓴다. 현재 문헌과
UniProt P00533에서 쓰는 번호로 변환하려면 **+24** 해야 한다.
아래 11개 위치에서 잔기 이름까지 모두 일치함을 확인했다.

| UniProt(현재) | 1M17(레거시) | 잔기 | 리간드까지 최단거리 | 역할 |
|---|---|---|---|---|
| L718 | 694 | LEU | 3.27 Å | P-loop 소수성 바닥 |
| K745 | 721 | LYS | 3.70 Å | β3 Lys, 촉매 염다리 |
| E762 | 738 | GLU | 3.81 Å | αC-helix |
| **T790** | **766** | **THR** | **3.41 Å** | **gatekeeper — 야생형 Thr** |
| Q791 | 767 | GLN | 3.15 Å | 힌지 |
| **M793** | **769** | **MET** | **2.70 Å** | **힌지 수소결합 앵커** |
| G796 | 772 | GLY | 3.24 Å | 힌지 끝 |
| **C797** | **773** | **CYS** | **4.73 Å** | **공유 앵커 — 야생형 Cys** |
| D855 | 831 | ASP | 3.11 Å | DFG 모티프 |
| F856 | 832 | PHE | 5.98 Å | DFG 모티프 |
| **L858** | **834** | **LEU** | **10.12 Å** | **activation loop — 야생형 Leu** |

읽는 법: T790M을 다루려면 1M17에서는 **766번 잔기**를 봐야 한다.
C797S는 **773번**, L858R은 **834번**이다.

### 좌표 재현 방법

```bash
wget https://files.rcsb.org/download/1M17.pdb
grep "^HETATM" 1M17.pdb | grep "AQ4" | \
  awk '{x+=substr($0,31,8); y+=substr($0,39,8); z+=substr($0,47,8); n++} \
       END {printf "center: %.3f %.3f %.3f  (n=%d)\n", x/n, y/n, z/n, n}'
# center: 22.014 0.253 52.794  (n=29)
```

---

## 6. 이 구조의 한계

### 6.1 1M17은 wild type이다

`pdbx_mutation`이 비어 있고, 790·797·858번 위치가 모두 야생형 잔기
(Thr·Cys·Leu)로 관측된다. 따라서 이 구조는 **내성 변이를 전혀 담고 있지 않다.**

### 6.2 이 구조만으로는 변이 특이적 작용을 답할 수 없다

| 질문 | 1M17로 답할 수 있나 | 이유 |
|---|---|---|
| erlotinib이 ATP 포켓에 어떻게 앉는가 | **가능** | 공결정 구조가 직접 보여준다 |
| 힌지 수소결합이 어디서 일어나는가 | **가능** | M793(769) 2.70 Å 접촉 |
| T790M이 왜 내성을 유발하는가 | **불가능** | Met790 곁사슬이 구조에 없다 |
| C797S가 왜 osimertinib을 무력화하는가 | **불가능** | Ser797도, 공유결합 리간드도 없다 |
| L858R이 왜 활성을 높이는가 | **불가능** | Arg858도 없고, A-loop는 리간드에서 10 Å 밖이다 |
| 4세대 저해제의 선택성 근거 | **불가능** | 변이 포켓의 형태 변화를 담지 못한다 |

구체적으로:
- **T790M**은 입체 충돌만이 아니라 **ATP 친화도 상승**으로 작용하므로, 야생형 Thr
  구조에서는 그 효과를 재현할 수 없다.
- **C797S**는 Cys의 티올이 Ser의 알코올로 바뀌어 Michael 부가가 불가능해지는 변화다.
  1M17에는 Cys797(773)이 야생형으로 존재하고 결합 리간드도 비공유 가역 저해제라
  공유결합 상실이라는 현상 자체가 나타나지 않는다.
- **L858R**은 activation loop의 형태 평형을 바꾸는데, 이 자리는 리간드에서 10.12 Å
  떨어져 있어 리간드 결합부 좌표만으로는 영향을 판단할 수 없다.

### 6.3 추가 한계

| 항목 | 내용 |
|---|---|
| 분해능 | 2.6 Å로 중간 수준. 물 분자 매개 수소결합이나 곁사슬 회전이성질체의 정밀 판정에는 부족하다 |
| 번호 체계 | 레거시 번호(−24). 변이 번호를 그대로 적용하면 **엉뚱한 잔기를 보게 된다** |
| 리간드 세대 | erlotinib은 1세대 가역 저해제다. 2·3세대의 공유결합이나 4세대의 알로스테릭 결합 양식은 이 구조에 없다 |
| 용매·이온 | HOH 20분자만 모델링되어 포켓 수화 구조 해석에는 한계가 있다 |

### 6.4 그래서 다음 단계로 무엇이 필요한가

1M17은 **야생형 기준점·대조군**으로만 쓰고, 변이 특이적 질문에는 변이가 실제로
들어 있는 구조를 써야 한다.

| 목적 | 필요한 구조 | 비고 |
|---|---|---|
| 삼중변이 표적 도킹 | **6LUD** (2.05 Å, L858R/T790M/C797S + osimertinib) | 1단계에서 선정 |
| T790M 단독 효과 | 2JIU / 2JIV / 6JX0 | Met790 곁사슬 관측 |
| C797S의 공유결합 상실 | 6LUD, 6JRX, 7ZYN | 비공유 복합체로 직접 시각화 |
| 야생형 선택성 대조 | **6JXT** (2.31 Å, WT + osimertinib) | 1M17보다 고분해능·동일 리간드 계열 |
| 알로스테릭 포켓 | 7JXQ (1.83 Å, αC-out) | ATP 포켓과 상보적 |

**결론**: 1M17은 "erlotinib이 사람 EGFR 야생형 ATP 포켓에 가역적으로 결합한다"는
사실을 좌표로 확정해 주지만, 본 과제의 표적인 L858R/T790M/C797S 삼중변이에 대한
작용은 이 구조만으로 답할 수 없다. 변이 특이적 스크리닝에는 6LUD를 쓰고,
1M17은 야생형 참조 및 번호 체계 교차검증용으로 사용한다.
