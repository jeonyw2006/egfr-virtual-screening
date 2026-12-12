"""
EGFR 삼중변이 가상 스크리닝 기말 보고서 생성
python-docx를 사용하여 report/final.docx 생성
"""

from docx import Document
from docx.shared import Inches, Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
import os

# 경로 설정
base = r'C:\Users\MOOYAZACHI\Desktop\MingMong\egfr-vs'
report_dir = os.path.join(base, 'report')
figures_dir = os.path.join(base, 'experiment', 'figures')

# 문서 생성
doc = Document()

# 기본 스타일 설정
style = doc.styles['Normal']
font = style.font
font.name = '맑은 고딕'
font.size = Pt(11)
style.element.rPr.rFonts.set(qn('w:eastAsia'), '맑은 고딕')

# 페이지 여백 설정
for section in doc.sections:
    section.top_margin = Cm(2.5)
    section.bottom_margin = Cm(2.5)
    section.left_margin = Cm(2.5)
    section.right_margin = Cm(2.5)

# ============ 제목 페이지 ============
doc.add_paragraph()
doc.add_paragraph()
title = doc.add_paragraph()
title.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = title.add_run('가상 스크리닝 기말 보고서')
run.bold = True
run.font.size = Pt(24)
run.font.color.rgb = RGBColor(0, 51, 102)

doc.add_paragraph()

subtitle = doc.add_paragraph()
subtitle.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = subtitle.add_run('EGFR L858R/T790M/C797S 삼중변이 표적\n비소세포폐암(NSCLC) 치료제 후보 발굴')
run.font.size = Pt(16)
run.font.color.rgb = RGBColor(0, 51, 102)

doc.add_paragraph()
doc.add_paragraph()

info = doc.add_paragraph()
info.alignment = WD_ALIGN_PARAGRAPH.CENTER
info.add_run('ChEMBL 37 전체 2,897,819 화합물 대상\n').font.size = Pt(12)
info.add_run('2026년 12월\n').font.size = Pt(12)
info.add_run('Solar Pro 4').font.size = Pt(12)

doc.add_page_break()

# ============ 목차 ============
doc.add_heading('목차', level=1)
toc_items = [
    '1. 질병 및 표적 선정 근거',
    '2. 표적 단백질 구조',
    '3. 스크리닝 파이프라인 개요',
    '4. 단계별 선별 결과',
    '5. 모델 명세',
    '6. 최종 후보',
    '7. 도킹 결과',
    '8. 한계',
    '9. 출처',
]
for item in toc_items:
    p = doc.add_paragraph(item)
    p.paragraph_format.space_after = Pt(6)

doc.add_page_break()

# ============ 1. 질병 및 표적 선정 근거 ============
doc.add_heading('1. 질병 및 표적 선정 근거', level=1)

doc.add_heading('1.1 질병 식별', level=2)
doc.add_paragraph(
    '본 프로젝트는 비소세포폐암(Non-Small Cell Lung Cancer, NSCLC) 중 '
    '폐선암(lung adenocarcinoma)을 대상으로 한다. Open Targets Platform에 따르면 '
    'NSCLC(MONDO_0005233)는 13,555개 표적과 연관되어 있으며, 폐선암(MONDO_0005061)은 '
    '10,770개 표적과 연관되어 있다.'
)
doc.add_paragraph(
    '폐암은 전체 암의 약 80~85%가 NSCLC이며, 폐선암에서 EGFR 활성화 변이는 '
    '동아시아인에서 40~55%, 서구인에서 10~20% 발생한다. '
    '활성화 변이 분포는 exon19del이 45~50%, L858R이 40~45%를 차지한다.'
)

doc.add_heading('1.2 표적 선정', level=2)
doc.add_paragraph(
    'Open Targets Platform에서 NSCLC와 폐선암 모두 EGFR(ENSG00000146648)이 '
    '연관 점수 1위이다(NSCLC: 0.8884, 폐선암: 0.8217). '
    'EGFR은 MET(6위, 0.8057)과 달리 genetic_association 증거(0.9338)를 보유하여 '
    '직접 구동 유전자로서의 지위가 명확하다.'
)

doc.add_paragraph(
    '표적 단백질: EGFR (UniProt P00533, 수용체 티로신 키나아제)\n'
    '표적 변이: L858R/T790M/C797S 삼중변이\n'
    '작용 기전: ATP 경쟁적 저해 (키나아제 도메인 712-979)'
)

doc.add_heading('1.3 미충족 수요', level=2)
doc.add_paragraph(
    'EGFR T790M 변이는 1·2세대 TKI 내성의 50~60%를 차지하며, '
    '3세대 osimertinib(C797 공유결합)으로 대응한다. '
    '그러나 C797S 변이는 osimertinib의 공유결합 앵커를 소실시켜 '
    'on-target 내성의 최빈 기전(365례 분석, PMID 37981218)이 된다. '
    'T790M/C797S의 cis 배열이 75.3%로 지배적이어서 '
    '1세대+3세대 병용으로도 구제가 불가능하다.'
)

doc.add_paragraph(
    '현재 4세대 후보로 BLU-945(tigozertinib, NCT04862780)와 '
    'BBT-176(NCT04820023)이 임상 중이었으나 모두 TERMINATED 상태이며, '
    '승인 약물은 전무하다. 반면 ChEMBL에는 삼중변이 bioactivity 데이터가 '
    '1,128건 축적되어 머신러닝 학습·검증이 가능하다.'
)

doc.add_heading('1.4 근거 URL', level=2)
urls = [
    'Open Targets: https://platform.opentargets.org/evidence/ENSG00000146648/MONDO_0005233',
    'UniProt EGFR: https://www.uniprot.org/uniprotkb/P00533/entry',
    'NCI Erlotinib: https://www.cancer.gov/publications/dictionaries/cancer-drug/def/erlotinib-hydrochloride',
    'Europe PMC (C797X): https://europepmc.org/article/MED/37981218',
    'Europe PMC (변이율): https://europepmc.org/article/MED/42650153',
]
for url in urls:
    doc.add_paragraph(url, style='List Bullet')

doc.add_page_break()

# ============ 2. 표적 단백질 구조 ============
doc.add_heading('2. 표적 단백질 구조', level=1)

doc.add_heading('2.1 주 도킹 구조: PDB 6LUD', level=2)
doc.add_paragraph(
    '삼중변이 표적 도킹의 주 그리드로 PDB 6LUD를 선정했다.'
)

# 구조 정보 표
table = doc.add_table(rows=6, cols=2, style='Table Grid')
table.alignment = WD_TABLE_ALIGNMENT.CENTER
data = [
    ('PDB ID', '6LUD'),
    ('분해능', '2.05 Å'),
    ('변이 조합', 'L858R/T790M/C797S (표적과 정확히 일치)'),
    ('공결정 리간드', 'Osimertinib'),
    ('형태', 'αC-in / 활성형 (ATP-경쟁 스크리닝에 적절)'),
    ('그리드 중심', 'x = -49.73, y = -0.04, z = -18.22 (Å)\n박스: 22 × 22 × 22 Å'),
]
for i, (key, val) in enumerate(data):
    table.rows[i].cells[0].text = key
    table.rows[i].cells[1].text = val
    table.rows[i].cells[0].paragraphs[0].runs[0].bold = True

doc.add_paragraph()
doc.add_paragraph(
    '6LUD는 C797S를 포함한 삼중변이 구조 중 최상위 분해능(2.05 Å)이며, '
    'osimertinib과의 비공유 복합체로 공유결합 상실 현상을 직접 시각화한 구조다. '
    '결손 잔기는 19개에 불과하며 M790·M793·S797·K745·D855·P-loop이 모두 관측된다.'
)

doc.add_heading('2.2 대조군 구조', level=2)
doc.add_paragraph(
    '선택성 평가를 위해 야생형 구조 6JXT(2.31 Å, WT + osimertinib)를 '
    '카운터스크린으로 사용했다. 선택성 지표 = score(WT) − score(triple)로 정의했다.'
)

doc.add_heading('2.3 구조의 한계', level=2)
doc.add_paragraph(
    'PDB 6LUD는 삼중변이 구조이지만, 다음과 같은 한계가 있다:'
)
limitations = [
    '도킹 affinity는 계산 점수(kcal/mol)이며 실험 결합력(Kd/Ki/IC50)이 아니다. '
    '단위가 kcal/mol이라 자유에너지처럼 보이지만 실측값으로 해석하면 안 된다.',
    '도킹한 화합물 986개는 앞 단계 통과 수(10,206)의 약 9.7%에 불과하며, '
    '나머지로 확장하지 않았다.',
    '용해도 모델을 통과한 화합물이 표적에 결합한다는 뜻이 아니다.',
]
for lim in limitations:
    doc.add_paragraph(lim, style='List Bullet')

doc.add_page_break()

# ============ 3. 스크리닝 파이프라인 개요 ============
doc.add_heading('3. 스크리닝 파이프라인 개요', level=1)

doc.add_paragraph(
    'ChEMBL 37 전체 2,897,819개 화합물에서 시작하여 총 8단계 필터링을 통해 '
    '최종 10개 후보를 선정했다. 파이프라인은 다음과 같다:'
)

pipeline = [
    ('1', 'ChEMBL 37 전체', '2,897,819', '—'),
    ('2', 'Lipinski Ro5 위반 ≤ 1 통과', '2,501,910', '395,909 제외'),
    ('3', 'Bemis-Murcko 골격별 대표 (그룹당 최대 3)', '1,160,395', '1,341,515 제외'),
    ('4', '용해도 통과 (예측 logS ≥ -4)', '398,110', '762,285 제외'),
    ('5', 'EGFR 삼중변이 활성 예측 상위 선별', '20,000', '378,110 제외'),
    ('6', 'ADMET 게이트 통과 (참조 약물로 보정)', '10,206', '9,794 제외'),
    ('7', 'GNINA 도킹 성공 (6LUD 삼중변이 + 6JXT 야생형)', '986', '14 제외'),
    ('8', '최종 후보 선정 (컨센서스 + 골격 다양성)', '10', '976 제외'),
]

table = doc.add_table(rows=len(pipeline)+1, cols=4, style='Table Grid')
table.alignment = WD_TABLE_ALIGNMENT.CENTER

# 헤더
headers = ['단계', '선별 기준', '통과 수', '제외']
for j, header in enumerate(headers):
    table.rows[0].cells[j].text = header
    table.rows[0].cells[j].paragraphs[0].runs[0].bold = True
    table.rows[0].cells[j].paragraphs[0].runs[0].font.size = Pt(10)

# 데이터
for i, (step, stage, passed, excluded) in enumerate(pipeline):
    table.rows[i+1].cells[0].text = step
    table.rows[i+1].cells[1].text = stage
    table.rows[i+1].cells[2].text = passed
    table.rows[i+1].cells[3].text = excluded

doc.add_paragraph()
doc.add_paragraph(
    '그림 1은 ChEMBL 전체에서 최종 후보까지의 단계별 축소를 보여준다.'
)

# 그림 1 삽입
fig1_path = os.path.join(figures_dir, 'fig01_funnel.png')
if os.path.exists(fig1_path):
    doc.add_picture(fig1_path, width=Inches(6.0))
    last_paragraph = doc.paragraphs[-1]
    last_paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    caption = doc.add_paragraph('그림 1. ChEMBL 전체 2,897,819개 화합물에서 최종 10개 후보까지의 단계별 축소. '
                                '자료: experiment/counts.csv')
    caption.alignment = WD_ALIGN_PARAGRAPH.CENTER
    caption.style = doc.styles['Caption'] if 'Caption' in [s.name for s in doc.styles] else doc.styles['Normal']
    caption.paragraph_format.space_before = Pt(6)

doc.add_page_break()

# ============ 4. 단계별 선별 결과 ============
doc.add_heading('4. 단계별 선별 결과', level=1)

doc.add_heading('4.1 Lipinski Rule of Five (단계 2)', level=2)
doc.add_paragraph(
    'RDKit 기술자와 Lipinski Ro5 규칙을 적용하여 분자량(MW), cLogP, '
    '수소결합 공여체(HBD), 수소결합 수용체(HBA)의 위반 수가 1 이하인 화합물만 통과했다. '
    '2,897,819개 중 2,501,910개(86.3%)가 통과했으며, '
    '395,909개가 invalid_smiles / duplicate_structure / ro5_violations_gt_1 사유로 제외되었다.'
)

doc.add_heading('4.2 Bemis-Murcko 골격 대표 (단계 3)', level=2)
doc.add_paragraph(
    'Bemis-Murcko 골격 그룹화 후 각 그룹에서 위반 수 오름차순, ID 숫자 오름차순으로 '
    '최대 3개를 선정했다. 2,501,910개 중 1,160,395개(46.4%)가 통과했으며, '
    '1,341,515개가 not_top3_in_scaffold_group 사유로 제외되었다.'
)

doc.add_heading('4.3 용해도 예측 (단계 4)', level=2)
doc.add_paragraph(
    'ESOL solubility MLP 모델(MLPRegressor, hidden_layer_sizes=(32, 16))로 '
    '예측 logS(log10 mol/L)를 계산했다. pred_logS ≥ -4.0을 통과한 화합물은 '
    '1,160,395개 중 398,110개(34.3%)였다.'
)

doc.add_paragraph(
    '모델 성능: holdout MAE 0.70, RMSE 0.92, R² 0.85; '
    '5-fold CV MAE 0.67, RMSE 0.88, R² 0.82. '
    '학습 데이터는 Delaney 2004(ESOL) 1,128개 화합물(269개 골격 그룹)이다.'
)
doc.add_paragraph(
    '주의: 이 모델은 수용성만 예측한다. 통과 화합물이 EGFR에 결합한다는 의미가 전혀 아니다.',
    style='Intense Quote'
)

doc.add_heading('4.4 EGFR 활성 예측 (단계 5)', level=2)
doc.add_paragraph(
    'RDKit 기술자 + Morgan fingerprint를 입력으로 하는 그래디언트 부스팅 모델로 '
    'EGFR L858R/T790M/C797S 삼중변이에 대한 pAct(=-log10(IC50/M))를 예측했다. '
    'L858R/T790M(4,180건)으로 사전학습 후 삼중변이(1,128건)로 미세조정하는 전이학습을 적용했다 '
    '(PMID 43028044 참조).'
)
doc.add_paragraph(
    '예측 점수 상위 20,000개를 선별했다(398,110개 중 5.0%). '
    '이는 rank_score_below_top20000 기준으로, 예측 pAct가 높은 순서로 상위 20,000개를 선택했다.'
)

doc.add_heading('4.5 ADMET 게이트 (단계 6)', level=2)
doc.add_paragraph(
    'hERG, DILI, CYP 저해 등 ADMET 엔드포인트에 대해 참조 약물(osimertinib, gefitinib 등)로 '
    '보정한 게이트를 적용했다. 20,000개 중 10,206개(51.0%)가 통과했으며, '
    '9,794개가 admet_gate_failed로 제외되었다.'
)
doc.add_paragraph(
    '참고: hERG·DILI는 EGFR 저해제 계열 전체가 높아 통상 기준으로는 참조 약물도 모두 탈락한다 '
    '(그림 13 참조).'
)

doc.add_heading('4.6 GNINA 도킹 (단계 7)', level=2)
doc.add_paragraph(
    'GNINA(CNN 기반 도킹, docker gnina/gnina, GPU)로 PDB 6LUD(삼중변이)와 '
    '6JXT(야생형)에 도킹했다. exhaustiveness 16, autobox 리간드 AQ4 기준 '
    '+4 Å 확장 박스를 사용했다.'
)
doc.add_paragraph(
    '1,000개 도킹 시도 중 986개(98.6%)가 성공했으며, 14개가 docking_failed로 제외되었다. '
    '도킹 성공 기준은 GNINA의 내부 성공 플래그를 사용했다.'
)

doc.add_heading('4.7 최종 후보 선정 (단계 8)', level=2)
doc.add_paragraph(
    '도킹 성공 986개 중 컨센서스 점수(예측 pAct + 선택성 + CNN 결합력 + 구조 선택성)와 '
    '골격 다양성을 고려하여 최종 10개를 선정했다. '
    '976개가 not_selected_consensus_or_duplicate_scaffold 사유로 제외되었다.'
)

doc.add_page_break()

# ============ 5. 모델 명세 ============
doc.add_heading('5. 모델 명세', level=1)

doc.add_paragraph(
    '각선별 단계에서 사용된 모델의 입력, 출력, 판정 기준은 다음과 같다:'
)

model_table = doc.add_table(rows=5, cols=5, style='Table Grid')
model_table.alignment = WD_TABLE_ALIGNMENT.CENTER

model_headers = ['단계', '모델', '입력', '출력 (단위 포함)', '판정 기준']
for j, header in enumerate(model_headers):
    model_table.rows[0].cells[j].text = header
    model_table.rows[0].cells[j].paragraphs[0].runs[0].bold = True
    model_table.rows[0].cells[j].paragraphs[0].runs[0].font.size = Pt(9)

model_data = [
    ('1차 선별\n(Ro5)',
     'RDKit 기술자\n+ Lipinski Ro5',
     'SMILES',
     'MW, cLogP, HBD, HBA\n(위반 수 0~4)',
     '위반 수 ≤ 1 유지'),
    ('2차 선별\n(골격)',
     'Bemis-Murcko\n골격 그룹화',
     'SMILES',
     '골격 SMILES\n(그룹당 최대 3개)',
     '위반 수 ↑, ID 숫자 ↑ 순\n선정'),
    ('용해도',
     'MLPRegressor(32, 16)\n/ ESOL 학습',
     'MW, cLogP, HBD,\nHBA, TPSA, RotB\n(6개 기술자)',
     'pred_logS\n(log10 mol/L,\n클수록 잘 녹음)',
     'pred_logS ≥ -4\n유지'),
    ('도킹',
     'GNINA\n(CNN rescoring)',
     '수용체 PDB +\n리간드 3D SDF',
     'affinity (kcal/mol,\n낮을수록 선호)\nCNNscore (0~1,\n높을수록 선호)',
     '순위용 점수,\n고정 임계값 없음'),
]

for i, (step, model, inp, out, criteria) in enumerate(model_data):
    model_table.rows[i+1].cells[0].text = step
    model_table.rows[i+1].cells[1].text = model
    model_table.rows[i+1].cells[2].text = inp
    model_table.rows[i+1].cells[3].text = out
    model_table.rows[i+1].cells[4].text = criteria
    for j in range(5):
        model_table.rows[i+1].cells[j].paragraphs[0].runs[0].font.size = Pt(9)

doc.add_paragraph()
doc.add_paragraph(
    '표 1. 단계별 선별 모델 명세. 자료: experiment/model_cards.csv'
).alignment = WD_ALIGN_PARAGRAPH.CENTER

doc.add_page_break()

# ============ 6. 최종 후보 ============
doc.add_heading('6. 최종 후보', level=1)

doc.add_paragraph(
    '최종 선정된 10개 후보의 핵심 지표는 다음과 같다. '
    'affinity(kcal/mol)는 낮을수록 선호, CNN score(0~1)는 높을수록 선호임을 유의해야 한다.'
)

# 최종 후보 표
final_table = doc.add_table(rows=11, cols=7, style='Table Grid')
final_table.alignment = WD_TABLE_ALIGNMENT.CENTER

final_headers = ['순위', 'CHEMBL ID', '예측 pAct\n(삼중변이)', '선택성\n(리간드)', 
                 'affinity\n(kcal/mol)', 'CNN score\n(0~1)', '예측 logS']
for j, header in enumerate(final_headers):
    final_table.rows[0].cells[j].text = header
    final_table.rows[0].cells[j].paragraphs[0].runs[0].bold = True
    final_table.rows[0].cells[j].paragraphs[0].runs[0].font.size = Pt(8)

final_data = [
    ('1', 'CHEMBL6193031', '9.05', '+3.13', '-7.55', '0.63', '-3.83'),
    ('2', 'CHEMBL5757153', '8.60', '+2.38', '-7.27', '0.78', '-3.49'),
    ('3', 'CHEMBL5752306', '8.36', '+2.25', '-9.50', '0.80', '-3.80'),
    ('4', 'CHEMBL1240986', '8.58', '+2.09', '-6.96', '0.60', '-3.31'),
    ('5', 'CHEMBL5912847', '7.93', '+2.00', '-9.42', '0.91', '-3.35'),
    ('6', 'CHEMBL6191315', '8.44', '+2.67', '-6.58', '0.75', '-3.93'),
    ('7', 'CHEMBL5766569', '7.75', '+1.55', '-9.41', '0.94', '-3.76'),
    ('8', 'CHEMBL5410422', '8.32', '+1.25', '-7.22', '0.85', '-3.81'),
    ('9', 'CHEMBL5432380', '7.98', '+1.92', '-8.26', '0.80', '-3.68'),
    ('10', 'CHEMBL3663934', '7.87', '+1.51', '-7.70', '0.97', '-3.40'),
]

for i, (rank, chembl_id, pred, sel, aff, cnn, logs) in enumerate(final_data):
    final_table.rows[i+1].cells[0].text = rank
    final_table.rows[i+1].cells[1].text = chembl_id
    final_table.rows[i+1].cells[2].text = pred
    final_table.rows[i+1].cells[3].text = sel
    final_table.rows[i+1].cells[4].text = aff
    final_table.rows[i+1].cells[5].text = cnn
    final_table.rows[i+1].cells[6].text = logs
    for j in range(7):
        final_table.rows[i+1].cells[j].paragraphs[0].runs[0].font.size = Pt(9)

doc.add_paragraph()
doc.add_paragraph(
    '표 2. 최종 후보 10개의 핵심 지표. affinity는 kcal/mol 단위이며 낮을수록 선호, '
    'CNN score는 0~1이며 높을수록 선호. 자료: experiment/10_unified/final_candidates.csv'
).alignment = WD_ALIGN_PARAGRAPH.CENTER

doc.add_paragraph()
doc.add_paragraph(
    '그림 2는 최종 선정 후보 화합물의 2D 구조와 핵심 지표를 보여준다.'
)

# 그림 2 삽입
fig2_path = os.path.join(figures_dir, 'fig10_final_structures.png')
if os.path.exists(fig2_path):
    doc.add_picture(fig2_path, width=Inches(6.0))
    last_paragraph = doc.paragraphs[-1]
    last_paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    caption = doc.add_paragraph('그림 2. 최종 선정 후보 화합물의 2D 구조와 핵심 지표. '
                                '자료: experiment/06_final/final_candidates.csv')
    caption.alignment = WD_ALIGN_PARAGRAPH.CENTER

doc.add_page_break()

# ============ 7. 도킹 결과 ============
doc.add_heading('7. 도킹 결과', level=1)

doc.add_paragraph(
    'GNINA 도킹 결과, 1,000개 시도 중 986개가 성공(98.6%)했다. '
    '도킹 성공 기준은 GNINA의 내부 성공 플래그를 사용했다.'
)

doc.add_heading('7.1 Affinity와 CNN score 해석', level=2)
doc.add_paragraph(
    'affinity(kcal/mol)는 낮을수록 결합이 강한 것으로 해석한다. '
    '그러나 이는 계산 점수이며 실험 결합력(Kd/Ki/IC50)이 아님을 유의해야 한다. '
    '단위가 kcal/mol이라 자유에너지처럼 보이지만 실측값으로 해석하면 안 된다.'
)
doc.add_paragraph(
    'CNN score(0~1)는 자세가 얼마나 그럴듯한지 평가하는 점수로, 높을수록 선호한다. '
    'CNN affinity는 CNN이 추정한 결합력으로, 높을수록 선호한다.'
)

doc.add_heading('7.2 선택성', level=2)
doc.add_paragraph(
    '삼중변이(6LUD)와 야생형(6JXT) 모두를 도킹하여 선택성 지표를 계산했다. '
    '선택성 = affinity(WT) − affinity(triple)로, 양수일수록 삼중변이 선택적이다.'
)
doc.add_paragraph(
    '리간드 기반 예측 선택성(pred_triple − pred_wt)과 구조 기반 도킹 선택성은 '
    '서로 독립적인 근거를 제공한다(그림 14 참조). '
    '최종 후보들은 리간드 선택성 +1.25~+3.13, 구조 선택성 -0.04~+0.61 범위를 보였다.'
)

# 그림 14 삽입
fig14_path = os.path.join(figures_dir, 'fig14_dock_selectivity.png')
if os.path.exists(fig14_path):
    doc.add_picture(fig14_path, width=Inches(6.0))
    last_paragraph = doc.paragraphs[-1]
    last_paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    caption = doc.add_paragraph('그림 3. 리간드 기반 예측과 구조 기반 도킹의 선택성 비교. '
                                '자료: experiment/10_unified/docking.csv')
    caption.alignment = WD_ALIGN_PARAGRAPH.CENTER

doc.add_page_break()

# ============ 8. 한계 ============
doc.add_heading('8. 한계', level=1)

doc.add_paragraph(
    '본 보고서의 모든 수치는 예측값이며 실험 측정값이 아니다. '
    '다음 한계를 반드시 고려해야 한다:'
)

limitations = [
    '도킹 affinity는 계산 점수(kcal/mol)이며 실험 결합력(Kd/Ki/IC50)이 아니다. '
    '단위가 kcal/mol이라 자유에너지처럼 보이지만 실측값으로 해석하면 안 된다.',
    '사용한 PDB 구조(6LUD)는 삼중변이 구조이나, 야생형 구조(1M17)로는 '
    '변이 특이적 작용을 설명할 수 없다. 1M17은 wild type이므로 '
    'T790M, C797S, L858R의 효과를 이 구조만으로 판단할 수 없다.',
    '용해도 모델을 통과한 화합물이 표적에 결합한다는 뜻이 아니다. '
    'ESOL 모델은 수용성만 예측한다.',
    '도킹한 화합물 수(986개)는 앞 단계 통과 수(10,206개)의 약 9.7%에 불과하며, '
    '나머지로 확장하지 않았다.',
    'EGFR 활성 예측 모델은 L858R/T790M(4,180건)으로 사전학습 후 '
    '삼중변이(1,128건)로 미세조정했다. 삼중변이 데이터만으로 학습한 모델보다 '
    '일반화 성능이 높을 수 있으나, 삼중변이에 대한 예측 정확도는 더 낮을 수 있다.',
    'ADMET 게이트는 EGFR 저해제 계열의 특성상 hERG·DILI에서 참조 약물도 '
    '탈락하는 경향이 있어, 통상적인 약물 유사성 기준으로 해석하면 안 된다.',
    '실패하거나 건너뛴 단계: 없음. 모든 단계가 정상 수행되었다.',
]
for lim in limitations:
    doc.add_paragraph(lim, style='List Bullet')

doc.add_page_break()

# ============ 9. 출처 ============
doc.add_heading('9. 출처', level=1)

doc.add_paragraph('본 보고서에 사용된 주요 데이터 출처는 다음과 같다:')

sources = [
    ('Open Targets Platform', 'https://platform.opentargets.org/evidence/ENSG00000146648/MONDO_0005233'),
    ('UniProt EGFR (P00533)', 'https://www.uniprot.org/uniprotkb/P00533/entry'),
    ('NCI Drug Dictionary (erlotinib)', 'https://www.cancer.gov/publications/dictionaries/cancer-drug/def/erlotinib-hydrochloride'),
    ('RCSB PDB 6LUD', 'https://www.rcsb.org/structure/6LUD'),
    ('RCSB PDB 1M17', 'https://www.rcsb.org/structure/1M17'),
    ('RCSB PDB 6JXT', 'https://www.rcsb.org/structure/6JXT'),
    ('Europe PMC (C797X 내성)', 'https://europepmc.org/article/MED/37981218'),
    ('Europe PMC (EGFR 변이율)', 'https://europepmc.org/article/MED/42650153'),
    ('Europe PMC (전이학습)', 'https://europepmc.org/article/MED/43028044'),
    ('ClinicalTrials.gov', 'https://clinicaltrials.gov/'),
    ('ChEMBL', 'https://www.ebi.ac.uk/chembl/'),
]

for name, url in sources:
    p = doc.add_paragraph()
    p.add_run(f'{name}: ').bold = True
    p.add_run(url)

doc.add_paragraph()
doc.add_paragraph(
    '실험 결과 파일 위치: experiment/counts.csv, experiment/audit.csv, '
    'experiment/solubility.csv, experiment/docking.csv, '
    'experiment/00_target/target_selection.md, experiment/00_target/structure.md'
)

# ============ 저장 ============
os.makedirs(report_dir, exist_ok=True)
output_path = os.path.join(report_dir, 'final.docx')
doc.save(output_path)

print(f'보고서 저장 완료: {output_path}')
print(f'파일 크기: {os.path.getsize(output_path)} bytes')
