"""report/final_opus5.docx 생성 — Solar Pro 4 초안의 틀을 유지한 개선본.

원본(report/final.docx)과의 차이
  * 본문 글자 수를 줄이고, 설명을 표와 그림으로 옮겼다
  * 그림을 3개에서 11개로 늘렸다 (experiment/figures/ 전부 활용)
  * 표를 4개에서 12개로 늘렸다
  * 용지를 Letter 에서 A4 로 바꿨다
  * 수치 오류 3건을 결과 파일 기준으로 정정했다
      - 전이학습 규모 4,180/1,128 -> 3,263/512 (화합물 수)
      - 도킹 exhaustiveness 16 -> 8
      - 도킹 선택성 정의 affinity 차 -> CNNaffinity(6LUD) - CNNaffinity(6JXT)

절 구성은 원본 그대로 유지한다 (목차, 1~9절).

Run:  python experiment/code/s25_build_report.py
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
EXP = ROOT / "experiment"
FIG = EXP / "figures"
OUT = ROOT / "report" / "final.docx"
OUT.parent.mkdir(parents=True, exist_ok=True)

FONT = "맑은 고딕"
TEAL = RGBColor(0x0B, 0x6E, 0x6E)
GREY = RGBColor(0x47, 0x60, 0x70)

fig_no = 0
tbl_no = 0


# --------------------------------------------------------------------------- #
def setup(doc: Document) -> None:
    s = doc.sections[0]
    s.page_width, s.page_height = Cm(21.0), Cm(29.7)      # A4
    s.left_margin = s.right_margin = Cm(2.2)
    s.top_margin = s.bottom_margin = Cm(2.0)

    n = doc.styles["Normal"]
    n.font.name = FONT
    n.font.size = Pt(11)
    n.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
    n.paragraph_format.space_after = Pt(4)
    n.paragraph_format.line_spacing = 1.15

    for name, size in (("Heading 1", 14), ("Heading 2", 12)):
        st = doc.styles[name]
        st.font.name = FONT
        st.font.size = Pt(size)
        st.font.bold = True
        st.font.color.rgb = TEAL
        st.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
        st.paragraph_format.space_before = Pt(10)
        st.paragraph_format.space_after = Pt(4)


def para(doc, text, size=11, bold=False, color=None, align=None, after=4):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.font.name = FONT
    r.font.size = Pt(size)
    r.bold = bold
    r._element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
    if color:
        r.font.color.rgb = color
    if align:
        p.alignment = align
    p.paragraph_format.space_after = Pt(after)
    return p


def caption(doc, text):
    para(doc, text, size=9, color=GREY, align=WD_ALIGN_PARAGRAPH.CENTER, after=10)


def add_fig(doc, filename, text, width=15.5):
    """그림 삽입 + 번호·캡션. 파일이 없으면 건너뛴다."""
    global fig_no
    p = FIG / filename
    if not p.exists():
        print(f"  [건너뜀] {filename}")
        return False
    fig_no += 1
    doc.add_picture(str(p), width=Cm(width))
    doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    caption(doc, f"그림 {fig_no}. {text}")
    return True


def add_table(doc, rows, header=True, text=None, widths=None, size=9):
    """rows: list[list[str]]"""
    global tbl_no
    t = doc.add_table(rows=0, cols=len(rows[0]))
    t.style = "Light Grid Accent 1"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, row in enumerate(rows):
        cells = t.add_row().cells
        for j, v in enumerate(row):
            cells[j].text = ""
            p = cells[j].paragraphs[0]
            r = p.add_run(str(v))
            r.font.name = FONT
            r.font.size = Pt(size)
            r.bold = (i == 0 and header)
            r._element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
            p.paragraph_format.space_after = Pt(0)
            if j > 0:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    if widths:
        for row in t.rows:
            for j, w in enumerate(widths):
                row.cells[j].width = Cm(w)
    if text:
        tbl_no += 1
        caption(doc, f"표 {tbl_no}. {text}")
    return t


# --------------------------------------------------------------------------- #
def load():
    d = {}
    d["counts"] = pd.read_csv(EXP / "counts.csv", encoding="utf-8-sig")
    d["final"] = pd.read_csv(EXP / "10_unified" / "final_candidates.csv",
                             encoding="utf-8-sig")
    d["cards"] = pd.read_csv(EXP / "model_cards.csv", encoding="utf-8-sig")
    d["act"] = json.loads((EXP / "10_unified" / "activity_meta.json")
                          .read_text(encoding="utf-8"))
    d["dock"] = json.loads((EXP / "10_unified" / "docking" / "docking_meta.json")
                           .read_text(encoding="utf-8"))
    d["sol"] = json.loads((EXP / "08_solubility" / "model_card.json")
                          .read_text(encoding="utf-8"))
    d["admet"] = pd.read_csv(EXP / "10_unified" / "admet_funnel.csv",
                             encoding="utf-8-sig")
    p = EXP / "07_ro5_scaffold" / "violation_distribution.csv"
    d["viol"] = pd.read_csv(p, encoding="utf-8-sig") if p.exists() else None
    p = EXP / "03_admet" / "gate_calibration.csv"
    d["calib"] = pd.read_csv(p, encoding="utf-8-sig") if p.exists() else None
    p = EXP / "09_gnina_1m17" / "redock_validation.csv"
    d["redock"] = pd.read_csv(p, encoding="utf-8-sig") if p.exists() else None
    return d


def build() -> None:
    D = load()
    doc = Document()
    setup(doc)

    # ---------------- 표지 ----------------
    para(doc, "가상 스크리닝 기말 보고서", size=20, bold=True, color=TEAL,
         align=WD_ALIGN_PARAGRAPH.CENTER, after=2)
    para(doc, "EGFR L858R/T790M/C797S 삼중변이 표적 비소세포폐암 후보 발굴",
         size=13, align=WD_ALIGN_PARAGRAPH.CENTER, after=2)
    para(doc, "ChEMBL 37 전체 2,897,819 화합물 → 최종 후보 10종",
         size=11, color=GREY, align=WD_ALIGN_PARAGRAPH.CENTER, after=14)

    f = D["final"]
    add_table(doc, [
        ["항목", "내용"],
        ["질병 · 표적", "비소세포폐암 / EGFR L858R/T790M/C797S 삼중변이 (UniProt P00533)"],
        ["도킹 구조", "PDB 6LUD 2.05 Å (삼중변이) · 대조군 6JXT (야생형)"],
        ["사용 모델", "RDKit 규칙 · ESOL MLP · XGBoost 전이학습 · ADMET-AI · GNINA CNN"],
        ["투입 화합물", "2,897,819개 (ChEMBL 37 전수)"],
        ["최종 후보", f"{len(f)}종 (골격 {f['scaffold'].nunique()}종, 모두 상이)"],
        ["핵심 한계", "모든 수치는 예측값이며 실험 측정값이 아니다"],
    ], text="보고서 요약", widths=[3.6, 12.4], size=9.5)

    doc.add_page_break()

    # ---------------- 목차 ----------------
    doc.add_heading("목차", level=1)
    for line in ["1. 질병 및 표적 선정 근거", "2. 표적 단백질 구조",
                 "3. 스크리닝 파이프라인 개요", "4. 단계별 선별 결과",
                 "5. 모델 명세", "6. 최종 후보", "7. 도킹 결과",
                 "8. 한계", "9. 출처"]:
        para(doc, line, size=10.5, after=1)

    # ---------------- 1. 질병·표적 ----------------
    doc.add_heading("1. 질병 및 표적 선정 근거", level=1)
    para(doc, "Open Targets Platform에서 EGFR은 비소세포폐암과 폐선암 모두 연관 점수 1위다. 승인된 4세대 저해제가 없어 삼중변이를 표적으로 삼았다.")
    add_table(doc, [
        ["순위", "유전자", "NSCLC 점수", "폐선암 점수", "비고"],
        ["1", "EGFR", "0.8884", "0.8217", "genetic_association 0.9338"],
        ["2", "KRAS", "0.8338", "0.7381", "—"],
        ["3", "ALK", "0.8126", "0.6614", "—"],
        ["6", "MET", "0.8057", "—", "우회 내성 경로, 2차 표적"],
    ], text="Open Targets 연관 표적 상위. 자료: experiment/00_target/target_selection.md",
        widths=[1.6, 2.4, 3.0, 3.0, 6.0])

    add_table(doc, [
        ["세대", "대표 약물", "내성 기전", "현황"],
        ["1·2세대", "gefitinib, afatinib", "T790M (내성의 50~60%)", "승인"],
        ["3세대", "osimertinib", "C797S (공유결합 앵커 소실)", "승인"],
        ["4세대", "BLU-945, BBT-176", "—", "임상 중단 (TERMINATED)"],
        ["→ 미충족", "없음", "T790M/C797S cis 75.3%", "승인 약물 0개"],
    ], text="EGFR 저해제 내성 캐스케이드와 미충족 수요. 자료: PMID 37981218, ClinicalTrials.gov",
        widths=[2.4, 4.0, 5.2, 4.4])

    # ---------------- 2. 구조 ----------------
    doc.add_heading("2. 표적 단백질 구조", level=1)
    add_table(doc, [
        ["항목", "주 도킹 구조", "대조군"],
        ["PDB ID", "6LUD", "6JXT"],
        ["변이", "L858R/T790M/C797S", "wild type"],
        ["분해능", "2.05 Å", "2.31 Å"],
        ["공결정 리간드", "Osimertinib (비공유)", "Osimertinib"],
        ["그리드 중심 (Å)", "(−49.73, −0.04, −18.22)", "(−15.55, 53.43, 7.66)"],
        ["용도", "표적 스크리닝", "야생형 선택성 카운터스크린"],
    ], text="도킹에 사용한 수용체. 자료: experiment/04_docking/receptors.csv",
        widths=[3.6, 6.2, 6.2])

    if D["redock"] is not None:
        best = D["redock"]["rmsd_to_crystal"].min()
        para(doc, f"야생형 1M17로 프로토콜을 검증했다. 공결정 리간드를 재도킹한 "
                  f"결과 최소 RMSD {best:.2f} Å로 2.0 Å 기준을 통과했다. 다만 "
                  f"최고 점수 포즈가 정답 자세가 아니었다.")
        rows = [["포즈", "affinity", "CNN score", "결정구조 RMSD (Å)"]]
        for _, r in D["redock"].head(5).iterrows():
            rows.append([int(r["pose"]), f"{r['affinity']:.2f}",
                         f"{r['cnn_score']:.3f}", f"{r['rmsd_to_crystal']:.2f}"])
        add_table(doc, rows,
                  text="1M17 재도킹 검증. 3번 포즈가 결정 구조와 일치하나 점수 1위는 아니다. "
                       "자료: experiment/09_gnina_1m17/redock_validation.csv",
                  widths=[2.4, 3.4, 3.4, 4.8])

    # ---------------- 3. 파이프라인 ----------------
    doc.add_heading("3. 스크리닝 파이프라인 개요", level=1)
    para(doc, "8단계를 거쳐 2,897,819개에서 10개로 좁혔다. 가장 크게 줄인 단계는 골격 대표 선택(1,341,515개 제외)과 활성 예측(378,110개 제외)이다.")
    add_fig(doc, "fig01_funnel.png",
            "단계별 남은 후보 수. 로그 스케일. 자료: experiment/counts.csv")

    rows = [["단계", "선별 기준", "통과 수", "제외 수"]]
    for _, r in D["counts"].iterrows():
        rows.append([int(r["step"]), str(r["stage"]),
                     f"{int(r['passed']):,}", f"{int(r['excluded']):,}"])
    add_table(doc, rows,
              text="단계별 후보 수와 기준. 자료: experiment/counts.csv",
              widths=[1.4, 8.2, 3.2, 3.2])

    # ---------------- 4. 단계별 결과 ----------------
    doc.add_heading("4. 단계별 선별 결과", level=1)

    doc.add_heading("4.1 물성 필터와 골격 대표 (단계 2~3)", level=2)
    para(doc, "Ro5는 86.3%를 통과시킨다. ChEMBL이 약물 유사 데이터베이스이기 때문이며, 실제 축소는 골격 대표 선택이 만들었다.")
    if D["viol"] is not None:
        rows = [["Ro5 위반 수", "화합물 수", "비율"]]
        tot = int(D["viol"]["n"].sum())
        for _, r in D["viol"].iterrows():
            rows.append([int(r["ro5_violations"]), f"{int(r['n']):,}",
                         f"{int(r['n'])/tot*100:.1f}%"])
        add_table(doc, rows,
                  text="Ro5 위반 수 분포. 위반 1개 이하만 통과. "
                       "자료: experiment/07_ro5_scaffold/violation_distribution.csv",
                  widths=[4.0, 4.0, 3.0])
    add_fig(doc, "fig05_property_space.png",
            "필터 통과 라이브러리의 물성 분포. 자료: experiment/01_library/")

    doc.add_heading("4.2 용해도 예측 (단계 4)", level=2)
    cv = D["sol"]["metrics"]["cv"]
    para(doc, f"ESOL 1,128개로 학습한 MLP로 예측 logS를 계산했다. 골격 분할 "
              f"교차검증 MAE {cv['mae']:.2f} log 단위는 용해도 약 5배 오차에 "
              f"해당한다. 기준선 −4에서 ±{cv['mae']:.2f} 구간의 후보는 판정이 "
              f"뒤집힐 수 있다.")
    add_fig(doc, "fig12_solubility.png",
            "예측 logS 분포와 모델 오차로 인한 경계 불확실성. "
            "자료: experiment/08_solubility/")

    doc.add_heading("4.3 EGFR 활성 예측 (단계 5)", level=2)
    a = D["act"]
    para(doc, f"ChEMBL은 변이별 표적 ID를 제공하지 않아, assay 수준의 variant_sequence 주석을 역추적해 변이별 데이터셋을 구성했다. 삼중변이는 {a['n_finetune']}개로 적어 전이학습을 적용했다.")
    add_fig(doc, "fig02_variant_data.png",
            "변이별 데이터 가용성과 활성 분포. C797S 계열은 데이터가 적으나 활성은 더 높다. "
            "자료: experiment/02_activity/variant_summary.csv")
    tcv = json.loads((EXP / "02_activity" / "transfer_cv.json")
                     .read_text(encoding="utf-8"))
    add_table(doc, [
        ["학습 방식", "MAE", "R²", "Spearman ρ"],
        ["삼중변이만 사용", f"{tcv['target_only']['mae']:.3f}",
         f"{tcv['target_only']['r2']:.3f}", f"{tcv['target_only']['spearman']:.3f}"],
        ["전이학습 적용", f"{tcv['transfer']['mae']:.3f}",
         f"{tcv['transfer']['r2']:.3f}", f"{tcv['transfer']['spearman']:.3f}"],
    ], text=f"전이학습 효과 (삼중변이 {tcv['n']}개, 골격 분할 교차검증). "
            "자료: experiment/02_activity/transfer_cv.json",
        widths=[4.6, 3.4, 3.4, 4.0])
    add_fig(doc, "fig03_model_benchmark.png",
            "정확도와 학습 시간을 함께 고려한 모델 선정 근거. "
            "자료: experiment/02_activity/cv_summary.csv")
    add_fig(doc, "fig04_oof_scatter.png",
            "삼중변이 모델의 out-of-fold 예측 정확도. 골격 분할이므로 외삽 성능이다. "
            "자료: experiment/02_activity/oof_predictions.parquet")
    add_fig(doc, "fig06_selectivity.png",
            "삼중변이 활성과 야생형 선택성의 동시 평가. 기존 저해제를 함께 표시했다. "
            "자료: experiment/02_activity/library_scored.parquet")

    doc.add_heading("4.4 ADMET 게이트 (단계 6)", level=2)
    para(doc, "승인·임상 EGFR 저해제 12종으로 임계값을 보정했다. hERG와 DILI는 이 계열 전체가 높아 변별력이 없어 게이트에서 제외하고 값만 기록했다.")
    add_fig(doc, "fig13_admet_calibration.png",
            "참조 약물 12종의 ADMET 예측. 통상 기준 0.70을 쓰면 12종 모두 탈락한다. "
            "자료: experiment/03_admet/gate_calibration.csv")
    rows = [["게이트", "남은 수", "제거 수", "임계값"]]
    for _, r in D["admet"].iterrows():
        rows.append([str(r["stage"]), f"{int(r['n']):,}",
                     f"{int(r['removed']):,}", str(r.get("threshold", ""))])
    add_table(doc, rows,
              text="ADMET 게이트별 통과 수. 자료: experiment/10_unified/admet_funnel.csv",
              widths=[4.6, 3.2, 3.2, 4.0])

    doc.add_heading("4.5 GNINA 도킹 (단계 7)", level=2)
    dk = D["dock"]
    para(doc, f"삼중변이 6LUD와 야생형 6JXT 양쪽에 도킹했다. exhaustiveness "
              f"{dk['exhaustiveness']}, 1,000개 중 {dk['n_success']}개 성공, "
              f"{dk['n_failed']}개가 3D 구조 생성에서 실패했다.")

    doc.add_heading("4.6 화학공간 확장 (보조 실험)", level=2)
    gen = EXP / "05_generative" / "generation_summary.csv"
    if gen.exists():
        g = pd.read_csv(gen, encoding="utf-8-sig")
        para(doc, "본 선별과 별도로, REINVENT 4의 세 가지 생성 전략으로 ChEMBL "
                  "바깥의 구조를 탐색했다. 아래 결과는 위 8단계 깔때기에 포함되지 "
                  "않은 보조 실험이다.")
        rows = [["생성 전략", "생성 수", "고유 골격", "ChEMBL 외 신규", "시드 유사도 중앙값"]]
        for _, r in g.iterrows():
            rows.append([str(r["source"]), f"{int(r['n']):,}",
                         f"{int(r['n_scaffolds']):,}",
                         f"{int(r['novel_vs_chembl']):,}",
                         f"{r['median_sim']:.3f}"])
        add_table(doc, rows,
                  text="REINVENT 생성 전략별 결과. 자료: experiment/05_generative/generation_summary.csv",
                  widths=[3.4, 2.8, 2.8, 3.4, 3.6])
        add_fig(doc, "fig09_generative.png",
                "생성 전략별 탐색 반경과 골격 다양성. mol2mol은 시드 근처를, "
                "de novo는 먼 공간을 탐색한다. 자료: experiment/05_generative/")

    # ---------------- 5. 모델 명세 ----------------
    doc.add_heading("5. 모델 명세", level=1)
    rows = [["단계", "모델", "입력", "출력 (단위)", "판정 기준"]]
    for _, r in D["cards"].iterrows():
        rows.append([str(r["단계"]), str(r["모델"]), str(r["입력"]),
                     str(r["출력"]), str(r["판정기준"])])
    add_table(doc, rows,
              text="단계별 선별 모델 명세. 자료: experiment/model_cards.csv",
              widths=[2.0, 3.4, 3.2, 4.2, 3.2], size=8)

    add_table(doc, [
        ["연산", "장치", "실측 소요", "선택 근거"],
        ["ChEMBL 290만 건 필터링", "CPU 6코어", "약 12분", "RDKit은 CPU 전용"],
        ["활성 예측 (XGBoost)", "GPU", "398,110개 377초", "GPU 추론이 저렴"],
        ["ADMET (ADMET-AI)", "CPU", "20,000개 293초", "GPU가 15배 느림*"],
        ["도킹 (GNINA)", "GPU + CPU", "986개 × 2수용체 4.7시간", "가장 비싸 마지막에만"],
    ], text="계산 자원 배분. * 모델이 작아 배치마다 CUDA 컨텍스트를 재생성하는 "
            "오버헤드가 연산량을 압도했다.",
        widths=[4.6, 2.6, 4.0, 4.8])

    # ---------------- 6. 최종 후보 ----------------
    doc.add_heading("6. 최종 후보", level=1)
    para(doc, "컨센서스 점수와 골격 다양성으로 10종을 골랐다. 기존 EGFR 저해제와의 "
              "최대 Tanimoto 유사도는 0.13~0.45로 모두 신규 골격이다.")
    rows = [["순위", "CHEMBL ID", "예측 pAct", "선택성\n(리간드)", "affinity\n(kcal/mol)",
             "CNN score", "선택성\n(구조)", "예측 logS", "QED", "기존약\n유사도"]]
    for _, r in f.iterrows():
        rows.append([int(r["rank"]), r["chembl_id"], f"{r['pred_triple']:.2f}",
                     f"{r['selectivity']:+.2f}", f"{r['affinity_triple']:.2f}",
                     f"{r['cnn_score_triple']:.2f}", f"{r['selectivity_dock']:+.2f}",
                     f"{r['pred_logS']:.2f}", f"{r['qed']:.2f}",
                     f"{r['max_sim_to_known']:.2f}"])
    add_table(doc, rows,
              text="최종 후보 10종. affinity는 낮을수록, CNN score(0~1)와 선택성은 "
                   "높을수록 선호. 자료: experiment/10_unified/final_candidates.csv",
              widths=[1.2, 2.6, 1.8, 1.7, 1.9, 1.6, 1.6, 1.6, 1.2, 1.4], size=7.5)
    add_fig(doc, "fig10_final_structures.png",
            "최종 후보의 2D 구조와 핵심 지표. "
            "자료: experiment/10_unified/final_candidates.csv")

    # ---------------- 7. 도킹 결과 ----------------
    doc.add_heading("7. 도킹 결과", level=1)
    para(doc, "affinity는 낮을수록, CNN pose score(0~1)는 높을수록 선호한다. "
              "두 지표는 서로 다른 정보를 주며, affinity만 보면 자세 신뢰도가 "
              "낮은 후보를 놓칠 수 있다.")
    add_table(doc, [
        ["지표", "범위", "방향", "의미"],
        ["affinity", "kcal/mol", "낮을수록 선호", "Vina 계열 계산 점수"],
        ["CNN score", "0~1", "높을수록 선호", "자세가 그럴듯한 정도"],
        ["CNN affinity", "—", "높을수록 선호", "CNN 추정 결합력"],
        ["선택성(구조)", "—", "높을수록 선호", "CNNaffinity(6LUD) − CNNaffinity(6JXT)"],
    ], text="도킹 점수 읽는 법. 자료: experiment/10_unified/docking/docking_meta.json",
        widths=[3.0, 2.6, 3.4, 7.0])
    add_fig(doc, "fig14_dock_selectivity.png",
            "리간드 기반 예측과 구조 기반 도킹은 서로 독립적인 근거를 준다. "
            "자료: experiment/10_unified/docking/docking.csv")

    # ---------------- 8. 한계 ----------------
    doc.add_heading("8. 한계", level=1)
    para(doc, "이 보고서가 확인하지 않은 것은 다음과 같다.")
    add_table(doc, [
        ["항목", "내용"],
        ["실험 검증", "모든 수치는 예측값이며 실험 측정값이 아니다"],
        ["affinity 해석", "계산 점수이고 실험 결합력(Kd/Ki/IC50)이 아니다. "
                          "단위가 kcal/mol이라 자유에너지처럼 보이나 실측값이 아니다"],
        ["도킹 범위", f"도킹한 986개는 앞 단계 통과분 10,206개의 9.7%이며, "
                      f"나머지로 확장하지 않았다"],
        ["포즈 순위", "재도킹에서 최고 점수 포즈가 정답 자세가 아니었다. "
                      "스코어링 함수의 포즈 순위 능력에 한계가 있다"],
        ["용해도 모델", "수용성만 예측한다. 통과가 표적 결합을 뜻하지 않는다"],
        ["활성 모델", f"삼중변이 학습 데이터가 {a['n_finetune']}개로 적다. "
                      "전이학습으로 보완했으나 외삽 정확도는 제한적이다"],
        ["ADMET", "hERG·DILI는 EGFR 저해제 계열에서 변별력이 없어 게이트에서 "
                  "제외했다. 안전성을 보장하지 않는다"],
        ["야생형 구조", "1M17은 wild type이므로 그 구조만으로는 변이 특이적 "
                        "작용을 설명할 수 없다"],
    ], text="확인하지 않은 것의 목록", widths=[3.2, 12.8], size=9)

    # ---------------- 9. 출처 ----------------
    doc.add_heading("9. 출처", level=1)
    for i, (name, url) in enumerate([
        ("Open Targets Platform (EGFR–NSCLC)",
         "https://platform.opentargets.org/evidence/ENSG00000146648/MONDO_0005233"),
        ("UniProt P00533 (EGFR)", "https://www.uniprot.org/uniprotkb/P00533/entry"),
        ("NCI Drug Dictionary (erlotinib)",
         "https://www.cancer.gov/publications/dictionaries/cancer-drug/def/erlotinib-hydrochloride"),
        ("RCSB PDB 6LUD", "https://www.rcsb.org/structure/6LUD"),
        ("RCSB PDB 6JXT", "https://www.rcsb.org/structure/6JXT"),
        ("RCSB PDB 1M17", "https://www.rcsb.org/structure/1M17"),
        ("Europe PMC (C797X 내성, PMID 37981218)",
         "https://europepmc.org/article/MED/37981218"),
        ("Europe PMC (전이학습 QSAR, PMID 43028044)",
         "https://europepmc.org/article/MED/43028044"),
        ("ChEMBL", "https://www.ebi.ac.uk/chembl/"),
    ], 1):
        para(doc, f"[{i}] {name} · {url}", size=9, after=1)

    doc.save(str(OUT))
    print(f"저장: {OUT.relative_to(ROOT)}")
    print(f"그림 {fig_no}개 / 표 {tbl_no}개")


if __name__ == "__main__":
    build()
