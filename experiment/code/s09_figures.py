"""Stage 9 - every matplotlib figure and table used by the report.

Figures are written to experiment/figures/ as 300 dpi PNG with an accompanying
figures_index.csv that states, for each file, which experiment artefact it was
computed from. The report skill is instructed to cite only files listed there.

Run:  python src/s09_figures.py
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter

def _repo_root() -> Path:
    """Walk up until the experiment/ folder is found, so the scripts keep
    working regardless of where inside the repository they live."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / 'experiment').is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
EXP = ROOT / "experiment"
FIG = EXP / "figures"
FIG.mkdir(parents=True, exist_ok=True)

def _korean_font() -> str:
    """Pick a Korean-capable font so axis labels do not render as tofu."""
    from matplotlib import font_manager
    installed = {f.name for f in font_manager.fontManager.ttflist}
    for name in ("Malgun Gothic", "NanumGothic", "AppleGothic",
                 "Noto Sans CJK KR", "Gulim"):
        if name in installed:
            return name
    return "DejaVu Sans"


plt.rcParams.update({
    "font.family": _korean_font(),
    "axes.unicode_minus": False,
    "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.labelsize": 9, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.6,
    "legend.frameon": False, "figure.facecolor": "white",
})

TEAL, CORAL, SLATE, AMBER = "#0B6E6E", "#D1495B", "#2E4057", "#E8A33D"
PALETTE = [TEAL, CORAL, SLATE, AMBER, "#7A9E7E", "#8367C7"]

INDEX: list[dict] = []


def save(fig, name: str, caption: str, source: str) -> None:
    path = FIG / f"{name}.png"
    fig.savefig(path)
    plt.close(fig)
    INDEX.append(dict(file=path.name, caption=caption, source=source))
    print(f"  {path.name}")


def thousands(ax, axis="y") -> None:
    f = FuncFormatter(lambda v, _: f"{int(v):,}")
    (ax.yaxis if axis == "y" else ax.xaxis).set_major_formatter(f)


def read(p: Path):
    if not p.exists():
        return None
    return pd.read_parquet(p) if p.suffix == ".parquet" else pd.read_csv(p)


# --------------------------------------------------------------------------- #
def fig_funnel() -> None:
    """통합 counts.csv 가 있으면 그것을, 없으면 예전 분산 퍼널을 쓴다."""
    unified = read(EXP / "counts.csv")
    if unified is not None and {"stage", "passed"} <= set(unified.columns):
        stages = list(unified["stage"])
        counts = [int(v) for v in unified["passed"]]
    else:
        lib = read(EXP / "01_library" / "funnel_counts.csv")
        rank = read(EXP / "02_activity" / "ranking_funnel.csv")
        adm = read(EXP / "03_admet" / "admet_funnel.csv")
        if lib is None:
            return
        stages = list(lib["stage"])
        counts = list(lib["n"])
        if rank is not None:
            stages += [rank["stage"].iloc[-1]]
            counts += [int(rank["n"].iloc[-1])]
        if adm is not None:
            stages += ["ADMET 게이트 통과"]
            counts += [int(adm["n"].iloc[-1])]

    fig, ax = plt.subplots(figsize=(7.2, 0.46 * len(stages) + 1.1))
    y = np.arange(len(stages))[::-1]
    ax.barh(y, counts, color=[TEAL] * len(stages), height=0.62)
    ax.set_yticks(y, stages)
    ax.set_xscale("log")
    ax.set_xlabel("화합물 수 (로그 스케일)")
    ax.set_title("가상 스크리닝 단계별 축소 과정")
    for yi, c, prev in zip(y, counts, [None] + counts[:-1]):
        txt = f"{c:,}"
        if prev:
            txt += f"  ({c / prev * 100:.1f}%)"
        ax.text(c * 1.15, yi, txt, va="center", fontsize=8)
    ax.set_xlim(right=max(counts) * 6)
    save(fig, "fig01_funnel", "ChEMBL 전체에서 최종 후보까지의 단계별 축소",
         "counts.csv")


def fig_variant_data() -> None:
    v = read(EXP / "02_activity" / "variant_summary.csv")
    if v is None:
        return
    v = v.sort_values("n_compounds", ascending=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.4, 3.4),
                               gridspec_kw={"width_ratios": [1.3, 1]})
    colors = [CORAL if "C797S" in s else TEAL for s in v["variant"]]
    a.barh(v["variant"], v["n_compounds"], color=colors, height=0.65)
    a.set_xlabel("화합물 수"); a.set_title("EGFR 변이별 ChEMBL 활성 데이터")
    thousands(a, "x")
    for i, (n, s) in enumerate(zip(v["n_compounds"], v["n_scaffolds"])):
        a.text(n * 1.03, i, f"{n:,} ({s:,} 골격)", va="center", fontsize=7.5)
    a.set_xlim(right=v["n_compounds"].max() * 1.45)

    b.barh(v["variant"], v["median_pact"], color=colors, height=0.65)
    b.set_xlabel("pAct 중앙값"); b.set_title("변이별 활성 분포")
    b.set_xlim(left=5.5)
    b.set_yticklabels([])
    for i, m in enumerate(v["median_pact"]):
        b.text(m + 0.05, i, f"{m:.2f}", va="center", fontsize=7.5)
    fig.suptitle("C797S 계열(적색)은 데이터가 적지만 활성은 더 높다", fontsize=9,
                 y=1.02, color=SLATE)
    save(fig, "fig02_variant_data", "변이별 데이터 가용성과 활성 분포",
         "02_activity/variant_summary.csv")


def fig_model_benchmark() -> None:
    cv = read(EXP / "02_activity" / "cv_summary.csv")
    folds = read(EXP / "02_activity" / "cv_folds.csv")
    if cv is None:
        return
    piv = cv.pivot(index="variant", columns="model", values="r2")
    order = piv.mean(axis=1).sort_values().index
    piv = piv.loc[order]

    fig, axes = plt.subplots(1, 3, figsize=(10.4, 3.4),
                             gridspec_kw={"width_ratios": [1.5, 1, 1]})
    a, b, c = axes
    x = np.arange(len(piv))
    w = 0.38
    for i, m in enumerate(piv.columns):
        a.barh(x + (i - 0.5) * w, piv[m], height=w, label=m, color=PALETTE[i])
    a.set_yticks(x, piv.index)
    a.set_xlabel("R² (scaffold split, out-of-fold)")
    a.set_title("모델별 예측 정확도"); a.legend(fontsize=8)

    auc = cv.pivot(index="variant", columns="model", values="auc_p7").loc[order]
    for i, m in enumerate(auc.columns):
        b.barh(x + (i - 0.5) * w, auc[m], height=w, color=PALETTE[i])
    b.set_yticks(x, []); b.set_xlim(0.5, 1.0)
    b.set_xlabel("AUC (pAct ≥ 7)"); b.set_title("활성 분류 성능")

    if folds is not None:
        t = folds.groupby("model")["fit_s"].sum().sort_values()
        c.bar(t.index, t.values, color=[PALETTE[list(piv.columns).index(m)]
                                        if m in list(piv.columns) else SLATE
                                        for m in t.index], width=0.5)
        c.set_ylabel("총 학습 시간 (초)")
        c.set_title("계산 비용")
        for i, v in enumerate(t.values):
            c.text(i, v, f"{v:.0f}s", ha="center", va="bottom", fontsize=8)
    save(fig, "fig03_model_benchmark",
         "정확도와 계산 비용을 함께 고려한 모델 선정 근거",
         "02_activity/cv_summary.csv, 02_activity/cv_folds.csv")


def fig_oof_scatter() -> None:
    oof = read(EXP / "02_activity" / "oof_predictions.parquet")
    if oof is None:
        return
    target = "L858R/T790M/C797S"
    sub = oof[(oof["variant"] == target)]
    if sub.empty:
        return
    models = sub["model"].unique()
    fig, axes = plt.subplots(1, len(models), figsize=(3.5 * len(models), 3.4),
                             sharex=True, sharey=True)
    axes = np.atleast_1d(axes)
    for ax, m in zip(axes, models):
        d = sub[sub["model"] == m]
        ax.scatter(d["y_true"], d["y_pred"], s=9, alpha=0.45, color=TEAL,
                   edgecolors="none")
        lo = min(d["y_true"].min(), d["y_pred"].min()) - 0.3
        hi = max(d["y_true"].max(), d["y_pred"].max()) + 0.3
        ax.plot([lo, hi], [lo, hi], color=CORAL, lw=1, ls="--")
        r2 = 1 - ((d["y_true"] - d["y_pred"]) ** 2).sum() / \
             ((d["y_true"] - d["y_true"].mean()) ** 2).sum()
        mae = (d["y_true"] - d["y_pred"]).abs().mean()
        ax.set_title(f"{m}\nR² {r2:.3f} · MAE {mae:.3f}")
        ax.set_xlabel("실측 pAct")
    axes[0].set_ylabel("예측 pAct")
    fig.suptitle(f"{target} 삼중변이 — scaffold split 외삽 성능", y=1.03, fontsize=9)
    save(fig, "fig04_oof_scatter", "삼중변이 모델의 out-of-fold 예측 정확도",
         "02_activity/oof_predictions.parquet")


def fig_property_space() -> None:
    """단계 3을 통과한 골격 대표의 물성 분포 (본문 퍼널과 같은 집합)."""
    lib = read(EXP / "07_ro5_scaffold" / "audit_selected.parquet")
    if lib is None:
        lib = read(EXP / "01_library" / "library_filtered.parquet")
    if lib is None:
        return
    lib = lib.rename(columns={"logp": "clogp"})
    s = lib.sample(min(80000, len(lib)), random_state=2026)
    specs = [("mw", "분자량 (Da)"), ("clogp", "cLogP"),
             ("ro5_violations", "Ro5 위반 수")]
    specs = [sp for sp in specs if sp[0] in s.columns]
    fig, axes = plt.subplots(1, len(specs), figsize=(3.4 * len(specs), 3.2))
    axes = np.atleast_1d(axes)
    for ax, (col, label) in zip(axes, specs):
        ax.hist(s[col], bins=60, color=TEAL, alpha=0.85)
        ax.set_xlabel(label)
        ax.axvline(s[col].median(), color=CORAL, lw=1.2, ls="--",
                   label=f"중앙값 {s[col].median():.1f}")
        ax.legend(fontsize=8)
        thousands(ax)
    axes[0].set_ylabel("화합물 수")
    fig.suptitle("골격 대표 1,160,395개의 물리화학적 성질 분포", y=1.03, fontsize=9)
    save(fig, "fig05_property_space", "단계 3을 통과한 골격 대표의 물성 분포",
         "07_ro5_scaffold/audit_selected.parquet")


def fig_selectivity() -> None:
    """단계 5에서 실제로 점수를 매긴 398,110개를 쓴다 (본문 퍼널과 동일)."""
    scored = read(EXP / "10_unified" / "scored_solubility_passed.parquet")
    if scored is None:
        scored = read(EXP / "02_activity" / "library_scored.parquet")
    refs = read(EXP / "02_activity" / "reference_scores.csv")
    if scored is None:
        return
    s = scored.sample(min(60000, len(scored)), random_state=2026)
    fig, ax = plt.subplots(figsize=(6.0, 4.6))
    ax.scatter(s["pred_wt"], s["pred_triple"], s=4, alpha=0.18, color=SLATE,
               edgecolors="none", label="ChEMBL 라이브러리")
    lo = min(s["pred_wt"].min(), s["pred_triple"].min())
    hi = max(s["pred_wt"].max(), s["pred_triple"].max())
    ax.plot([lo, hi], [lo, hi], color="black", lw=0.8, ls=":")
    ax.fill_between([lo, hi], [lo, hi], hi, color=TEAL, alpha=0.07)
    ax.text(lo + 0.2, hi - 0.2, "삼중변이 선택적 영역", color=TEAL, fontsize=8.5)
    if refs is not None:
        ax.scatter(refs["pred_wt"], refs["pred_triple"], s=46, color=CORAL,
                   edgecolors="white", linewidths=0.8, zorder=5, label="기존 저해제")
        for _, r in refs.iterrows():
            ax.annotate(r["name"], (r["pred_wt"], r["pred_triple"]),
                        textcoords="offset points", xytext=(5, 3), fontsize=7)
    ax.set_xlabel("예측 pAct — 야생형 EGFR (항표적)")
    ax.set_ylabel("예측 pAct — L858R/T790M/C797S (표적)")
    ax.set_title("표적 활성 대 야생형 선택성")
    ax.legend(fontsize=8, loc="lower right")
    save(fig, "fig06_selectivity", "삼중변이 활성과 야생형 선택성의 동시 평가",
         "10_unified/scored_solubility_passed.parquet, 02_activity/reference_scores.csv")


def fig_admet() -> None:
    funnel = read(EXP / "03_admet" / "admet_funnel.csv")
    adm = read(EXP / "03_admet" / "admet_predictions.parquet")
    if funnel is None:
        return
    f = funnel[funnel["removed"] > 0].sort_values("removed", ascending=True)
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.6),
                             gridspec_kw={"width_ratios": [1, 1.1]})
    a, b = axes
    a.barh(f["stage"], f["removed"], color=CORAL, height=0.62)
    a.set_xlabel("제거된 화합물 수"); a.set_title("ADMET 게이트별 탈락 기여도")
    thousands(a, "x")

    if adm is not None:
        cols = [c for c in ["hERG", "DILI", "AMES", "CYP3A4_Veith", "Pgp_Broccatelli"]
                if c in adm.columns]
        data = [pd.to_numeric(adm[c], errors="coerce").dropna() for c in cols]
        if data:
            parts = b.violinplot(data, showmedians=True, widths=0.8)
            for pc in parts["bodies"]:
                pc.set_facecolor(TEAL); pc.set_alpha(0.55)
            b.set_xticks(range(1, len(cols) + 1), cols, rotation=20, ha="right")
            b.set_ylabel("예측 확률"); b.set_title("주요 독성·대사 엔드포인트 분포")
            b.axhline(0.7, color=CORAL, lw=1, ls="--")
    save(fig, "fig07_admet", "ADMET 게이트의 단계별 기여와 엔드포인트 분포",
         "03_admet/admet_funnel.csv, 03_admet/admet_predictions.parquet")


def fig_docking() -> None:
    dock = read(EXP / "04_docking" / "docking_results.parquet")
    if dock is None:
        return
    aff = next((c for c in ("cnn_affinity_primary", "vina_affinity_primary")
                if c in dock.columns), None)
    if aff is None:
        return
    d = dock.dropna(subset=[aff])
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.6))
    a, b = axes
    a.hist(d[aff], bins=50, color=TEAL, alpha=0.85)
    a.set_xlabel("도킹 점수 (primary, 6LUD)"); a.set_ylabel("화합물 수")
    a.set_title("도킹 점수 분포")

    if "pred_pact" in d.columns:
        b.scatter(d["pred_pact"], d[aff], s=7, alpha=0.3, color=SLATE,
                  edgecolors="none")
        rho = d["pred_pact"].corr(d[aff], method="spearman")
        b.set_xlabel("ML 예측 pAct"); b.set_ylabel("도킹 점수")
        b.set_title(f"리간드 기반 vs 구조 기반 (Spearman ρ = {rho:.3f})")
    save(fig, "fig08_docking", "도킹 점수 분포와 ML 예측과의 상관",
         "04_docking/docking_results.parquet")


def fig_generative() -> None:
    gen = read(EXP / "05_generative" / "generated.parquet")
    summary = read(EXP / "05_generative" / "generation_summary.csv")
    if gen is None:
        return
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.5))
    a, b = axes
    for i, (src, g) in enumerate(gen.groupby("source")):
        a.hist(g["max_sim_to_seed"], bins=40, alpha=0.6, label=src,
               color=PALETTE[i % len(PALETTE)])
    a.set_xlabel("시드 히트와의 최대 Tanimoto 유사도")
    a.set_ylabel("생성 분자 수"); a.set_title("생성 전략별 탐색 반경")
    a.legend(fontsize=8)

    if summary is not None:
        x = np.arange(len(summary))
        b.bar(x - 0.2, summary["n"], width=0.4, label="생성 분자", color=TEAL)
        b.bar(x + 0.2, summary["n_scaffolds"], width=0.4, label="고유 골격",
              color=AMBER)
        b.set_xticks(x, summary["source"])
        b.set_ylabel("개수"); b.set_title("생성 전략별 산출량과 골격 다양성")
        b.legend(fontsize=8); thousands(b)
    save(fig, "fig09_generative", "REINVENT 생성 전략별 화학공간 확장 범위",
         "05_generative/generated.parquet, 05_generative/generation_summary.csv")


def fig_final_structures() -> None:
    from rdkit import Chem
    from rdkit.Chem import Draw
    # 통합 파이프라인 결과를 우선한다. 06_final 은 통합 이전의 옛 선별이므로
    # 본문 표와 어긋난다.
    final = read(EXP / "10_unified" / "final_candidates.csv")
    if final is None:
        final = read(EXP / "06_final" / "final_candidates.csv")
    if final is None:
        return
    top = final.head(10)
    mols, legends = [], []
    for _, r in top.iterrows():
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            continue
        mols.append(m)
        bits = [str(r.get("chembl_id", ""))]
        for col, fmt in (("pred_triple", "pAct {:.2f}"),
                         ("cnn_affinity_primary", "CNN {:.2f}"),
                         ("vina_affinity_primary", "Vina {:.2f}")):
            if col in r and pd.notna(r[col]):
                bits.append(fmt.format(r[col]))
        legends.append(" | ".join(bits))
    if not mols:
        return
    img = Draw.MolsToGridImage(mols, molsPerRow=4, subImgSize=(300, 220),
                               legends=legends, returnPNG=False)
    path = FIG / "fig10_final_structures.png"
    img.save(path)
    INDEX.append(dict(file=path.name,
                      caption="최종 선정 후보 화합물의 2D 구조와 핵심 지표",
                      source="10_unified/final_candidates.csv"))
    print(f"  {path.name}")


def fig_solubility() -> None:
    """ESOL 모델의 예측 분포와 판정 경계 부근의 불확실성."""
    sol = read(EXP / "08_solubility" / "solubility.parquet")
    card = EXP / "08_solubility" / "model_card.json"
    if sol is None:
        return
    mae = None
    if card.exists():
        m = json.loads(card.read_text(encoding="utf-8")).get("metrics", {})
        mae = m.get("cv", {}).get("mae")

    s = sol.sample(min(200000, len(sol)), random_state=2026)
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 3.6),
                               gridspec_kw={"width_ratios": [1.3, 1]})
    a.hist(s["pred_logS"], bins=80, color=TEAL, alpha=0.85)
    a.axvline(-4, color="black", lw=1.4)
    a.text(-3.9, a.get_ylim()[1] * 0.92, "판정 기준 -4", fontsize=8.5)
    if mae:
        a.axvspan(-4 - mae, -4 + mae, color=CORAL, alpha=0.18)
        n_amb = int(((sol["pred_logS"] >= -4 - mae) &
                     (sol["pred_logS"] <= -4 + mae)).sum())
        a.text(-4 - mae, a.get_ylim()[1] * 0.78,
               f"MAE +/-{mae:.2f} 구간\n{n_amb:,}개 ({n_amb/len(sol)*100:.1f}%)\n판정 뒤집힐 수 있음",
               fontsize=7.5, color=CORAL)
    a.set_xlabel("예측 logS (log10 mol/L)"); a.set_ylabel("화합물 수")
    a.set_title("용해도 예측 분포와 판정 경계")
    thousands(a)

    keep = sol["keep_logS_ge_neg4"] == 1
    b.bar(["유지", "제외"], [int(keep.sum()), int((~keep).sum())],
          color=[TEAL, SLATE], width=0.55)
    for i, v in enumerate([int(keep.sum()), int((~keep).sum())]):
        b.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=9)
    b.set_ylabel("화합물 수"); b.set_title("용해도 게이트 결과")
    thousands(b)
    save(fig, "fig12_solubility", "예측 logS 분포와 모델 오차로 인한 경계 불확실성",
         "08_solubility/solubility.parquet, 08_solubility/model_card.json")


def fig_admet_calibration() -> None:
    """참조 약물로 ADMET 임계값을 보정한 근거."""
    ref = read(EXP / "03_admet" / "reference_drug_admet.csv")
    cal = read(EXP / "03_admet" / "gate_calibration.csv")
    if ref is None or cal is None:
        return
    cols = [c for c in ["hERG", "DILI", "AMES", "CYP2D6_Veith",
                        "Carcinogens_Lagunin"] if c in ref.columns]
    if not cols:
        return
    fig, ax = plt.subplots(figsize=(7.4, 3.8))
    data = [pd.to_numeric(ref[c], errors="coerce").dropna() for c in cols]
    parts = ax.violinplot(data, showmedians=True, widths=0.75)
    for pc in parts["bodies"]:
        pc.set_facecolor(TEAL); pc.set_alpha(0.5)
    for i, d in enumerate(data, 1):
        ax.scatter([i] * len(d), d, s=14, color=SLATE, zorder=3, alpha=0.75)
    ax.axhline(0.70, color=CORAL, lw=1.4, ls="--")
    ax.text(0.6, 0.72, "통상 기준 0.70", color=CORAL, fontsize=8.5)
    ax.set_xticks(range(1, len(cols) + 1), cols, rotation=15, ha="right")
    ax.set_ylabel("ADMET-AI 예측 확률")
    ax.set_title("승인·임상 EGFR 저해제 12종의 ADMET 예측")
    save(fig, "fig13_admet_calibration",
         "hERG·DILI는 EGFR 저해제 계열 전체가 높아 통상 기준으로는 참조 약물도 모두 탈락한다",
         "03_admet/reference_drug_admet.csv, 03_admet/gate_calibration.csv")


def fig_dock_selectivity() -> None:
    """삼중변이(6LUD) 대 야생형(6JXT) 도킹 선택성."""
    d = read(EXP / "10_unified" / "docking" / "docking.csv")
    if d is None or "cnn_affinity_triple" not in d.columns:
        return
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.8, 3.8))
    if "cnn_affinity_wt" in d.columns:
        a.scatter(d["cnn_affinity_wt"], d["cnn_affinity_triple"], s=10,
                  alpha=0.35, color=SLATE, edgecolors="none")
        lo = float(min(d["cnn_affinity_wt"].min(), d["cnn_affinity_triple"].min()))
        hi = float(max(d["cnn_affinity_wt"].max(), d["cnn_affinity_triple"].max()))
        a.plot([lo, hi], [lo, hi], color="black", lw=0.8, ls=":")
        a.fill_between([lo, hi], [lo, hi], hi, color=TEAL, alpha=0.08)
        a.text(lo + 0.1, hi - 0.2, "삼중변이 선택적", color=TEAL, fontsize=8.5)
        a.set_xlabel("CNN 결합력 — 야생형 6JXT")
        a.set_ylabel("CNN 결합력 — 삼중변이 6LUD")
        a.set_title("구조 기반 선택성")
    if "pred_triple" in d.columns:
        b.scatter(d["pred_triple"], d["cnn_affinity_triple"], s=10, alpha=0.35,
                  color=TEAL, edgecolors="none")
        rho = d["pred_triple"].corr(d["cnn_affinity_triple"], method="spearman")
        b.set_xlabel("ML 예측 pAct (리간드 기반)")
        b.set_ylabel("CNN 결합력 (구조 기반)")
        b.set_title(f"두 접근의 일치도 (Spearman ρ = {rho:.3f})")
    save(fig, "fig14_dock_selectivity",
         "리간드 기반 예측과 구조 기반 도킹은 서로 독립적인 근거를 준다",
         "10_unified/docking/docking.csv")


def main() -> None:
    print("rendering figures ...")
    for fn in (fig_funnel, fig_variant_data, fig_model_benchmark, fig_oof_scatter,
               fig_property_space, fig_selectivity, fig_admet, fig_docking,
               fig_generative, fig_solubility, fig_admet_calibration,
               fig_dock_selectivity, fig_final_structures):
        try:
            fn()
        except Exception as e:
            print(f"  [skip] {fn.__name__}: {e}")
    pd.DataFrame(INDEX).to_csv(FIG / "figures_index.csv", index=False,
                               encoding="utf-8-sig")
    print(f"\n{len(INDEX)} figures -> experiment/figures/")


if __name__ == "__main__":
    main()


