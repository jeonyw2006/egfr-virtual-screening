"""통합 파이프라인 8단계 — 최종 후보 선정.

세 갈래 근거를 하나의 컨센서스 점수로 합친다.

  리간드 기반  pred_triple (XGBoost 전이학습), selectivity (삼중변이 - 야생형)
  물성·ADMET   pred_logS, QED
  구조 기반    cnn_affinity_triple (6LUD), selectivity_dock (6LUD - 6JXT)

그 뒤 Bemis-Murcko 골격이 겹치지 않도록 골라, 유사 구조만 나열되는 것을 막는다.
기존 EGFR 저해제와 지나치게 비슷한 것(Tanimoto > 임계값)은 제외한다.

Run:  python experiment/code/s23_final_select.py --n 10
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED
from rdkit.Chem import rdFingerprintGenerator as rfp
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
OUT = ROOT / "experiment" / "10_unified"
DOCK = OUT / "docking"
MORGAN = rfp.GetMorganGenerator(radius=2, fpSize=2048)

KNOWN = {
    "Gefitinib": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
    "Erlotinib": "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1",
    "Afatinib": "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1",
    "Osimertinib": "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
    "Lazertinib": "C=CC(=O)Nc1cc(Nc2nccc(-n3cc(CN(C)C)c(-c4ccccc4)n3)n2)c(OC)cc1N1CCOCC1",
    "BLU-945": "CO[C@@H]1CCN(c2nccc(Nc3cc4c(C(C)C)ccc(N5C[C@H](CS(C)(=O)=O)[C@H]5C)c4cn3)n2)C[C@@H]1F",
    "CH7233163": "CC(C)n1c2cc(Nc3ccnc(-c4cnn(S(=O)(=O)C5CC5)c4)n3)ncc2c2c(OCC(F)(F)F)cc(N3CCN(C)CC3)cc21",
    "Brigatinib": "COc1cc(N2CCC(N3CCN(C)CC3)CC2)ccc1Nc1ncc(Cl)c(Nc2ccccc2P(C)(C)=O)n1",
}

TERMS = [
    ("pred_triple", 1.0, False, "삼중변이 예측 pAct"),
    ("selectivity", 0.6, False, "야생형 대비 선택성 (리간드 기반)"),
    ("cnn_affinity_triple", 1.0, False, "GNINA CNN 결합력 (6LUD)"),
    ("cnn_score_triple", 0.4, False, "GNINA 자세 신뢰도"),
    ("selectivity_dock", 0.6, False, "야생형 대비 선택성 (구조 기반)"),
    ("qed", 0.3, False, "약물 유사도 QED"),
]


def zscore(s: pd.Series) -> pd.Series:
    sd = s.std(ddof=0)
    return (s - s.mean()) / sd if sd and np.isfinite(sd) else s * 0.0


def describe(smi: str) -> dict:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return {}
    return dict(mw=round(Descriptors.MolWt(m), 1),
                clogp=round(Crippen.MolLogP(m), 2),
                tpsa=round(Descriptors.TPSA(m), 1),
                hbd=Lipinski.NumHDonors(m), hba=Lipinski.NumHAcceptors(m),
                rotb=Lipinski.NumRotatableBonds(m),
                rings=Lipinski.RingCount(m),
                arom_rings=Lipinski.NumAromaticRings(m),
                qed=round(QED.qed(m), 3),
                scaffold=MurckoScaffold.MurckoScaffoldSmiles(mol=m) or "(acyclic)")


def similarity_to_known(smiles: list[str]) -> tuple[list[float], list[str]]:
    refs = {k: MORGAN.GetFingerprint(Chem.MolFromSmiles(v)) for k, v in KNOWN.items()}
    names, vals = list(refs), list(refs.values())
    best_s, best_n = [], []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        if m is None:
            best_s.append(np.nan); best_n.append("")
            continue
        sims = DataStructs.BulkTanimotoSimilarity(MORGAN.GetFingerprint(m), vals)
        i = int(np.argmax(sims))
        best_s.append(round(sims[i], 4)); best_n.append(names[i])
    return best_s, best_n


def rationale(r: pd.Series) -> str:
    bits = []
    if pd.notna(r.get("pred_triple")):
        bits.append(f"삼중변이 예측 pAct {r['pred_triple']:.2f}")
    if pd.notna(r.get("selectivity")):
        bits.append(f"리간드 선택성 {r['selectivity']:+.2f}")
    if pd.notna(r.get("cnn_affinity_triple")):
        bits.append(f"CNN 결합력 {r['cnn_affinity_triple']:.2f}")
    if pd.notna(r.get("cnn_score_triple")):
        bits.append(f"자세 신뢰도 {r['cnn_score_triple']:.2f}")
    if pd.notna(r.get("selectivity_dock")):
        bits.append(f"구조 선택성 {r['selectivity_dock']:+.2f}")
    if pd.notna(r.get("pred_logS")):
        bits.append(f"예측 logS {r['pred_logS']:.2f}")
    if pd.notna(r.get("max_sim_to_known")):
        bits.append(f"기존약 최대 유사도 {r['max_sim_to_known']:.2f}"
                    f"({r.get('most_similar_drug', '')})")
    return " · ".join(bits)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--max-sim-known", type=float, default=0.80)
    args = ap.parse_args()

    src = DOCK / "docking.csv"
    if not src.exists():
        raise SystemExit(f"도킹 결과 없음: {src}  (s22 를 먼저 끝내라)")
    df = pd.read_csv(src, encoding="utf-8-sig")
    print(f"도킹 성공 {len(df):,}개에서 선정 시작")

    desc = pd.DataFrame([describe(s) for s in df["smiles"]])
    for c in desc.columns:
        df[c] = desc[c] if c not in df.columns else df[c].fillna(desc[c])

    sims, names = similarity_to_known(df["smiles"].tolist())
    df["max_sim_to_known"] = sims
    df["most_similar_drug"] = names

    used, weights = [], []
    for col, w, _, label in TERMS:
        if col in df.columns and df[col].notna().any():
            used.append((col, w, label))
            weights.append(w)
    mat = pd.concat([zscore(df[c]) for c, _, _ in used], axis=1).fillna(0.0)
    df["consensus"] = (mat.to_numpy() * np.asarray(weights)).sum(axis=1) / sum(weights)
    print("컨센서스 항목: " + ", ".join(f"{l}(w={w})" for _, w, l in used))

    pool = df[df["max_sim_to_known"] <= args.max_sim_known].copy()
    print(f"기존약 유사도 ≤ {args.max_sim_known} 필터: {len(df):,} -> {len(pool):,}")

    picked, seen = [], set()
    for _, r in pool.sort_values("consensus", ascending=False).iterrows():
        sc = r.get("scaffold") or "(acyclic)"
        if sc in seen:
            continue
        seen.add(sc)
        picked.append(r)
        if len(picked) >= args.n:
            break
    final = pd.DataFrame(picked).reset_index(drop=True)
    final.insert(0, "rank", np.arange(1, len(final) + 1))
    final["rationale"] = final.apply(rationale, axis=1)

    cols = [c for c in ["rank", "chembl_id", "smiles", "scaffold", "consensus",
                        "pred_triple", "pred_wt", "selectivity",
                        "affinity_triple", "cnn_score_triple", "cnn_affinity_triple",
                        "affinity_wt", "cnn_affinity_wt", "selectivity_dock",
                        "pred_logS", "mw", "clogp", "tpsa", "hbd", "hba", "rotb",
                        "rings", "arom_rings", "qed",
                        "max_sim_to_known", "most_similar_drug", "rationale"]
            if c in final.columns]
    final[cols].round(4).to_csv(OUT / "final_candidates.csv", index=False,
                                encoding="utf-8-sig")
    pool.round(4).to_csv(OUT / "candidate_pool.csv", index=False,
                         encoding="utf-8-sig")

    counts = pd.DataFrame([
        dict(step=8, stage="최종 후보 선정 (컨센서스 + 골격 다양성)",
             input=len(df), passed=len(final), excluded=len(df) - len(final),
             exclude_reason="not_selected_consensus_or_duplicate_scaffold")
    ])
    counts.to_csv(OUT / "counts_final.csv", index=False, encoding="utf-8-sig")

    (OUT / "final_meta.json").write_text(json.dumps({
        "consensus_terms": [{"column": c, "weight": w, "label": l}
                            for c, w, l in used],
        "max_sim_to_known": args.max_sim_known,
        "n_docked": int(len(df)), "n_pool": int(len(pool)),
        "n_final": int(len(final)),
        "n_scaffolds": int(final["scaffold"].nunique()) if len(final) else 0,
        "note": "모든 값은 예측이며 실험 측정값이 아니다.",
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    show = [c for c in ["rank", "chembl_id", "pred_triple", "selectivity",
                        "cnn_affinity_triple", "cnn_score_triple",
                        "selectivity_dock", "qed", "max_sim_to_known"]
            if c in final.columns]
    print(f"\n최종 {len(final)}개 / 골격 {final['scaffold'].nunique()}종")
    print(final[show].round(3).to_string(index=False))
    print(f"\n-> {(OUT / 'final_candidates.csv').relative_to(ROOT)}")


if __name__ == "__main__":
    main()
