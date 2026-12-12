"""ADMET 게이트 임계값을 승인·임상 단계 EGFR 저해제로 보정한다.

문제
  초기 게이트(hERG < 0.70)는 25,000개 중 20,941개(84%)를 제거했다. 키나아제
  저해제는 소수성 아민 구조가 많아 hERG 예측이 구조적으로 높게 나오는 계열이라,
  실제로 시판 중인 약도 같은 기준에서 탈락한다.

방법
  이미 사람에게 투여되고 있는 EGFR 저해제 12종을 ADMET-AI로 예측한 뒤,
  그 분포를 보고 임계값을 정한다. **기준은 "참조 약물이 통과하는 값"** 으로
  잡는다. 임의의 둥근 숫자를 쓰지 않는다.

Run:  .venv-admet\Scripts\python.exe experiment/code/s19_calibrate_admet.py
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("PYTHONIOENCODING", "utf-8")

import pandas as pd


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "experiment").is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
OUT = ROOT / "experiment" / "03_admet"
OUT.mkdir(parents=True, exist_ok=True)

# 임상에서 실제로 쓰이거나 임상시험에 올라간 EGFR 저해제.
# 이들이 통과하지 못하는 기준은 너무 빡빡한 기준이다.
REFERENCE = {
    "Gefitinib (1세대, 승인)": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
    "Erlotinib (1세대, 승인)": "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1",
    "Icotinib (1세대, 승인)": "C#Cc1cccc(Nc2ncnc3cc4c(cc23)OCCOCCOCCO4)c1",
    "Afatinib (2세대, 승인)": "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1",
    "Dacomitinib (2세대, 승인)": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1NC(=O)/C=C/CN1CCCCC1",
    "Neratinib (2세대, 승인)": "CCOc1cc2ncc(C#N)c(Nc3ccc(OCc4ccccn4)c(Cl)c3)c2cc1NC(=O)/C=C/CN(C)C",
    "Osimertinib (3세대, 승인)": "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
    "Lazertinib (3세대, 승인)": "C=CC(=O)Nc1cc(Nc2nccc(-n3cc(CN(C)C)c(-c4ccccc4)n3)n2)c(OC)cc1N1CCOCC1",
    "Aumolertinib (3세대, 승인)": "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C4CC4)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
    "Mobocertinib (3세대, 승인)": "C=CC(=O)Nc1cc(Nc2ncc(C(=O)OC(C)C)c(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
    "BLU-945 (4세대, 임상)": "CO[C@@H]1CCN(c2nccc(Nc3cc4c(C(C)C)ccc(N5C[C@H](CS(C)(=O)=O)[C@H]5C)c4cn3)n2)C[C@@H]1F",
    "CH7233163 (4세대, 전임상)": "CC(C)n1c2cc(Nc3ccnc(-c4cnn(S(=O)(=O)C5CC5)c4)n3)ncc2c2c(OCC(F)(F)F)cc(N3CCN(C)CC3)cc21",
}

# 보정 대상 엔드포인트. direction=high_is_bad 이면 값이 클수록 위험하다.
ENDPOINTS = [
    ("hERG", "hERG 억제 위험", "high_is_bad"),
    ("DILI", "간독성", "high_is_bad"),
    ("AMES", "변이원성", "high_is_bad"),
    ("CYP3A4_Veith", "CYP3A4 억제", "high_is_bad"),
    ("CYP2D6_Veith", "CYP2D6 억제", "high_is_bad"),
    ("ClinTox", "임상 독성", "high_is_bad"),
    ("Carcinogens_Lagunin", "발암성", "high_is_bad"),
    ("HIA_Hou", "장관 흡수", "low_is_bad"),
    ("Bioavailability_Ma", "생체이용률", "low_is_bad"),
]

MARGIN = 0.05  # 참조 약물 최댓값에 주는 여유


def main() -> None:
    from admet_ai import ADMETModel

    names = list(REFERENCE)
    smiles = [REFERENCE[n] for n in names]
    print(f"참조 EGFR 저해제 {len(names)}종 예측 중 ...", flush=True)

    model = ADMETModel()
    pred = model.predict(smiles=smiles).reset_index(drop=True)
    pred.insert(0, "drug", names)
    pred.to_csv(OUT / "reference_drug_admet.csv", index=False,
                encoding="utf-8-sig")

    rows, gates = [], []
    for col, label, direction in ENDPOINTS:
        if col not in pred.columns:
            rows.append(dict(endpoint=col, label=label, status="컬럼 없음"))
            continue
        v = pd.to_numeric(pred[col], errors="coerce").dropna()
        if direction == "high_is_bad":
            thr = round(min(1.0, float(v.max()) + MARGIN), 3)
            rule = f"< {thr}"
            n_fail_old = int((v >= 0.70).sum()) if col in ("hERG", "DILI", "AMES") else None
        else:
            thr = round(max(0.0, float(v.min()) - MARGIN), 3)
            rule = f"> {thr}"
            n_fail_old = None
        rows.append(dict(endpoint=col, label=label, direction=direction,
                         ref_min=round(float(v.min()), 3),
                         ref_median=round(float(v.median()), 3),
                         ref_max=round(float(v.max()), 3),
                         calibrated_threshold=thr, rule=rule,
                         n_reference_failing_old_0_70=n_fail_old))
        gates.append(dict(label=label, column=col, direction=direction,
                          threshold=thr))

    tab = pd.DataFrame(rows)
    tab.to_csv(OUT / "gate_calibration.csv", index=False, encoding="utf-8-sig")
    (OUT / "gates_calibrated.json").write_text(
        json.dumps(dict(margin=MARGIN, reference_n=len(names), gates=gates),
                   indent=2, ensure_ascii=False), encoding="utf-8")

    print("\n참조 약물 기준 보정 결과")
    show = [c for c in ["label", "ref_min", "ref_median", "ref_max",
                        "calibrated_threshold", "rule"] if c in tab.columns]
    print(tab[show].to_string(index=False))

    if "hERG" in pred.columns:
        h = pd.to_numeric(pred["hERG"], errors="coerce")
        bad = pred.loc[h >= 0.70, "drug"].tolist()
        print(f"\n기존 기준(hERG < 0.70)으로는 참조 약물 {len(bad)}/{len(pred)}종이 "
              f"탈락한다:")
        for b in bad:
            print(f"  - {b}")

    print(f"\n-> {(OUT / 'gate_calibration.csv').relative_to(ROOT)}")
    print(f"-> {(OUT / 'gates_calibrated.json').relative_to(ROOT)}")


if __name__ == "__main__":
    main()
