"""Stage 4 - ADMET profiling of the activity-ranked shortlist.

Runs in the SEPARATE .venv-admet environment (ADMET-AI pins chemprop 1.x):

    .venv-admet\\Scripts\\python.exe src/s04_admet.py --input <parquet/csv> --n 20000

Predicts 41 TDC ADMET endpoints plus physicochemical properties, then applies a
transparent, literature-anchored gate so the report can show exactly how many
compounds each liability removed.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("PYTHONIOENCODING", "utf-8")

import pandas as pd

def _repo_root() -> Path:
    """Walk up until the experiment/ folder is found, so the scripts keep
    working regardless of where inside the repository they live."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / 'experiment').is_dir():
            return parent
    return here.parents[1]


ROOT = _repo_root()
OUT = ROOT / "experiment" / "03_admet"
OUT.mkdir(parents=True, exist_ok=True)

# Gate thresholds. Each is a soft, well-documented rule of thumb for an orally
# dosed kinase inhibitor; they are applied as an auditable cascade, not a
# black box, so the funnel figure can attribute every rejection.
GATES = [
    ("hERG 억제 위험", "hERG", lambda s: s < 0.70),
    ("간독성(DILI)", "DILI", lambda s: s < 0.70),
    ("변이원성(AMES)", "AMES", lambda s: s < 0.70),
    ("CYP3A4 억제", "CYP3A4_Veith", lambda s: s < 0.80),
    ("CYP2D6 억제", "CYP2D6_Veith", lambda s: s < 0.80),
    ("장관 흡수(HIA)", "HIA_Hou", lambda s: s > 0.50),
    ("생체이용률", "Bioavailability_Ma", lambda s: s > 0.40),
    ("수용성(AqSolDB)", "Solubility_AqSolDB", lambda s: s > -6.0),
    ("대사 안정성", "Clearance_Microsome_AZ", lambda s: s < 60.0),
    ("급성독성 LD50", "LD50_Zhu", lambda s: s > 2.0),
]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=str(ROOT / "experiment" / "02_activity" / "ranked_library.parquet"))
    ap.add_argument("--n", type=int, default=20000)
    ap.add_argument("--batch", type=int, default=2000)
    args = ap.parse_args()

    src = Path(args.input)
    df = pd.read_parquet(src) if src.suffix == ".parquet" else pd.read_csv(src)
    if "pred_pact" in df.columns:
        df = df.sort_values("pred_pact", ascending=False)
    df = df.head(args.n).reset_index(drop=True)
    smiles = df["smiles"].tolist()
    print(f"ADMET on {len(smiles):,} compounds from {src.name}", flush=True)

    from admet_ai import ADMETModel
    model = ADMETModel()

    t0 = time.time()
    chunks = []
    for i in range(0, len(smiles), args.batch):
        part = smiles[i:i + args.batch]
        res = model.predict(smiles=part)
        res = res.reset_index().rename(columns={"index": "smiles"})
        chunks.append(res)
        print(f"  {min(i + args.batch, len(smiles)):>7,}/{len(smiles):,}"
              f"  {time.time() - t0:6.0f}s", flush=True)
    adm = pd.concat(chunks, ignore_index=True)

    merged = df.merge(adm, on="smiles", how="left", suffixes=("", "_admet"))
    merged.to_parquet(OUT / "admet_predictions.parquet", index=False)

    rows, keep = [], pd.Series(True, index=merged.index)
    rows.append(dict(stage="ADMET 입력", n=int(keep.sum()), removed=0))
    for label, col, rule in GATES:
        if col not in merged.columns:
            rows.append(dict(stage=f"{label} (미사용: 컬럼없음)", n=int(keep.sum()), removed=0))
            continue
        ok = rule(pd.to_numeric(merged[col], errors="coerce")).fillna(False)
        before = int(keep.sum())
        keep &= ok
        rows.append(dict(stage=label, n=int(keep.sum()), removed=before - int(keep.sum())))

    merged["admet_pass"] = keep.astype(int)
    merged.to_parquet(OUT / "admet_predictions.parquet", index=False)
    merged[keep].to_parquet(OUT / "admet_passed.parquet", index=False)
    pd.DataFrame(rows).to_csv(OUT / "admet_funnel.csv", index=False, encoding="utf-8-sig")

    (OUT / "admet_meta.json").write_text(json.dumps({
        "input": str(src), "n_input": int(len(df)),
        "n_passed": int(keep.sum()),
        "endpoints": [c for c in adm.columns if c != "smiles"],
        "gates": [[l, c] for l, c, _ in GATES],
        "elapsed_s": round(time.time() - t0, 1),
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\npassed {int(keep.sum()):,} / {len(merged):,} in {time.time() - t0:.0f}s")
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
