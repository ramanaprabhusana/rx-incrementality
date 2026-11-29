"""Leave-one-out stability of the headline payment effect.

    python3 scripts/leave_one_out.py                 # diabetes, full run
    python3 scripts/leave_one_out.py --sample 0.05   # dry run on 5% of prescribers
    python3 scripts/leave_one_out.py --class anticoagulant    # the replication class

Writes ``results/leave_one_out.json`` for diabetes and ``results/leave_one_out_<class>.json``
for any other class. ``results/estimates.json`` and the replication files are untouched.

The headline is one coefficient pooled over many drugs and six years, so a single
drug or a single year could be carrying it. This is a routine influence check: the
headline regression (log claims on the payment indicator, observed cells, with
physician-year, drug-year and physician-drug fixed effects) is run again without
each drug family in turn and without each calendar year in turn. Nothing else
changes. Every specification here is round 7: chosen before this script was first
run, and every drug family and year in the sample is reported.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rxinc.drugdata import build_drug_panel, load_part_d, load_payments  # noqa: E402
from rxinc.estimators import triple_diff  # noqa: E402

YEARS = list(range(2019, 2025))
THREE_WAY = ("physician_year", "drug_year", "physician_drug")
MIN_FAMILY_PEAK_CLAIMS = 100_000


def pct(b: float) -> float:
    return 100.0 * (math.exp(b) - 1.0)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", type=float, default=1.0)
    ap.add_argument("--class", dest="klass", default="diabetes")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    klass = args.klass
    out_rel = args.out or ("results/leave_one_out.json" if klass == "diabetes"
                           else f"results/leave_one_out_{klass}.json")

    t0 = time.time()
    claims, attrs = load_part_d([ROOT / f"data/raw/{klass}_dy{y}.csv" for y in YEARS], klass=klass)
    pay = load_payments({y: ROOT / f"data/raw/openpayments_{klass}_{y}.csv" for y in YEARS}, klass=klass)
    peak = claims.groupby(["family", "year"])["claims"].sum().groupby("family").max()
    families = sorted(peak[peak >= MIN_FAMILY_PEAK_CLAIMS].index)
    if args.sample < 1.0:
        rng = np.random.default_rng(20261004)
        npis = claims["npi"].unique()
        keep = set(rng.choice(npis, size=int(len(npis) * args.sample), replace=False))
        claims, attrs, pay = claims[claims.npi.isin(keep)], attrs[attrs.npi.isin(keep)], pay[pay.npi.isin(keep)]
    phys, _ = build_drug_panel(claims, attrs, pay, families=families, population="physician")
    phys = phys[phys["exposure_known"]]
    obs = phys[phys["any_rx"] == 1]
    print(f"{len(obs):,} observed cells, {len(families)} drug families ({time.time()-t0:.0f}s)", flush=True)

    def fit(label, frame, dropped):
        est = triple_diff(frame, outcome="log_rx", treatment="pay_any", absorb=THREE_WAY)
        row = {"spec": label, "round": 7, "dropped": dropped, "coef": est.coef, "se": est.se,
               "ci_low": est.ci95[0], "ci_high": est.ci95[1], "pct": pct(est.coef),
               "n_obs": est.n_obs, "n_clusters": est.n_clusters}
        print(f"  {label:32s} {est.coef:+.4f} (se {est.se:.4f}) {row['pct']:+5.1f}%  n={est.n_obs:>9,}  "
              f"[{time.time()-t0:.0f}s]", flush=True)
        return row

    full = fit("all drugs, all years", obs, None)
    by_drug = [fit(f"without {f}", obs[obs["family"] != f], f) for f in families]
    by_year = [fit(f"without {y}", obs[obs["year"] != y], y) for y in YEARS]

    out = {"generated": time.strftime("%Y-%m-%d"), "class": klass, "sample": args.sample,
           "rounds": {"7": "leave one drug family or one year out, chosen before the first run"},
           "full": full, "without_drug": by_drug, "without_year": by_year}
    path = ROOT / out_rel
    path.write_text(json.dumps(out, indent=2, default=float))
    print(f"wrote {path.relative_to(ROOT)}  total {time.time()-t0:.0f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
