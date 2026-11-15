"""Count-model robustness: Poisson pseudo-maximum likelihood on a drug class panel.

    python3 scripts/ppml_real.py                          # diabetes, full run
    python3 scripts/ppml_real.py --sample 0.05            # dry run on 5% of prescribers
    python3 scripts/ppml_real.py --class anticoagulant    # the replication class

Writes ``results/ppml.json`` for diabetes and ``results/ppml_<class>.json`` for
any other class. The log-linear estimates in ``results/estimates.json`` and
``results/replication_<class>.json`` are untouched.

The primary estimate is a log-linear regression on cells at or above Part D's
11-claim floor. Two things could bias it: heteroskedasticity, which makes the
log of a mean differ from the mean of a log (Santos Silva and Tenreyro 2006),
and dropping every cell below the floor. PPML answers the first directly. For
the second, a suppressed cell holds between 0 and 10 claims, and neither value
is known, so the full grid is run twice: with every suppressed cell at 0 and
at 10. If the payment effect has the same sign and similar size at both
extremes, suppression does not drive it.

Every specification here is round 6: chosen before this script was first run.
The other classes run the same specifications with the same code, unchanged.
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
from rxinc.ppml import ppml_hdfe  # noqa: E402

YEARS = list(range(2019, 2025))
THREE_WAY = ("physician_year", "drug_year", "physician_drug")
MIN_FAMILY_PEAK_CLAIMS = 100_000
FLOOR = 11


def pct(b: float) -> float:
    return 100.0 * (math.exp(b) - 1.0)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", type=float, default=1.0)
    ap.add_argument("--op-dir", default="data/raw")
    ap.add_argument("--class", dest="klass", default="diabetes")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    klass = args.klass
    out_rel = args.out or ("results/ppml.json" if klass == "diabetes" else f"results/ppml_{klass}.json")

    t0 = time.time()
    claims, attrs = load_part_d([ROOT / f"data/raw/{klass}_dy{y}.csv" for y in YEARS], klass=klass)
    pay = load_payments({y: ROOT / args.op_dir / f"openpayments_{klass}_{y}.csv" for y in YEARS}, klass=klass)
    peak = claims.groupby(["family", "year"])["claims"].sum().groupby("family").max()
    families = sorted(peak[peak >= MIN_FAMILY_PEAK_CLAIMS].index)
    if args.sample < 1.0:
        rng = np.random.default_rng(20261004)
        npis = claims["npi"].unique()
        keep = set(rng.choice(npis, size=int(len(npis) * args.sample), replace=False))
        claims, attrs, pay = claims[claims.npi.isin(keep)], attrs[attrs.npi.isin(keep)], pay[pay.npi.isin(keep)]
    phys, report = build_drug_panel(claims, attrs, pay, families=families, population="physician")
    phys = phys[phys["exposure_known"]]
    print(f"panel {len(phys):,} cells, {int(phys.any_rx.sum()):,} observed ({time.time()-t0:.0f}s)", flush=True)

    results = []

    def record(label, est, kind, note=""):
        row = {"spec": label, "round": 6, "kind": kind, "coef": est.coef, "se": est.se,
               "ci_low": est.ci95[0], "ci_high": est.ci95[1], "pct": pct(est.coef),
               "n_obs": est.n_obs, "n_clusters": est.n_clusters, "extra": est.extra, "note": note}
        results.append(row)
        print(f"  {label:58s} {est.coef:+.4f} (se {est.se:.4f}) {row['pct']:+5.1f}%  n={est.n_obs:>9,}  "
              f"[{time.time()-t0:.0f}s]", flush=True)

    obs = phys[phys["any_rx"] == 1]
    source = "estimates.json" if klass == "diabetes" else f"replication_{klass}.json"
    record(f"log OLS, observed cells (as in {source})",
           triple_diff(obs, outcome="log_rx", treatment="pay_any", absorb=THREE_WAY), "ols")
    record("PPML, observed cells",
           ppml_hdfe(obs, outcome="claims", treatment="pay_any", absorb=THREE_WAY), "ppml")
    record("PPML, observed cells + next year's payment",
           ppml_hdfe(obs.dropna(subset=["pay_any_lead"]), outcome="claims", treatment="pay_any",
                     controls=("pay_any_lead",), absorb=THREE_WAY), "ppml",
           note="falsification: next year's payment should not predict this year's claims")
    for fill in (0.0, float(FLOOR - 1)):
        grid = phys.copy()
        grid["claims_filled"] = np.where(grid["any_rx"] == 1, grid["claims"], fill)
        record(f"PPML, full grid, suppressed cells at {fill:g} claims",
               ppml_hdfe(grid, outcome="claims_filled", treatment="pay_any", absorb=THREE_WAY), "ppml",
               note="bound: a suppressed cell holds 0 to 10 claims")
        del grid

    out = {"generated": time.strftime("%Y-%m-%d"), "class": klass, "sample": args.sample,
           "rounds": {"6": "count-model robustness, chosen before the first run"},
           "panel": {"n_rows": int(len(phys)), "n_observed": int(phys.any_rx.sum())},
           "estimates": results}
    path = ROOT / out_rel
    path.write_text(json.dumps(out, indent=2, default=float))
    print(f"wrote {path.relative_to(ROOT)}  total {time.time()-t0:.0f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
