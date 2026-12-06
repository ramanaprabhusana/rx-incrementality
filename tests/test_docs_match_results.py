"""The numbers quoted in the README and results page must match the results files.

Documentation drifts: an estimate is re-run, a table is edited by hand, and a
figure that was right last month is quietly wrong. Each claim below is derived
from ``results/estimates.json`` or ``results/sensitivity.json``, formatted the
way the documents quote it, and looked up in the text. Changing a result
without updating the prose, or the prose without the result, fails here.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
README, RESULTS = "README.md", "docs/results.md"
REPLICATION = "docs/replication-anticoagulants.md"
PLAIN = "docs/plain-language.md"
ROBUST = "docs/robustness.md"
BOTH = (README, RESULTS)


@pytest.fixture(scope="module")
def est():
    return json.loads((ROOT / "results/estimates.json").read_text())


@pytest.fixture(scope="module")
def sens():
    return json.loads((ROOT / "results/sensitivity.json").read_text())


@pytest.fixture(scope="module")
def docs():
    # Collapse whitespace so a number is found even where the prose wraps mid-phrase.
    names = (*BOTH, "docs/data-sources.md", REPLICATION, PLAIN, ROBUST)
    return {name: re.sub(r"\s+", " ", (ROOT / name).read_text()) for name in names}


def pct(b: float) -> float:
    return 100.0 * math.expm1(b)


def spec(est, label: str, population: str = "physician") -> dict:
    rows = [r for r in est["estimates"] if r["spec"] == label and r["population"] == population]
    assert len(rows) == 1, f"expected exactly one estimate labelled {label!r}, found {len(rows)}"
    return rows[0]


def effect(row: dict) -> str:
    return f"{pct(row['coef']):+.1f}%"


def interval(row: dict) -> str:
    lo, hi = pct(row["ci_low"]), pct(row["ci_high"])
    return f"{lo:.1f} to {hi:.1f}%" if lo > 0 else f"{lo:.1f} to {hi:+.1f}%"


def require(docs, text: str, where) -> None:
    for name in (where,) if isinstance(where, str) else where:
        assert text in docs[name], f"{name} does not quote {text!r}"


def test_sample_sizes(est, docs):
    phys, npp, unbal = (est["panels"][k] for k in ("physician", "npp", "physician_unbalanced"))
    require(docs, f"{phys['n_physicians']:,}", BOTH)
    for value in (phys["n_rows"], phys["n_observed"], phys["n_clean_onset_pairs"], phys["n_never_paid_pairs"],
                  npp["n_physicians"], npp["n_rows_exposure_known"], unbal["n_physicians"]):
        require(docs, f"{value:,}", RESULTS)
    require(docs, f"{100 * phys['share_paid_cells']:.1f}%", RESULTS)


def test_headline_estimates(est, docs):
    main = spec(est, "intensive: log claims ~ paid")
    require(docs, f"**{effect(main)}**", BOTH)
    require(docs, interval(main), RESULTS)
    lo, hi = pct(main["ci_low"]), pct(main["ci_high"])
    assert f"95% CI {lo:.1f} to {hi:.1f}%" in docs[README]

    lead = spec(est, "3-way: all three + next year's payment")
    require(docs, f"**{effect(lead)}**", README)
    require(docs, f"| {effect(lead)} | {interval(lead)} |", RESULTS)

    floor = spec(est, "intensive, pairs above the floor in every year")
    require(docs, f"({effect(floor)})", BOTH)
    require(docs, f"| {effect(floor)} | {interval(floor)} |", RESULTS)

    dollars = spec(est, "intensive: log claims ~ log(1 + $)")
    require(docs, f"| {effect(dollars)} | {interval(dollars)} |", RESULTS)

    adopt = spec(est, "extensive: prescribes at >= 11 claims ~ paid")
    require(docs, f"+{100 * adopt['coef']:.1f} points | {100 * adopt['ci_low']:.1f} to {100 * adopt['ci_high']:.1f} |",
            RESULTS)
    require(docs, f"+{100 * adopt['coef']:.1f} point estimate", README)


def test_specification_comparison(est, docs):
    rows = [("2-way: physician-year + drug-year", "Physician-year + drug-year"),
            ("published: physician-drug + drug-year", "Physician-drug + drug-year (Carey, Lieber and Miller)"),
            ("3-way: all three", "**All three**")]
    for label, name in rows:
        base = spec(est, label)
        extra = spec(est, f"{label} + next year's payment")["extra"]
        lead, se = extra["pay_any_lead"], extra["pay_any_lead_se"]
        bold = "**" if name.startswith("**") else ""
        require(docs, f"| {name} | {bold}{effect(base)}{bold} | {bold}{lead:+.3f} (SE {se:.3f}){bold} |", RESULTS)
        # The figures' alt text quotes both series without signs.
        require(docs, f"{pct(base['coef']):.1f}", BOTH)
        require(docs, f"{pct(lead):.1f}", BOTH)
    naive = spec(est, "2-way: physician-year + drug-year")
    require(docs, effect(naive), README)
    residual = spec(est, "3-way: all three + next year's payment")["extra"]
    require(docs, f"({residual['pay_any_lead']:+.3f}, SE {residual['pay_any_lead_se']:.3f})", BOTH)


def test_event_study_paths(est, docs):
    studies = est["event_studies"]
    claims, pooled = studies["physician"]["cohort (Sun-Abraham)"], studies["physician"]["pooled dummies"]
    adoption = studies["physician_extensive"]["cohort (Sun-Abraham)"]
    pooled_by_period = dict(zip(pooled["rel_periods"], pooled["coefs"], strict=True))
    for rel, c_claims, c_adopt in zip(claims["rel_periods"], claims["coefs"], adoption["coefs"], strict=True):
        middle = f"{pct(pooled_by_period[rel]):+.1f}%" if rel in pooled_by_period else ""
        row = f"| {rel:+d} |" if rel > 0 else f"| {rel} |"
        found = re.search(re.escape(row) + r" \**" + re.escape(f"{pct(c_claims):+.1f}%") + r"\** \| "
                          + re.escape(middle) + r" ?\| " + re.escape(f"{100 * c_adopt:+.2f} pt") + r" \|",
                          docs[RESULTS])
        assert found, f"event-study row for year {rel} does not match the results file"
    require(docs, f"p = {claims['pretrend_p']:.2f}", BOTH)
    require(docs, f"p = {pooled['pretrend_p']:.2f}", RESULTS)
    assert adoption["pretrend_p"] < 0.001
    by_period = dict(zip(claims["rel_periods"], claims["coefs"], strict=True))
    require(docs, f"{pct(by_period[0]):+.1f}% in the year of first payment to {pct(by_period[2]):+.1f}% two years",
            README)
    npp = studies["npp"]["cohort (Sun-Abraham)"]
    require(docs, f"(p = {npp['pretrend_p']:.2f})", RESULTS)


def test_trend_adjusted_estimates(est, docs):
    claims = est["event_studies"]["physician"]["cohort (Sun-Abraham)"]["detrended"]
    adoption = est["event_studies"]["physician_extensive"]["cohort (Sun-Abraham)"]["detrended"]
    # Standard error carried to the percent scale by the delta method.
    se_pct = 100 * math.exp(claims["post_average"]) * claims["post_average_se"]
    require(docs, f"**{pct(claims['post_average']):+.1f}%** (SE {se_pct:.1f})", RESULTS)
    require(docs, f"**{100 * adoption['post_average']:+.2f} pt** (SE {100 * adoption['post_average_se']:.2f})", RESULTS)
    require(docs, f"{100 * adoption['slope']:+.2f} pt (SE {100 * adoption['slope_se']:.2f})", RESULTS)


def test_heterogeneity_and_robustness(est, docs):
    table = {
        "class: GLP-1": "GLP-1 agents", "class: SGLT2": "SGLT2 inhibitors", "class: DPP-4": "DPP-4 inhibitors",
        "GLP-1, 2019-2021": "GLP-1, 2019 to 2021", "GLP-1, 2022-2024": "GLP-1, 2022 to 2024",
        "GLP-1, 2022-2024, excluding Mounjaro": "GLP-1, 2022 to 2024, excluding Mounjaro",
        "specialty: Family or general practice": "Family or general practice",
        "specialty: Internal medicine": "Internal medicine", "specialty: Endocrinology": "Endocrinology",
        "specialty: Cardiology": "Cardiology", "specialty: Nephrology": "Nephrology",
        "paid last year": "Paid last year rather than this year",
        "payment >= $25": "Payment of at least $25", "payment >= $100": "Payment of at least $100",
        "paid + same-city peer share paid": "Controlling for same-city peer exposure",
        "paid + paid about another drug by same manufacturer":
            "Controlling for payments about the same manufacturer's other drugs",
        "all classes excluding Mounjaro (launch)": "Excluding Mounjaro",
        "food only vs any non-food (speaker, consulting, travel)": "Food and beverage only",
    }
    for label, name in table.items():
        row = spec(est, label)
        require(docs, f"| {name} | {effect(row)} | {interval(row)} |", RESULTS)
    for label, name in {"specialty: Nurse practitioner": "Nurse practitioners, 2021 to 2024",
                        "specialty: Physician assistant": "Physician assistants, 2021 to 2024"}.items():
        row = spec(est, label, "npp")
        require(docs, f"| {name} | {effect(row)} | {interval(row)} |", RESULTS)

    for label in ("class: GLP-1", "class: SGLT2", "GLP-1, 2022-2024, excluding Mounjaro"):
        require(docs, effect(spec(est, label)), README)
    npp = spec(est, "non-physician practitioners, 2021-2024: intensive", "npp")
    require(docs, f"({effect(npp)})", README)
    require(docs, f"{effect(npp)} overall", RESULTS)

    food = spec(est, "food only vs any non-food (speaker, consulting, travel)")
    nonfood = f"{pct(food['extra']['pay_nonfood_any']):+.1f}%"
    require(docs, f"({nonfood} against {effect(food)})", README)
    require(docs, f"| Any speaker, consulting or travel payment | {nonfood} |", RESULTS)

    specialties = [pct(r["coef"]) for r in est["estimates"]
                   if r["spec"].startswith("specialty:") and r["population"] == "physician"]
    require(docs, f"({min(specialties):.1f}% to {max(specialties):.1f}%)", README)
    require(docs, f"between +{min(specialties):.1f}% and +{max(specialties):.1f}%", RESULTS)

    other = spec(est, "paid + paid about another drug by same manufacturer")["extra"]
    require(docs, f"by {abs(pct(other['pay_same_mfr_other'])):.1f}% (SE {100 * other['pay_same_mfr_other_se']:.1f}%)",
            RESULTS)
    unbalanced = spec(est, "physicians, unbalanced panel (all years present not required)", "physician_unbalanced")
    require(docs, f"| {effect(unbalanced)} | {interval(unbalanced)} |", RESULTS)


def test_sensitivity_breakdowns(sens, docs):
    studies = sens["studies"]
    claims, adoption, npp = studies["physician"], studies["physician_extensive"], studies["npp"]

    def m(study, target="first_two_years"):
        return f"{100 * study['targets'][target]['breakdown_m']:.2f}"

    require(docs, f"| Breakdown, bends either way | {m(claims)} | {m(adoption)} | {m(npp)} |", RESULTS)
    require(docs, f"M = {m(claims)}", BOTH)
    require(docs, f"M = {m(adoption)}", BOTH)

    names = {"t+0": "Onset year (t0)", "t+1": "Year after (t+1)", "t+2": "Two years after (t+2)",
             "t+3": "Three years after (t+3)", "all_years": "All five years averaged"}
    for key, name in names.items():
        c, a = claims["targets"][key], adoption["targets"][key]
        found = re.search(re.escape(f"| {name} | {pct(c['estimate_m0']):+.1f}% | {m(claims, key)} | "
                                    f"{100 * a['estimate_m0']:+.2f} pt") + r"[^|]*\| " + re.escape(m(adoption, key)),
                          docs[RESULTS])
        assert found, f"breakdown row {name!r} does not match the results file"
    c, a = claims["targets"]["first_two_years"], adoption["targets"]["first_two_years"]
    require(docs, f"**{pct(c['estimate_m0']):+.1f}%** | **{m(claims)}** | **{100 * a['estimate_m0']:+.2f} pt** | "
                  f"**{m(adoption)}**", RESULTS)


def test_one_sided_restrictions(sens, docs):
    studies = sens["studies"]
    claims, adoption, npp = (studies[k]["restricted"] for k in ("physician", "physician_extensive", "npp"))
    assert adoption["concave"]["verdict"] == "supported"
    assert claims["concave"]["verdict"] == "mixed"
    for study in (claims, adoption, npp):
        assert math.isinf(study["concave"]["breakdown_first_two_years"])
    floor = 100 * adoption["concave"]["lowest_lower_limit_on_grid"]
    require(docs, f"+{floor:.2f} points", BOTH)
    require(docs, f"| Lowest lower limit at any M, can only flatten | "
                  f"{pct(claims['concave']['lowest_lower_limit_on_grid']):+.2f}% | **{floor:+.2f} pt** | "
                  f"{pct(npp['concave']['lowest_lower_limit_on_grid']):+.2f}% |", RESULTS)
    for key in ("increasing", "positive_bias"):
        row = " | ".join(f"{100 * s[key]['breakdown_first_two_years']:.2f}" for s in (claims, adoption, npp))
        assert f"| {row} |" in docs[RESULTS], f"{key} breakdowns do not match the results file"


def test_pre_period_bending(sens, docs):
    claims = {b["centred_on"]: b for b in sens["studies"]["physician"]["pre_period_bending"]}
    adoption = {b["centred_on"]: b for b in sens["studies"]["physician_extensive"]["pre_period_bending"]}
    words = {-2: "two", -3: "three", -4: "four"}
    for centre, word in words.items():
        c, a = claims[centre], adoption[centre]
        found = re.search(re.escape(f"| Centred {word} years before onset | {100 * c['value']:+.2f} "
                                    f"(SE {100 * c['se']:.2f}) | ") + r"\**"
                          + re.escape(f"{100 * a['value']:+.2f} (SE {100 * a['se']:.2f})"), docs[RESULTS])
        assert found, f"bending centred {word} years before onset does not match the results file"


def test_unlinkable_records(est, docs):
    quality = est["data_quality"]
    payments = quality["open_payments"]
    assert quality["part_d"]["rows_dropped_invalid_npi"] == 0 and payments["rows_invalid_npi"] == 0
    rows = f"{payments['rows_blank_npi']:,}"
    require(docs, rows, (README, "docs/data-sources.md"))
    require(docs, f"{payments['rows']:,}", (README, "docs/data-sources.md"))
    share_rows = f"{100 * payments['rows_blank_npi'] / payments['rows']:.2f}%"
    share_dollars = f"{100 * payments['dollars_blank_npi'] / payments['dollars']:.2f}%"
    for name in (README, "docs/data-sources.md"):
        assert share_rows in docs[name] and share_dollars in docs[name], f"{name}: unlinkable shares are out of date"


def test_provenance_describes_the_committed_results(est, docs):
    provenance = json.loads((ROOT / "results/provenance.json").read_text())
    for name in ("estimates", "sensitivity"):
        digest = hashlib.sha256((ROOT / f"results/{name}.json").read_bytes()).hexdigest()
        assert provenance[f"{name}_sha256"] == digest, f"results/{name}.json changed after `make provenance` last ran"

    diabetes = [f for f in provenance["files"] if f.get("class", "diabetes") == "diabetes"]
    payments = [f for f in diabetes if f["dataset"].startswith("Open Payments")]
    assert len(payments) == 6
    for record in payments:
        assert f"| {record['year']} |" in docs["docs/data-sources.md"]
        assert f"| {int(record['rows']):,} |" in docs["docs/data-sources.md"], f"{record['year']}: matched rows differ"
    assert sum(int(f["rows"]) for f in payments) == est["data_quality"]["open_payments"]["rows"]
    claims = [f for f in diabetes if f["dataset"].startswith("Medicare Part D")]
    require(docs, f"{sum(int(f['rows']) for f in claims):,} rows", README)


def test_payment_value(est, docs):
    value = est["payment_value"]
    every, early, late = value["all_years"], value["2019_2021"], value["2022_2024"]

    def dollars(x: float) -> str:
        return f"${x:,.0f}"

    head, cons = every["causal"]["headline"], every["causal"]["conservative"]
    early_caused = early["causal"]["headline"]["per_payment_dollar"]
    late_caused = late["causal"]["headline"]["per_payment_dollar"]
    for text in (dollars(every["naive_per_payment_dollar"]), f"${head['per_payment_dollar']:.2f}",
                 f"${cons['per_payment_dollar']:.2f}", f"${early_caused:.2f}", f"${late_caused:.2f}",
                 dollars(early["naive_per_payment_dollar"]), dollars(late["naive_per_payment_dollar"])):
        require(docs, text, BOTH)
    naive = [dollars(v["naive_per_payment_dollar"]) for v in (every, early, late)]
    require(docs, f"| **Naive: that spending per payment dollar** | **{naive[0]}** | {naive[1]} | {naive[2]} |",
            RESULTS)
    paid = [f"${v['payment_dollars'] / 1e6:.1f}M" for v in (every, early, late)]
    require(docs, f"| Payments to these physicians about these drugs | {' | '.join(paid)} |", RESULTS)
    spent = [f"${v['gross_spending_paid_observed'] / 1e9:.1f}B" for v in (every, early, late)]
    require(docs, f"| {' | '.join(spent)} |", RESULTS)
    cents = round(100 * early["causal"]["headline"]["per_payment_dollar"])
    require(docs, f"about {cents} cents", RESULTS)

    ratio_low = every["naive_per_payment_dollar"] / head["per_payment_dollar"]
    ratio_high = every["naive_per_payment_dollar"] / cons["per_payment_dollar"]
    require(docs, f"{ratio_low:.0f} to {ratio_high:.0f} times", BOTH)
    years = every["naive_by_year"]
    require(docs, f"from {dollars(years['2019'])} in 2019 to {dollars(years['2024'])} in 2024", BOTH)
    assert years["2024"] > years["2019"] and every["payment_dollars"] > 0

    main = spec(est, "intensive: log gross spending ~ paid")
    lead = spec(est, "intensive: log gross spending ~ paid + next year's payment")
    assert main["coef"] == pytest.approx(head["tau"]) and lead["coef"] == pytest.approx(cons["tau"])
    require(docs, f"**{effect(main)}** (95% CI {pct(main['ci_low']):.1f} to {pct(main['ci_high']):.1f}%), "
                  f"or {effect(lead)} controlling", RESULTS)
    require(docs, f"({effect(main)}, pre-trend test passes)", README)
    split = {"2019-2021": early, "2022-2024": late}
    rows = {years: spec(est, f"log gross spending ~ paid, {years}") for years in split}
    for years, row in rows.items():
        assert row["coef"] == pytest.approx(split[years]["causal"]["headline"]["tau"])
    require(docs, f"| Effect on spending | {effect(main)} | {effect(rows['2019-2021'])} | "
                  f"{effect(rows['2022-2024'])} |", RESULTS)

    events = est["event_studies"]["physician_spending"]["cohort (Sun-Abraham)"]
    by_period = dict(zip(events["rel_periods"], events["coefs"], strict=True))
    require(docs, f"(p = {events['pretrend_p']:.2f})", RESULTS)
    require(docs, f"{pct(by_period[0]):+.1f}% in the year of first payment, {pct(by_period[2]):+.1f}% two years later",
            RESULTS)


@pytest.fixture(scope="module")
def rep():
    return json.loads((ROOT / "results/replication_anticoagulant.json").read_text())


def test_replication_anticoagulant(rep, est, docs):
    def row(label):
        rows = [r for r in rep["estimates"] if r["spec"] == label]
        assert len(rows) == 1, label
        return rows[0]

    panel = rep["panel"]
    for value in (panel["n_physicians"], panel["n_rows"], panel["n_observed"]):
        require(docs, f"{value:,}", REPLICATION)
    require(docs, f"{panel['n_physicians']:,} physicians", README)
    require(docs, f"| Cells with a payment | {100 * panel['share_paid_cells']:.1f}% |", REPLICATION)
    require(docs, f"| {len(rep['families'])} | 15 |", REPLICATION)
    q = rep["data_quality"]["open_payments"]
    require(docs, f"{q['rows_blank_npi']:,} of {q['rows']:,} records ({100 * q['rows_blank_npi'] / q['rows']:.2f}%)",
            REPLICATION)
    require(docs, f"{100 * q['dollars_blank_npi'] / q['dollars']:.2f}% of dollars", REPLICATION)

    main = row("intensive: log claims ~ paid")
    require(docs, f"| **{effect(main)}** | {interval(main)} | {effect(spec(est, 'intensive: log claims ~ paid'))} |",
            REPLICATION)
    require(docs, f"**{effect(main)}**", README)
    for label, name in (("3-way: all three + next year's payment", "Same, controlling for next year's payment"),
                        ("intensive, pairs above the floor in every year",
                         "Same, pairs above the reporting floor every year"),
                        ("intensive: log gross spending ~ paid", "Medicare gross spending on the drug"),
                        ("promoted drugs only (excluding warfarin)", "Promoted drugs only, warfarin excluded")):
        r = row(label)
        require(docs, f"| {name} | {effect(r)} | {interval(r)} |", REPLICATION)
    adopt = row("extensive: prescribes at >= 11 claims ~ paid")
    lo, hi = 100 * adopt["ci_low"], 100 * adopt["ci_high"]
    require(docs, f"| +{100 * adopt['coef']:.2f} points | {lo:.2f} to {hi:.2f} |", REPLICATION)

    for label, name in (("2-way: physician-year + drug-year", "Physician-year + drug-year"),
                        ("published: physician-drug + drug-year",
                         "Physician-drug + drug-year (Carey, Lieber and Miller)"),
                        ("3-way: all three", "**All three**")):
        base, lead = row(label), row(f"{label} + next year's payment")["extra"]
        bold = "**" if name.startswith("**") else ""
        require(docs, f"| {name} | {bold}{effect(base)}{bold} | "
                      f"{bold}{lead['pay_any_lead']:+.3f} (SE {lead['pay_any_lead_se']:.3f}){bold} |", REPLICATION)
    naive, three = row("2-way: physician-year + drug-year"), row("3-way: all three")
    require(docs, f"{effect(naive)} against {effect(three)}", README)
    require(docs, f"| Naive comparison (physician-year + drug-year) | {effect(naive)} | "
                  f"{effect(spec(est, '2-way: physician-year + drug-year'))} |", README)
    require(docs, f"{pct(naive['coef']) / pct(three['coef']):.0f} times too large", REPLICATION)
    lead3 = row("3-way: all three + next year's payment")["extra"]["pay_any_lead"]
    lead3_dm = spec(est, "3-way: all three + next year's payment")["extra"]["pay_any_lead"]
    require(docs, f"| Next year's payment, all three (should be 0) | {lead3:+.3f} | {lead3_dm:+.3f} |", README)

    food = row("food only vs any non-food (speaker, consulting, travel)")
    nonfood = food["extra"]
    se = 100 * nonfood["pay_nonfood_any_se"]
    require(docs, f"goes with {pct(nonfood['pay_nonfood_any']):+.1f}% (SE {se:.1f}%), "
                  f"against {effect(food)} for meals only", REPLICATION)

    es = rep["event_studies"]["physician"]["cohort (Sun-Abraham)"]
    for rel, c in zip(es["rel_periods"], es["coefs"], strict=True):
        label = f"| {rel:+d} |" if rel > 0 else f"| {rel} |"
        require(docs, f"{label} {pct(c):+.1f}% |", REPLICATION)
    require(docs, f"| Joint pre-trend test | p = {es['pretrend_p']:.2f} |", REPLICATION)
    post = [c for rel, c in zip(es["rel_periods"], es["coefs"], strict=True) if rel >= 0]
    assert max(post) <= 0.0, "the docs describe the post-payment path as flat or declining"

    v = rep["payment_value"]["all_years"]
    head, cons = v["causal"]["headline"], v["causal"]["conservative"]
    require(docs, f"| **${head['per_payment_dollar']:.2f}** (${cons['per_payment_dollar']:.2f} conservative) |",
            REPLICATION)
    require(docs, f"| ${head['per_payment_dollar']:.2f} | "
                  f"${est['payment_value']['all_years']['causal']['headline']['per_payment_dollar']:.2f} |", README)
    require(docs, f"| **${v['naive_per_payment_dollar']:,.0f}** |", REPLICATION)
    require(docs, f"| ${v['payment_dollars'] / 1e6:.1f}M |", REPLICATION)
    require(docs, f"| ${v['gross_spending_paid_observed'] / 1e9:.1f}B |", REPLICATION)
    ratio = v["naive_per_payment_dollar"] / head["per_payment_dollar"]
    assert 55 <= ratio <= 65, "the docs say the naive ratio overstates the return 60 times"
    by_year = v["naive_by_year"]
    require(docs, f"from ${by_year['2019']:,.0f} in 2019 to ${by_year['2024']:,.0f} in 2024", REPLICATION)


def test_provenance_hashes_the_replication():
    provenance = json.loads((ROOT / "results/provenance.json").read_text())
    path = ROOT / "results/replication_anticoagulant.json"
    assert provenance["replication_sha256"]["anticoagulant"] == hashlib.sha256(path.read_bytes()).hexdigest()
    anticoagulant = [f for f in provenance["files"] if f.get("class") == "anticoagulant"]
    assert len(anticoagulant) == 12
    records = {f["year"]: int(f["rows"]) for f in anticoagulant if f["dataset"].startswith("Open Payments")}
    text = re.sub(r"\s+", " ", (ROOT / REPLICATION).read_text())
    assert f"{records[2019]:,} Open Payments records naming these brands in 2019 to {records[2024]:,} in 2024" in text


def test_count_model(est, docs):
    ppml = json.loads((ROOT / "results/ppml.json").read_text())
    rows = {r["spec"]: r for r in ppml["estimates"]}
    ols = rows["log OLS, observed cells (as in estimates.json)"]
    assert ols["coef"] == pytest.approx(spec(est, "intensive: log claims ~ paid")["coef"], abs=1e-9)
    table = {
        "Log claims, observed cells (headline)": ols,
        "PPML, observed cells": rows["PPML, observed cells"],
        "PPML, observed cells, controlling for next year's payment":
            rows["PPML, observed cells + next year's payment"],
        "PPML, all cells, suppressed cells at 0 claims": rows["PPML, full grid, suppressed cells at 0 claims"],
        "PPML, all cells, suppressed cells at 10 claims": rows["PPML, full grid, suppressed cells at 10 claims"],
    }
    for label, row in table.items():
        require(docs, f"| {label} | {effect(row)} | {interval(row)} |", RESULTS)
    zero = rows["PPML, full grid, suppressed cells at 0 claims"]
    require(docs, f"{int(zero['extra']['n_separated']):,}", RESULTS)
    assert zero["coef"] > 0 and rows["PPML, full grid, suppressed cells at 10 claims"]["coef"] > 0
    provenance = json.loads((ROOT / "results/provenance.json").read_text())
    digest = hashlib.sha256((ROOT / "results/ppml.json").read_bytes()).hexdigest()
    assert provenance["ppml_sha256"] == digest, "results/ppml.json changed after `make provenance` last ran"



def test_count_model_replication(rep, docs):
    ppml = json.loads((ROOT / "results/ppml_anticoagulant.json").read_text())
    assert ppml["class"] == "anticoagulant"
    rows = {r["spec"]: r for r in ppml["estimates"]}
    ols = rows["log OLS, observed cells (as in replication_anticoagulant.json)"]
    headline = [r for r in rep["estimates"] if r["spec"] == "intensive: log claims ~ paid"][0]
    assert ols["coef"] == pytest.approx(headline["coef"], abs=1e-9)
    table = {
        "Log claims, observed cells (headline)": ols,
        "PPML, observed cells": rows["PPML, observed cells"],
        "PPML, observed cells, controlling for next year's payment":
            rows["PPML, observed cells + next year's payment"],
        "PPML, all cells, suppressed cells at 0 claims": rows["PPML, full grid, suppressed cells at 0 claims"],
        "PPML, all cells, suppressed cells at 10 claims": rows["PPML, full grid, suppressed cells at 10 claims"],
    }
    for label, row in table.items():
        require(docs, f"| {label} | {effect(row)} | {interval(row)} |", REPLICATION)
    zero = rows["PPML, full grid, suppressed cells at 0 claims"]
    require(docs, f"{int(zero['extra']['n_separated']):,} cells", REPLICATION)
    assert all(r["coef"] > 0 for r in table.values())
    provenance = json.loads((ROOT / "results/provenance.json").read_text())
    digest = hashlib.sha256((ROOT / "results/ppml_anticoagulant.json").read_bytes()).hexdigest()
    assert provenance["ppml_class_sha256"]["anticoagulant"] == digest, "rerun `make provenance`"

def test_leave_one_out_replication(rep, docs):
    loo = json.loads((ROOT / "results/leave_one_out_anticoagulant.json").read_text())
    assert loo["class"] == "anticoagulant"
    headline = [r for r in rep["estimates"] if r["spec"] == "intensive: log claims ~ paid"][0]
    assert loo["full"]["coef"] == pytest.approx(headline["coef"], abs=1e-9)
    assert loo["full"]["n_obs"] == headline["n_obs"]
    assert len(loo["without_drug"]) == 4 and len(loo["without_year"]) == 6
    rows = {"Nothing (headline)": loo["full"],
            **{r["dropped"].title(): r for r in loo["without_drug"]},
            **{str(r["dropped"]): r for r in loo["without_year"]}}
    for label, row in rows.items():
        require(docs, f"| {label} | {effect(row)} | {interval(row)} | {row['n_obs']:,} |", REPLICATION)
    drugs = sorted(loo["without_drug"], key=lambda r: r["coef"])
    assert all(r["coef"] > 0 for r in drugs)
    require(docs, f"ranges from {effect(drugs[0])} to {effect(drugs[-1])}", REPLICATION)
    by_year = {r["dropped"]: r for r in loo["without_year"]}
    by_spec = {r["spec"]: r for r in rep["estimates"]}
    control = by_spec["3-way: all three + next year's payment"]
    assert control["n_obs"] == by_year[2024]["n_obs"]
    require(docs, f"gives {effect(control)} (coefficient {control['coef']:.4f}, against "
                  f"{by_year[2024]['coef']:.4f} here)", REPLICATION)
    warfarin = [r for r in drugs if r["dropped"] == "WARFARIN"][0]
    promoted = by_spec["promoted drugs only (excluding warfarin)"]
    assert warfarin["n_obs"] == promoted["n_obs"]
    assert warfarin["coef"] == pytest.approx(promoted["coef"], abs=1e-9)
    others = [by_year[y] for y in by_year if y not in (2019,)]
    assert min(others, key=lambda r: r["coef"])["coef"] > by_year[2019]["coef"]
    require(docs, f"leave {effect(min(others, key=lambda r: r['coef']))} to "
                  f"{effect(max(others, key=lambda r: r['coef']))}", REPLICATION)
    provenance = json.loads((ROOT / "results/provenance.json").read_text())
    digest = hashlib.sha256((ROOT / "results/leave_one_out_anticoagulant.json").read_bytes()).hexdigest()
    assert provenance["leave_one_out_class_sha256"]["anticoagulant"] == digest, "rerun `make provenance`"


def test_plain_language_summary(est, rep, docs):
    """The non-technical summary quotes the same numbers as the README."""
    main = spec(est, "intensive: log claims ~ paid")
    lead = spec(est, "3-way: all three + next year's payment")
    require(docs, f"about {pct(lead['coef']):.1f}% to {pct(main['coef']):.0f}% more", PLAIN)
    require(docs, f"says {effect(spec(est, '2-way: physician-year + drug-year'))}", PLAIN)
    reps = {r["spec"]: r for r in rep["estimates"]}
    naive, three = reps["2-way: physician-year + drug-year"], reps["3-way: all three"]
    require(docs, f"from {effect(naive)} to {effect(three)}", PLAIN)
    require(docs, f"({effect(spec(est, 'class: GLP-1'))})", PLAIN)
    value = est["payment_value"]["all_years"]
    head, cons = value["causal"]["headline"], value["causal"]["conservative"]
    require(docs, f"about ${value['naive_per_payment_dollar']:,.0f} per payment dollar", PLAIN)
    require(docs, f"about ${cons['per_payment_dollar']:.2f} to ${head['per_payment_dollar']:.2f} per", PLAIN)
    assert 0.80 <= 1 - pct(main["coef"]) / pct(spec(est, "2-way: physician-year + drug-year")["coef"]) <= 0.86, \
        "the summary says about five sixths of the raw gap is targeting"
    assert est["panels"]["physician"]["n_physicians"] >= 10_000, "the summary says tens of thousands of doctors"


def test_leave_one_out(est, docs):
    loo = json.loads((ROOT / "results/leave_one_out.json").read_text())
    headline = spec(est, "intensive: log claims ~ paid")
    assert loo["full"]["coef"] == pytest.approx(headline["coef"], abs=1e-9)
    assert loo["full"]["n_obs"] == headline["n_obs"]
    drugs = sorted(loo["without_drug"], key=lambda r: r["coef"])
    assert len(drugs) == 15 and len(loo["without_year"]) == 6
    low, high = drugs[0], drugs[-1]
    rows = {"Nothing (headline)": loo["full"],
            f"{low['dropped'].title()} (lowest of the 15 families)": low,
            f"{high['dropped'].title()} (highest of the 15 families)": high,
            **{str(r["dropped"]): r for r in loo["without_year"]}}
    for label, row in rows.items():
        require(docs, f"| {label} | {effect(row)} | {interval(row)} | {row['n_obs']:,} |", RESULTS)
    by_year = {r["dropped"]: r for r in loo["without_year"]}
    others = [by_year[y] for y in by_year if y != 2024]
    require(docs, f"between {effect(low)} and {effect(high)}", RESULTS)
    require(docs, f"leaves {effect(min(others, key=lambda r: r['coef']))} to "
                  f"{effect(max(others, key=lambda r: r['coef']))}", RESULTS)
    control = spec(est, "3-way: all three + next year's payment")
    assert control["n_obs"] == by_year[2024]["n_obs"]
    require(docs, f"coefficient {control['coef']:.4f}, against {by_year[2024]['coef']:.4f}", RESULTS)
    provenance = json.loads((ROOT / "results/provenance.json").read_text())
    digest = hashlib.sha256((ROOT / "results/leave_one_out.json").read_bytes()).hexdigest()
    assert provenance["leave_one_out_sha256"] == digest, "rerun `make provenance`"


def test_robustness_summary(est, rep, docs):
    """The one-page summary quotes the same robustness figures as the two results pages."""
    def ppml(name):
        return {r["spec"]: r for r in json.loads((ROOT / f"results/{name}.json").read_text())["estimates"]}

    def loo(name):
        data = json.loads((ROOT / f"results/{name}.json").read_text())
        return [sorted(data[k], key=lambda r: r["coef"]) for k in ("without_drug", "without_year")]

    def span(rows):
        return f"{effect(rows[0])} to {effect(rows[-1])}"

    reps = {r["spec"]: r for r in rep["estimates"]}
    diab_ppml, anti_ppml = ppml("ppml"), ppml("ppml_anticoagulant")
    diab_loo, anti_loo = loo("leave_one_out"), loo("leave_one_out_anticoagulant")
    lead = "3-way: all three + next year's payment"
    rows = {
        "Log claims, observed cells (headline)":
            (spec(est, "intensive: log claims ~ paid"), reps["intensive: log claims ~ paid"]),
        "Log claims, controlling for next year's payment": (spec(est, lead), reps[lead]),
    }
    for label, key in {
        "PPML, observed cells": "PPML, observed cells",
        "PPML, observed cells, controlling for next year's payment": "PPML, observed cells + next year's payment",
        "PPML, all cells, suppressed cells at 0 claims": "PPML, full grid, suppressed cells at 0 claims",
        "PPML, all cells, suppressed cells at 10 claims": "PPML, full grid, suppressed cells at 10 claims",
    }.items():
        rows[label] = (diab_ppml[key], anti_ppml[key])
    for label, (diab, anti) in rows.items():
        assert diab["coef"] > 0 and anti["coef"] > 0, "the summary says every estimate is positive"
        require(docs, f"| {label} | {effect(diab)} | {effect(anti)} |", ROBUST)
    for i, label in enumerate(("Leave one drug family out (range)", "Leave one year out (range)")):
        assert diab_loo[i][0]["coef"] > 0 and anti_loo[i][0]["coef"] > 0
        require(docs, f"| {label} | {span(diab_loo[i])} | {span(anti_loo[i])} |", ROBUST)
    assert diab_loo[1][0]["dropped"] == 2024 and anti_loo[1][0]["dropped"] == 2019
    assert effect(diab_loo[1][0]) == effect(spec(est, lead))
    require(docs, f"diabetes estimate to {effect(spec(est, lead))}", ROBUST)
    require(docs, "docs/robustness.md", README)
