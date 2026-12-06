# Robustness at a glance

Every robustness check already reported in [results.md](results.md) (diabetes drugs) and
[replication-anticoagulants.md](replication-anticoagulants.md) (oral anticoagulants), gathered in one table.
Nothing here is new: each figure is read from the results file named in the last column, and
`tests/test_docs_match_results.py` checks every one of them against that file.

All figures are the percentage change in a physician's yearly claims for a drug in a year with an
industry payment about that drug, with physician by year, drug by year and physician by drug fixed effects.
The leave one out rows give the range of the estimate over the refits that each drop one drug family or one
calendar year.

| Check | Diabetes | Anticoagulants | Source |
|---|---|---|---|
| Log claims, observed cells (headline) | +4.0% | +1.9% | estimates.json, replication_anticoagulant.json |
| Log claims, controlling for next year's payment | +2.5% | +1.9% | estimates.json, replication_anticoagulant.json |
| PPML, observed cells | +3.6% | +1.8% | ppml.json, ppml_anticoagulant.json |
| PPML, observed cells, controlling for next year's payment | +2.1% | +1.8% | ppml.json, ppml_anticoagulant.json |
| PPML, all cells, suppressed cells at 0 claims | +2.5% | +1.8% | ppml.json, ppml_anticoagulant.json |
| PPML, all cells, suppressed cells at 10 claims | +6.4% | +2.5% | ppml.json, ppml_anticoagulant.json |
| Leave one drug family out (range) | +3.1% to +4.6% | +1.3% to +4.3% | leave_one_out.json, leave_one_out_anticoagulant.json |
| Leave one year out (range) | +2.5% to +4.5% | +0.9% to +2.4% | leave_one_out.json, leave_one_out_anticoagulant.json |

How to read it:

- Every estimate in the table is positive. The count model (PPML) and the log model agree on observed cells.
- Controlling for next year's payment lowers the diabetes estimate to +2.5%. That specification cannot use 2024
  (2025 payments are not in the data), and dropping 2024 alone gives the same +2.5%: the fall comes from the
  change of sample, not from the control (see results.md, leave one out).
- Cells with fewer than 11 claims are suppressed in the public data. Filling them at either extreme (0 or 10
  claims) keeps the sign; the bound matters more for diabetes drugs.
- The lowest anticoagulant year out estimate drops 2019; replication-anticoagulants.md discusses it.
