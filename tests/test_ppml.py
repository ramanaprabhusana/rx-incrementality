"""Tests for Poisson pseudo-maximum likelihood with absorbed fixed effects."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from rxinc.ppml import drop_separated, ppml_hdfe


def _panel(n_doc=150, n_drug=6, n_year=4, tau=0.2, seed=0, zero_rate=0.0):
    rng = np.random.default_rng(seed)
    rows = []
    a = rng.normal(0, 0.8, (n_doc, n_year))
    d = rng.normal(1.5, 0.5, (n_drug, n_year))
    g = rng.normal(0, 0.5, (n_doc, n_drug))
    for i in range(n_doc):
        for j in range(n_drug):
            for t in range(n_year):
                paid = float(rng.random() < 0.25 + 0.2 * (g[i, j] > 0))
                mean = np.exp(tau * paid + a[i, t] + d[j, t] + g[i, j])
                y = rng.poisson(mean)
                if rng.random() < zero_rate:
                    y = 0
                rows.append((i, j, t, paid, y))
    df = pd.DataFrame(rows, columns=["physician_id", "drug", "year", "treated", "claims"])
    df["physician_year"] = df.physician_id.astype(str) + "_" + df.year.astype(str)
    df["drug_year"] = df.drug.astype(str) + "_" + df.year.astype(str)
    df["physician_drug"] = df.physician_id.astype(str) + "_" + df.drug.astype(str)
    df.attrs["true_effect"] = tau
    return df


def _dummy_poisson(df, factors, treatment="treated", outcome="claims"):
    """Reference: Newton's method on the Poisson likelihood with full dummies."""
    cols = [df[[treatment]].to_numpy(float)]
    for k, f in enumerate(factors):
        dm = pd.get_dummies(df[f], drop_first=k > 0).to_numpy(float)
        cols.append(dm)
    X = np.column_stack(cols)
    y = df[outcome].to_numpy(float)
    b = np.zeros(X.shape[1])
    b[1:] = np.linalg.lstsq(X[:, 1:], np.log(y + 1.0), rcond=None)[0]
    for _ in range(100):
        mu = np.exp(X @ b)
        step = np.linalg.lstsq(X.T @ (X * mu[:, None]), X.T @ (y - mu), rcond=None)[0]
        b += step
        if np.abs(step).max() < 1e-12:
            break
    return float(b[0])


def test_matches_explicit_dummy_poisson():
    df = _panel(n_doc=40, n_drug=5, n_year=3, seed=1)
    factors = ["physician_year", "drug_year"]
    est = ppml_hdfe(df, absorb=factors, tol=1e-14, absorb_tol=1e-13)
    assert est.coef == pytest.approx(_dummy_poisson(df, factors), abs=1e-6)


def test_recovers_effect_with_three_way_fixed_effects():
    df = _panel(seed=2)
    est = ppml_hdfe(df, absorb=["physician_year", "drug_year", "physician_drug"])
    assert abs(est.coef - 0.2) < 3 * est.se
    assert 0 < est.se < 0.05


def test_keeps_zeros_and_drops_separated_groups():
    df = _panel(n_doc=60, seed=3, zero_rate=0.3)
    sep = df.physician_id == 0
    df.loc[sep, "claims"] = 0
    est = ppml_hdfe(df, absorb=["physician_year", "drug_year"])
    assert est.extra["n_separated"] >= sep.sum()
    assert est.extra["n_zero"] > 0
    kept = drop_separated(df, "claims", ["physician_year", "drug_year"])
    assert not (kept.physician_id == 0).any()


def test_rejects_negative_outcome_and_missing_columns():
    df = _panel(n_doc=10, seed=4)
    with pytest.raises(ValueError, match="columns"):
        ppml_hdfe(df.drop(columns="drug_year"))
    df.loc[0, "claims"] = -1
    with pytest.raises(ValueError, match="non-negative"):
        ppml_hdfe(df)
