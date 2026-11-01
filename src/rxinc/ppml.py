"""Poisson pseudo-maximum likelihood with absorbed fixed effects.

The log-linear triple difference in :func:`rxinc.estimators.triple_diff` can
only use cells with positive claims, and Part D suppresses cells below 11
claims. Santos Silva and Tenreyro (2006) show that log-linear estimates are
inconsistent under heteroskedasticity, and that Poisson pseudo-maximum
likelihood (PPML) is consistent for the same conditional mean,

    E[claims_ijt | x] = exp(tau * Paid_ijt + alpha_it + delta_jt + gamma_ij),

whenever that mean is right, whatever the variance. PPML also accepts zero
outcomes directly, so a panel can keep zero or suppressed cells under an
explicit rule instead of silently dropping them.

The algorithm follows Correia, Guimaraes and Zylkin (2020, ppmlhdfe):
iteratively reweighted least squares, where each step partials the fixed
effects out of the working outcome and the regressors by weighted
alternating projections, so no dummy matrix is ever built. Observations in a
fixed-effect group whose outcomes are all zero are dropped first: their
fixed effect diverges to minus infinity and they carry no information on
``tau`` (they are "separated").
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd

from rxinc.estimators import Estimate, _absorbed_dof


def drop_separated(frame: pd.DataFrame, outcome: str, factors: Sequence[str]) -> pd.DataFrame:
    """Drop observations in any fixed-effect group whose outcomes sum to zero.

    Repeats until no such group is left, since one drop can empty another
    group. This catches the separation that fixed effects alone create; it
    does not catch separation by the regressors, which is rare with a binary
    treatment that varies within groups.
    """
    keep = np.ones(len(frame), dtype=bool)
    y = frame[outcome].to_numpy(dtype=float)
    codes = [pd.factorize(frame[f])[0] for f in factors]
    while True:
        changed = False
        for c in codes:
            k = c.max() + 1
            total = np.bincount(c[keep], weights=y[keep], minlength=k)
            bad = keep & (total[c] <= 0)
            if bad.any():
                keep &= ~bad
                changed = True
        if not changed:
            return frame.loc[keep]


def _weighted_absorb(
    values: np.ndarray,
    codes: list[tuple[np.ndarray, int]],
    weights: np.ndarray,
    tol: float,
    max_iter: int,
) -> np.ndarray:
    """Weighted alternating projections: partial every factor out of ``values``."""
    values = values.copy()
    wsum = [np.bincount(c, weights=weights, minlength=k) for c, k in codes]
    for _ in range(max_iter):
        worst = 0.0
        for j in range(values.shape[1]):
            col = values[:, j]
            for (c, k), ws in zip(codes, wsum, strict=True):
                m = np.bincount(c, weights=weights * col, minlength=k) / ws
                col = col - m[c]
                worst = max(worst, float(np.abs(m).max()))
            values[:, j] = col
        if worst < tol:
            break
    return values


def ppml_hdfe(
    frame: pd.DataFrame,
    outcome: str = "claims",
    treatment: str = "treated",
    absorb: Sequence[str] = ("physician_year", "drug_year"),
    cluster_on: str = "physician_id",
    controls: Sequence[str] = (),
    tol: float = 1e-8,
    max_iter: int = 200,
    absorb_tol: float = 1e-9,
) -> Estimate:
    """PPML with high-dimensional fixed effects and cluster-robust errors.

    Args:
        frame: Panel with a count outcome (zeros allowed, no negatives).
        outcome: Count outcome column, in levels.
        treatment: Exposure column; ``tau`` is its coefficient in log points.
        absorb: Fixed-effect columns.
        cluster_on: Column to cluster standard errors on.
        controls: Further regressors; returned in ``Estimate.extra``.
        tol: Convergence tolerance on the relative change in deviance.
        max_iter: Maximum IRLS iterations.
        absorb_tol: Tolerance of each weighted projection.

    Returns:
        The estimate. ``extra`` also reports ``n_separated`` (dropped
        observations), ``iterations`` and ``n_zero`` (zero outcomes kept).

    Raises:
        ValueError: On missing columns, negative outcomes, no positive outcomes
            or no treatment variation after absorbing the fixed effects.
    """
    controls = list(controls)
    factors = list(absorb)
    required = {outcome, treatment, cluster_on, *controls, *factors}
    missing = sorted(required - set(frame.columns))
    if missing:
        raise ValueError(f"ppml_hdfe needs columns {missing}")
    if (frame[outcome] < 0).any():
        raise ValueError("ppml_hdfe needs a non-negative outcome")
    data = drop_separated(frame, outcome, factors)
    if data.empty:
        raise ValueError("no observations left after dropping separated groups")

    y = data[outcome].to_numpy(dtype=float)
    X = data[[treatment, *controls]].to_numpy(dtype=float)
    codes = []
    for f in factors:
        c, _ = pd.factorize(data[f])
        codes.append((c, int(c.max()) + 1))

    # Start from the mean shrunk toward y, as ppmlhdfe does.
    mu = 0.5 * (y + y.mean())
    eta = np.log(mu)
    beta = np.zeros(X.shape[1])
    dev_old = np.inf
    iterations = 0
    xt = X
    for iterations in range(1, max_iter + 1):
        z = eta + (y - mu) / mu
        tilde = _weighted_absorb(np.column_stack([z, X]), codes, mu, absorb_tol, 10_000)
        zt, xt = tilde[:, 0], tilde[:, 1:]
        if iterations == 1 and float(np.abs(xt[:, 0]).max()) < 1e-10:
            raise ValueError("treatment has no variation left after absorbing the fixed effects")
        xw = xt * mu[:, None]
        beta = np.linalg.solve(xt.T @ xw, xw.T @ zt)
        # The fixed effects are implied: eta = z - (residual of the weighted fit).
        eta = z - (zt - xt @ beta)
        mu = np.exp(eta)
        with np.errstate(divide="ignore", invalid="ignore"):
            term = np.where(y > 0, y * np.log(y / mu), 0.0)
        dev = 2.0 * float(np.sum(term - (y - mu)))
        if abs(dev - dev_old) / max(abs(dev), 1.0) < tol:
            break
        dev_old = dev

    # Sandwich: bread (X~' W X~)^-1, meat from cluster scores X~ (y - mu).
    bread = np.linalg.inv(xt.T @ (xt * mu[:, None]))
    cl, _ = pd.factorize(data[cluster_on])
    g = int(cl.max()) + 1
    scores = np.zeros((g, xt.shape[1]))
    np.add.at(scores, cl, xt * (y - mu)[:, None])
    n, k = xt.shape
    k_eff = k + _absorbed_dof(data, factors, cluster_on)
    corr = (g / max(g - 1, 1)) * ((n - 1) / max(n - k_eff, 1))
    vcov = corr * bread @ (scores.T @ scores) @ bread

    extra: dict[str, float] = {
        "n_separated": float(len(frame) - len(data)),
        "n_zero": float(np.sum(y == 0)),
        "iterations": float(iterations),
    }
    for j, name in enumerate(controls, start=1):
        extra[name] = float(beta[j])
        extra[f"{name}_se"] = float(np.sqrt(vcov[j, j]))
    return Estimate(
        name="PPML (" + " + ".join(factors) + ")",
        coef=float(beta[0]),
        se=float(np.sqrt(vcov[0, 0])),
        n_obs=len(data),
        n_clusters=g,
        true_effect=frame.attrs.get("true_effect"),
        extra=extra,
    )
