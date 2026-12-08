"""Shared definitions for the 2019-2025 analysis (version 2).

The input is data/queries_2019_2025.json, which holds one record per query and data
year as returned by the InEK DatenBrowser. Age distributions were recorded as the
unrounded shares delivered to the browser, so age-band counts are exact integers.
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
DATA = os.path.join(ROOT, "data")
RESULTS = os.path.join(ROOT, "results", "v2")
FIGURES = os.path.join(ROOT, "figures", "v2")
YEARS = ["2019", "2020", "2021", "2022", "2023", "2024", "2025"]
Z = 1.959963984540054

NATIVE = ["<28 days", "28 days-1 year", "1-2", "3-5", "6-9", "10-15", "16-17", "18-29",
          "30-39", "40-49", "50-54", "55-59", "60-64", "65-74", "75-79", "80+"]
BANDS = ["<40", "40-49", "50-54", "55-59", "60-64", "65-74", "75-79", "80+"]
BAND_IDX = {"<40": list(range(0, 9)), "40-49": [9], "50-54": [10], "55-59": [11],
            "60-64": [12], "65-74": [13], "75-79": [14], "80+": [15]}
LT60, GE60 = BANDS[:4], BANDS[4:]


def load():
    with open(os.path.join(DATA, "queries_2019_2025.json"), encoding="utf-8") as f:
        return json.load(f)


def bands(rec):
    """Exact counts in the eight analysis bands (zeros for a suppressed record)."""
    if rec is None or rec.get("suppressed"):
        return np.zeros(len(BANDS))
    n = rec["age_n"]
    return np.array([sum(n[i] for i in BAND_IDX[b]) for b in BANDS], float)


def total(rec):
    return 0 if rec is None or rec.get("suppressed") else rec["n"]


def wilson(x, n, z=Z):
    if n <= 0:
        return (float("nan"), float("nan"))
    p = x / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (c - h, c + h)


def poisson_ci(x, z=Z):
    """Byar approximation to the exact Poisson interval for a count."""
    lo = 0.0 if x <= 0 else x * (1 - 1 / (9 * x) - z / (3 * math.sqrt(x))) ** 3
    x1 = x + 1
    hi = x1 * (1 - 1 / (9 * x1) + z / (3 * math.sqrt(x1))) ** 3
    return (lo, hi)


def rate_ratio(c1, d1, c0, d0, z=Z):
    """Ratio of two rates c/d with fixed denominators; log-scale Wald interval."""
    rr = (c1 / d1) / (c0 / d0)
    se = math.sqrt(1 / c1 + 1 / c0)
    return rr, rr * math.exp(-z * se), rr * math.exp(z * se)


def risk_ratio(x1, n1, x0, n0, z=Z):
    rr = (x1 / n1) / (x0 / n0)
    se = math.sqrt(1 / x1 - 1 / n1 + 1 / x0 - 1 / n0)
    return rr, rr * math.exp(-z * se), rr * math.exp(z * se)


def risk_difference(x1, n1, x0, n0, z=Z):
    """Newcombe hybrid score interval (method 10)."""
    p1, p0 = x1 / n1, x0 / n0
    l1, u1 = wilson(x1, n1, z)
    l0, u0 = wilson(x0, n0, z)
    d = p1 - p0
    return d, d - math.sqrt((p1 - l1) ** 2 + (u0 - p0) ** 2), d + math.sqrt((u1 - p1) ** 2 + (p0 - l0) ** 2)


def norm_sf(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


def cochran_armitage(x, n):
    x, n = np.asarray(x, float), np.asarray(n, float)
    t = np.arange(len(x), dtype=float)
    p = x.sum() / n.sum()
    stat = np.sum(t * (x - n * p))
    var = p * (1 - p) * (np.sum(n * t ** 2) - np.sum(n * t) ** 2 / n.sum())
    zval = stat / math.sqrt(var)
    return zval, 2 * norm_sf(abs(zval))


def poisson_glm(y, X, offset, max_iter=200):
    """Poisson log-linear model by IRLS; returns coefficients, quasi-Poisson covariance
    (scaled by the Pearson dispersion when this exceeds 1) and the dispersion."""
    y, X, off = np.asarray(y, float), np.asarray(X, float), np.asarray(offset, float)
    beta = np.zeros(X.shape[1])
    beta[0] = math.log(y.sum() / np.exp(off).sum())
    for _ in range(max_iter):
        eta = X @ beta + off
        mu = np.exp(eta)
        zw = eta - off + (y - mu) / mu
        XtW = X.T * mu
        new = np.linalg.solve(XtW @ X, XtW @ zw)
        if np.max(np.abs(new - beta)) < 1e-11:
            beta = new
            break
        beta = new
    mu = np.exp(X @ beta + off)
    cov = np.linalg.inv((X.T * mu) @ X)
    disp = float(np.sum((y - mu) ** 2 / mu) / (len(y) - X.shape[1]))
    return beta, cov * max(1.0, disp), disp


def shapley3(f, a0, a1):
    """Exact Shapley decomposition of f(a1) - f(a0) over three factors.

    a0 and a1 are tuples (factor1, factor2, factor3). Each factor's contribution is
    its marginal effect averaged over the six orderings in which the factors change.
    """
    import itertools
    contrib = [0.0, 0.0, 0.0]
    perms = list(itertools.permutations(range(3)))
    for order in perms:
        cur = list(a0)
        for k in order:
            before = f(*cur)
            cur[k] = a1[k]
            contrib[k] += f(*cur) - before
    return [c / len(perms) for c in contrib]
