#!/usr/bin/env python3
"""Analysis for data years 2019-2025 (version 2).

Primary cohort: principal diagnosis of arterial cerebral infarction (ICD-10-GM I63.0-I63.5,
I63.8, I63.9; venous infarction I63.6 excluded) with cranial decompression (OPS 5-012.0).
Reference population: all episodes with the same principal diagnoses.

Writes CSV tables and summary.json into results/v2/ and checks every arithmetic
constraint between queries (tests at the end of the file).
"""
import csv
import json
import math
import os

import numpy as np

from revision_common import (BANDS, GE60, LT60, RESULTS, YEARS, Z, bands, cochran_armitage,
                             load, poisson_ci, poisson_glm, rate_ratio, risk_difference,
                             risk_ratio, shapley3, total, wilson)

os.makedirs(RESULTS, exist_ok=True)
D = load()
Q = D["years"]
S = {}
CHECKS = []


def write(name, header, rows):
    with open(os.path.join(RESULTS, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def r(x, k=1):
    return None if x is None or (isinstance(x, float) and math.isnan(x)) else round(float(x), k)


def check(name, cond, detail=""):
    CHECKS.append([name, bool(cond), detail])


def pct(x, n):
    return 100.0 * x / n if n else float("nan")


def grp(v, group):
    return float(sum(v[BANDS.index(b)] for b in group))


def B(y, q):
    return bands(Q[y].get(q))


def N(y, q):
    return total(Q[y].get(q))


def sup(y, q):
    rec = Q[y].get(q)
    return rec is not None and rec.get("suppressed", False)


# ------------------------------------------------------------------ integrity
for y in YEARS:
    for q, rec in Q[y].items():
        if not isinstance(rec, dict) or "n" not in rec or rec.get("suppressed"):
            continue
        check(f"{y} {q} age bands sum to total", sum(rec["age_n"]) == rec["n"],
              f"{sum(rec['age_n'])} vs {rec['n']}")
    a02, a01 = N(y, "A02"), N(y, "A01")
    check(f"{y} cohort below denominator", a02 < a01)
    for q in ["A03", "A04", "A05", "A06", "A07", "E02", "PS", "PG", "H", "T02"]:
        check(f"{y} {q} nested in A02", N(y, q) <= a02 and np.all(B(y, q) <= B(y, "A02")))
    check(f"{y} E02 within E01", N(y, "E02") <= N(y, "E01"))
    check(f"{y} E03 within E02 and A03", N(y, "E03") <= N(y, "E02") and N(y, "E03") <= N(y, "A03"))
    check(f"{y} E04 within E02 and A04", N(y, "E04") <= N(y, "E02") and N(y, "E04") <= N(y, "A04"))
    check(f"{y} transfer 06 within 06/08/29", N(y, "A07") <= N(y, "A04"))
    check(f"{y} dispositions do not exceed total",
          N(y, "A03") + N(y, "A04") + N(y, "A05") + N(y, "A06") <= a02)
    check(f"{y} PGS within PS and PG", N(y, "PGS") <= min(N(y, "PS"), N(y, "PG")))
    check(f"{y} T02 within T01 and A02", N(y, "T02") <= N(y, "T01"))

# --------------------------------------------------------- pooled age profile
coh = sum(B(y, "A02") for y in YEARS)
den = sum(B(y, "A01") for y in YEARS)
dth = sum(B(y, "A03") for y in YEARS)
trf = sum(B(y, "A04") for y in YEARS)
reh = sum(B(y, "A05") for y in YEARS)
NT = int(sum(N(y, "A02") for y in YEARS))
MT = int(sum(N(y, "A01") for y in YEARS))
DT = int(sum(N(y, "A03") for y in YEARS))
check("pooled band sums equal totals", coh.sum() == NT and den.sum() == MT and dth.sum() == DT)

rows = []
for i, b in enumerate(BANDS):
    lo, hi = poisson_ci(coh[i])
    mlo, mhi = wilson(dth[i], coh[i])
    tlo, thi = wilson(trf[i], coh[i])
    rows.append([b, int(coh[i]), r(pct(coh[i], NT)), int(den[i]), r(pct(den[i], MT)),
                 r(1000 * coh[i] / den[i], 2), r(1000 * lo / den[i], 2), r(1000 * hi / den[i], 2),
                 int(dth[i]), r(pct(dth[i], coh[i])), r(100 * mlo), r(100 * mhi),
                 int(trf[i]), r(pct(trf[i], coh[i])), r(100 * tlo), r(100 * thi),
                 int(reh[i]), r(pct(reh[i], coh[i]))])
for name, g in (("<60", LT60), (">=60", GE60), ("All ages", BANDS)):
    c, d, x, t, h = grp(coh, g), grp(den, g), grp(dth, g), grp(trf, g), grp(reh, g)
    lo, hi = poisson_ci(c)
    mlo, mhi = wilson(x, c)
    tlo, thi = wilson(t, c)
    rows.append([name, int(c), r(pct(c, NT)), int(d), r(pct(d, MT)), r(1000 * c / d, 2),
                 r(1000 * lo / d, 2), r(1000 * hi / d, 2), int(x), r(pct(x, c)), r(100 * mlo),
                 r(100 * mhi), int(t), r(pct(t, c)), r(100 * tlo), r(100 * thi), int(h), r(pct(h, c))])
HDR_AGE = ["age_band", "episodes", "episodes_pct", "stroke_episodes", "stroke_pct", "per_1000",
           "per_1000_lcl", "per_1000_ucl", "deaths", "mortality_pct", "mort_lcl", "mort_ucl",
           "transfers", "transfer_pct", "transfer_lcl", "transfer_ucl", "rehabilitation",
           "rehabilitation_pct"]
write("age_profile_pooled.csv", HDR_AGE, rows)
S["age_profile"] = {row[0]: dict(zip(HDR_AGE[1:], row[1:])) for row in rows}

c0, d0, c1, d1 = grp(coh, LT60), grp(den, LT60), grp(coh, GE60), grp(den, GE60)
S["util_ratio_lt60_vs_ge60"] = [r(x, 2) for x in rate_ratio(c0, d0, c1, d1)]
S["util_ratio_lt60_vs_75plus"] = [r(x, 1) for x in rate_ratio(
    c0, d0, grp(coh, ["75-79", "80+"]), grp(den, ["75-79", "80+"]))]
S["stroke_share_ge60"] = r(pct(d1, MT))
S["stroke_share_75plus"] = r(pct(grp(den, ["75-79", "80+"]), MT))
S["cohort_share_ge60"] = r(pct(c1, NT))
S["cohort_share_60_74"] = r(pct(grp(coh, ["60-64", "65-74"]), NT))
S["cohort_share_75plus"] = r(pct(grp(coh, ["75-79", "80+"]), NT))
x0, x1 = grp(dth, LT60), grp(dth, GE60)
S["mortality_rr_ge60"] = [r(v, 2) for v in risk_ratio(x1, c1, x0, c0)]
S["mortality_rd_ge60_pp"] = [r(100 * v, 1) for v in risk_difference(x1, c1, x0, c0)]
S["totals"] = {"episodes": NT, "stroke_episodes": MT, "deaths": DT,
               "transfers": int(trf.sum()), "rehabilitation": int(reh.sum()),
               "mean_per_year": r(NT / len(YEARS), 0)}

# --------------------------------------------------------------- annual profile
std_w = den / den.sum()  # pooled stroke age distribution as standard
ann = []
for y in YEARS:
    n, m, d = N(y, "A02"), N(y, "A01"), N(y, "A03")
    rec = Q[y]["A02"]
    rate = B(y, "A02") / B(y, "A01")
    std = 1000 * float(np.sum(std_w * rate))
    lo, hi = poisson_ci(n)
    tr, re, nu, t06 = N(y, "A04"), N(y, "A05"), N(y, "A06"), N(y, "A07")
    ann.append([y, n, r(rec["male_pct"]), r(rec["los_mean"]), r(rec["los_sd"]),
                r(pct(grp(B(y, "A02"), GE60), n)), m, r(pct(grp(B(y, "A01"), GE60), m)),
                r(1000 * n / m, 2), r(1000 * lo / m, 2), r(1000 * hi / m, 2), r(std, 2),
                d, r(pct(d, n)), tr, r(pct(tr, n)), t06, re, r(pct(re, n)), nu, r(pct(nu, n)),
                n - d - tr - re - nu, r(pct(n - d - tr - re - nu, n)),
                N(y, "E02"), r(pct(N(y, "E02"), n)), N(y, "T02"), r(pct(N(y, "T02"), n))])
HDR_ANN = ["year", "episodes", "male_pct", "los_mean", "los_sd", "aged_60plus_pct",
           "stroke_episodes", "stroke_60plus_pct", "per_1000", "per_1000_lcl", "per_1000_ucl",
           "per_1000_age_standardised", "deaths", "mortality_pct", "transfers", "transfer_pct",
           "transfers_06_only", "rehabilitation", "rehabilitation_pct", "nursing", "nursing_pct",
           "other", "other_pct", "oedema_coded", "oedema_coded_pct", "thrombectomy",
           "thrombectomy_pct"]
write("annual_profile.csv", HDR_ANN, ann)
S["annual"] = {row[0]: dict(zip(HDR_ANN[1:], row[1:])) for row in ann}
male = sum(Q[y]["A02"]["male_pct"] * N(y, "A02") for y in YEARS) / NT
losm = sum(Q[y]["A02"]["los_mean"] * N(y, "A02") for y in YEARS) / NT
lossd = math.sqrt(sum(N(y, "A02") * (Q[y]["A02"]["los_sd"] ** 2 + (Q[y]["A02"]["los_mean"] - losm) ** 2)
                      for y in YEARS) / NT)
S["male_pct"] = r(male)
S["los_mean_sd"] = [r(losm), r(lossd)]
S["episodes_range"] = [min(x[1] for x in ann), max(x[1] for x in ann)]
S["per_1000_range"] = [min(x[8] for x in ann), max(x[8] for x in ann)]
S["std_per_1000_range"] = [min(x[11] for x in ann), max(x[11] for x in ann)]
S["per_1000_pooled"] = r(1000 * NT / MT, 2)

# ----------------------------------------------------------- temporal change
# grouped Poisson model: age-band effects + linear calendar year, offset log(stroke episodes)
yv, Xr, off, ylt = [], [], [], []
for t, y in enumerate(YEARS):
    c, dd = B(y, "A02"), B(y, "A01")
    for i, b in enumerate(BANDS):
        row = [1.0] + [1.0 if j == i else 0.0 for j in range(1, len(BANDS))] + [t]
        yv.append(c[i]); Xr.append(row); off.append(math.log(dd[i])); ylt.append(b in LT60)
beta, cov, disp = poisson_glm(yv, Xr, off)
k = len(BANDS)
se = math.sqrt(cov[k, k])
S["trend_age_adjusted_rr_per_year"] = [r(math.exp(beta[k]), 3), r(math.exp(beta[k] - Z * se), 3),
                                       r(math.exp(beta[k] + Z * se), 3), r(disp, 2)]
# separate slopes below and from 60 years
Xi = [row[:-1] + [row[-1] * (1.0 if lt else 0.0), row[-1] * (0.0 if lt else 1.0)]
      for row, lt in zip(Xr, ylt)]
bi, ci, di = poisson_glm(yv, Xi, off)
for name, j in (("lt60", k), ("ge60", k + 1)):
    s_ = math.sqrt(ci[j, j])
    S[f"trend_rr_per_year_{name}"] = [r(math.exp(bi[j]), 3), r(math.exp(bi[j] - Z * s_), 3),
                                      r(math.exp(bi[j] + Z * s_), 3)]
diff = bi[k] - bi[k + 1]
sed = math.sqrt(ci[k, k] + ci[k + 1, k + 1] - 2 * ci[k, k + 1])
S["trend_interaction_p"] = float(f"{2 * (0.5 * math.erfc(abs(diff / sed) / math.sqrt(2))):.2g}")
crude = poisson_glm([N(y, "A02") for y in YEARS], [[1.0, t] for t in range(len(YEARS))],
                    [math.log(N(y, "A01")) for y in YEARS])
s_ = math.sqrt(crude[1][1, 1])
S["trend_crude_rr_per_year"] = [r(math.exp(crude[0][1]), 3), r(math.exp(crude[0][1] - Z * s_), 3),
                                r(math.exp(crude[0][1] + Z * s_), 3), r(crude[2], 2)]
for key, q in (("mortality", "A03"), ("transfer", "A04"), ("rehabilitation", "A05"),
               ("oedema_coded", "E02"), ("thrombectomy", "T02")):
    zval, p = cochran_armitage([N(y, q) for y in YEARS], [N(y, "A02") for y in YEARS])
    S[f"trend_{key}"] = {"first": r(pct(N(YEARS[0], q), N(YEARS[0], "A02"))),
                         "last": r(pct(N(YEARS[-1], q), N(YEARS[-1], "A02"))),
                         "z": r(zval, 2), "p": float(f"{p:.2g}")}

# ---------------------------------------------------------------- decomposition
def volume(H, p, rr):
    return H * float(np.sum(p * rr))


dec_rows = []
y0, y1 = YEARS[0], YEARS[-1]
for a, b_ in [(YEARS[i], YEARS[i + 1]) for i in range(len(YEARS) - 1)] + [(y0, y1)]:
    H0, H1 = N(a, "A01"), N(b_, "A01")
    p0, p1 = B(a, "A01") / H0, B(b_, "A01") / H1
    r0, r1 = B(a, "A02") / B(a, "A01"), B(b_, "A02") / B(b_, "A01")
    v0, v1 = volume(H0, p0, r0), volume(H1, p1, r1)
    parts = shapley3(volume, (H0, p0, r0), (H1, p1, r1))
    check(f"decomposition {a}-{b_} reproduces counts", abs(v0 - N(a, "A02")) < 1e-6 and abs(v1 - N(b_, "A02")) < 1e-6)
    check(f"decomposition {a}-{b_} sums", abs(sum(parts) - (v1 - v0)) < 1e-6)
    dec_rows.append([a, b_, int(round(v0)), int(round(v1)), r(v1 - v0, 1)] + [r(x, 1) for x in parts])
write("decomposition.csv", ["from", "to", "episodes_from", "episodes_to", "change",
                            "stroke_volume", "stroke_age_structure", "age_specific_utilisation"], dec_rows)
S["decomposition_first_last"] = dict(zip(["from", "to", "episodes_from", "episodes_to", "change",
                                          "stroke_volume", "age_structure", "utilisation"], dec_rows[-1]))
S["decomposition_cumulative_yearly"] = {
    "stroke_volume": r(sum(x[5] for x in dec_rows[:-1]), 1),
    "age_structure": r(sum(x[6] for x in dec_rows[:-1]), 1),
    "utilisation": r(sum(x[7] for x in dec_rows[:-1]), 1)}

# ------------------------------------------------------- alternative definitions
def union_posterior(y):
    """Episodes with any posterior fossa marker: PS + PG - PGS. A suppressed PGS is
    0 to 3 episodes; the main estimate uses 0 (largest union, i.e. the most episodes
    removed in the exclusion analysis) and the bound is reported."""
    v = B(y, "PS") + B(y, "PG") - B(y, "PGS")
    n = N(y, "PS") + N(y, "PG") - N(y, "PGS")
    return v, n, (3 if sup(y, "PGS") else 0)


def ucount(y, suffix):
    return (B(y, "PS" + suffix) + B(y, "PG" + suffix) - B(y, "PGS" + suffix),
            N(y, "PS" + suffix) + N(y, "PG" + suffix) - N(y, "PGS" + suffix),
            sum(3 if sup(y, q + suffix) else 0 for q in ("PS", "PG", "PGS")))


defs = {}
pc = sum(union_posterior(y)[0] for y in YEARS)
pd_ = sum(ucount(y, "7")[0] for y in YEARS)
pt = sum(ucount(y, "TR")[0] for y in YEARS)
defs["Primary: arterial infarction with decompression"] = (coh, dth, trf, den)
defs["With coded brain compression or oedema"] = (
    sum(B(y, "E02") for y in YEARS), sum(B(y, "E03") for y in YEARS), sum(B(y, "E04") for y in YEARS), den)
defs["Without coded brain compression or oedema"] = (
    coh - sum(B(y, "E02") for y in YEARS), dth - sum(B(y, "E03") for y in YEARS),
    trf - sum(B(y, "E04") for y in YEARS), den)
defs["Excluding posterior fossa markers"] = (coh - pc, dth - pd_, trf - pt, den)
defs["Posterior fossa marker present"] = (pc, pd_, pt, den)
defs["Supratentorial access code present"] = (
    sum(B(y, "H") for y in YEARS), sum(B(y, "H7") for y in YEARS), sum(B(y, "HTR") for y in YEARS), den)
alt = []
for name, (c, d, t, dn) in defs.items():
    n = c.sum()
    a, b0, a1, b1 = grp(c, LT60), grp(dn, LT60), grp(c, GE60), grp(dn, GE60)
    rr = rate_ratio(a, b0, a1, b1) if a1 > 0 else (float("nan"),) * 3
    md = rate_ratio(grp(d, GE60), a1, grp(d, LT60), a) if grp(d, LT60) > 0 and grp(d, GE60) > 0 else (float("nan"),) * 3
    alt.append([name, int(n), r(pct(n, NT)), r(pct(a1, n)), r(1000 * n / MT, 2), r(1000 * a / b0, 2),
                r(1000 * a1 / b1, 2), r(rr[0], 2), r(rr[1], 2), r(rr[2], 2),
                int(d.sum()), r(pct(d.sum(), n)), r(pct(grp(d, LT60), a)), r(pct(grp(d, GE60), a1)),
                r(pct(t.sum(), n))])
HDR_ALT = ["definition", "episodes", "pct_of_primary", "aged_60plus_pct", "per_1000_all",
           "per_1000_lt60", "per_1000_ge60", "ratio_lt60_ge60", "ratio_lcl", "ratio_ucl",
           "deaths", "mortality_pct", "mortality_lt60", "mortality_ge60", "transfer_pct"]
write("alternative_definitions.csv", HDR_ALT, alt)
S["alternative_definitions"] = {row[0]: dict(zip(HDR_ALT[1:], row[1:])) for row in alt}
S["posterior_union_suppression_bound_total"] = int(sum(union_posterior(y)[2] for y in YEARS))


def union_range(suffix):
    """Range of the posterior fossa union for a subset query (deaths '7', transfers 'TR')
    when PG or PGS subset counts are suppressed (0 to 3 episodes each). The union is
    PS + (PG - PGS), and PG - PGS lies in [0, 3] if PG is suppressed and in
    [max(PG - 3, 0), PG] if only PGS is suppressed."""
    main = lo = hi = 0
    for y in YEARS:
        ps, pg, pgs = N(y, "PS" + suffix), N(y, "PG" + suffix), N(y, "PGS" + suffix)
        main += ps + pg - pgs
        if sup(y, "PG" + suffix):
            dlo, dhi = 0, 3
        elif sup(y, "PGS" + suffix):
            dlo, dhi = max(pg - 3, 0), pg
        else:
            dlo = dhi = pg - pgs
        lo += ps + dlo
        hi += ps + dhi
    return main, lo, hi


_d, _t = union_range("7"), union_range("TR")
_n_ex = NT - int(sum(union_posterior(y)[1] for y in YEARS))
S["posterior_union_bounds"] = {
    "deaths": list(_d), "transfers": list(_t),
    "mortality_excluding_posterior_pct": [r(pct(DT - x, _n_ex)) for x in _d],
    "mortality_posterior_pct": [r(pct(x, NT - _n_ex)) for x in _d]}
check("posterior union bounds contain main estimate", _d[1] <= _d[0] <= _d[2] and _t[1] <= _t[0] <= _t[2])
S["posterior_by_year"] = {y: {"suboccipital_access": N(y, "PS"), "G46.4": N(y, "PG"),
                              "both": "S" if sup(y, "PGS") else N(y, "PGS"),
                              "union": int(union_posterior(y)[1]),
                              "union_pct": r(pct(union_posterior(y)[1], N(y, "A02")))} for y in YEARS}
S["supratentorial_by_year"] = {y: {"n": N(y, "H"), "pct": r(pct(N(y, "H"), N(y, "A02")))} for y in YEARS}

# age-specific utilisation under each definition (figure input)
rows = []
for name, (c, d, t, dn) in defs.items():
    for i, b in enumerate(BANDS):
        lo, hi = poisson_ci(c[i])
        rows.append([name, b, int(c[i]), int(dn[i]), r(1000 * c[i] / dn[i], 3),
                     r(1000 * lo / dn[i], 3), r(1000 * hi / dn[i], 3)])
write("utilisation_by_definition_and_age.csv",
      ["definition", "age_band", "episodes", "stroke_episodes", "per_1000", "lcl", "ucl"], rows)

# oedema-coded denominator: share operated among strokes with coded oedema
eden = sum(B(y, "E01") for y in YEARS)
eco = sum(B(y, "E02") for y in YEARS)
rows = []
for i, b in enumerate(BANDS):
    lo, hi = wilson(eco[i], eden[i])
    rows.append([b, int(eden[i]), int(eco[i]), r(pct(eco[i], eden[i])), r(100 * lo), r(100 * hi),
                 r(pct(eco[i], coh[i]))])
for name, g in (("<60", LT60), (">=60", GE60), ("All ages", BANDS)):
    a, b0 = grp(eco, g), grp(eden, g)
    lo, hi = wilson(a, b0)
    rows.append([name, int(b0), int(a), r(pct(a, b0)), r(100 * lo), r(100 * hi), r(pct(a, grp(coh, g)))])
write("oedema_denominator_by_age.csv", ["age_band", "oedema_coded_strokes", "with_decompression",
                                        "pct", "lcl", "ucl", "coded_share_of_decompressions_pct"], rows)
S["oedema"] = {row[0]: dict(zip(["strokes", "operated", "pct", "lcl", "ucl", "coded_share"], row[1:]))
               for row in rows}
S["oedema_ratio_lt60_vs_ge60"] = r((grp(eco, LT60) / grp(eden, LT60)) / (grp(eco, GE60) / grp(eden, GE60)), 1)
ecoded = [pct(N(y, "E02"), N(y, "A02")) for y in YEARS]
S["oedema_coded_share_range"] = [r(min(ecoded)), r(max(ecoded))]

# ------------------------------------------------------------- reperfusion
rows = []
for y in YEARS + ["Pooled"]:
    ys = YEARS if y == "Pooled" else [y]
    t1 = sum(N(z, "T01") for z in ys)
    t2 = sum(N(z, "T02") for z in ys)
    a1 = sum(N(z, "A01") for z in ys)
    a2 = sum(N(z, "A02") for z in ys)
    rr = rate_ratio(t2, t1, a2 - t2, a1 - t1)
    rows.append([y, t1, t2, r(1000 * t2 / t1, 1), a1 - t1, a2 - t2, r(1000 * (a2 - t2) / (a1 - t1), 2),
                 r(rr[0], 1), r(rr[1], 1), r(rr[2], 1), r(pct(t1, a1))])
write("reperfusion.csv", ["year", "thrombectomy_strokes", "thrombectomy_with_decompression",
                          "per_1000_thrombectomy", "no_thrombectomy_strokes",
                          "no_thrombectomy_with_decompression", "per_1000_no_thrombectomy",
                          "rate_ratio", "lcl", "ucl", "thrombectomy_pct_of_strokes"], rows)
S["reperfusion"] = {row[0]: row[1:] for row in rows}
t1a = sum(B(y, "T01") for y in YEARS)
t2a = sum(B(y, "T02") for y in YEARS)
S["reperfusion_by_age_per_1000"] = {
    b: [r(1000 * t2a[i] / t1a[i], 1), r(1000 * (coh[i] - t2a[i]) / (den[i] - t1a[i]), 2)]
    for i, b in enumerate(BANDS)}
zt, pt_ = cochran_armitage([N(y, "T02") for y in YEARS], [N(y, "T01") for y in YEARS])
S["trend_decompression_among_thrombectomy"] = {"z": r(zt, 2), "p": float(f"{pt_:.2g}")}

# ---------------------------------------------------- transfer sensitivity
def scen(dd, tt, nn, q):
    return (dd + q * tt) / nn


rows = []
for name, g in [(b, [b]) for b in BANDS] + [("<60", LT60), (">=60", GE60), ("All ages", BANDS)]:
    nn, dd, tt = grp(coh, g), grp(dth, g), grp(trf, g)
    rows.append([name, int(nn), int(dd), int(tt)] +
                [r(100 * scen(dd, tt, nn, q)) for q in (0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0)])
write("transfer_mortality_scenarios.csv",
      ["age_group", "episodes", "deaths", "transfers", "q0", "q05", "q10", "q20", "q30", "q50", "q100"], rows)
S["transfer_scenarios"] = {row[0]: row[1:] for row in rows}
mY, tY = grp(dth, LT60) / c0, grp(trf, LT60) / c0
mO, tO = grp(dth, GE60) / c1, grp(trf, GE60) / c1
S["transfer_tipping"] = {
    "m_lt60": r(100 * mY), "t_lt60": r(100 * tY), "m_ge60": r(100 * mO), "t_ge60": r(100 * tO),
    "delta_at_q0_pp": r(100 * (mO - mY)),
    # q_young needed to equalise when q_old = 0 and when q_old = q_young
    "q_young_needed_if_q_old_0": r(100 * (mO - mY) / tY),
    "q_young_needed_if_q_old_equal_any": "difference persists" if tO >= tY else
        r(100 * (mO - mY) / (tY - tO)),
    "q_young_minus_q_old_needed_if_q_old_20": r(100 * ((mO - mY + 0.2 * tO) / tY - 0.2)),
}

# ------------------------------------------------- neurocritical care markers
reg_rows = []
CODES = [("8-924", "Invasive neurological monitoring"), ("5-022.00", "External ventricular drain"),
         ("8-701", "Endotracheal intubation"), ("G93.6", "Cerebral oedema (secondary)"),
         ("G93.5", "Brain compression (secondary)"), ("G46.0", "MCA syndrome (secondary)"),
         ("G46.4", "Cerebellar syndrome (secondary)"), ("G91.1", "Obstructive hydrocephalus (secondary)"),
         ("5-010.10", "Craniectomy access, calvaria"), ("5-010.00", "Craniotomy access, calvaria"),
         ("5-010.13", "Craniectomy access, temporal"), ("5-010.14", "Craniectomy access, suboccipital"),
         ("5-010.04", "Craniotomy access, suboccipital"), ("5-015.20", "Excision of other diseased intracerebral tissue, one lobe")]
for code, label in CODES:
    row = [code, label]
    tot = 0
    for y in YEARS:
        reg = Q[y].get("A02_registers", {})
        m = {c: n for c, n, _ in reg.get("sdx", []) + reg.get("proc", [])}
        v = m.get(code)
        row.append(v if v is not None else "<5")
        tot += v or 0
    row += [tot, r(pct(tot, NT))]
    reg_rows.append(row)
write("register_markers.csv", ["code", "label"] + YEARS + ["pooled_at_least", "pooled_pct_at_least"], reg_rows)
S["register_markers"] = {row[0]: {"pooled": row[-2], "pct": row[-1]} for row in reg_rows}

# principal-diagnosis composition of the cohort (register of query A02)
pdx_rows, pdx_tot = [], {}
for y in YEARS:
    reg = Q[y].get("A02_registers", {}).get("pdx")
    if not reg:
        continue
    m = {c[0]: c[1] for c in reg}
    check(f"{y} principal-diagnosis register sums to cohort", sum(m.values()) == N(y, "A02"),
          f"{sum(m.values())} vs {N(y, 'A02')}")
    for c, v in m.items():
        pdx_tot[c] = pdx_tot.get(c, 0) + v
    pdx_rows.append([y] + [m.get(c, 0) for c in ["I63.0", "I63.1", "I63.2", "I63.3", "I63.4", "I63.5", "I63.8", "I63.9"]])
write("principal_diagnosis_by_year.csv", ["year", "I63.0", "I63.1", "I63.2", "I63.3", "I63.4", "I63.5", "I63.8", "I63.9"],
      pdx_rows)
if pdx_rows and len(pdx_rows) == len(YEARS):
    tot = sum(pdx_tot.values())
    S["pdx_share"] = {c: r(pct(v, tot)) for c, v in sorted(pdx_tot.items())}
    S["pdx_cerebral_artery_share"] = r(pct(sum(pdx_tot.get(c, 0) for c in ("I63.3", "I63.4", "I63.5")), tot))
    S["pdx_precerebral_share"] = r(pct(sum(pdx_tot.get(c, 0) for c in ("I63.0", "I63.1", "I63.2")), tot))

# venous infarction excluded from the primary cohort
S["venous_I63_6"] = {y: ("S" if sup(y, "V02") else N(y, "V02")) for y in YEARS}

# ---------------------------------------------------------- reconciliation
# The 2019-2024 release (v1.x) used all nine I63 codes. Arterial cohort + venous (I63.6)
# decompression episodes must reproduce the earlier cohort; a suppressed V02 is 0-3.
base_file = os.path.join(os.path.dirname(RESULTS), "annual_profile.csv")
if os.path.exists(base_file):
    with open(base_file, encoding="utf-8") as f:
        base = {row["year"]: row for row in csv.DictReader(f)}
    rec_rows = []
    for y in YEARS:
        if y not in base:
            continue
        b_all, b_den = int(base[y]["episodes"]), int(base[y]["primary_I63_episodes"])
        diff = b_all - N(y, "A02")
        ok = (0 <= diff <= 3) if sup(y, "V02") else diff == N(y, "V02")
        rec_rows.append([y, b_all, N(y, "A02"), "<4" if sup(y, "V02") else N(y, "V02"), ok,
                         b_den, N(y, "A01"), b_den - N(y, "A01")])
        check(f"{y} arterial + venous decompression = v1 cohort", ok, f"{b_all} vs {N(y, 'A02')}")
        check(f"{y} v1 denominator exceeds arterial denominator", b_den > N(y, "A01"))
    write("reconciliation_v1.csv", ["year", "v1_cohort_all_I63", "arterial_cohort", "venous_cohort",
                                    "consistent", "v1_denominator_all_I63", "arterial_denominator",
                                    "venous_principal_episodes"], rec_rows)
    S["venous_denominator_pooled_2019_2024"] = int(sum(x[-1] for x in rec_rows))

write("checks.csv", ["check", "passed", "detail"], CHECKS)
S["checks_failed"] = [c[0] for c in CHECKS if not c[1]]
with open(os.path.join(RESULTS, "summary.json"), "w", encoding="utf-8") as f:
    json.dump(S, f, indent=1, ensure_ascii=False)
print(json.dumps({k: S[k] for k in ["totals", "util_ratio_lt60_vs_ge60", "checks_failed"]}, indent=1))
if S["checks_failed"]:
    raise SystemExit("checks failed: " + "; ".join(S["checks_failed"]))
