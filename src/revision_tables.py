"""Tables for the 2019-2025 analysis (version 2).

Reads data/queries_2019_2025.json and the outputs of revision_analysis.py and writes
Markdown tables to results/v2/tables. Every number in the tables is computed here or
read from results/v2; nothing is entered by hand.
"""
import csv
import json
import os

from revision_common import (BANDS, GE60, LT60, RESULTS, YEARS, bands, load, poisson_ci, total,
                             wilson)

OUT = os.path.join(RESULTS, "tables")
os.makedirs(OUT, exist_ok=True)
Q = load()["years"]
S = json.load(open(os.path.join(RESULTS, "summary.json"), encoding="utf-8"))
LABEL = {"<40": "<40", "40-49": "40–49", "50-54": "50–54", "55-59": "55–59", "60-64": "60–64",
         "65-74": "65–74", "75-79": "75–79", "80+": "≥80", "<60": "<60", ">=60": "≥60",
         "All ages": "All ages"}


def B(y, q):
    return bands(Q[y].get(q))


def N(y, q):
    return total(Q[y].get(q))


def sup(y, q):
    rec = Q[y].get(q)
    return rec is not None and rec.get("suppressed", False)


def pooled(q):
    return sum(B(y, q) for y in YEARS)


def g(v, grp):
    return int(round(sum(v[BANDS.index(b)] for b in grp)))


def n_(x):
    x = int(round(x))
    return f"{x:,}" if abs(x) >= 10000 else str(x)


def f1(x):
    return f"{x:.1f}"


def np_(x, n):
    return f"{n_(x)} ({100 * x / n:.1f})"


def npci(x, n):
    lo, hi = wilson(x, n)
    return f"{n_(x)} ({100 * x / n:.1f}; {100 * lo:.1f}–{100 * hi:.1f})"


def rate(c, d):
    lo, hi = poisson_ci(c)
    return f"{1000 * c / d:.2f} ({1000 * lo / d:.2f}–{1000 * hi / d:.2f})"


def md(header, rows, align=None):
    align = align or ["l"] + ["r"] * (len(header) - 1)
    sep = ["---:" if a == "r" else ":---" for a in align]
    out = ["| " + " | ".join(header) + " |", "| " + " | ".join(sep) + " |"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out) + "\n"


def save(name, text):
    with open(os.path.join(OUT, name), "w", encoding="utf-8") as f:
        f.write(text)


def csvrows(name):
    with open(os.path.join(RESULTS, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


GROUPS = [("<60", LT60), (">=60", GE60), ("All ages", BANDS)]

# ------------------------------------------------------------------ Table 1
coh, den = pooled("A02"), pooled("A01")
e01, e02 = pooled("E01"), pooled("E02")
union = sum(B(y, "PS") + B(y, "PG") - B(y, "PGS") for y in YEARS)
rows = []
rows.append(["Stroke episodes (reference population)"] + [n_(g(den, gr)) for _, gr in GROUPS])
rows.append(["Decompression episodes, n (% of all decompression episodes)"]
            + [np_(g(coh, gr), coh.sum()) for _, gr in GROUPS])
rows.append(["Decompression per 1000 stroke episodes (95% CI)"]
            + [rate(g(coh, gr), g(den, gr)) for _, gr in GROUPS])
rows.append(["Strokes with coded oedema that included decompression, n/N (%)"]
            + [f"{n_(g(e02, gr))}/{n_(g(e01, gr))} ({100 * g(e02, gr) / g(e01, gr):.1f})"
               for _, gr in GROUPS])
rows.append(["**Codes recorded in decompression episodes, n (%)**", "", "", ""])
for lab, v in (("Brain compression or cerebral oedema (G93.5, G93.6)", e02),
               ("Supratentorial access code", pooled("H")),
               ("Posterior fossa marker^a^", union),
               ("Endovascular thrombectomy (8-836.80)", pooled("T02"))):
    rows.append([lab] + [np_(g(v, gr), g(coh, gr)) for _, gr in GROUPS])
rows.append(["**Discharge reason, n (%; 95% CI)**", "", "", ""])
for lab, q in (("Death in hospital", "A03"), ("Transfer to another hospital^b^", "A04"),
               ("Rehabilitation facility", "A05")):
    v = pooled(q)
    rows.append([lab] + [npci(g(v, gr), g(coh, gr)) for _, gr in GROUPS])
v = pooled("A06")
rows.append(["Nursing facility"] + [np_(g(v, gr), g(coh, gr)) for _, gr in GROUPS])
oth = coh - pooled("A03") - pooled("A04") - pooled("A05") - pooled("A06")
rows.append(["Home or other"] + [np_(g(oth, gr), g(coh, gr)) for _, gr in GROUPS])
save("table1.md", md(["", "<60 years", "≥60 years", "All ages"], rows))

# ------------------------------------------------------------------ Table 2
DEFS = [("Primary: arterial infarction with decompression", "All decompression episodes (primary)"),
        ("With coded brain compression or oedema", "With coded brain compression or oedema"),
        ("Without coded brain compression or oedema", "Without coded brain compression or oedema"),
        ("Supratentorial access code present", "With supratentorial access code"),
        ("Excluding posterior fossa markers", "Without posterior fossa marker"),
        ("Posterior fossa marker present", "With posterior fossa marker")]
alt = {r["definition"]: r for r in csvrows("alternative_definitions.csv")}
rows = []
for key, lab in DEFS:
    r = alt[key]
    rows.append([lab, f"{n_(float(r['episodes']))} ({float(r['pct_of_primary']):.1f})",
                 f1(float(r["aged_60plus_pct"])),
                 f"{float(r['per_1000_lt60']):.2f}", f"{float(r['per_1000_ge60']):.2f}",
                 f"{float(r['ratio_lt60_ge60']):.2f} ({float(r['ratio_lcl']):.2f}–{float(r['ratio_ucl']):.2f})",
                 f1(float(r["mortality_lt60"])), f1(float(r["mortality_ge60"]))])
save("table2.md", md(["Case definition", "Episodes, n (% of primary)", "Aged ≥60 years, %",
                      "Per 1000 strokes, <60 years", "Per 1000 strokes, ≥60 years",
                      "Rate ratio <60 vs ≥60 (95% CI)", "Mortality <60 years, %",
                      "Mortality ≥60 years, %"], rows))

# ------------------------------------------------------- Supplementary tables
man = csvrows("../../metadata/query_manifest_v2.csv")
GLOSS = {"ART": "Arterial", "-": "–"}
rows = [[m["query_id"], GLOSS.get(m["principal_diagnosis"], m["principal_diagnosis"]),
         m["secondary_diagnosis"].replace("-", "–") if m["secondary_diagnosis"] == "-" else m["secondary_diagnosis"],
         m["procedure"].replace("-", "–") if m["procedure"] == "-" else m["procedure"],
         m["further_procedure"].replace("-", "–") if m["further_procedure"] == "-" else m["further_procedure"],
         m["discharge_reason"].replace("-", "–") if m["discharge_reason"] == "-" else m["discharge_reason"],
         m["content"][:1].upper() + m["content"][1:]] for m in man]
save("tableS1.md", md(["Query", "Principal diagnosis", "Secondary diagnosis", "Procedure",
                       "Further procedure", "Discharge reason", "Content"], rows,
                      ["l"] * 7))

ann = csvrows("annual_profile.csv")
rows = []
for a in ann:
    y = a["year"]
    rows.append([y, n_(float(a["stroke_episodes"])), a["stroke_60plus_pct"], a["episodes"],
                 a["aged_60plus_pct"], a["male_pct"], f"{a['los_mean']} ({a['los_sd']})",
                 f"{float(a['per_1000']):.2f} ({float(a['per_1000_lcl']):.2f}–{float(a['per_1000_ucl']):.2f})",
                 f"{float(a['per_1000_age_standardised']):.2f}",
                 f"{a['deaths']} ({a['mortality_pct']})", f"{a['transfers']} ({a['transfer_pct']})",
                 f"{a['rehabilitation']} ({a['rehabilitation_pct']})", f"{a['nursing']} ({a['nursing_pct']})",
                 f"{a['other']} ({a['other_pct']})"])
tot = S["totals"]
rows.append(["2019–2025", n_(tot["stroke_episodes"]), f1(S["stroke_share_ge60"]), n_(tot["episodes"]),
             f1(S["cohort_share_ge60"]), f1(S["male_pct"]),
             f"{S['los_mean_sd'][0]} ({S['los_mean_sd'][1]})",
             f"{S['per_1000_pooled']:.2f}", "–",
             np_(tot["deaths"], tot["episodes"]), np_(tot["transfers"], tot["episodes"]),
             np_(tot["rehabilitation"], tot["episodes"]),
             np_(sum(N(y, "A06") for y in YEARS), tot["episodes"]),
             np_(tot["episodes"] - tot["deaths"] - tot["transfers"] - tot["rehabilitation"]
                 - sum(N(y, "A06") for y in YEARS), tot["episodes"])])
save("tableS2.md", md(["Year", "Stroke episodes", "Stroke ≥60 y, %", "Decompression episodes",
                       "Decompression ≥60 y, %", "Men, %", "LOS, mean (SD), days",
                       "Per 1000 strokes (95% CI)", "Age-standardised per 1000",
                       "Death, n (%)", "Transfer, n (%)", "Rehabilitation, n (%)",
                       "Nursing facility, n (%)", "Home or other, n (%)"], rows))

# S3: utilisation by definition and age band
util = csvrows("utilisation_by_definition_and_age.csv")
rows = []
for key, lab in DEFS:
    for r in [u for u in util if u["definition"] == key]:
        rows.append([lab if r["age_band"] == BANDS[0] else "", LABEL[r["age_band"]], r["episodes"],
                     n_(float(r["stroke_episodes"])),
                     f"{float(r['per_1000']):.2f} ({float(r['lcl']):.2f}–{float(r['ucl']):.2f})"])
save("tableS3.md", md(["Case definition", "Age, years", "Episodes", "Stroke episodes",
                       "Per 1000 strokes (95% CI)"], rows, ["l", "l", "r", "r", "r"]))

# S4: posterior fossa and supratentorial markers by year
rows = []
for y in YEARS:
    p = S["posterior_by_year"][y]
    st = S["supratentorial_by_year"][y]
    both = p["both"] if p["both"] != "S" else "<4"
    rows.append([y, N(y, "A02"), p["suboccipital_access"], p["G46.4"], both,
                 f"{p['union']} ({p['union_pct']})", f"{st['n']} ({st['pct']})"])
pu = sum(S["posterior_by_year"][y]["union"] for y in YEARS)
psum = sum(S["supratentorial_by_year"][y]["n"] for y in YEARS)
rows.append(["2019–2025", tot["episodes"], sum(N(y, "PS") for y in YEARS),
             sum(N(y, "PG") for y in YEARS), sum(N(y, "PGS") for y in YEARS),
             np_(pu, tot["episodes"]), np_(psum, tot["episodes"])])
save("tableS4.md", md(["Year", "Decompression episodes", "Suboccipital access (5-010.04/.14)",
                       "Cerebellar syndrome (G46.4)", "Both", "Any posterior fossa marker, n (%)",
                       "Supratentorial access, n (%)"], rows))

# S5: oedema-coded strokes by age
rows = []
for r in csvrows("oedema_denominator_by_age.csv"):
    rows.append([LABEL[r["age_band"]], n_(float(r["oedema_coded_strokes"])), r["with_decompression"],
                 f"{r['pct']} ({r['lcl']}–{r['ucl']})", r["coded_share_of_decompressions_pct"]])
save("tableS5.md", md(["Age, years", "Strokes with coded oedema", "With decompression",
                       "Decompression, % (95% CI)", "Coded oedema among decompression episodes, %"],
                      rows))

# S6: temporal change
t = S
rows = [["Utilisation, crude (rate ratio per year)",
         f"{t['trend_crude_rr_per_year'][0]:.3f} ({t['trend_crude_rr_per_year'][1]:.3f}–{t['trend_crude_rr_per_year'][2]:.3f})"],
        ["Utilisation, age-adjusted (rate ratio per year)",
         f"{t['trend_age_adjusted_rr_per_year'][0]:.3f} ({t['trend_age_adjusted_rr_per_year'][1]:.3f}–{t['trend_age_adjusted_rr_per_year'][2]:.3f})"],
        ["Utilisation <60 years (rate ratio per year)",
         f"{t['trend_rr_per_year_lt60'][0]:.3f} ({t['trend_rr_per_year_lt60'][1]:.3f}–{t['trend_rr_per_year_lt60'][2]:.3f})"],
        ["Utilisation ≥60 years (rate ratio per year)",
         f"{t['trend_rr_per_year_ge60'][0]:.3f} ({t['trend_rr_per_year_ge60'][1]:.3f}–{t['trend_rr_per_year_ge60'][2]:.3f})"],
        ["Difference in slope, <60 vs ≥60 years (P)", f"{t['trend_interaction_p']}"]]
for key, lab in (("mortality", "In-hospital death"), ("transfer", "Transfer to another hospital"),
                 ("rehabilitation", "Discharge to rehabilitation"),
                 ("oedema_coded", "Coded brain compression or oedema"),
                 ("thrombectomy", "Thrombectomy in the same episode")):
    v = t[f"trend_{key}"]
    p = v["p"]
    ps = "<0.001" if p < 0.001 else f"{p:.3f}" if p < 0.01 else f"{p:.2f}"
    rows.append([f"{lab}, % in 2019 and 2025 (P for trend)", f"{v['first']} and {v['last']} ({ps})"])
save("tableS6a.md", md(["Quantity", "Estimate"], rows, ["l", "l"]))
rows = []
for r in csvrows("decomposition.csv"):
    rows.append([f"{r['from']}–{r['to']}", r["episodes_from"], r["episodes_to"], f1(float(r["change"])),
                 f1(float(r["stroke_volume"])), f1(float(r["stroke_age_structure"])),
                 f1(float(r["age_specific_utilisation"]))])
save("tableS6b.md", md(["Interval", "Episodes, first year", "Episodes, second year", "Change",
                        "Number of stroke episodes", "Age structure of stroke episodes",
                        "Age-specific utilisation"], rows))

# S7: transfer scenarios
rows = []
for r in csvrows("transfer_mortality_scenarios.csv"):
    rows.append([LABEL[r["age_group"]], r["episodes"], r["deaths"], r["transfers"], r["q0"], r["q10"],
                 r["q20"], r["q30"], r["q50"], r["q100"]])
save("tableS7.md", md(["Age, years", "Episodes", "Deaths", "Transfers", "0%", "10%", "20%", "30%",
                       "50%", "100%"], rows))

# S8: thrombectomy
rows = []
for r in csvrows("reperfusion.csv"):
    rows.append([r["year"].replace("Pooled", "2019–2025"), n_(float(r["thrombectomy_strokes"])),
                 r["thrombectomy_with_decompression"], r["per_1000_thrombectomy"],
                 n_(float(r["no_thrombectomy_strokes"])), r["no_thrombectomy_with_decompression"],
                 r["per_1000_no_thrombectomy"], f"{r['rate_ratio']} ({r['lcl']}–{r['ucl']})"])
save("tableS8.md", md(["Year", "Strokes with thrombectomy", "With decompression", "Per 1000",
                       "Strokes without thrombectomy", "With decompression", "Per 1000",
                       "Rate ratio (95% CI)"], rows))

# S9: register markers and principal diagnoses
rows = []
for r in csvrows("register_markers.csv"):
    rows.append([r["code"], r["label"]] + [r[y] for y in YEARS]
                + [f"{r['pooled_at_least']} ({r['pooled_pct_at_least']})"])
save("tableS9a.md", md(["Code", "Description"] + YEARS + ["2019–2025, n (%)"], rows,
                       ["l", "l"] + ["r"] * 8))
pdx = csvrows("principal_diagnosis_by_year.csv")
codes = [c for c in pdx[0].keys() if c != "year"]
rows = []
for c in codes:
    vals = [int(p[c]) for p in pdx]
    rows.append([c] + [v if v else "–" for v in vals] + [np_(sum(vals), tot["episodes"])])
rows.append(["Not listed (<5 episodes)"]
            + [N(y, "A02") - sum(int(p[c]) for c in codes) for p, y in zip(pdx, YEARS)]
            + [str(tot["episodes"] - sum(int(p[c]) for p in pdx for c in codes))])
save("tableS9b.md", md(["Principal diagnosis"] + YEARS + ["2019–2025, n (%)"], rows))

# S10: reconciliation and venous infarction
rows = []
for r in csvrows("reconciliation_v1.csv"):
    rows.append([r["year"], r["v1_cohort_all_I63"], r["arterial_cohort"], r["venous_cohort"],
                 n_(float(r["v1_denominator_all_I63"])), n_(float(r["arterial_denominator"])),
                 r["venous_principal_episodes"]])
save("tableS10.md", md(["Year", "Decompression, earlier extraction (all I63)", "Decompression, arterial",
                        "Decompression, venous (I63.6)", "Strokes, earlier extraction (all I63)",
                        "Strokes, arterial", "Strokes, venous (I63.6), by difference"],
                       rows))
print("tables written to", OUT, sorted(os.listdir(OUT)))
