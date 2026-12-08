#!/usr/bin/env python3
"""Figures for data years 2019-2025 (version 2), drawn from the CSV files in results/v2.

Each figure is written as vector PDF and EPS, as TIFF at 1200 dpi (line art) and as
PNG at 600 dpi for embedding in documents.
"""
import csv
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from revision_common import BANDS, FIGURES, RESULTS, YEARS  # noqa: E402

os.makedirs(FIGURES, exist_ok=True)
MM = 1 / 25.4
INK = "#222222"
GREY = "#8c8c8c"
LIGHT = "#c8c8c8"
ACCENT = "#3d6f8e"
LABELS = ["<40", "40–49", "50–54", "55–59", "60–64", "65–74", "75–79", "≥80"]

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "lines.linewidth": 0.8,
    "lines.markersize": 3.2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "legend.frameon": False, "legend.fontsize": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.transparent": False, "figure.facecolor": "white"})


def read(name):
    with open(os.path.join(RESULTS, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fl(x):
    return float("nan") if x in ("", None) else float(x)


def panel(ax, letter):
    ax.text(-0.16, 1.02, letter, transform=ax.transAxes, fontsize=8, va="bottom", ha="left", color=INK)


def save(fig, name):
    for ext, kw in (("pdf", {"metadata": {"CreationDate": None}}), ("eps", {}),
                    ("png", {"dpi": 600}), ("tiff", {"dpi": 1200})):
        extra = {"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tiff" else {}
        fig.savefig(os.path.join(FIGURES, f"{name}.{ext}"), bbox_inches="tight", pad_inches=0.02,
                    **kw, **extra)
    plt.close(fig)


def errbar(ax, x, y, lo, hi, **kw):
    y, lo, hi = np.asarray(y), np.asarray(lo), np.asarray(hi)
    ax.errorbar(x, y, yerr=[y - lo, hi - y], fmt=kw.pop("fmt", "o"), capsize=0,
                elinewidth=0.6, **kw)


age = {r["age_band"]: r for r in read("age_profile_pooled.csv")}
x = np.arange(len(BANDS))

# ------------------------------------------------------------------ Figure 1
fig, axs = plt.subplots(1, 3, figsize=(174 * MM, 58 * MM))
fig.subplots_adjust(wspace=0.42)
ax = axs[0]
ax.plot(x, [fl(age[b]["stroke_pct"]) for b in BANDS], "o", mfc="white", mec=GREY, mew=0.7, ls="none")
ax.plot(x, [fl(age[b]["episodes_pct"]) for b in BANDS], "o", color=ACCENT, ls="none")
ax.text(6.7, fl(age["80+"]["stroke_pct"]), "All stroke\nepisodes", ha="right", va="center",
        fontsize=6, color=GREY)
ax.text(5.0, fl(age["65-74"]["episodes_pct"]) + 4, "Decompression", ha="center", fontsize=6, color=ACCENT)
ax.set_ylabel("Share of episodes (%)")
ax.set_ylim(0, 45)
panel(ax, "a")

ax = axs[1]
errbar(ax, x, [fl(age[b]["per_1000"]) for b in BANDS], [fl(age[b]["per_1000_lcl"]) for b in BANDS],
       [fl(age[b]["per_1000_ucl"]) for b in BANDS], color=ACCENT, ms=3.2)
ax.set_yscale("log")
ax.set_ylim(0.1, 30)
ax.set_yticks([0.03, 0.1, 0.3, 1, 3, 10, 30])
ax.set_yticklabels(["0.03", "0.1", "0.3", "1", "3", "10", "30"])
ax.minorticks_off()
ax.set_ylabel("Decompression episodes per 1000\nstroke episodes")
panel(ax, "b")

oed = {r["age_band"]: r for r in read("oedema_denominator_by_age.csv")}
ax = axs[2]
errbar(ax, x, [fl(oed[b]["pct"]) for b in BANDS], [fl(oed[b]["lcl"]) for b in BANDS],
       [fl(oed[b]["ucl"]) for b in BANDS], color=ACCENT, ms=3.2)
ax.set_ylim(0, 50)
ax.set_ylabel("Decompression among stroke episodes\nwith coded oedema (%)")
panel(ax, "c")
for ax in axs:
    ax.set_xticks(x)
    ax.set_xticklabels(LABELS, rotation=45, ha="right")
    ax.set_xlabel("Age (years)")
    ax.axvline(3.5, color=LIGHT, lw=0.5, ls=(0, (2, 2)), zorder=0)
save(fig, "fig1_age_utilisation")

# ------------------------------------------------------------------ Figure 2
fig, axs = plt.subplots(1, 2, figsize=(130 * MM, 58 * MM))
fig.subplots_adjust(wspace=0.38)
ax = axs[0]
errbar(ax, x, [fl(age[b]["mortality_pct"]) for b in BANDS], [fl(age[b]["mort_lcl"]) for b in BANDS],
       [fl(age[b]["mort_ucl"]) for b in BANDS], color=INK, ms=3.2)
ax.axhline(fl(age["All ages"]["mortality_pct"]), color=GREY, lw=0.5, ls=(0, (3, 2)), zorder=0)
ax.set_ylim(0, 60)
ax.set_ylabel("In-hospital mortality (%)")
panel(ax, "a")
ax = axs[1]
errbar(ax, x, [fl(age[b]["transfer_pct"]) for b in BANDS], [fl(age[b]["transfer_lcl"]) for b in BANDS],
       [fl(age[b]["transfer_ucl"]) for b in BANDS], color=ACCENT, ms=3.2)
ax.plot(x, [fl(age[b]["rehabilitation_pct"]) for b in BANDS], "^", color=GREY, ms=3.2, ls="none")
ax.text(7.25, fl(age["80+"]["transfer_pct"]), "Transfer", va="center", fontsize=6, color=ACCENT)
ax.text(7.25, fl(age["80+"]["rehabilitation_pct"]), "Rehabilitation", va="center", fontsize=6, color=GREY)
ax.set_ylim(0, 60)
ax.set_xlim(-0.4, 8.6)
ax.set_ylabel("Share of episodes (%)")
panel(ax, "b")
for ax in axs:
    ax.set_xticks(x)
    ax.set_xticklabels(LABELS, rotation=45, ha="right")
    ax.set_xlabel("Age (years)")
save(fig, "fig2_outcome_by_age")

# ------------------------------------------------------------------ Figure 3
ann = {r["year"]: r for r in read("annual_profile.csv")}
xy = np.arange(len(YEARS))
fig, axs = plt.subplots(1, 2, figsize=(130 * MM, 58 * MM))
fig.subplots_adjust(wspace=0.38)
ax = axs[0]
errbar(ax, xy - 0.08, [fl(ann[y]["per_1000"]) for y in YEARS], [fl(ann[y]["per_1000_lcl"]) for y in YEARS],
       [fl(ann[y]["per_1000_ucl"]) for y in YEARS], color=ACCENT, ms=3.2)
ax.plot(xy + 0.08, [fl(ann[y]["per_1000_age_standardised"]) for y in YEARS], "o", mfc="white",
        mec=INK, mew=0.7, ms=3.2)
ax.set_ylim(0, 5)
ax.set_ylabel("Decompression episodes per 1000\nstroke episodes")
ax.text(6.1, fl(ann[YEARS[-1]]["per_1000"]) + 0.45, "Crude", fontsize=6, color=ACCENT, ha="right")
ax.text(6.1, fl(ann[YEARS[-1]]["per_1000_age_standardised"]) - 0.6, "Age-standardised", fontsize=6,
        color=INK, ha="right")
panel(ax, "a")
ax = axs[1]
series = [("transfer_pct", "Transfer", ACCENT, "o", ACCENT),
          ("mortality_pct", "Death", INK, "s", "white"),
          ("rehabilitation_pct", "Rehabilitation", GREY, "^", GREY),
          ("other_pct", "Other", LIGHT, "D", "white")]
for key, lab, col, m, mfc in series:
    yv = [fl(ann[y][key]) for y in YEARS]
    ax.plot(xy, yv, marker=m, color=col, mfc=mfc, mec=col if col != LIGHT else GREY, lw=0.6, ms=3)
    ax.text(6.25, yv[-1], lab, va="center", fontsize=6, color=col if col != LIGHT else GREY)
ax.set_ylim(0, 50)
ax.set_xlim(-0.4, 7.9)
ax.set_ylabel("Share of episodes (%)")
panel(ax, "b")
for ax in axs:
    ax.set_xticks(xy)
    ax.set_xticklabels([y[2:] if i else y for i, y in enumerate(YEARS)])
    ax.set_xlabel("Data year")
save(fig, "fig3_annual")

# ---------------------------------------------------- Supplementary Figure S1
util = read("utilisation_by_definition_and_age.csv")
defs = [("Primary: arterial infarction with decompression", "Primary cohort", INK, "o", INK),
        ("Excluding posterior fossa markers", "Excluding posterior fossa markers", ACCENT, "s", "white"),
        ("With coded brain compression or oedema", "With coded oedema", GREY, "^", GREY),
        ("Supratentorial access code present", "With supratentorial access code", GREY, "D", "white")]
fig, ax = plt.subplots(figsize=(140 * MM, 66 * MM))
for k, (key, lab, col, m, mfc) in enumerate(defs):
    rr = {r["age_band"]: r for r in util if r["definition"] == key}
    off = (k - 1.5) * 0.09
    errbar(ax, x + off, [fl(rr[b]["per_1000"]) for b in BANDS], [fl(rr[b]["lcl"]) for b in BANDS],
           [fl(rr[b]["ucl"]) for b in BANDS], color=col, mfc=mfc, mec=col, ms=2.8, fmt=m, label=lab)
ax.set_yscale("log")
ax.set_ylim(0.03, 30)
ax.set_yticks([0.03, 0.1, 0.3, 1, 3, 10, 30])
ax.set_yticklabels(["0.03", "0.1", "0.3", "1", "3", "10", "30"])
ax.minorticks_off()
ax.set_xticks(x)
ax.set_xticklabels(LABELS, rotation=45, ha="right")
ax.set_xlabel("Age (years)")
ax.set_ylabel("Episodes per 1000 stroke episodes")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), handletextpad=0.3, borderaxespad=0.2)
save(fig, "figS1_definitions_by_age")

# ---------------------------------------------------- Supplementary Figure S2
dec = read("decomposition.csv")
yearly = [d for d in dec if not (d["from"] == YEARS[0] and d["to"] == YEARS[-1])]
fig, ax = plt.subplots(figsize=(110 * MM, 62 * MM))
comp = [("stroke_volume", "Number of stroke episodes", GREY, "s", "white"),
        ("stroke_age_structure", "Age structure of stroke episodes", INK, "^", INK),
        ("age_specific_utilisation", "Age-specific utilisation", ACCENT, "o", ACCENT)]
xp = np.arange(len(yearly))
ax.axhline(0, color=LIGHT, lw=0.5, zorder=0)
ax.plot(xp, [fl(d["change"]) for d in yearly], "_", color=INK, ms=9, mew=0.9, label="Total change")
for k, (key, lab, col, m, mfc) in enumerate(comp):
    ax.plot(xp + (k - 1) * 0.12, [fl(d[key]) for d in yearly], m, color=col, mfc=mfc, mec=col, ms=3,
            label=lab, ls="none")
ax.set_xticks(xp)
ax.set_xticklabels([f"{d['from']}–{d['to'][2:]}" for d in yearly])
ax.set_xlabel("Interval")
ax.set_ylabel("Change in decompression episodes")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), handletextpad=0.3)
save(fig, "figS2_decomposition")

# ---------------------------------------------------- Supplementary Figure S3
sc = {r["age_group"]: r for r in read("transfer_mortality_scenarios.csv")}
qs = np.linspace(0, 0.5, 51)
fig, ax = plt.subplots(figsize=(90 * MM, 62 * MM))
for g, lab, col, ls in (("<60", "<60 years", ACCENT, "-"), (">=60", "≥60 years", INK, (0, (3, 2)))):
    n, d, t = (fl(sc[g][k]) for k in ("episodes", "deaths", "transfers"))
    ax.plot(100 * qs, 100 * (d + qs * t) / n, color=col, ls=ls, lw=0.8)
    ax.text(51, 100 * (d + 0.5 * t) / n, lab, va="center", fontsize=6, color=col)
ax.set_xlim(0, 58)
ax.set_ylim(0, 50)
ax.set_xlabel("Assumed mortality after transfer (%)")
ax.set_ylabel("Mortality including deaths after transfer (%)")
save(fig, "figS3_transfer_scenarios")
print("figures written to", FIGURES)
