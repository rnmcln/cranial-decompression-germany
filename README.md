# Decompressive surgery for arterial ischaemic stroke in Germany, 2019–2025

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24236654.svg)](https://doi.org/10.5281/zenodo.24236654)

Code and extracted aggregate counts for a descriptive study of how decompressive
surgery for arterial ischaemic stroke is used across age in Germany, relative to the
stroke population of the same age, and how in-hospital mortality and discharge
destination vary with age.

The repository rebuilds every table value and figure of the study from the raw query
records in `data/raw_v2/`. It contains no individual-level data.

Version 2.0.0 replaces the 2019–2024 analysis of version 1 (see "Version 1" below).

## Study summary

**Data.** Aggregate counts from the InEK DatenBrowser (<https://datenbrowser.inek.org>),
which publishes the discharge data that German hospitals reimbursed under the Diagnosis
Related Groups system transmit under §21 KHEntgG. Data years 2019 to 2025, all queried
on 8 December 2026. The 2025 data year is published as "DRG 2025 gruppiert nach 2026".
The unit of observation is the discharge episode; episodes of the same patient are not
linked.

**Reference population.** Episodes with a principal diagnosis of arterial cerebral
infarction, ICD-10-GM I63.0 to I63.5, I63.8 or I63.9. Venous infarction (I63.6) is
excluded and its decompression episodes are counted separately.

**Cohort.** Reference-population episodes with OPS 5-012.0 (decompression).

**Measures.** Age distribution of cohort and reference population; decompression
episodes per 1000 stroke episodes of the same age; decompression among strokes with
coded brain compression or cerebral oedema (G93.5, G93.6); in-hospital death (discharge
reason 07); transfer (06, 08, 29; 06 and 08 in 2019, when reason 29 did not exist);
rehabilitation (09) and nursing facility (10); posterior fossa markers (OPS 5-010.04,
5-010.14, ICD-10-GM G46.4) and supratentorial access codes (OPS 5-010.00 to .03,
5-010.10 to .13); thrombectomy (OPS 8-836.80); selected register codes.

**Analyses.** Wilson and Poisson (Byar) intervals; risk ratio, risk difference
(Newcombe) and rate ratio; direct age standardisation to the pooled 2019–2025 age
distribution; Poisson regression of cohort episodes on age band and year with the
logarithm of stroke episodes as offset, standard errors scaled when the Pearson
dispersion exceeds 1, and separate slopes below and from 60 years; Cochran–Armitage
tests; three-factor Shapley decomposition of annual change (stroke volume, age
structure, age-specific utilisation); mortality under assumed proportions of deaths
after transfer; alternative case definitions.

**Main results (2019–2025 pooled).**

| Measure | Value |
|---|---|
| Stroke episodes (reference population) | 1,749,978 |
| Decompression episodes | 6381 (853 to 968 per year) |
| Aged 60 years or older | 49.9% of decompression episodes; 85.8% of stroke episodes |
| Decompression per 1000 stroke episodes | 17.49 below 40 years; 0.20 at 80 years or older; rate ratio below versus from 60 years 6.06 (95% CI 5.77–6.37) |
| Decompression among strokes with coded oedema | 34.4% below 60 years; 9.7% from 60 years |
| In-hospital mortality | 19.8% below 60 years; 30.3% from 60 years; risk ratio 1.53 (1.40–1.67) |
| Transfer to another hospital | 41.0% |
| Age-adjusted change in utilisation | rate ratio per year 0.990 (0.978–1.002) |

## Repository layout

```
data/
  raw_v2/<year>.txt          one line per query: id | episodes | 16 age-band counts |
                             % men | mean and SD of length of stay | PCCL distribution |
                             extraction time | filters applied; then the secondary-
                             diagnosis/procedure and principal-diagnosis registers of
                             the cohort query
  queries_2019_2025.json     the same records parsed (generated)
metadata/
  query_manifest_v2.csv      definition of the 26 queries run for every data year
src/
  revision_common.py         definitions, loading, interval estimators, Poisson model,
                             Shapley decomposition
  revision_build_data.py     raw_v2 -> queries_2019_2025.json
  revision_analysis.py       all estimates and 324 consistency checks -> results/v2
  revision_figures.py        figures -> figures/v2 (PDF, EPS, PNG 600 dpi, TIFF 1200 dpi)
  revision_tables.py         Markdown tables -> results/v2/tables
results/v2/                  CSV tables, summary.json, checks.csv, tables/ (generated)
figures/v2/                  figures (generated)
```

Age-band counts are exact: the DatenBrowser transmits the age distribution as
unrounded shares, and share × episodes / 100 is an integer to within 0.02. Queries
with fewer than four episodes are suppressed by the source; they are stored as
suppressed, set to zero in point estimates and carried as zero to three episodes in
the bounds reported in `summary.json`. `revision_analysis.py` checks, for every year,
that age bands sum to totals, that every subset query is contained in the cohort
overall and in every age band, that discharge categories do not exceed the total, and
that the arterial cohort plus venous decompression episodes reproduce the version 1
cohort (2019–2024). It stops with an error if any check fails.

## Reproduce

Python 3.10 or later.

```bash
pip install -r requirements.txt
cd src
python revision_build_data.py
python revision_analysis.py
python revision_figures.py
python revision_tables.py
```

The pipeline is deterministic; repeated runs give identical result files. TIFF and EPS
figure files are generated but not tracked.

## Version 1

The files `src/common.py`, `src/analysis.py`, `src/figures.py`, the JSON files
`data/cohort_by_year.json`, `data/subcode_disposition_denominator_by_year.json` and
`data/additional_queries_by_year.json`, and the contents of `results/` and `figures/`
outside the `v2` folders belong to version 1 (data years 2019–2024, all I63 codes
including I63.6). They are kept unchanged for reference and are superseded by
version 2.

## Data source and licence

The counts in `data/` were read from the publicly accessible InEK DatenBrowser of the
Institut für das Entgeltsystem im Krankenhaus (InEK GmbH). They are aggregate published
figures, reproduced with attribution so that the analysis can be checked; they are not
covered by the code licence. Source: InEK DatenBrowser, Datenveröffentlichung gemäß §21
KHEntgG, data years 2019–2025, <https://datenbrowser.inek.org>.

The code in `src/` is released under the MIT License (see `LICENSE`).

## Citation

See `CITATION.cff`. All versions are archived on Zenodo:
<https://doi.org/10.5281/zenodo.24236654>.
