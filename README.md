# KRAS-CRC-Atlas

**A reproducible, multi-cohort analysis of *KRAS* alterations and overall survival in colorectal cancer.**

[![CI](https://github.com/waihida0406/kras-crc-atlas/actions/workflows/ci.yml/badge.svg)](https://github.com/waihida0406/kras-crc-atlas/actions/workflows/ci.yml)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

---

## The question

How frequent are *KRAS* alterations in public colorectal cancer cohorts, **which** variants
are they, what else is mutated alongside them, and is *KRAS* status associated with overall
survival once stage, age, sex, MSI status, tumour sidedness and *BRAF* status are accounted
for?

That last clause is the whole point. A raw Kaplan–Meier split by *KRAS* status in a
colorectal cohort is mostly a picture of **stage**, because *KRAS*-mutant tumours are not
distributed evenly across stages, sides, or MSI classes. This pipeline reports the
unadjusted comparison *and* the adjusted one, and tells you when the adjusted model's
assumptions do not hold.

## Why this is not a point-and-click project

The starting brief was a portal-clicking exercise: open cBioPortal, read a percentage off
an OncoPrint, screenshot a survival curve. That answers the question once, for one cohort,
in a way nobody can check. This repository instead:

| Clicking the portal | This pipeline |
|---|---|
| One cohort | Several cohorts, pooled by random-effects meta-analysis with I² heterogeneity |
| "KRAS altered: 42%" | Frequency with an **exact** binomial interval, over the mutation-profiled denominator |
| One pooled mutant group | Resolved to codon and amino-acid change, hotspot vs not, G12C flagged as druggable |
| Survival curve by eye | KM + log-rank + **multivariable Cox** + a proportional-hazards diagnostic |
| Nothing about co-mutations | Fisher screen across eight partner genes with BH-FDR control |
| Screenshot in a folder | Versioned tables, figures, a run manifest, and an auto-written limitations file |
| Unverifiable | 109 tests, including estimators validated against published reference values |

## Quickstart

```bash
git clone https://github.com/waihida0406/kras-crc-atlas.git
cd kras-crc-atlas
pip install -r requirements-dev.txt && pip install -e .
```

**Run the whole thing with no network and no downloads:**

```bash
krascrc demo
```

This generates a simulated colorectal cohort, runs every step of the real pipeline over it,
writes all figures and tables, and then prints how far each estimate landed from the
simulation's known truth. Start here — it takes about thirty seconds and shows you the
entire output set.

**Run it against real cBioPortal data:**

```bash
krascrc validate     # do the configured studies still exist? which clinical fields do they have?
krascrc fetch        # download and cache the payloads
krascrc analyse      # build tables and figures
```

`validate` first, always. cBioPortal re-releases studies, renames clinical attributes and
retires study IDs. The command tells you exactly which of the configured cohorts are still
reachable and which clinical fields each one actually carries, instead of letting the
analysis fail silently halfway through.

## What it produces

```
results/
├── figures/
│   ├── fig1_kras_frequency.(png|pdf)        frequency across cohorts, exact 95% CIs
│   ├── fig2_variant_spectrum_<study>.*      codon/variant spectrum, druggable variants flagged
│   ├── fig3_comutation_<study>.*            co-occurrence vs mutual exclusivity, FDR-controlled
│   ├── fig4_km_os_<study>.*                 KM curves, CI bands, numbers at risk, log-rank
│   ├── fig5_cox_forest_<study>.*            adjusted hazard ratios, PH violations flagged
│   ├── fig6_subgroups_<study>.*             G12C / G12D / codon 12 vs 13 against wild-type
│   └── fig7_meta_forest.*                   per-cohort and pooled KRAS effect, with I²
├── tables/
│   ├── kras_frequency.csv                   numerator, denominator, percentage, exact CI
│   ├── kras_variants_<study>.csv            share of mutants AND share of profiled samples
│   ├── comutation_<study>.csv               2×2 counts, odds ratios, p, q
│   ├── cox_<study>.csv                      coefficients, HRs, CIs, Wald p, PH p
│   ├── kras_subgroups_<study>.csv           subgroup HRs, with underpowered ones marked untested
│   ├── survival_summary.csv                 one row per cohort
│   ├── meta_analysis.json                   fixed and random effects, Q, I², τ²
│   ├── attribute_availability_<study>.csv   which clinical field satisfied which role
│   └── run_manifest.json                    config, git commit, platform, timestamps
└── LIMITATIONS.md                           written automatically from what each cohort lacked
```

Per-sample frames go to `data/processed/`, which is git-ignored: the repository publishes
aggregate results, not redistributed cohort records.

## Method notes that actually matter

**The denominator.** Alteration frequency divides by the samples *profiled for mutations*
(cBioPortal's `_sequenced` sample list), not by total cohort size. Using cohort size
silently deflates every frequency in a study where some samples were never assayed. The
sample list is resolved per study and recorded in the manifest.

**What counts as "altered".** Silent and other non-coding consequences are excluded from
the driver definition by default. A synonymous *KRAS* call is not an activating event, and
counting it both inflates frequency and dilutes any survival signal. The fixture
deliberately contains silent calls so this exclusion is exercised by the test suite.

**Variant resolution.** Every call is parsed to reference amino acid, codon and alternate
amino acid, classified as hotspot (codons 12, 13, 59, 61, 117, 146) or not, and flagged
where a targeted agent exists — G12C (sotorasib, adagrasib) and G12D (late-phase). Variants
that cannot be parsed are kept and shown as unparsed rather than dropped.

**Two different percentages.** `pct_of_mutant` compares with published spectra (G12D is
roughly 30–37% of *KRAS* mutants in colorectal series); `pct_of_profiled` compares with
population prevalence (G12C is roughly 3% of all colorectal cancer). Conflating them is a
common reporting error, so both are always reported.

**Co-mutation.** Fisher's exact test per partner gene, two-sided, with Benjamini–Hochberg
q-values across the panel. Direction is read from the odds ratio: below 1 is the mutual
exclusivity expected of *KRAS* and *BRAF*, which both activate MAPK signalling.

**Survival.** Kaplan–Meier with Greenwood variance and log–log confidence bands (which stay
inside [0,1] in the heavily censored right tail), Mantel–Haenszel log-rank, and Cox
proportional hazards fitted by Newton–Raphson on the **Efron** partial likelihood. Efron
rather than Breslow because cBioPortal reports survival in whole months, so ties are
everywhere and Breslow biases coefficients toward zero. Every model reports a
Grambsch–Therneau test on scaled Schoenfeld residuals; where it fails, the figure labels
that covariate **PH violated**, because a single pooled hazard ratio is then a poor summary.

**Adjustment set.** *BRAF* is included deliberately. It is near-mutually-exclusive with
*KRAS*, carries a much worse prognosis, and clusters in right-sided MSI-high disease.
Omitting it biases the *KRAS* hazard ratio toward the null — which is demonstrable here,
not just assertable: see below.

**Administrative censoring** at 120 months makes cohorts with different follow-up windows
comparable. It is applied explicitly, flagged per row, and recorded in the manifest.

## Validation

Statistics you wrote yourself are worth nothing unless they reproduce known answers.

**Against published reference values** (Freireich 6-mercaptopurine trial, the standard
worked example; R `survival` package values):

| Quantity | This implementation | Published |
|---|---|---|
| Median survival, 6-MP / placebo | 23 / 8 | 23 / 8 |
| S(10), 6-MP arm | 0.7529 | 0.753 |
| Log-rank χ² (1 df) | 16.793 | 16.79 |
| Log-rank p | 4.169 × 10⁻⁵ | 4.17 × 10⁻⁵ |
| Cox coefficient, Efron ties | 1.5721 (SE 0.4124) | 1.5721 (SE 0.4124) |
| Cox coefficient, Breslow ties | 1.5092 (SE 0.4096) | 1.5092 (SE 0.4096) |
| Likelihood-ratio statistic | 16.35 | 16.35 |
| Harrell's c-index | 0.6898 | 0.690 |

**Against simulated truth.** `krascrc demo` prints every estimate beside the value the
generator actually used. The frequency is recovered exactly; the hazard ratios land where
sampling variation puts them. At n = 30,000 the Cox model returns 1.20 for a true 1.18.

**The confounding demonstration.** Drop *BRAF* from the adjustment set and the same
simulation returns a *KRAS* hazard ratio of 1.142 and an MSI hazard ratio of 0.804. Put it
back and they return to 1.205 and 0.729, against true values of 1.18 and 0.72. That is
omitted-variable bias, reproduced on demand.

**What the demo also shows, uncomfortably.** On one 480-patient draw the pipeline reports a
*KRAS* hazard ratio of 1.60 with p = 0.0004 — statistically significant, and wrong by a
wide margin, against a true value of 1.18. Across 25 seeds the geometric mean is 1.12.
A single cohort of a few hundred patients can produce a confident-looking effect that is
mostly noise. This is kept in the output on purpose. It is the most useful thing in the
repository.

## Honest limitations

- Secondary analysis of de-identified public data. Nothing here supports a causal claim,
  and nothing here can guide the care of any individual patient.
- Whole-exome and targeted-panel cohorts are not interchangeable. Panel cohorts enrich for
  advanced, pre-treated disease, so frequencies are not directly comparable between them.
  This is why heterogeneity (I²) is reported rather than hidden inside a pooled estimate.
- **Treatment is largely unrecorded.** *KRAS* status determines eligibility for anti-EGFR
  therapy, so any survival difference may reflect treatment assignment rather than tumour
  biology. This analysis cannot separate the two, and no amount of statistical adjustment
  in this dataset will.
- Stage, MSI and sidedness are incompletely recorded; multivariable models are
  complete-case, and the number of dropped rows is reported.
- Subgroup analyses by individual variant are underpowered in any single cohort. Groups
  below the configured minimum are reported but explicitly not tested.
- The published reference range drawn on the frequency figure is context, not a target.
  No part of the analysis is tuned to reproduce it.

## Repository layout

```
config/cohorts.yaml      cohorts, genes, covariates, thresholds - edit here, not in code
src/krascrc/
  api.py                 cBioPortal client with an on-disk payload cache
  fixtures.py            synthetic cohort in the portal's own JSON shape
  cohorts.py             clinical attribute resolution and vocabulary harmonisation
  mutations.py           variant parsing, alteration matrix, co-mutation screen
  survival.py            Kaplan-Meier, log-rank, Cox (Efron/Breslow), c-index, PH test
  stats_utils.py         exact binomial intervals, Benjamini-Hochberg
  analysis.py            per-cohort orchestration and meta-analysis
  plotting.py            figures
  cli.py                 validate / fetch / analyse / demo / all
tests/                   109 tests
docs/REPORT_TEMPLATE.md  write-up scaffold mapped to the results this pipeline emits
```

## Configuration

Everything that could reasonably be argued about lives in `config/cohorts.yaml`: the study
IDs, the partner-gene panel, the hotspot codon list, which variants count as targetable,
the MSI threshold, the follow-up horizon, the covariate set, the minimum subgroup size and
the random seed. Change it and re-run; nothing is hard-coded in the analysis.

## Reproducibility

Every run writes `run_manifest.json` containing the full resolved configuration, the git
commit, the Python version and platform, timestamps, and per-cohort sample counts. API
payloads are cached under a hash of the request, so an analysis can be re-run against the
exact bytes that produced the original figures — which matters, because cBioPortal studies
are re-released and a figure made in March can legitimately disagree with one made in
September.

## References

Methodological and biological anchors used to sanity-check the outputs:

- Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. *JASA* 1958;53:457–481.
- Cox DR. Regression models and life-tables. *J R Stat Soc B* 1972;34:187–202.
- Efron B. The efficiency of Cox's likelihood function for censored data. *JASA* 1977;72:557–565.
- Grambsch PM, Therneau TM. Proportional hazards tests and diagnostics based on weighted residuals. *Biometrika* 1994;81:515–526.
- Benjamini Y, Hochberg Y. Controlling the false discovery rate. *J R Stat Soc B* 1995;57:289–300.
- Cerami E *et al.* The cBio Cancer Genomics Portal. *Cancer Discov* 2012;2:401–404.
- Gao J *et al.* Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. *Sci Signal* 2013;6:pl1.

Fill in the specific colorectal literature you cite in `docs/REPORT_TEMPLATE.md` as you read it.

## Data use

Public, de-identified research data accessed through cBioPortal, used under the terms of
the contributing studies. No attempt is made to re-identify participants or link records to
individuals. Cite the original study publication, not this repository, when referring to a
cohort's data.

## Author

**Waihida Yashmin** — MSc Biotechnology, SRM Institute of Science and Technology, Chennai.

Licensed under the [MIT License](LICENSE).
