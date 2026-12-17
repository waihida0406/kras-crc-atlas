<a id="top"></a>

<div align="center">

# 🧬 KRAS in Colorectal Cancer

### A Reproducible Multi-Cohort Genomic Analysis

**How frequent are *KRAS* alterations in colorectal cancer, which variants are they,
what co-occurs with them, and do they change survival once stage, MSI status,
tumour side and *BRAF* are accounted for?**

[Overview](#-overview) • [Data](#-data) • [Methods](#-methods) • [Results](#-results) • [Validation](#-validation) • [Limitations](#-limitations) • [Reproduce](#-reproduce) • [Author](#-author)

<img src="https://img.shields.io/badge/DATA-cBioPortal-1f6feb?style=flat-square" />
<img src="https://img.shields.io/badge/COHORTS-3-6f42c1?style=flat-square" />
<img src="https://img.shields.io/badge/PATIENTS-2,287-2da44e?style=flat-square" />
<img src="https://img.shields.io/badge/GENE-KRAS-d1242f?style=flat-square" />
<br/>
<img src="https://img.shields.io/badge/PYTHON-3.10+-3572A5?style=flat-square" />
<img src="https://img.shields.io/badge/TESTS-121%20passing-2da44e?style=flat-square" />
<img src="https://img.shields.io/badge/LICENSE-MIT-bf8700?style=flat-square" />
<br/>
<img src="https://img.shields.io/badge/KAPLAN–MEIER-survival-0969da?style=flat-square" />
<img src="https://img.shields.io/badge/COX%20PH-Efron%20ties-0969da?style=flat-square" />
<img src="https://img.shields.io/badge/META--ANALYSIS-random%20effects-0969da?style=flat-square" />
<img src="https://img.shields.io/badge/FDR-Benjamini–Hochberg-0969da?style=flat-square" />

<br/>

<img src="results/figures/poster_graphical_abstract.png" width="92%" />

</div>

---

## 🎯 Overview

*KRAS* acts as a molecular on/off switch for cell growth. In colorectal cancer it is
frequently locked "on" by mutation, which drives proliferation and makes anti-EGFR
antibodies ineffective. One specific variant, **G12C**, now has approved inhibitors.

This project does not read a percentage off a web portal. It is a reproducible pipeline
that pulls three public cohorts from cBioPortal, resolves every *KRAS* call down to its
codon, screens for co-mutated genes, and models overall survival with the confounders
colorectal cohorts are riddled with.

| | |
|---|---|
| **Project type** | Independent project, carried out individually |
| **Programme** | MSc Biotechnology |
| **Institute** | SRM Institute of Science and Technology, Kattankulathur, Chennai |
| **Field** | Computational oncology · precision medicine · bioinformatics |
| **Data source** | cBioPortal for Cancer Genomics (public, de-identified) |
| **Gene** | *KRAS* (Entrez 3845), with 8 partner genes |
| **Endpoint** | Overall survival, censored at 120 months |

### Why this is not a point-and-click project

| Clicking the portal | This pipeline |
|---|---|
| One cohort | Three cohorts, pooled by random-effects meta-analysis with I² |
| "KRAS altered: 42%" | Frequency with an **exact** binomial interval over the profiled denominator |
| One pooled mutant group | Resolved to codon and amino-acid change; G12C flagged as druggable |
| Survival curve by eye | KM + log-rank + **multivariable Cox** + proportional-hazards diagnostic |
| Nothing on co-mutation | Fisher screen across 8 partner genes with BH-FDR control |
| A screenshot | Versioned tables, figures, a run manifest and an auto-written limitations file |
| Unverifiable | 121 tests; estimators validated against published reference values |

<div align="right"><a href="#top">⬆ Back to top</a></div>

---

## 🧪 Data

| Cohort | Study ID | Assay | Profiled samples |
|---|---|---|---|
| TCGA PanCancer Atlas (COADREAD) | `coadread_tcga_pan_can_atlas_2018` | Whole exome | 534 |
| MSK-IMPACT CRC (metastatic) | `crc_msk_2017` | Targeted panel | 1,134 |
| DFCI (Giannakis *et al.*) | `coadread_dfci_2016` | Whole exome | 619 |

**Denominator.** Frequency divides by the samples actually *profiled for mutations*
(cBioPortal's `_sequenced` sample list), never by total cohort size.

**Alteration definition.** Somatic sequence mutations. Silent and other non-coding
consequences are excluded — a synonymous *KRAS* call is not an activating event.

<div align="right"><a href="#top">⬆ Back to top</a></div>

---

## ⚙️ Methods

| Step | Approach |
|---|---|
| **Variant resolution** | Protein changes parsed to codon; hotspots at 12, 13, 59, 61, 117, 146 |
| **Actionability** | G12C (sotorasib, adagrasib) and G12D (late-phase) flagged |
| **Frequency** | Clopper–Pearson exact 95% intervals |
| **Co-mutation** | Fisher's exact test, two-sided, Benjamini–Hochberg FDR |
| **Survival** | Kaplan–Meier with Greenwood variance and log–log bands |
| **Group test** | Mantel–Haenszel log-rank |
| **Adjusted model** | Cox PH, Newton–Raphson on the **Efron** partial likelihood |
| **Diagnostics** | Grambsch–Therneau test on scaled Schoenfeld residuals |
| **Pooling** | Fixed and DerSimonian–Laird random effects, with Cochran's Q and I² |

> **Why Efron and not Breslow:** cBioPortal reports survival in whole months, so tied
> event times are everywhere, and Breslow biases coefficients toward zero.

> **Why *BRAF* is in the adjustment set:** it is near-mutually-exclusive with *KRAS*,
> carries a far worse prognosis, and clusters in right-sided MSI-high disease. Omitting
> it biases the *KRAS* hazard ratio toward the null.

<div align="right"><a href="#top">⬆ Back to top</a></div>

---

## 📈 Results

### KRAS alteration frequency

| Cohort | Altered / profiled | Frequency | 95% CI |
|---|---|---|---|
| TCGA PanCancer Atlas | 218 / 534 | **40.8%** | 36.6 – 45.1 |
| MSK-IMPACT CRC | 495 / 1,134 | **43.7%** | 40.7 – 46.6 |
| DFCI (Giannakis *et al.*) | 173 / 619 | **28.0%** | 24.4 – 31.7 |

TCGA and MSK sit squarely inside the published 35–45% range for colorectal cancer, and
MSK being highest is consistent with it being a metastatic cohort. **DFCI at 28% falls
below every published series** — reported here as a discrepancy worth investigating
rather than smoothed over.

<div align="center">
<img src="results/figures/fig1_kras_frequency.png" width="78%" />
</div>

### Overall survival by KRAS status

Adjusted for age, sex, stage, MSI status, tumour sidedness and *BRAF* status.

| Cohort | n | Events | Hazard ratio | 95% CI | p |
|---|---|---|---|---|---|
| TCGA PanCancer Atlas | 513 | 105 | 0.89 | 0.59 – 1.35 | 0.579 |
| MSK-IMPACT CRC | 689 | 235 | **1.36** | 1.03 – 1.80 | **0.032** |

The two cohorts disagree: no detectable effect in TCGA, a modest but significant
increase in hazard in the metastatic MSK cohort. That disagreement is a finding, not a
failure — and it is what the cohort composition would predict. DFCI records no survival
data and is therefore excluded from this analysis, which the pipeline notes automatically.

<div align="center">
<img src="results/figures/fig7_meta_forest.png" width="78%" />
</div>

### Co-mutation landscape

*BRAF* shows the expected mutual exclusivity with *KRAS* — both activate MAPK signalling,
so a tumour rarely needs to hit each. This also serves as a sanity check that the
pipeline is wired correctly.

<div align="center">
<img src="results/figures/fig3_comutation_coadread_tcga_pan_can_atlas_2018.png" width="78%" />
</div>

> Every figure, table and interval in this section is regenerated from scratch by
> `krascrc analyse`. Nothing here was transcribed by hand.

<div align="right"><a href="#top">⬆ Back to top</a></div>

---

## ✅ Validation

Statistics written from scratch are worth nothing unless they reproduce known answers.
All survival estimators here are implemented from first principles and checked against
the **Freireich 6-mercaptopurine trial**, the standard worked example, using R's
`survival` package values as reference.

| Quantity | This implementation | Published |
|---|---|---|
| Median survival, 6-MP / placebo | 23 / 8 | 23 / 8 |
| S(10), 6-MP arm | 0.7529 | 0.753 |
| Log-rank χ² (1 df) | 16.793 | 16.79 |
| Log-rank p | 4.169 × 10⁻⁵ | 4.17 × 10⁻⁵ |
| Cox coefficient, **Efron** ties | 1.5721 (SE 0.4124) | 1.5721 (SE 0.4124) |
| Cox coefficient, **Breslow** ties | 1.5092 (SE 0.4096) | 1.5092 (SE 0.4096) |
| Likelihood-ratio statistic | 16.35 | 16.35 |
| Harrell's c-index | 0.6898 | 0.690 |

**Simulated ground truth.** `krascrc demo` builds a cohort whose true effects are known
in advance and prints every estimate beside the real answer. The frequency is recovered
exactly; the hazard ratios land where sampling variation puts them.

**Confounding, demonstrated rather than asserted.** Drop *BRAF* from the adjustment set
and the same simulation returns a *KRAS* hazard ratio of 1.14 and an MSI hazard ratio of
0.80. Put it back and they return to 1.21 and 0.73, against true values of 1.18 and 0.72.

**An uncomfortable result, kept on purpose.** On one 480-patient simulated draw the
pipeline reported a hazard ratio of **1.60 with p = 0.0004** — significant, and wrong,
against a true value of 1.18. Across 25 seeds the geometric mean is 1.12. A small cohort
can hand you a confident answer that is mostly noise, and with real patients there is no
answer key to catch it.

<div align="right"><a href="#top">⬆ Back to top</a></div>

---

## ⚠️ Limitations

- Secondary analysis of de-identified public data. **No causal claim** is licensed by any
  association reported here, and nothing here can guide the care of any patient.
- **Treatment is largely unrecorded.** *KRAS* status determines anti-EGFR eligibility, so
  a survival difference may reflect treatment assignment rather than tumour biology. No
  statistical adjustment available in this dataset can separate the two.
- Whole-exome and targeted-panel cohorts are **not interchangeable**. Panel cohorts
  enrich for advanced, pre-treated disease, which is why heterogeneity (I²) is reported
  rather than hidden inside a pooled estimate.
- Stage, MSI status and sidedness are incompletely recorded; multivariable models are
  complete-case, and dropped rows are counted and reported.
- Subgroup analyses by individual variant are **underpowered** in any single cohort.
  Groups below the configured minimum are reported but explicitly not tested.
- The DFCI frequency of 28% is unexplained and should be resolved before the number is
  quoted anywhere.

`results/LIMITATIONS.md` is written automatically on every run from what each cohort
could and could not supply.

<div align="right"><a href="#top">⬆ Back to top</a></div>

---

## 🔁 Reproduce

```bash
git clone https://github.com/waihida0406/kras-crc-atlas.git
cd kras-crc-atlas
pip install -r requirements-dev.txt && pip install -e .
```

**Run offline on simulated data — no network, about thirty seconds:**

```bash
krascrc demo
```

**Run against live cBioPortal data:**

```bash
krascrc validate     # do the studies still exist? which clinical fields do they carry?
krascrc fetch        # download and cache the payloads
krascrc analyse      # build every table and figure
krascrc poster       # build the graphical abstract
```

Always `validate` first. cBioPortal re-releases studies and renames clinical attributes;
the command reports exactly what is reachable instead of failing silently halfway through.

### Repository layout

```
config/cohorts.yaml      cohorts, genes, covariates, thresholds — edit here, not in code
src/krascrc/
  api.py                 cBioPortal client with an on-disk payload cache
  fixtures.py            synthetic cohort in the portal's own JSON shape
  cohorts.py             clinical attribute resolution and vocabulary harmonisation
  mutations.py           variant parsing, alteration matrix, co-mutation screen
  survival.py            Kaplan–Meier, log-rank, Cox (Efron/Breslow), c-index, PH test
  analysis.py            per-cohort orchestration and meta-analysis
  plotting.py            figures
  poster.py              one-page graphical abstract
  cli.py                 validate / fetch / analyse / demo / poster
tests/                   121 tests
docs/REPORT_TEMPLATE.md  write-up scaffold mapped to the pipeline's outputs
notebooks/               annotated walkthrough
```

Every run writes `run_manifest.json` with the resolved configuration, platform, versions
and per-cohort counts. API payloads are cached under a hash of the request, so an
analysis can be re-run against the exact bytes that produced the original figures.

<div align="right"><a href="#top">⬆ Back to top</a></div>

---

## 📚 References

- Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. *JASA* 1958;53:457–481.
- Cox DR. Regression models and life-tables. *J R Stat Soc B* 1972;34:187–202.
- Efron B. The efficiency of Cox's likelihood function for censored data. *JASA* 1977;72:557–565.
- Grambsch PM, Therneau TM. Proportional hazards tests and diagnostics based on weighted residuals. *Biometrika* 1994;81:515–526.
- Benjamini Y, Hochberg Y. Controlling the false discovery rate. *J R Stat Soc B* 1995;57:289–300.
- Cerami E *et al.* The cBio Cancer Genomics Portal. *Cancer Discov* 2012;2:401–404.
- Gao J *et al.* Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. *Sci Signal* 2013;6:pl1.

**Data use.** Public, de-identified research data accessed through cBioPortal under the
terms of the contributing studies. No attempt is made to re-identify participants. Cite
the original study publication, not this repository, when referring to a cohort's data.

<div align="right"><a href="#top">⬆ Back to top</a></div>

---

## 👤 Author

<div align="center">

**Waihida Yashmin**

MSc Biotechnology · SRM Institute of Science and Technology, Kattankulathur, Chennai
BSc Biotechnology · Chandigarh University

Bioinformatics · computational oncology · precision medicine

<a href="https://github.com/waihida0406"><img src="https://img.shields.io/badge/GitHub-waihida0406-181717?style=flat-square&logo=github" /></a>
<a href="https://linkedin.com/in/waihida-yashmin-3467bb230"><img src="https://img.shields.io/badge/LinkedIn-Waihida%20Yashmin-0A66C2?style=flat-square&logo=linkedin" /></a>
<img src="https://img.shields.io/badge/LICENSE-MIT-bf8700?style=flat-square" />

</div>

<div align="right"><a href="#top">⬆ Back to top</a></div>
