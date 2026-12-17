# Mini-report template

A scaffold for the 1,000–1,500-word write-up. Every placeholder in `«angle quotes»`
has a matching number in `results/tables/` — the file to read is named under each
section. Delete these notes as you fill it in.

> **Before you start:** run `krascrc validate`, then `krascrc fetch`, then
> `krascrc analyse`. Record the access date. If you write this from a `krascrc demo`
> run, say so in the title — those numbers are simulated.

---

## 1. Title and research question

**Title:** «e.g. *KRAS* alterations and overall survival in «study name»: a secondary
analysis of a public colorectal cohort»

**Research question:** How frequent are *KRAS* alterations in «study», which variants
predominate, and is *KRAS* status associated with overall survival before and after
adjustment for stage, age, sex, MSI status, tumour sidedness and *BRAF* status?

## 2. Abstract (100–150 words)

One sentence each: why *KRAS* matters in colorectal cancer; which cohort and how it was
accessed; what was computed; the frequency with its interval; the adjusted hazard ratio
with its interval and p-value; and one sentence of honest interpretation.

State the main result whichever way it came out. A hazard ratio whose interval crosses 1
is a finding and should be written as one — "no evidence of an association in this cohort,
with a confidence interval wide enough to be compatible with a modest effect in either
direction" — not quietly replaced by a different analysis.

## 3. Introduction

- Colorectal cancer burden, in two or three sentences.
- *KRAS* in MAPK signalling, and why activating mutations matter: constitutive signalling,
  and loss of benefit from anti-EGFR antibodies.
- Why the variant matters and not just the gene: G12C is now druggable; G12D is in
  late-phase trials; A146T and codon-13 variants behave differently again.
- The gap this analysis addresses: most portal-level summaries report one pooled
  "KRAS mutant" group and one unadjusted survival curve.

## 4. Methods

*Numbers: `results/tables/run_manifest.json`, `attribute_availability_<study>.csv`.*

- **Data source.** cBioPortal study `«study_id»`, accessed «date». Cite the original
  publication of the cohort, not the portal alone.
- **Denominator.** Mutation-profiled sample list `«sample_list_id»`, n = «n_profiled»,
  out of «total cohort» samples in the study.
- **Alteration definition.** Somatic sequence mutations; silent and other non-coding
  consequences excluded. State this explicitly — it changes the frequency.
- **Variant annotation.** Protein changes parsed to codon; hotspots defined as codons
  12, 13, 59, 61, 117, 146.
- **Co-mutation.** Fisher's exact test against «n» partner genes; Benjamini–Hochberg FDR.
- **Survival.** Overall survival; Kaplan–Meier with log–log confidence bands; log-rank
  test; Cox proportional hazards with Efron tie handling, adjusted for «covariates».
  Proportional hazards assessed by Grambsch–Therneau test on scaled Schoenfeld residuals.
  Follow-up administratively censored at «horizon» months.
- **Missing data.** Multivariable models are complete-case; «n» of «N» samples were
  dropped for missing covariates.
- **Software.** Python «version»; analysis code at «repository URL», commit «hash».

## 5. Results

*Numbers: `kras_frequency.csv`, `kras_variants_<study>.csv`, `comutation_<study>.csv`,
`cox_<study>.csv`, `kras_subgroups_<study>.csv`.*

**Cohort.** «n_profiled» samples profiled for mutations. Median age «x», «y»% male,
stage distribution «…», MSI-high «z»%, right-sided «w»%. Note what was unavailable.

**Frequency.** *KRAS* was altered in «n_altered» of «n_profiled» samples
(«frequency_pct»%, 95% CI «lower»–«upper»%). *Figure 1.*

**Variant spectrum.** Codon 12 accounted for «x»% of mutants, codon 13 «y»%. The
commonest change was «variant» («pct_of_mutant»% of mutants, «pct_of_profiled»% of all
profiled samples). G12C, for which inhibitors are approved, was present in «n» samples
(«pct»% of profiled). *Figure 2.*

**Co-mutation.** «gene» showed «co-occurrence / mutual exclusivity» with *KRAS*
(odds ratio «or», q = «q»). Comment specifically on *BRAF*: mutual exclusivity is the
expected pattern and its presence is a sanity check on the pipeline. *Figure 3.*

**Survival.** Median overall survival was «a» months in *KRAS*-mutant and «b» months in
*KRAS* wild-type cases (log-rank p = «p»). After adjustment, the hazard ratio for *KRAS*
mutation was «hr» (95% CI «lo»–«hi», p = «p»); concordance «c». *Figures 4 and 5.*

Report the proportional-hazards diagnostic. If any covariate failed, say which and say
that its pooled hazard ratio is therefore a poor summary.

**Subgroups.** Report the subgroup table as it stands, including rows marked untested.
Do not present an underpowered subgroup result as a finding because its p-value was small.

## 6. Discussion

- Compare the frequency and spectrum with published colorectal series. A frequency
  materially outside the usual range is a prompt to check the denominator and the
  alteration definition first, not a discovery.
- Interpret the survival result at the strength the data support. Distinguish clearly
  between the unadjusted and adjusted estimates, and say what changed between them.
- **Confounding by treatment.** *KRAS* status determines anti-EGFR eligibility. If
  treatment is unrecorded, any survival association may be a treatment effect. State
  this plainly rather than burying it.
- Assay and cohort composition: panel cohorts enrich for advanced disease.
- Multiplicity: the co-mutation screen tested several genes and is FDR-controlled.
- What you would do next, and what data you would need to do it.

## 7. Conclusion

Answer the question asked, at the strength the evidence supports, without claiming
causation. Two or three sentences.

## 8. References

The cohort's original publication; the cBioPortal papers; the methodological references
in the repository README; and at least three colorectal/*KRAS* papers — a biology review,
a prevalence study, and an outcome study. Record authors, year, title, journal, and
DOI or PMID.

---

## Checklist before submitting

- [ ] Exact study ID and access date recorded
- [ ] Denominator is the profiled sample list, and this is stated
- [ ] Alteration definition stated, including the exclusion of silent variants
- [ ] Both variant percentages reported (of mutants, and of profiled samples)
- [ ] Confidence intervals accompany every proportion and hazard ratio
- [ ] Unadjusted and adjusted survival results both reported
- [ ] Proportional-hazards diagnostic reported
- [ ] Underpowered subgroups labelled as such
- [ ] Unavailable clinical fields listed (see `LIMITATIONS.md`)
- [ ] No causal language anywhere
- [ ] A non-significant result, if that is what you got, reported as the result
