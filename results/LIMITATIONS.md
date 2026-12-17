# Limitations and data-availability notes

Generated automatically from what each cohort could and could not supply.

## Structural limitations that apply to every run

- Secondary analysis of de-identified public data; no causal claim is
  licensed by any association reported here.
- Cohorts mix whole-exome and targeted-panel assays. Panel cohorts
  enrich for advanced and pre-treated disease, so frequencies are not
  directly comparable between cohorts.
- Treatment is largely unrecorded. A survival difference by KRAS status
  may reflect eligibility for anti-EGFR therapy rather than tumour
  biology, and this analysis cannot separate the two.
- Stage, MSI status and tumour sidedness are incompletely recorded;
  multivariable models are complete-case.
- A single pooled 'KRAS mutant' group mixes variants with different
  biology. Subgroup estimates are reported but are underpowered.

## Per-cohort notes

### TCGA PanCancer Atlas (COADREAD) (`coadread_tcga_pan_can_atlas_2018`)

- Clinical fields unavailable in coadread_tcga_pan_can_atlas_2018: site
- Multivariable model is complete-case: 17 of 530 samples dropped for missing covariates.

### MSK-IMPACT CRC (`crc_msk_2017`)

- Clinical fields unavailable in crc_msk_2017: pfs_months, pfs_status
- Multivariable model is complete-case: 324 of 1013 samples dropped for missing covariates.
- Proportional-hazards assumption questionable for: msi_group=MSI-H (vs MSS). The pooled hazard ratio for these covariates is a poor summary.

### DFCI (Giannakis et al.) (`coadread_dfci_2016`)

- Clinical fields unavailable in coadread_dfci_2016: os_months, os_status, pfs_months, pfs_status, sample_type, stage
- Survival analysis skipped: 0 samples with usable overall-survival data and 0 events. Reported as a limitation rather than analysed.
