"""Analysis orchestration: one cohort in, a set of result tables out."""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .cohorts import build_cohort_frame, pivot_clinical, resolve_attributes
from .mutations import (
    annotate_mutations,
    build_alteration_matrix,
    comutation_table,
    kras_variant_summary,
    normalise_mutation_records,
)
from .stats_utils import clopper_pearson
from .survival import CoxPH, kaplan_meier, logrank_test

log = logging.getLogger(__name__)

__all__ = ["CohortResult", "analyse_cohort", "make_design_matrix", "meta_analyse"]


@dataclass
class CohortResult:
    study_id: str
    study_label: str
    frame: pd.DataFrame
    frequency: dict[str, Any]
    variants: pd.DataFrame
    comutation: pd.DataFrame
    km: dict[str, Any] = field(default_factory=dict)
    logrank: Any = None
    cox: Any = None
    subgroups: pd.DataFrame = field(default_factory=pd.DataFrame)
    attribute_report: list[dict] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


# ---------------------------------------------------------------------------
def make_design_matrix(
    df: pd.DataFrame, covariates: list[str], reference: dict[str, str] | None = None
) -> tuple[np.ndarray, list[str], pd.Index]:
    """Build a Cox design matrix with explicit, recorded reference levels.

    Categorical covariates are dummy-coded against a stated reference level so
    that a hazard ratio of 1.8 for ``stage_group=IV`` is unambiguously "versus
    stage I". Rows with any missing covariate are dropped and the caller is
    told how many -- complete-case analysis is a choice that has to be
    reported, not a silent default.
    """
    reference = reference or {
        "stage_group": "I",
        "msi_group": "MSS",
        "sidedness": "Left colon",
        "sex": "Female",
        "kras_group": "KRAS wild-type",
        "braf_group": "BRAF wild-type",
    }
    usable = [c for c in covariates if c in df.columns and df[c].notna().any()]
    if not usable:
        return np.empty((0, 0)), [], df.index[:0]

    sub = df.dropna(subset=usable)
    cols: list[np.ndarray] = []
    names: list[str] = []
    for cov in usable:
        series = sub[cov]
        if pd.api.types.is_numeric_dtype(series) and series.nunique() > 5:
            cols.append(series.to_numpy(float))
            names.append(cov)
            continue
        levels = sorted(series.dropna().unique().tolist(), key=str)
        ref = reference.get(cov, levels[0])
        if ref not in levels:
            ref = levels[0]
        for lvl in levels:
            if lvl == ref:
                continue
            cols.append((series == lvl).to_numpy(float))
            names.append(f"{cov}={lvl} (vs {ref})")
    if not cols:
        return np.empty((0, 0)), [], sub.index
    return np.column_stack(cols), names, sub.index


def _frequency_block(frame: pd.DataFrame, gene: str = "KRAS") -> dict[str, Any]:
    col = f"{gene}_mut"
    n = len(frame)
    k = int(frame[col].sum()) if col in frame else 0
    lo, hi = clopper_pearson(k, n)
    return {
        "gene": gene,
        "n_profiled": n,
        "n_altered": k,
        "frequency_pct": round(100 * k / n, 2) if n else np.nan,
        "ci_lower_pct": round(100 * lo, 2),
        "ci_upper_pct": round(100 * hi, 2),
        "ci_method": "Clopper-Pearson exact",
    }


def _subgroup_survival(frame: pd.DataFrame, min_n: int = 20) -> pd.DataFrame:
    """KRAS subgroup comparisons, each against the shared wild-type reference.

    Pooling every KRAS mutation into one group assumes G12C, G12D and A146T
    carry the same prognosis. They may not. Each subgroup is only tested when
    it clears ``min_n``; smaller ones are reported as underpowered rather than
    tested anyway.
    """
    usable = frame[frame["survival_usable"]]
    if usable.empty:
        return pd.DataFrame()

    wt = usable[usable["KRAS_mut"] == 0]
    mut = usable[usable["KRAS_mut"] == 1]
    rows: list[dict] = []

    definitions: dict[str, pd.DataFrame] = {"Any KRAS mutation": mut}
    if "kras_variant" in usable.columns:
        for label, query in {
            "KRAS G12C": mut["kras_variant"] == "G12C",
            "KRAS G12D": mut["kras_variant"] == "G12D",
            "KRAS G12V": mut["kras_variant"] == "G12V",
            "KRAS G13D": mut["kras_variant"] == "G13D",
            "KRAS codon 12": mut["kras_codon"] == 12,
            "KRAS codon 13": mut["kras_codon"] == 13,
            "KRAS non-codon-12/13": ~mut["kras_codon"].isin([12, 13]),
        }.items():
            definitions[label] = mut[query.fillna(False)]

    for label, grp in definitions.items():
        n_grp = len(grp)
        if n_grp == 0:
            continue
        powered = n_grp >= min_n and len(wt) >= min_n
        row = {
            "subgroup": label,
            "n": n_grp,
            "n_events": int(grp["os_event"].sum()),
            "n_reference": len(wt),
            "median_months": np.nan,
            "reference_median_months": np.nan,
            "hazard_ratio": np.nan,
            "hr_ci_lower": np.nan,
            "hr_ci_upper": np.nan,
            "logrank_p": np.nan,
            "tested": powered,
            "note": "" if powered else f"n<{min_n}: reported, not tested (underpowered)",
        }
        km_grp = kaplan_meier(grp["os_months"], grp["os_event"])
        km_wt = kaplan_meier(wt["os_months"], wt["os_event"])
        row["median_months"] = km_grp.median
        row["reference_median_months"] = km_wt.median

        if powered:
            pooled = pd.concat([grp.assign(_g=1), wt.assign(_g=0)])
            lr = logrank_test(pooled["os_months"], pooled["os_event"], pooled["_g"])
            row["logrank_p"] = lr.p_value
            try:
                fit = CoxPH().fit(
                    pooled[["_g"]].to_numpy(float),
                    pooled["os_months"], pooled["os_event"], names=[label],
                )
                row["hazard_ratio"] = float(fit.hr[0])
                row["hr_ci_lower"] = float(fit.ci_lower[0])
                row["hr_ci_upper"] = float(fit.ci_upper[0])
            except ValueError as exc:
                row["note"] = f"Cox not fitted: {exc}"
        rows.append(row)
    return pd.DataFrame(rows)


def analyse_cohort(
    client,
    study_id: str,
    study_label: str,
    cfg: dict,
    manifest=None,
) -> CohortResult:
    """Run the full analysis for one study and return its result tables."""
    genes_cfg = cfg["genes"]
    all_genes = [genes_cfg["primary"], *genes_cfg["partners"]]
    analysis_cfg = cfg["analysis"]
    notes: list[str] = []

    # ---- resolve what the study actually offers -------------------------
    profile_id = client.mutation_profile_id(study_id)
    if not profile_id:
        raise RuntimeError(f"{study_id}: no mutation profile - cannot proceed")
    sample_list_id = client.sequenced_sample_list_id(study_id)
    if not sample_list_id:
        raise RuntimeError(f"{study_id}: no usable sample list")

    sample_ids = list(client.sample_ids(study_id, sample_list_id))
    if not sample_ids:
        raise RuntimeError(f"{study_id}: sample list {sample_list_id} returned no sample IDs")

    attrs = {a["clinicalAttributeId"] for a in client.clinical_attributes(study_id)}
    resolution = resolve_attributes(attrs, cfg["clinical_attributes"], study_id)
    if resolution.missing:
        notes.append(
            f"Clinical fields unavailable in {study_id}: {', '.join(sorted(resolution.missing))}"
        )

    # ---- mutations -------------------------------------------------------
    entrez = client.genes(all_genes)
    missing_genes = [g for g in all_genes if g not in entrez]
    if missing_genes:
        notes.append(f"Gene symbols not resolved: {', '.join(missing_genes)}")
    raw_muts = client.mutations(profile_id, sample_list_id, list(entrez.values()))
    records, dropped = normalise_mutation_records(
        raw_muts, {eid: sym for sym, eid in entrez.items()}
    )
    if dropped:
        notes.append(
            f"{dropped} of {len(raw_muts)} mutation records carried no resolvable "
            "gene symbol and were excluded."
        )
    muts = annotate_mutations(pd.DataFrame(records))

    exclude_silent = analysis_cfg.get("alteration_definition") == "somatic_sequence_mutations"
    matrix = build_alteration_matrix(
        muts, sample_ids, list(entrez), protein_altering_only=exclude_silent
    )

    # ---- clinical --------------------------------------------------------
    patient_records = client.clinical_data(study_id, "PATIENT")
    sample_records = client.clinical_data(study_id, "SAMPLE")
    patient_wide = pivot_clinical(patient_records, "patientId")
    sample_wide = pivot_clinical(sample_records, "sampleId")

    sample_to_patient: dict[str, str] = {}
    for rec in sample_records:
        if rec.get("sampleId") and rec.get("patientId"):
            sample_to_patient[rec["sampleId"]] = rec["patientId"]
    for m in records:
        if m.get("sampleId") and m.get("patientId"):
            sample_to_patient.setdefault(m["sampleId"], m["patientId"])
    for sid in sample_ids:
        # cBioPortal sample IDs are the patient ID plus a sample suffix.
        sample_to_patient.setdefault(sid, sid.rsplit("-", 1)[0])

    frame = build_cohort_frame(
        sample_ids=sample_ids,
        patient_clinical=patient_wide,
        sample_clinical=sample_wide,
        sample_to_patient=sample_to_patient,
        resolution=resolution,
        alteration_matrix=matrix,
        study_id=study_id,
        study_label=study_label,
        max_followup_months=analysis_cfg["survival"].get("max_followup_months"),
    )

    # Attach the dominant KRAS variant per sample for subgroup work.
    kras_calls = muts[
        (muts["hugoGeneSymbol"].str.upper() == "KRAS") & muts["is_protein_altering"]
    ]
    if not kras_calls.empty:
        per_sample = (
            kras_calls.sort_values("is_hotspot", ascending=False)
            .drop_duplicates("sampleId")
            .set_index("sampleId")
        )
        frame["kras_variant"] = frame["sampleId"].map(per_sample["variant_short"])
        frame["kras_codon"] = frame["sampleId"].map(per_sample["codon"])
    else:
        frame["kras_variant"] = np.nan
        frame["kras_codon"] = pd.array([None] * len(frame), dtype="Int64")

    # ---- descriptive outputs --------------------------------------------
    frequency = _frequency_block(frame, genes_cfg["primary"])
    variants = kras_variant_summary(muts, frequency["n_profiled"])
    comut = comutation_table(matrix, primary=genes_cfg["primary"])

    result = CohortResult(
        study_id=study_id, study_label=study_label, frame=frame,
        frequency=frequency, variants=variants, comutation=comut,
        attribute_report=resolution.to_rows(), notes=notes,
    )

    # ---- survival --------------------------------------------------------
    usable = frame[frame["survival_usable"]]
    min_group = analysis_cfg["survival"].get("min_group_size", 20)
    if len(usable) < 2 * min_group or usable["os_event"].sum() < 5:
        result.notes.append(
            f"Survival analysis skipped: {len(usable)} samples with usable overall-survival "
            f"data and {int(usable['os_event'].sum()) if len(usable) else 0} events. "
            "Reported as a limitation rather than analysed."
        )
        return result

    for label, grp in usable.groupby("kras_group"):
        result.km[label] = kaplan_meier(grp["os_months"], grp["os_event"])
    result.logrank = logrank_test(
        usable["os_months"], usable["os_event"], usable["kras_group"]
    )

    covariates = ["kras_group", *analysis_cfg["survival"]["covariates"]]
    X, names, idx = make_design_matrix(usable, covariates)
    if X.size and len(idx) >= 2 * min_group:
        dropped = len(usable) - len(idx)
        if dropped:
            result.notes.append(
                f"Multivariable model is complete-case: {dropped} of {len(usable)} "
                f"samples dropped for missing covariates."
            )
        try:
            result.cox = CoxPH().fit(X, usable.loc[idx, "os_months"],
                                     usable.loc[idx, "os_event"], names=names)
            if not result.cox.converged:
                result.notes.append("Cox model did not converge; treat estimates with caution.")
        except ValueError as exc:
            result.notes.append(f"Cox model not fitted: {exc}")
    else:
        result.notes.append("Too few complete cases for a multivariable model.")

    result.subgroups = _subgroup_survival(usable, min_n=min_group)
    return result


# ---------------------------------------------------------------------------
def meta_analyse(estimates: list[dict]) -> dict[str, Any]:
    """Pool log hazard ratios across cohorts.

    Fixed-effect inverse-variance and DerSimonian-Laird random-effects
    estimates are both reported, with Cochran's Q and I-squared. Cohorts
    sequenced on targeted panels and cohorts sequenced by exome are not
    interchangeable, so heterogeneity is the quantity of interest, not a
    nuisance -- a high I-squared is the finding.
    """
    rows = [e for e in estimates if np.isfinite(e.get("log_hr", np.nan))
            and np.isfinite(e.get("se", np.nan)) and e["se"] > 0]
    if len(rows) < 2:
        return {"k": len(rows), "note": "Fewer than two cohorts with estimable effects."}

    y = np.array([r["log_hr"] for r in rows])
    se = np.array([r["se"] for r in rows])
    w = 1.0 / se**2

    fixed = float(np.sum(w * y) / np.sum(w))
    se_fixed = float(np.sqrt(1.0 / np.sum(w)))
    Q = float(np.sum(w * (y - fixed) ** 2))
    df = len(rows) - 1
    tau2 = max(0.0, (Q - df) / (np.sum(w) - np.sum(w**2) / np.sum(w)))
    w_star = 1.0 / (se**2 + tau2)
    random = float(np.sum(w_star * y) / np.sum(w_star))
    se_random = float(np.sqrt(1.0 / np.sum(w_star)))
    i2 = float(max(0.0, 100 * (Q - df) / Q)) if Q > 0 else 0.0

    return {
        "k": len(rows),
        "cohorts": [r["study_id"] for r in rows],
        "fixed_hr": float(np.exp(fixed)),
        "fixed_ci": (float(np.exp(fixed - 1.96 * se_fixed)), float(np.exp(fixed + 1.96 * se_fixed))),
        "fixed_p": float(2 * stats.norm.sf(abs(fixed / se_fixed))),
        "random_hr": float(np.exp(random)),
        "random_ci": (float(np.exp(random - 1.96 * se_random)),
                      float(np.exp(random + 1.96 * se_random))),
        "random_p": float(2 * stats.norm.sf(abs(random / se_random))),
        "Q": Q,
        "Q_p": float(stats.chi2.sf(Q, df)),
        "I2_pct": i2,
        "tau2": tau2,
    }
