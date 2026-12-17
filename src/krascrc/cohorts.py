"""Clinical-attribute resolution and cross-cohort harmonisation.

Different colorectal studies record the same biology under different field
names and different vocabularies: stage appears as ``STAGE IIA`` in TCGA and
as ``Stage 2`` elsewhere; MSI arrives as a MANTIS score in one cohort and as
a label in another; "right-sided" is spelled a dozen ways. None of this can
be assumed. Every attribute here is *resolved* against what the study
actually exposes, and whatever cannot be resolved is recorded as unavailable
rather than quietly imputed.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

__all__ = [
    "AttributeResolution",
    "build_cohort_frame",
    "harmonise_msi",
    "harmonise_os_status",
    "harmonise_sex",
    "harmonise_sidedness",
    "harmonise_stage",
    "pivot_clinical",
    "resolve_attributes",
]

# MANTIS score above this threshold indicates microsatellite instability.
# Threshold from the MANTIS publication; recorded explicitly because an
# unstated cut-off is an unreproducible one.
MANTIS_MSI_THRESHOLD = 0.4

_RIGHT = (
    "cecum", "caecum", "ascending", "hepatic flexure", "transverse",
    "right", "proximal", "appendix",
)
_LEFT = ("splenic flexure", "descending", "sigmoid", "left", "distal")
_RECTUM = ("rectum", "rectal", "rectosigmoid")


@dataclass
class AttributeResolution:
    """Which clinical field satisfied each analysis role, per cohort."""

    study_id: str
    resolved: dict[str, str] = field(default_factory=dict)
    missing: list[str] = field(default_factory=list)

    def to_rows(self) -> list[dict]:
        rows = [
            {"study_id": self.study_id, "role": r, "attribute_id": a, "status": "resolved"}
            for r, a in self.resolved.items()
        ]
        rows += [
            {"study_id": self.study_id, "role": r, "attribute_id": None, "status": "unavailable"}
            for r in self.missing
        ]
        return rows


def resolve_attributes(
    available: set[str], candidates: dict[str, list[str]], study_id: str
) -> AttributeResolution:
    """Pick the first candidate attribute ID that the study actually has."""
    res = AttributeResolution(study_id=study_id)
    upper = {a.upper() for a in available}
    for role, options in candidates.items():
        for option in options:
            if option.upper() in upper:
                res.resolved[role] = option
                break
        else:
            res.missing.append(role)
    return res


def pivot_clinical(records: list[dict], id_col: str) -> pd.DataFrame:
    """Turn cBioPortal's long clinical records into a wide table."""
    if not records:
        return pd.DataFrame()
    df = pd.DataFrame(records)
    needed = {id_col, "clinicalAttributeId", "value"}
    if not needed.issubset(df.columns):
        return pd.DataFrame()
    wide = df.pivot_table(
        index=id_col, columns="clinicalAttributeId", values="value", aggfunc="first"
    )
    wide.columns.name = None
    return wide.reset_index()


# ---------------------------------------------------------------------------
# vocabulary harmonisation
# ---------------------------------------------------------------------------
def harmonise_stage(value) -> str | float:
    """Collapse AJCC stage strings to I / II / III / IV."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return np.nan
    s = str(value).upper().strip()
    if not s or s in {"NA", "N/A", "UNKNOWN", "[NOT AVAILABLE]", "[UNKNOWN]", "[DISCREPANCY]"}:
        return np.nan
    s = s.replace("STAGE", "").strip()
    # Order matters: IV before I, III before II, II before I.
    for roman, arabic in (("IV", "IV"), ("4", "IV"), ("III", "III"), ("3", "III"),
                          ("II", "II"), ("2", "II"), ("I", "I"), ("1", "I")):
        if s.startswith(roman):
            return arabic
    return np.nan


def harmonise_msi(row: pd.Series, msi_attr: str | None) -> str | float:
    """Return MSI-H / MSS from a label, a MANTIS score, or a TCGA subtype."""
    if not msi_attr or msi_attr not in row.index:
        return np.nan
    raw = row[msi_attr]
    if raw is None or (isinstance(raw, float) and np.isnan(raw)):
        return np.nan
    s = str(raw).strip()
    if not s:
        return np.nan

    if msi_attr.upper().startswith("MSI_SCORE"):
        try:
            return "MSI-H" if float(s) > MANTIS_MSI_THRESHOLD else "MSS"
        except ValueError:
            return np.nan

    u = s.upper()
    if "MSI-H" in u or u in {"MSI", "MSI-HIGH", "INSTABLE", "UNSTABLE"} or "MSI_H" in u:
        return "MSI-H"
    if "MSS" in u or "STABLE" in u or "MSI-L" in u or "MSI-LOW" in u:
        # MSI-low behaves like MSS clinically and is pooled with it here.
        return "MSS"
    if "CIN" in u or "GS" in u:          # TCGA SUBTYPE fallback
        return "MSS"
    if "HM-SNV" in u or "HM-INDEL" in u:
        return "MSI-H"
    return np.nan


def harmonise_sidedness(value) -> str | float:
    """Map primary tumour site to right colon / left colon / rectum."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return np.nan
    s = str(value).lower().strip()
    if not s or s in {"na", "n/a", "unknown"}:
        return np.nan
    # Rectum first: "rectosigmoid" contains "sigmoid".
    if any(k in s for k in _RECTUM):
        return "Rectum"
    if any(k in s for k in _RIGHT):
        return "Right colon"
    if any(k in s for k in _LEFT):
        return "Left colon"
    if "colon" in s:
        return np.nan      # site known only as "colon": too coarse to assign
    return np.nan


def harmonise_sex(value) -> str | float:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return np.nan
    s = str(value).upper().strip()
    if s.startswith("M"):
        return "Male"
    if s.startswith("F"):
        return "Female"
    return np.nan


def harmonise_os_status(value) -> float:
    """Decode overall-survival status to 1 (death) / 0 (censored).

    cBioPortal writes either ``1:DECEASED`` or a bare ``DECEASED``. Treating
    the string as truthy -- a real and silent failure mode -- would mark every
    patient as an event and produce a survival curve that drops to zero.
    """
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return np.nan
    s = str(value).upper().strip()
    if not s:
        return np.nan
    if s.startswith("1") or "DECEASED" in s or "DEAD" in s:
        return 1.0
    if s.startswith("0") or "LIVING" in s or "ALIVE" in s or "CENSOR" in s:
        return 0.0
    return np.nan


def _numeric(value) -> float:
    if value is None:
        return np.nan
    try:
        return float(str(value).strip())
    except (ValueError, TypeError):
        return np.nan


def build_cohort_frame(
    sample_ids: list[str],
    patient_clinical: pd.DataFrame,
    sample_clinical: pd.DataFrame,
    sample_to_patient: dict[str, str],
    resolution: AttributeResolution,
    alteration_matrix: pd.DataFrame,
    study_id: str,
    study_label: str,
    max_followup_months: float | None = None,
) -> pd.DataFrame:
    """Join mutation status to harmonised clinical data, one row per sample.

    Returns a frame whose rows are the mutation-profiled samples -- the
    denominator the frequency calculation must use.
    """
    res = resolution.resolved
    df = pd.DataFrame({"sampleId": sample_ids})
    df["patientId"] = df["sampleId"].map(sample_to_patient)
    df["study_id"] = study_id
    df["study_label"] = study_label

    pat = patient_clinical.set_index("patientId") if "patientId" in patient_clinical else pd.DataFrame()
    smp = sample_clinical.set_index("sampleId") if "sampleId" in sample_clinical else pd.DataFrame()

    def from_patient(attr):
        if not attr or pat.empty or attr not in pat.columns:
            return pd.Series(np.nan, index=df.index)
        return df["patientId"].map(pat[attr])

    def from_sample(attr):
        if not attr or smp.empty or attr not in smp.columns:
            return pd.Series(np.nan, index=df.index)
        return df["sampleId"].map(smp[attr])

    def either(attr):
        a = from_patient(attr)
        b = from_sample(attr)
        return a.where(a.notna(), b)

    df["os_months"] = either(res.get("os_months")).map(_numeric)
    df["os_event"] = either(res.get("os_status")).map(harmonise_os_status)
    df["age"] = either(res.get("age")).map(_numeric)
    df["sex"] = either(res.get("sex")).map(harmonise_sex)
    df["stage_group"] = either(res.get("stage")).map(harmonise_stage)
    df["sidedness"] = either(res.get("site")).map(harmonise_sidedness)

    msi_attr = res.get("msi")
    if msi_attr:
        merged = pd.DataFrame({msi_attr: either(msi_attr)})
        df["msi_group"] = merged.apply(lambda r: harmonise_msi(r, msi_attr), axis=1)
    else:
        df["msi_group"] = np.nan

    # Administrative censoring makes cohorts with different follow-up windows
    # comparable, at the cost of discarding late events. Applied explicitly and
    # recorded in the manifest so the choice is visible, not buried.
    if max_followup_months:
        beyond = df["os_months"] > max_followup_months
        df.loc[beyond, "os_event"] = 0.0
        df.loc[beyond, "os_months"] = max_followup_months
        df["administratively_censored"] = beyond.fillna(False)
    else:
        df["administratively_censored"] = False

    for gene in alteration_matrix.columns:
        df[f"{gene}_mut"] = df["sampleId"].map(alteration_matrix[gene]).fillna(0).astype(int)

    if "KRAS_mut" in df.columns:
        df["kras_group"] = np.where(df["KRAS_mut"] == 1, "KRAS mutant", "KRAS wild-type")
    # BRAF is the key confounder of any KRAS prognostic estimate in colorectal
    # cancer: the two are near-mutually-exclusive, BRAF V600E carries a far
    # worse prognosis, and it clusters in right-sided MSI-H disease. Leaving it
    # out of the adjustment set biases the KRAS hazard ratio toward the null.
    if "BRAF_mut" in df.columns:
        df["braf_group"] = np.where(df["BRAF_mut"] == 1, "BRAF mutant", "BRAF wild-type")

    df["survival_usable"] = df["os_months"].notna() & df["os_event"].notna() & (df["os_months"] >= 0)
    return df
