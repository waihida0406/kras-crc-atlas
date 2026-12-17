"""KRAS variant annotation and co-mutation testing.

The project brief asks for a count of KRAS-altered samples. That count is the
least interesting thing the data can tell you: a hazard ratio for "KRAS
mutated vs not" pools G12D with A146T and with a silent passenger variant.
This module therefore resolves each call down to codon and amino-acid change,
separates hotspot from non-hotspot, and flags the variants with an approved
targeted option.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

from .stats_utils import benjamini_hochberg

__all__ = [
    "ParsedVariant",
    "annotate_mutations",
    "build_alteration_matrix",
    "comutation_table",
    "kras_variant_summary",
    "normalise_mutation_records",
    "parse_protein_change",
]

# Variant consequences that do not change the protein product. Counting these
# as "KRAS altered" inflates frequency and dilutes any survival signal, so the
# pipeline excludes them from the driver definition by default.
NON_CODING_TYPES = {
    "silent", "synonymous_variant", "3'utr", "5'utr", "3'flank", "5'flank",
    "intron", "igr", "rna", "splice_region",
}

# Loss-of-function consequences. For an oncogene like KRAS these are almost
# never activating, which is itself a reason to keep them separate.
TRUNCATING_TYPES = {
    "nonsense_mutation", "nonstop_mutation", "frame_shift_del",
    "frame_shift_ins", "splice_site", "translation_start_site",
}

# Codons with established activating hotspots in KRAS.
HOTSPOT_CODONS = (12, 13, 59, 61, 117, 146)

# Variants with an approved inhibitor (sotorasib, adagrasib for G12C) or a
# late-phase agent (G12D). Kept in one place so the claim is auditable.
TARGETABLE = {
    "G12C": "KRAS G12C inhibitors (sotorasib, adagrasib) - approved in CRC with cetuximab",
    "G12D": "KRAS G12D inhibitors - investigational, late-phase trials",
}

_PROTEIN_RE = re.compile(r"^p?\.?([A-Z])(\d+)([A-Z*]|fs.*|del.*|ins.*|dup.*|=)?$", re.IGNORECASE)


@dataclass(frozen=True)
class ParsedVariant:
    raw: str
    ref_aa: str | None
    codon: int | None
    alt_aa: str | None

    @property
    def short(self) -> str:
        if self.ref_aa and self.codon and self.alt_aa:
            return f"{self.ref_aa}{self.codon}{self.alt_aa}"
        return self.raw


def parse_protein_change(value: str | float | None) -> ParsedVariant:
    """Parse a HGVS-ish protein change into (ref AA, codon, alt AA).

    Handles the forms cBioPortal actually emits: ``G12D``, ``p.G12D``,
    ``p.A146T``, ``p.K117Nfs*12``. Anything unrecognised is preserved verbatim
    rather than silently dropped -- an unparsed variant must still be
    countable, and must be visible as unparsed in the output tables.
    """
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ParsedVariant("", None, None, None)
    raw = str(value).strip()
    m = _PROTEIN_RE.match(raw)
    if not m:
        return ParsedVariant(raw, None, None, None)
    ref, codon, alt = m.group(1).upper(), int(m.group(2)), m.group(3)
    return ParsedVariant(raw, ref, codon, (alt or "").upper() or None)


def normalise_mutation_records(
    records: list[dict], symbol_by_entrez: dict[int, str] | None = None
) -> tuple[list[dict], int]:
    """Flatten cBioPortal mutation records to a table-friendly shape.

    The API nests the gene symbol: a Mutation carries ``entrezGeneId`` at the
    top level but puts ``hugoGeneSymbol`` inside a ``gene`` object. Reading it
    from the top level raises KeyError on every record. Where the ``gene``
    object is absent entirely, the symbol is recovered from the Entrez ID
    that the gene lookup already resolved.

    Returns the usable records and the number dropped for having no
    resolvable gene symbol, so the caller can report the loss rather than
    absorb it silently.
    """
    symbol_by_entrez = symbol_by_entrez or {}
    out: list[dict] = []
    dropped = 0
    for record in records:
        row = dict(record)
        symbol = row.get("hugoGeneSymbol")
        gene = row.get("gene")
        if not symbol and isinstance(gene, dict):
            symbol = gene.get("hugoGeneSymbol")
        if not symbol:
            symbol = symbol_by_entrez.get(row.get("entrezGeneId"))
        if not symbol:
            dropped += 1
            continue
        row["hugoGeneSymbol"] = symbol
        row.pop("gene", None)
        out.append(row)
    return out, dropped


def annotate_mutations(df: pd.DataFrame, gene_col: str = "hugoGeneSymbol") -> pd.DataFrame:
    """Add codon, variant-class and actionability columns to a mutation table."""
    if df.empty:
        return df.assign(
            codon=pd.Series(dtype="Int64"), variant_short="", variant_class="",
            is_hotspot=False, is_protein_altering=False, targetable=None,
        )

    out = df.copy()
    protein_col = "proteinChange" if "proteinChange" in out.columns else "aminoAcidChange"
    parsed = [parse_protein_change(v) for v in out.get(protein_col, pd.Series([None] * len(out)))]
    out["codon"] = pd.array([p.codon for p in parsed], dtype="Int64")
    out["variant_short"] = [p.short for p in parsed]

    mtype = out.get("mutationType", pd.Series([""] * len(out))).fillna("").str.lower()
    out["variant_class"] = np.select(
        [mtype.isin(NON_CODING_TYPES), mtype.isin(TRUNCATING_TYPES)],
        ["non_coding", "truncating"],
        default="protein_altering",
    )
    out["is_protein_altering"] = out["variant_class"] != "non_coding"
    out["is_hotspot"] = (
        out["codon"].isin(HOTSPOT_CODONS).fillna(False)
        & (out[gene_col].str.upper() == "KRAS")
        & out["is_protein_altering"]
    )
    out["targetable"] = out["variant_short"].map(TARGETABLE)
    return out


def build_alteration_matrix(
    mutations: pd.DataFrame,
    sample_ids: list[str],
    genes: list[str],
    protein_altering_only: bool = True,
    gene_col: str = "hugoGeneSymbol",
    sample_col: str = "sampleId",
) -> pd.DataFrame:
    """Samples x genes binary matrix over the *profiled* sample list.

    Every profiled sample gets a row, including those with no mutation at all.
    Building the matrix from the mutation table alone is the single most
    common way to get an alteration frequency wrong: absent samples silently
    vanish from the denominator.
    """
    mat = pd.DataFrame(0, index=pd.Index(sample_ids, name="sampleId"), columns=genes, dtype=int)
    if mutations.empty:
        return mat
    sub = mutations
    if protein_altering_only and "is_protein_altering" in sub.columns:
        sub = sub[sub["is_protein_altering"]]
    for gene in genes:
        hit = sub.loc[sub[gene_col].str.upper() == gene.upper(), sample_col].unique()
        mat.loc[mat.index.intersection(hit), gene] = 1
    return mat


def kras_variant_summary(
    mutations: pd.DataFrame, n_profiled: int, gene_col: str = "hugoGeneSymbol"
) -> pd.DataFrame:
    """One row per distinct KRAS protein change, with both denominators.

    ``pct_of_mutant`` compares to published spectra (G12D ~30-37% of KRAS
    mutants in CRC); ``pct_of_profiled`` compares to population prevalence
    (G12C ~3% of all CRC). Conflating the two is a common reporting error.
    """
    kras = mutations[
        (mutations[gene_col].str.upper() == "KRAS") & mutations["is_protein_altering"]
    ]
    if kras.empty:
        return pd.DataFrame(
            columns=["variant", "codon", "n_samples", "pct_of_mutant", "pct_of_profiled",
                     "is_hotspot", "targetable"]
        )

    per_sample = kras.drop_duplicates(subset=["sampleId", "variant_short"])
    n_mutant = kras["sampleId"].nunique()
    rows = (
        per_sample.groupby("variant_short")
        .agg(
            codon=("codon", "first"),
            n_samples=("sampleId", "nunique"),
            is_hotspot=("is_hotspot", "max"),
        )
        .reset_index()
        .rename(columns={"variant_short": "variant"})
    )
    rows["pct_of_mutant"] = 100 * rows["n_samples"] / n_mutant if n_mutant else np.nan
    rows["pct_of_profiled"] = 100 * rows["n_samples"] / n_profiled if n_profiled else np.nan
    rows["targetable"] = rows["variant"].map(TARGETABLE)
    return rows.sort_values("n_samples", ascending=False).reset_index(drop=True)


def comutation_table(matrix: pd.DataFrame, primary: str = "KRAS") -> pd.DataFrame:
    """Test each partner gene for co-occurrence with or exclusivity from KRAS.

    Fisher's exact test on the 2x2 table, two-sided, with Benjamini-Hochberg
    q-values across partners. Direction is read from the odds ratio: < 1 is
    the mutual-exclusivity pattern expected for KRAS and BRAF, which share the
    MAPK pathway and rarely both need to be hit.
    """
    if primary not in matrix.columns:
        raise KeyError(f"{primary} missing from alteration matrix")

    rows = []
    primary_vec = matrix[primary].to_numpy()
    for gene in matrix.columns:
        if gene == primary:
            continue
        other = matrix[gene].to_numpy()
        both = int(np.sum((primary_vec == 1) & (other == 1)))
        only_p = int(np.sum((primary_vec == 1) & (other == 0)))
        only_o = int(np.sum((primary_vec == 0) & (other == 1)))
        neither = int(np.sum((primary_vec == 0) & (other == 0)))
        table = [[both, only_p], [only_o, neither]]
        odds, p = stats.fisher_exact(table, alternative="two-sided")
        rows.append(
            {
                "gene": gene,
                "both": both,
                f"{primary}_only": only_p,
                "partner_only": only_o,
                "neither": neither,
                "pct_in_kras_mut": 100 * both / max(both + only_p, 1),
                "pct_in_kras_wt": 100 * only_o / max(only_o + neither, 1),
                "odds_ratio": float(odds),
                "p_value": float(p),
            }
        )

    out = pd.DataFrame(rows)
    out["q_value"] = benjamini_hochberg(out["p_value"])
    out["pattern"] = np.where(
        out["q_value"] >= 0.05, "no evidence",
        np.where(out["odds_ratio"] > 1, "co-occurrence", "mutual exclusivity"),
    )
    return out.sort_values("p_value").reset_index(drop=True)
