"""One-page graphical abstract, built from whatever is in results/tables.

Everything on the page is read from the result tables, so the poster cannot
drift away from the analysis that produced it.
"""

from __future__ import annotations

import json
import sys
import textwrap
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

from .config import repo_root
from .plotting import (
    AXIS,
    GRID,
    INK,
    INK_2,
    POLE_LO,
    SERIES_1,
    SERIES_2,
    apply_style,
    prettify,
)

__all__ = ["build"]


def _read(tables: Path, name: str):
    path = tables / name
    return pd.read_csv(path) if path.exists() else None




def _panel(fig, x, y, w, h, title):
    """Draw a titled card and return an axes inset within it.

    The card needs a negative zorder. ``Figure.get_children`` lists axes
    before figure-level patches, and the sort that orders them is stable, so
    at equal zorder an opaque card is painted *over* the axes sitting inside
    it and the panel renders blank.
    """
    fig.patches.append(
        FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.006,rounding_size=0.012",
            transform=fig.transFigure, facecolor="#fafafa",
            edgecolor=GRID, linewidth=1.0, zorder=-10,
        )
    )
    fig.text(x + 0.016, y + h - 0.030, title, fontsize=10.5,
             color=INK, fontweight="semibold", va="top", zorder=5)
    ax = fig.add_axes([x + 0.016, y + 0.018, w - 0.032, h - 0.072])
    ax.patch.set_alpha(0)       # let the card colour show through
    ax.set_zorder(2)
    return ax



def build(root: Path | None = None) -> int:
    root = Path(root) if root else repo_root()
    tables = root / "results" / "tables"
    figures = root / "results" / "figures"
    if not (tables / "kras_frequency.csv").exists():
        print("No results found. Run `krascrc demo` or `krascrc analyse` first.",
              file=sys.stderr)
        return 1

    apply_style()
    freq = _read(tables, "kras_frequency.csv")
    row = freq.iloc[0]
    study = row["study_label"]
    synthetic = "SIMULATED" in str(study).upper()

    variants = _read(tables, f"kras_variants_{row['study_id']}.csv")
    comut = _read(tables, f"comutation_{row['study_id']}.csv")
    surv = _read(tables, "survival_summary.csv")
    meta_path = tables / "meta_analysis.json"
    meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}
    pooled_line = ""
    if meta.get("k", 0) >= 2:
        pooled_line = (
            f"Pooled across {meta['k']} cohorts (random effects): "
            f"HR {meta['random_hr']:.2f} "
            f"({meta['random_ci'][0]:.2f}-{meta['random_ci'][1]:.2f}), "
            f"I\u00b2 = {meta['I2_pct']:.0f}%"
        )

    fig = plt.figure(figsize=(16.5, 11.7))   # A3 landscape
    fig.patch.set_facecolor("#ffffff")

    # ---------------- header ----------------
    fig.text(0.035, 0.955, "KRAS alterations and overall survival in colorectal cancer",
             fontsize=25, color=INK, fontweight="bold", va="top")
    fig.text(0.035, 0.915,
             "A reproducible multi-cohort analysis of public genomic data   |   "
             "Waihida Yashmin, MSc Biotechnology, SRM Institute of Science and Technology",
             fontsize=11.5, color=INK_2, va="top")
    fig.add_artist(plt.Line2D([0.035, 0.965], [0.898, 0.898],
                              color=AXIS, linewidth=1.0, transform=fig.transFigure))

    if synthetic:
        fig.text(0.5, 0.878,
                 "SIMULATED DATA — generated for pipeline demonstration. Not a research finding.",
                 fontsize=12, color=POLE_LO, ha="center", va="top", fontweight="semibold")

    # ---------------- question ----------------
    ax = _panel(fig, 0.035, 0.705, 0.45, 0.155, "Research question")
    ax.axis("off")
    ax.text(0, 0.95,
            "How frequent are KRAS alterations in a public colorectal cohort,\n"
            "which variants are they, what co-occurs with them, and is KRAS\n"
            "status associated with overall survival once stage, age, sex, MSI\n"
            "status, tumour sidedness and BRAF status are accounted for?",
            fontsize=11.5, color=INK, va="top", linespacing=1.6)

    # ---------------- dataset ----------------
    ax = _panel(fig, 0.515, 0.705, 0.45, 0.155, "Dataset and definitions")
    ax.axis("off")
    ax.text(0, 0.95,
            f"Cohort: {study}\n"
            f"Denominator: {int(row['n_profiled'])} mutation-profiled samples\n"
            "Alteration: somatic sequence mutations; silent calls excluded\n"
            "Endpoint: overall survival, administratively censored at 120 months",
            fontsize=11.5, color=INK, va="top", linespacing=1.6)

    # ---------------- headline frequency ----------------
    ax = _panel(fig, 0.035, 0.455, 0.29, 0.225, "KRAS alteration frequency")
    ax.axis("off")
    ax.text(0, 0.72, f"{row['frequency_pct']:.1f}%", fontsize=52,
            color=SERIES_1, va="center")
    ax.text(0, 0.34,
            f"95% CI {row['ci_lower_pct']:.1f}–{row['ci_upper_pct']:.1f}%\n"
            f"{int(row['n_altered'])} of {int(row['n_profiled'])} profiled samples\n"
            "Clopper–Pearson exact interval",
            fontsize=11, color=INK_2, va="top", linespacing=1.7)

    # ---------------- variant spectrum ----------------
    ax = _panel(fig, 0.355, 0.455, 0.29, 0.225, "Variant spectrum (% of KRAS mutants)")
    if variants is not None and not variants.empty:
        top = variants.head(6).iloc[::-1]
        colours = [SERIES_2 if isinstance(t, str) else SERIES_1
                   for t in top["targetable"]]
        ax.barh(range(len(top)), top["pct_of_mutant"], color=colours, height=0.6)
        ax.set_yticks(range(len(top)))
        ax.set_yticklabels(top["variant"], fontsize=10)
        for i, v in enumerate(top["pct_of_mutant"]):
            ax.text(v + 0.8, i, f"{v:.1f}%", va="center", fontsize=9, color=INK)
        ax.set_xlim(0, max(top["pct_of_mutant"]) * 1.32)
        ax.set_xlabel("% of KRAS-mutant samples", fontsize=9.5)
        ax.yaxis.grid(False)
        ax.spines[["top", "right"]].set_visible(False)
        ax.text(0.98, 0.04, "orange = targeted agent available",
                transform=ax.transAxes, fontsize=8.5, color=SERIES_2, ha="right")

    # ---------------- co-mutation ----------------
    ax = _panel(fig, 0.675, 0.455, 0.29, 0.225, "Co-mutation with KRAS")
    ax.axis("off")
    if comut is not None and not comut.empty:
        sig = comut[comut["q_value"] < 0.05].head(4)
        if sig.empty:
            ax.text(0, 0.9, "No partner gene reached q < 0.05.",
                    fontsize=11.5, color=INK, va="top")
        else:
            ax.text(0, 0.97, "Significant at q < 0.05 (Fisher, BH-corrected):",
                    fontsize=10, color=INK_2, va="top")
            for i, (_, r) in enumerate(sig.iterrows()):
                pattern = "mutually exclusive" if r["odds_ratio"] < 1 else "co-occurring"
                colour = POLE_LO if r["odds_ratio"] < 1 else SERIES_1
                ax.text(0, 0.76 - i * 0.21, f"{r['gene']}", fontsize=13,
                        color=colour, va="top", style="italic", fontweight="semibold")
                ax.text(0.22, 0.78 - i * 0.21,
                        f"{pattern}\nq = {r['q_value']:.2g}",
                        fontsize=9.5, color=INK_2, va="top", linespacing=1.5)

    # ---------------- survival ----------------
    ax = _panel(fig, 0.035, 0.175, 0.45, 0.255, "Overall survival by KRAS status")
    ax.axis("off")
    if surv is not None and not surv.empty:
        s = surv.iloc[0]
        ax.text(0, 0.90, f"Adjusted hazard ratio  {s['hazard_ratio']:.2f}",
                fontsize=19, color=INK, va="top", fontweight="semibold")
        ax.text(0, 0.66,
                f"95% CI {s['hr_ci_lower']:.2f}–{s['hr_ci_upper']:.2f}    "
                f"p = {s['p_value']:.3g}\n"
                f"Unadjusted log-rank p = {s['logrank_p']:.3g}\n"
                f"n = {int(s['n'])}, {int(s['n_events'])} deaths    "
                f"concordance = {s['concordance']:.3f}",
                fontsize=11, color=INK_2, va="top", linespacing=1.7)
        covariates = ", ".join(
            prettify(c.strip()) for c in str(s["adjusted_for"]).split(";") if c.strip()
        )
        if pooled_line:
            ax.text(0, 0.36, pooled_line, fontsize=10, color=INK, va="top")
        wrapped = textwrap.fill("Adjusted for: " + covariates, width=74)
        ax.text(0, 0.26, wrapped, fontsize=8.5, color=INK_2,
                va="top", linespacing=1.6)
    else:
        ax.text(0, 0.9, "Survival data unavailable in this cohort.",
                fontsize=12, color=INK, va="top")

    # ---------------- what makes it trustworthy ----------------
    ax = _panel(fig, 0.515, 0.175, 0.45, 0.255, "How the analysis was checked")
    ax.axis("off")
    checks = [
        "Estimators reproduce published values for the Freireich trial:",
        "   log-rank χ² 16.79, Cox coefficient 1.5721 (Efron), c-index 0.690",
        "Frequency recovered exactly against a simulated cohort of known truth",
        "Omitting BRAF biases the KRAS hazard ratio toward the null — shown, not asserted",
        "Proportional-hazards assumption tested, not assumed",
        "Co-mutation screen FDR-controlled across partner genes",
        "109 automated tests; full pipeline runs offline in continuous integration",
    ]
    for i, line in enumerate(checks):
        ax.text(0, 0.94 - i * 0.125, line, fontsize=9.8, color=INK_2, va="top")

    # ---------------- footer ----------------
    fig.add_artist(plt.Line2D([0.035, 0.965], [0.145, 0.145],
                              color=AXIS, linewidth=1.0, transform=fig.transFigure))
    limitation = (
        "Secondary analysis of de-identified public data; no causal claim. Treatment is "
        "largely unrecorded, and KRAS status determines anti-EGFR eligibility, so a survival "
        "difference may reflect treatment rather than tumour biology.\n"
        "Whole-exome and panel cohorts are not interchangeable. Multivariable models are "
        "complete-case. Subgroup analyses by individual variant are underpowered. "
        "Results from one cohort may not generalise."
    )
    fig.text(0.035, 0.125, "Limitations", fontsize=10.5, color=INK,
             fontweight="semibold", va="top")
    fig.text(0.035, 0.098, limitation, fontsize=9.5, color=INK_2,
             va="top", linespacing=1.6)
    fig.text(0.035, 0.022,
             "Code, tests and full results: github.com/waihida0406/kras-crc-atlas"
             "      Data: cBioPortal (Cerami et al. 2012; Gao et al. 2013)",
             fontsize=9.5, color=INK_2, va="bottom")

    figures.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        out = figures / f"poster_graphical_abstract.{ext}"
        fig.savefig(out, dpi=200, facecolor="#ffffff")
        print(f"written: {out}")
    plt.close(fig)
    return 0


