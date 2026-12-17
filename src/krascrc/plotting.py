"""Publication-style figures.

Static figures for a report and a poster, so there is no hover layer and no
table view: axis labels and selective direct labels carry every value, which
is also the relief required for the light-surface contrast warning on the
orange slot.

Palette and mark conventions follow a validated categorical set (blue
``#257de0`` then orange ``#f47230``; worst adjacent CVD Delta E 26.6, normal
vision 35.2), a single-hue blue ramp for magnitude, and a blue-to-red
diverging pair with a neutral grey midpoint for signed quantities such as a
log odds ratio.
"""

from __future__ import annotations

import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Patch

__all__ = [
    "apply_style",
    "plot_comutation",
    "plot_forest",
    "plot_frequency",
    "plot_km",
    "plot_meta",
    "plot_variant_spectrum",
    "save",
]

SURFACE = "#ffffff"
INK = "#191919"
INK_2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"

SERIES_1 = "#257de0"   # blue  - primary categorical slot
SERIES_2 = "#f47230"   # orange - second slot (direct-labelled; sub-3:1 on white)
NEUTRAL = "#efefef"    # diverging midpoint
POLE_HI = "#257de0"    # diverging: co-occurrence
POLE_LO = "#ec4647"    # diverging: exclusivity

# Published colorectal reference range for KRAS mutation frequency, used only
# as visual context for the cohort estimate -- never as an expected value the
# analysis is tuned toward.
LIT_RANGE = (35.0, 45.0)


def apply_style() -> None:
    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 10,
            "axes.edgecolor": AXIS,
            "axes.linewidth": 0.8,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "axes.titlesize": 12,
            "axes.titleweight": "semibold",
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": GRID,
            "grid.linewidth": 0.8,
            "grid.linestyle": "-",          # solid hairline, never dashed
            "xtick.color": INK_2,
            "ytick.color": INK_2,
            "xtick.labelcolor": INK,
            "ytick.labelcolor": INK,
            "legend.frameon": False,
            "legend.fontsize": 9,
            "figure.dpi": 110,
        }
    )


def save(fig, outdir: Path, stem: str, formats=("png", "pdf"), dpi: int = 300) -> list[Path]:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    written = []
    for ext in formats:
        path = outdir / f"{stem}.{ext}"
        fig.savefig(path, dpi=dpi, bbox_inches="tight")
        written.append(path)
    plt.close(fig)
    return written


def _rounded_bar(ax, x, y, width, height, color, horizontal=False, radius_frac=0.3):
    """Bar with a rounded data-end, squared off where it meets the baseline.

    ``FancyBboxPatch`` grows the box by ``pad`` on every side, so the drawn
    rectangle must be inset by the radius first; otherwise every bar renders
    fatter than its slot and neighbouring bars collide.
    """
    span = width if horizontal else height
    thickness = height if horizontal else width
    if span == 0:
        return
    r = min(radius_frac * thickness, abs(span) * 0.5)
    if r <= 0:
        ax.add_patch(plt.Rectangle((x, y), width, height, linewidth=0,
                                   facecolor=color, clip_on=False))
        return

    sign = 1.0 if span >= 0 else -1.0
    x0, y0 = (min(x, x + width), y) if horizontal else (x, min(y, y + height))
    w = abs(width) if horizontal else width
    h = height if horizontal else abs(height)

    ax.add_patch(
        FancyBboxPatch(
            (x0 + r, y0 + r),
            max(w - 2 * r, 1e-9),
            max(h - 2 * r, 1e-9),
            boxstyle=f"round,pad={r}",
            linewidth=0, facecolor=color, clip_on=False,
        )
    )
    # Square the baseline end so bars read as anchored, not floating.
    cap = min(r * 1.05, abs(span))
    if horizontal:
        bx = x if sign > 0 else x - cap
        ax.add_patch(plt.Rectangle((bx, y0), cap, h, linewidth=0,
                                   facecolor=color, clip_on=False))
    else:
        by = y if sign > 0 else y - cap
        ax.add_patch(plt.Rectangle((x0, by), w, cap, linewidth=0,
                                   facecolor=color, clip_on=False))


PRETTY = {
    "kras_group=KRAS mutant (vs KRAS wild-type)": "KRAS mutant (vs wild-type)",
    "braf_group=BRAF mutant (vs BRAF wild-type)": "BRAF mutant (vs wild-type)",
    "msi_group=MSI-H (vs MSS)": "MSI-high (vs MSS)",
    "sex=Male (vs Female)": "Male (vs female)",
    "age": "Age (per year)",
}


def prettify(name: str) -> str:
    """Turn a design-matrix column name into something a reader can scan."""
    if name in PRETTY:
        return PRETTY[name]
    out = name
    out = re.sub(r"^stage_group=", "Stage ", out)
    out = re.sub(r"^sidedness=", "", out)
    out = out.replace("(vs Left colon)", "(vs left colon)")
    return out[:1].upper() + out[1:] if out else out


def _banner(fig, text: str) -> None:
    fig.text(0.005, 0.005, text, fontsize=7.5, color=INK_2, ha="left", va="bottom")


# ---------------------------------------------------------------------------
def _stat_tile(row: dict, note: str = "") -> plt.Figure:
    """Single-cohort frequency as a stat panel.

    One bar is not a bar chart: with nothing to compare against, bar length
    carries no information the number does not already give. So the figure
    becomes the number, with its interval, its denominators, and the published
    range as the only comparison that means anything.
    """
    apply_style()
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    ax.text(0.0, 0.97, "KRAS alteration frequency", fontsize=13,
            color=INK, fontweight="semibold", va="top")
    ax.text(0.0, 0.84, row["study_label"], fontsize=10.5, color=INK_2, va="top")

    ax.text(0.0, 0.57, f"{row['frequency_pct']:.1f}%", fontsize=46,
            color=SERIES_1, va="center", ha="left")
    ax.text(0.0, 0.345,
            f"95% CI {row['ci_lower_pct']:.1f}-{row['ci_upper_pct']:.1f}%"
            f"      {row['n_altered']} of {row['n_profiled']} profiled samples",
            fontsize=10.5, color=INK_2, va="center", ha="left")

    # Context strip: the published range, with this estimate marked on it.
    scale = 70.0
    y = 0.14
    h = 0.055
    ax.add_patch(plt.Rectangle((0.0, y), 1.0, h, facecolor=GRID, linewidth=0))
    lo_f, hi_f = LIT_RANGE[0] / scale, LIT_RANGE[1] / scale
    ax.add_patch(plt.Rectangle((lo_f, y), hi_f - lo_f, h,
                               facecolor=SERIES_1, alpha=0.25, linewidth=0))
    ax.text((lo_f + hi_f) / 2, y - 0.045,
            f"published {LIT_RANGE[0]:.0f}-{LIT_RANGE[1]:.0f}%",
            fontsize=8.5, color=INK_2, ha="center", va="top")

    pos = min(max(row["frequency_pct"] / scale, 0.0), 1.0)
    ax.plot([pos, pos], [y - 0.02, y + h + 0.02], color=SERIES_1, linewidth=2.4)
    ax.text(pos, y + h + 0.045, "this cohort", fontsize=8.5,
            color=SERIES_1, ha="center", va="bottom")

    ax.text(0.0, y - 0.045, "0%", fontsize=8.5, color=INK_2, va="top")
    ax.text(1.0, y - 0.045, f"{scale:.0f}%", fontsize=8.5,
            color=INK_2, ha="right", va="top")

    fig.text(0.5, -0.04,
             "95% Clopper-Pearson exact interval. Denominator is the "
             "mutation-profiled sample list.",
             ha="center", fontsize=8, color=INK_2)
    if note:
        _banner(fig, note)
    return fig


def plot_frequency(rows: list[dict], note: str = "") -> plt.Figure:
    """KRAS alteration frequency per cohort, with exact binomial intervals."""
    df = pd.DataFrame(rows)
    if len(df) == 1:
        return _stat_tile(df.iloc[0].to_dict(), note=note)

    apply_style()
    n = len(df)
    fig, ax = plt.subplots(figsize=(max(5.8, 1.9 * n + 2.6), 4.6))

    ax.axhspan(*LIT_RANGE, color=SERIES_1, alpha=0.07, zorder=0)
    ax.text(n - 0.45, LIT_RANGE[1] - 0.8,
            f"published CRC range {LIT_RANGE[0]:.0f}-{LIT_RANGE[1]:.0f}%",
            fontsize=8, color=INK_2, ha="right", va="top")

    for i, row in df.iterrows():
        _rounded_bar(ax, i - 0.28, 0, 0.56, row["frequency_pct"], SERIES_1)
        ax.plot([i, i], [row["ci_lower_pct"], row["ci_upper_pct"]],
                color=INK, linewidth=1.4, solid_capstyle="butt", zorder=5)
        ax.text(i, row["ci_upper_pct"] + 1.6,
                f"{row['frequency_pct']:.1f}%\n{row['n_altered']}/{row['n_profiled']}",
                ha="center", va="bottom", fontsize=9, color=INK, linespacing=1.35)

    ax.set_xticks(range(n))
    ax.set_xticklabels(
        [f"{r['study_label']}\n({r.get('assay', 'unknown')})" for _, r in df.iterrows()],
        fontsize=9,
    )
    ax.set_ylabel("KRAS-altered samples (% of profiled)")
    ax.set_title("KRAS alteration frequency in colorectal cohorts")
    ax.set_ylim(0, min(100, max(df["ci_upper_pct"]) * 1.38 + 6))
    ax.set_xlim(-0.65, n - 0.35)
    ax.xaxis.grid(False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.5, -0.09,
             "Error bars: 95% Clopper-Pearson exact interval. Denominator is the "
             "mutation-profiled sample list, not total cohort size.",
             ha="center", fontsize=8, color=INK_2)
    if note:
        _banner(fig, note)
    return fig


def plot_variant_spectrum(variants: pd.DataFrame, top: int = 12, note: str = "") -> plt.Figure:
    """KRAS protein changes as a share of KRAS-mutant samples."""
    apply_style()
    df = variants.head(top).iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7.2, max(3.4, 0.42 * len(df) + 1.7)))

    for i, row in df.iterrows():
        targetable = isinstance(row.get("targetable"), str)
        _rounded_bar(
            ax, 0, i - 0.32, row["pct_of_mutant"], 0.64,
            SERIES_2 if targetable else SERIES_1, horizontal=True,
        )
        ax.text(
            row["pct_of_mutant"] + 0.7, i,
            f"{row['pct_of_mutant']:.1f}%  (n={int(row['n_samples'])})",
            va="center", fontsize=9, color=INK,
        )

    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(df["variant"], fontsize=10)
    ax.set_xlabel("Share of KRAS-mutant samples (%)")
    ax.set_title("KRAS variant spectrum")
    ax.set_xlim(0, max(df["pct_of_mutant"]) * 1.3 + 4)
    ax.yaxis.grid(False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(
        handles=[
            Patch(facecolor=SERIES_2, label="Targeted agent approved or in late-phase trials"),
            Patch(facecolor=SERIES_1, label="No targeted agent"),
        ],
        loc="lower right", fontsize=8.5,
    )
    if note:
        _banner(fig, note)
    return fig


def plot_comutation(comut: pd.DataFrame, note: str = "") -> plt.Figure:
    """Signed co-mutation effect: log2 odds ratio with a neutral midpoint."""
    apply_style()
    df = comut.copy()
    # Haldane-Anscombe correction so a zero cell still yields a finite bar.
    adj = ((df["both"] + 0.5) * (df["neither"] + 0.5)) / (
        (df["KRAS_only"] + 0.5) * (df["partner_only"] + 0.5)
    )
    df["log2_or"] = np.log2(adj)
    df = df.sort_values("log2_or").reset_index(drop=True)
    n = len(df)

    fig, ax = plt.subplots(figsize=(8.4, max(3.2, 0.46 * n + 1.9)))
    for i, row in df.iterrows():
        colour = POLE_HI if row["log2_or"] > 0 else POLE_LO
        if row["q_value"] >= 0.05:
            colour = NEUTRAL
        _rounded_bar(ax, 0, i - 0.22, row["log2_or"], 0.44, colour, horizontal=True)

    ax.axvline(0, color=AXIS, linewidth=1.0, zorder=1)
    ax.set_yticks(range(n))
    ax.set_yticklabels(df["gene"], fontsize=10.5, style="italic")
    ax.set_xlabel("log\u2082 odds ratio for co-mutation with KRAS")
    ax.set_title("Co-mutation and mutual exclusivity with KRAS", pad=24)
    lim = max(1.0, float(np.nanmax(np.abs(df["log2_or"]))) * 1.18)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-0.7, n - 0.3)
    ax.yaxis.grid(False)
    ax.spines[["top", "right"]].set_visible(False)

    # Statistics live in a right-hand column, so no label can ever collide
    # with a bar end or run off the axis.
    for i, row in df.iterrows():
        star = " *" if row["q_value"] < 0.05 else ""
        ax.text(lim * 1.06, i,
                f"q = {row['q_value']:.3g}{star}    "
                f"{int(row['both'])} of {int(row['both'] + row['KRAS_only'])} KRAS-mutant",
                fontsize=8.5, va="center", ha="left",
                color=INK if row["q_value"] < 0.05 else INK_2)

    # Direction cues sit above the plot, clear of the axis labels.
    ax.text(-lim * 0.97, n - 0.45, "\u2190 mutual exclusivity",
            fontsize=8.5, color=INK_2, ha="left", va="center")
    ax.text(lim * 0.97, n - 0.45, "co-occurrence \u2192",
            fontsize=8.5, color=INK_2, ha="right", va="center")

    fig.text(0.5, -0.07,
             "Fisher exact test, two-sided; q = Benjamini-Hochberg FDR across partner "
             "genes.\nGrey = no evidence at q<0.05. Odds ratios use a 0.5 continuity "
             "correction for empty cells.",
             ha="center", fontsize=8, color=INK_2, linespacing=1.4)
    if note:
        _banner(fig, note)
    return fig


def plot_km(
    km: dict, logrank=None, title: str = "Overall survival by KRAS status",
    note: str = "", max_months: float | None = None,
) -> plt.Figure:
    """Kaplan-Meier curves with confidence bands and a numbers-at-risk table.

    Curves are named at their right-hand ends rather than in a legend: with
    two well-separated lines the end labels carry identity directly, which is
    also the relief required where a series colour sits below 3:1 contrast on
    a white surface.
    """
    apply_style()
    fig, (ax, ax_tbl) = plt.subplots(
        2, 1, figsize=(8.0, 6.2), gridspec_kw={"height_ratios": [3.3, 1.0], "hspace": 0.1}
    )
    labels = sorted(km)
    colours = dict(zip(labels, (SERIES_1, SERIES_2, "#00b894")))

    horizon = max_months or max(
        (float(r.time.max()) if len(r.time) else 0.0) for r in km.values()
    )
    horizon = max(float(horizon), 1.0)
    ticks = np.linspace(0, horizon, 6)
    # Right-hand margin reserved for the end labels.
    xmax = horizon * 1.34

    for label in labels:
        res = km[label]
        if len(res.time) == 0:
            continue
        t = np.concatenate([[0.0], res.time])
        s_ = np.concatenate([[1.0], res.survival])
        lo = np.concatenate([[1.0], res.lower])
        hi = np.concatenate([[1.0], res.upper])
        ax.step(t, s_, where="post", color=colours[label], linewidth=2.0)
        ax.fill_between(t, lo, hi, step="post", color=colours[label],
                        alpha=0.13, linewidth=0)
        median_txt = (f"median {res.median:.0f} mo" if np.isfinite(res.median)
                      else "median not reached")
        ax.text(min(float(t[-1]), horizon) + horizon * 0.025, float(s_[-1]),
                f"{label}\n{median_txt}\nn={res.n}, {res.n_events} deaths",
                fontsize=8.5, color=colours[label], va="center", linespacing=1.35)

    ax.set_ylim(0, 1.04)
    ax.set_xlim(0, xmax)
    ax.set_xticks(ticks)
    ax.set_xticklabels([])
    ax.set_ylabel("Overall survival probability")
    ax.set_title(title)
    ax.spines[["top", "right"]].set_visible(False)

    if logrank is not None:
        ax.text(horizon * 0.02, 0.07, f"log-rank {logrank.summary}",
                fontsize=9.5, color=INK)

    # --- numbers at risk, aligned to the curve axis ----------------------
    n_lab = len(labels)
    ax_tbl.set_xlim(0, xmax)
    ax_tbl.set_ylim(-1.7, n_lab + 0.3)
    ax_tbl.axis("off")
    ax_tbl.text(0, n_lab - 0.1, "Number at risk", fontsize=9.5,
                color=INK, fontweight="semibold", va="center")
    for row, label in enumerate(labels):
        y = n_lab - 1 - row
        # Group names go in the left margin in axes coordinates, so they can
        # never overlap the first count.
        ax_tbl.text(-0.055, y, label, transform=ax_tbl.get_yaxis_transform(),
                    fontsize=8.5, color=colours[label], ha="right", va="center")
        for tick, count in zip(ticks, km[label].at_risk_table(ticks)):
            ax_tbl.text(tick, y, str(count), fontsize=8.5, color=INK,
                        ha="center", va="center")
    for tick in ticks:
        ax_tbl.text(tick, -0.75, f"{tick:.0f}", fontsize=9.5, color=INK,
                    ha="center", va="center")
    ax_tbl.text(horizon / 2, -1.45, "Months from diagnosis", fontsize=10,
                color=INK, ha="center", va="center")
    if note:
        _banner(fig, note)
    return fig


def plot_forest(
    df: pd.DataFrame, label_col: str, hr_col: str = "hazard_ratio",
    lo_col: str = "hr_ci_lower", hi_col: str = "hr_ci_upper",
    title: str = "Adjusted hazard ratios", note: str = "",
    annotate_col: str | None = None, ph_col: str | None = None,
) -> plt.Figure:
    """Forest plot on a log hazard axis, reference line at 1."""
    apply_style()
    d = df.dropna(subset=[hr_col]).iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(8.0, max(3.0, 0.46 * len(d) + 2.0)))

    for i, row in d.iterrows():
        lo, hi = row.get(lo_col, np.nan), row.get(hi_col, np.nan)
        if np.isfinite(lo) and np.isfinite(hi):
            ax.plot([lo, hi], [i, i], color=INK_2, linewidth=1.4, solid_capstyle="butt")
            for bound in (lo, hi):
                ax.plot([bound, bound], [i - 0.13, i + 0.13], color=INK_2, linewidth=1.2)
        crosses = not (np.isfinite(lo) and np.isfinite(hi)) or (lo <= 1.0 <= hi)
        ax.plot(
            row[hr_col], i, marker="o", markersize=8,
            color=NEUTRAL if crosses else (POLE_LO if row[hr_col] > 1 else POLE_HI),
            markeredgecolor=SURFACE, markeredgewidth=2.0, zorder=5,
        )

    ax.axvline(1.0, color=AXIS, linewidth=1.0)
    ax.set_xscale("log")
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels([prettify(str(v)) for v in d[label_col]], fontsize=9.5)
    ax.set_xlabel("Hazard ratio (log scale)")
    ax.set_title(title, pad=24)
    ax.set_ylim(-0.7, len(d) - 0.3)
    ax.yaxis.grid(False)
    ax.spines[["top", "right"]].set_visible(False)

    finite = np.isfinite(d[[hr_col, lo_col, hi_col]].to_numpy(float))
    vals = d[[hr_col, lo_col, hi_col]].to_numpy(float)[finite]
    lo_lim = max(min(vals.min(), 0.5) / 1.6, 1e-3)
    hi_lim = max(vals.max(), 2.0) * 1.6
    ax.set_xlim(lo_lim, hi_lim)
    ax.set_xticks([0.25, 0.5, 1, 2, 4, 8])
    ax.set_xticklabels(["0.25", "0.5", "1", "2", "4", "8"])

    for i, row in d.iterrows():
        parts = []
        if np.isfinite(row.get(lo_col, np.nan)):
            parts.append(f"{row[hr_col]:.2f} ({row[lo_col]:.2f}-{row[hi_col]:.2f})")
        else:
            parts.append(f"{row[hr_col]:.2f}")
        if annotate_col and annotate_col in row and pd.notna(row[annotate_col]):
            parts.append(f"p={row[annotate_col]:.3g}")
        if ph_col and ph_col in row and pd.notna(row[ph_col]) and row[ph_col] < 0.05:
            parts.append("PH violated")
        ax.text(hi_lim * 1.08, i, "   ".join(parts), fontsize=8.5,
                color=INK, va="center", ha="left")

    ax.text(1.03, -0.9, "worse survival →", fontsize=8.5, color=INK_2, ha="left")
    ax.text(0.97, -0.9, "← better survival", fontsize=8.5, color=INK_2, ha="right")
    if note:
        _banner(fig, note)
    return fig


def plot_meta(per_cohort: pd.DataFrame, pooled: dict, note: str = "") -> plt.Figure:
    """Per-cohort KRAS hazard ratios plus the pooled estimate."""
    apply_style()
    rows = per_cohort.copy()
    if pooled.get("k", 0) >= 2:
        rows = pd.concat(
            [
                rows,
                pd.DataFrame([{
                    "study_label": f"Random-effects pooled (k={pooled['k']})",
                    "hazard_ratio": pooled["random_hr"],
                    "hr_ci_lower": pooled["random_ci"][0],
                    "hr_ci_upper": pooled["random_ci"][1],
                    "p_value": pooled["random_p"],
                }]),
            ],
            ignore_index=True,
        )
    fig = plot_forest(
        rows, "study_label",
        title="KRAS mutation and overall survival across cohorts",
        annotate_col="p_value", note=note,
    )
    if pooled.get("k", 0) >= 2:
        fig.text(
            0.5, -0.05,
            f"Heterogeneity: I² = {pooled['I2_pct']:.0f}%, "
            f"Cochran Q p = {pooled['Q_p']:.3g}. "
            "Cohorts differ in assay and stage mix; pooling is indicative only.",
            ha="center", fontsize=8, color=INK_2,
        )
    return fig
