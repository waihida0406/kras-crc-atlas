"""Command-line interface.

    krascrc validate        # does each configured study exist, with what fields?
    krascrc fetch           # download and cache payloads
    krascrc analyse         # build tables + figures from cache or live API
    krascrc demo            # same pipeline on a synthetic cohort, no network
    krascrc all             # fetch + analyse

Aggregate results go to ``results/``; per-sample frames stay in
``data/processed/`` which is git-ignored, so the repository never
redistributes cohort-level records.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from . import plotting, poster
from .analysis import analyse_cohort, meta_analyse
from .api import CBioPortalClient
from .config import RunManifest, load_config, resolve
from .fixtures import SYNTHETIC_STUDY_ID, FixtureClient

log = logging.getLogger("krascrc")

SYNTHETIC_BANNER = (
    "SYNTHETIC DATA - simulated cohort from krascrc.fixtures. Not a research finding."
)


def _client(cfg: dict, offline: bool = False):
    api = cfg["api"]
    return CBioPortalClient(
        base_url=api["base_url"],
        cache_dir=Path(cfg["_root"]) / api["cache_dir"],
        timeout=api.get("timeout_seconds", 120),
        max_retries=api.get("max_retries", 4),
        offline=offline,
    )


# ---------------------------------------------------------------------------
def cmd_validate(args, cfg) -> int:
    """Check configured studies against the live portal before any analysis."""
    client = _client(cfg, offline=args.offline)
    catalogue = {s["studyId"]: s for s in client.studies()}
    print(f"{len(catalogue)} studies visible on the portal\n")

    rows = []
    ok = True
    for entry in cfg["cohorts"]:
        sid = entry["study_id"]
        present = sid in catalogue
        profile = sample_list = None
        n_profiled = 0
        resolved: list[str] = []
        missing: list[str] = []
        if present:
            profile = client.mutation_profile_id(sid)
            sample_list = client.sequenced_sample_list_id(sid)
            if sample_list:
                n_profiled = client.sample_count(sid, sample_list)
            attrs = {a["clinicalAttributeId"] for a in client.clinical_attributes(sid)}
            for role, options in cfg["clinical_attributes"].items():
                hit = next((o for o in options if o.upper() in {a.upper() for a in attrs}), None)
                (resolved if hit else missing).append(f"{role}={hit}" if hit else role)
        status = "OK" if (present and profile and sample_list) else "PROBLEM"
        ok &= status == "OK"
        print(f"[{status}] {sid}")
        print(f"         name          : {catalogue.get(sid, {}).get('name', '(not found)')}")
        print(f"         mutation prof.: {profile}")
        print(f"         sample list   : {sample_list} (n={n_profiled})")
        print(f"         resolved      : {', '.join(resolved) or 'none'}")
        print(f"         UNAVAILABLE   : {', '.join(missing) or 'none'}\n")
        rows.append({
            "study_id": sid, "present": present, "mutation_profile": profile,
            "sample_list": sample_list, "n_profiled": n_profiled,
            "resolved": ";".join(resolved), "unavailable": ";".join(missing),
        })

    out = resolve(cfg, "tables") / "cohort_validation.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"written: {out}")
    return 0 if ok else 1


def cmd_fetch(args, cfg) -> int:
    """Warm the cache so later runs are reproducible and offline-capable."""
    client = _client(cfg, offline=False)
    genes = [cfg["genes"]["primary"], *cfg["genes"]["partners"]]
    for entry in cfg["cohorts"]:
        sid = entry["study_id"]
        log.info("fetching %s", sid)
        try:
            profile = client.mutation_profile_id(sid)
            sample_list = client.sequenced_sample_list_id(sid)
            client.clinical_attributes(sid)
            entrez = client.genes(genes)
            client.mutations(profile, sample_list, list(entrez.values()))
            client.clinical_data(sid, "PATIENT")
            client.clinical_data(sid, "SAMPLE")
            print(f"[OK] cached {sid}")
        except Exception as exc:
            print(f"[FAIL] {sid}: {exc}", file=sys.stderr)
    return 0


# ---------------------------------------------------------------------------
def _write_limitations(cfg, results, synthetic: bool) -> Path:
    lines = ["# Limitations and data-availability notes", ""]
    if synthetic:
        lines += [
            "> **This run used simulated data.** Every number below was produced by",
            "> `krascrc.fixtures`, not by a real cohort. Nothing here is a research",
            "> finding.", "",
        ]
    lines += [
        "Generated automatically from what each cohort could and could not supply.",
        "",
        "## Structural limitations that apply to every run",
        "",
        "- Secondary analysis of de-identified public data; no causal claim is",
        "  licensed by any association reported here.",
        "- Cohorts mix whole-exome and targeted-panel assays. Panel cohorts",
        "  enrich for advanced and pre-treated disease, so frequencies are not",
        "  directly comparable between cohorts.",
        "- Treatment is largely unrecorded. A survival difference by KRAS status",
        "  may reflect eligibility for anti-EGFR therapy rather than tumour",
        "  biology, and this analysis cannot separate the two.",
        "- Stage, MSI status and tumour sidedness are incompletely recorded;",
        "  multivariable models are complete-case.",
        "- A single pooled 'KRAS mutant' group mixes variants with different",
        "  biology. Subgroup estimates are reported but are underpowered.",
        "",
        "## Per-cohort notes", "",
    ]
    for r in results:
        lines.append(f"### {r.study_label} (`{r.study_id}`)")
        lines.append("")
        if r.notes:
            lines += [f"- {n}" for n in r.notes]
        else:
            lines.append("- No availability problems recorded.")
        if r.cox is not None:
            violated = [n for n, (_, p) in r.cox.ph_test.items()
                        if np.isfinite(p) and p < 0.05]
            if violated:
                lines.append(
                    "- Proportional-hazards assumption questionable for: "
                    + ", ".join(violated)
                    + ". The pooled hazard ratio for these covariates is a poor summary."
                )
        lines.append("")
    path = resolve(cfg, "tables").parent / "LIMITATIONS.md"
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def cmd_analyse(args, cfg) -> int:
    synthetic = bool(args.demo)
    manifest = RunManifest(cfg)
    tables = resolve(cfg, "tables")
    figures = resolve(cfg, "figures")
    processed = resolve(cfg, "processed")
    banner = SYNTHETIC_BANNER if synthetic else ""

    if synthetic:
        print(f"\n*** {SYNTHETIC_BANNER} ***\n")
        cohorts = [{"study_id": SYNTHETIC_STUDY_ID,
                    "label": "Synthetic CRC cohort (SIMULATED)", "assay": "simulated"}]
        clients = {SYNTHETIC_STUDY_ID: FixtureClient(
            n_samples=args.n, seed=cfg["analysis"]["random_seed"])}
    else:
        cohorts = cfg["cohorts"]
        client = _client(cfg, offline=args.offline)
        clients = {c["study_id"]: client for c in cohorts}

    results = []
    freq_rows, surv_rows, meta_input = [], [], []

    for entry in cohorts:
        sid, label = entry["study_id"], entry.get("label", entry["study_id"])
        try:
            res = analyse_cohort(clients[sid], sid, label, cfg, manifest)
        except Exception as exc:
            print(f"[FAIL] {sid}: {exc}", file=sys.stderr)
            manifest.record("cohort_failed", study_id=sid, error=str(exc))
            continue
        results.append(res)
        manifest.record("cohort_analysed", study_id=sid,
                        n_profiled=res.frequency["n_profiled"],
                        n_altered=res.frequency["n_altered"],
                        notes=res.notes)

        freq_rows.append({**res.frequency, "study_id": sid, "study_label": label,
                          "assay": entry.get("assay", "unknown")})
        res.variants.to_csv(tables / f"kras_variants_{sid}.csv", index=False)
        res.comutation.to_csv(tables / f"comutation_{sid}.csv", index=False)
        # Per-sample frame stays out of the repository.
        res.frame.to_csv(processed / f"cohort_frame_{sid}.csv", index=False)
        pd.DataFrame(res.attribute_report).to_csv(
            tables / f"attribute_availability_{sid}.csv", index=False)

        if res.cox is not None:
            cox_df = res.cox.to_frame()
            cox_df.insert(0, "study_id", sid)
            cox_df.to_csv(tables / f"cox_{sid}.csv", index=False)
            kras_rows = cox_df[cox_df["covariate"].str.startswith("kras_group=")]
            if not kras_rows.empty:
                row = kras_rows.iloc[0]
                meta_input.append({"study_id": sid, "study_label": label,
                                   "log_hr": float(np.log(row["hazard_ratio"])),
                                   "se": float(row["se"])})
                surv_rows.append({
                    "study_id": sid, "study_label": label,
                    "n": res.cox.n, "n_events": res.cox.n_events,
                    "hazard_ratio": float(row["hazard_ratio"]),
                    "hr_ci_lower": float(row["hr_ci_lower"]),
                    "hr_ci_upper": float(row["hr_ci_upper"]),
                    "p_value": float(row["p_value"]),
                    "logrank_p": res.logrank.p_value if res.logrank else np.nan,
                    "concordance": res.cox.concordance,
                    "adjusted_for": "; ".join(
                        n for n in res.cox.names if not n.startswith("kras_group=")),
                })
        if not res.subgroups.empty:
            sg = res.subgroups.copy()
            sg.insert(0, "study_id", sid)
            sg.to_csv(tables / f"kras_subgroups_{sid}.csv", index=False)

        # ---- per-cohort figures ----------------------------------------
        if not res.variants.empty:
            plotting.save(plotting.plot_variant_spectrum(res.variants, note=banner),
                          figures, f"fig2_variant_spectrum_{sid}", cfg["output"]["format"],
                          cfg["output"]["dpi"])
        if not res.comutation.empty:
            plotting.save(plotting.plot_comutation(res.comutation, note=banner),
                          figures, f"fig3_comutation_{sid}", cfg["output"]["format"],
                          cfg["output"]["dpi"])
        if res.km:
            plotting.save(
                plotting.plot_km(res.km, res.logrank, note=banner,
                                 title=f"Overall survival by KRAS status - {label}",
                                 max_months=cfg["analysis"]["survival"].get(
                                     "max_followup_months")),
                figures, f"fig4_km_os_{sid}", cfg["output"]["format"], cfg["output"]["dpi"])
        if res.cox is not None:
            plotting.save(
                plotting.plot_forest(res.cox.to_frame(), "covariate",
                                     title=f"Adjusted hazard ratios - {label}",
                                     annotate_col="p_value", ph_col="ph_p_value",
                                     note=banner),
                figures, f"fig5_cox_forest_{sid}", cfg["output"]["format"],
                cfg["output"]["dpi"])
        if not res.subgroups.empty and res.subgroups["hazard_ratio"].notna().any():
            plotting.save(
                plotting.plot_forest(res.subgroups, "subgroup",
                                     title=f"KRAS subgroups vs wild-type - {label}",
                                     annotate_col="logrank_p", note=banner),
                figures, f"fig6_subgroups_{sid}", cfg["output"]["format"],
                cfg["output"]["dpi"])

    if not results:
        print("No cohort produced results.", file=sys.stderr)
        return 1

    freq = pd.DataFrame(freq_rows)
    freq.to_csv(tables / "kras_frequency.csv", index=False)
    plotting.save(plotting.plot_frequency(freq_rows, note=banner), figures,
                  "fig1_kras_frequency", cfg["output"]["format"], cfg["output"]["dpi"])

    if surv_rows:
        surv = pd.DataFrame(surv_rows)
        surv.to_csv(tables / "survival_summary.csv", index=False)
        pooled = meta_analyse(meta_input)
        (tables / "meta_analysis.json").write_text(json.dumps(pooled, indent=2), encoding="utf-8")
        plotting.save(plotting.plot_meta(surv, pooled, note=banner), figures,
                      "fig7_meta_forest", cfg["output"]["format"], cfg["output"]["dpi"])

    if synthetic:
        _report_ground_truth(cfg, results, clients[SYNTHETIC_STUDY_ID])

    lim = _write_limitations(cfg, results, synthetic)
    mpath = manifest.write()

    print("\n--- summary ---")
    print(freq[["study_label", "n_profiled", "n_altered", "frequency_pct",
                "ci_lower_pct", "ci_upper_pct"]].to_string(index=False))
    if surv_rows:
        print()
        print(pd.DataFrame(surv_rows)[
            ["study_label", "n", "n_events", "hazard_ratio",
             "hr_ci_lower", "hr_ci_upper", "p_value"]].to_string(index=False))
    print(f"\ntables   -> {tables}")
    print(f"figures  -> {figures}")
    print(f"notes    -> {lim}")
    print(f"manifest -> {mpath}")
    if synthetic:
        print(f"\n*** {SYNTHETIC_BANNER} ***")
    return 0


def _report_ground_truth(cfg, results, fixture) -> None:
    """Compare estimates against the simulation's known answer.

    Only possible with synthetic data, and the most instructive output the
    repository produces: it shows directly how far a cohort of a few hundred
    patients can land from a true effect, in either direction.
    """
    res = results[0]
    truth = fixture.truth
    rows = []
    if res.cox is not None:
        est = res.cox.to_frame().set_index("covariate")
        for name, true_hr in truth["true_hazard_ratios"].items():
            if name not in est.index:
                continue
            row = est.loc[name]
            rows.append({
                "covariate": name,
                "true_hr": true_hr,
                "estimated_hr": round(float(row["hazard_ratio"]), 3),
                "ci_lower": round(float(row["hr_ci_lower"]), 3),
                "ci_upper": round(float(row["hr_ci_upper"]), 3),
                "ci_covers_truth": bool(row["hr_ci_lower"] <= true_hr <= row["hr_ci_upper"]),
            })
    payload = {
        "warning": SYNTHETIC_BANNER,
        "true_kras_frequency_pct": truth["kras_frequency_pct"],
        "estimated_kras_frequency_pct": res.frequency["frequency_pct"],
        "covariates_with_no_true_effect": truth["no_true_effect"],
        "hazard_ratios": rows,
    }
    out = resolve(cfg, "tables") / "synthetic_ground_truth.json"
    out.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print("\n--- simulation ground truth vs estimate ---")
    if rows:
        print(pd.DataFrame(rows).to_string(index=False))
        covered = sum(r["ci_covers_truth"] for r in rows)
        print(f"\n{covered}/{len(rows)} confidence intervals cover the true value.")
        print(
            "A single cohort of this size can land well away from a known truth in "
            "either direction.\nThat is sampling variation, not a finding -- the same "
            "caution applies to the real cohorts."
        )
    print(f"written: {out}")


def cmd_poster(args, cfg) -> int:
    """Build the graphical abstract from the current result tables."""
    return poster.build(Path(cfg["_root"]))


def cmd_all(args, cfg) -> int:
    if not args.demo:
        rc = cmd_fetch(args, cfg)
        if rc:
            return rc
    return cmd_analyse(args, cfg)


# ---------------------------------------------------------------------------
def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="krascrc",
        description="KRAS alterations and survival in colorectal cancer: "
                    "a reproducible cBioPortal analysis.",
    )
    parser.add_argument("--config", default=None, help="path to cohorts.yaml")
    parser.add_argument("--verbose", "-v", action="store_true")
    sub = parser.add_subparsers(dest="command", required=True)

    def add(name, fn, help_):
        p = sub.add_parser(name, help=help_)
        p.add_argument("--offline", action="store_true",
                       help="serve cached payloads only; never touch the network")
        p.add_argument("--demo", action="store_true",
                       help="run on a synthetic cohort instead of real data")
        p.add_argument("--n", type=int, default=420,
                       help="synthetic cohort size (with --demo)")
        p.set_defaults(func=fn)
        return p

    add("validate", cmd_validate, "check study IDs and clinical fields")
    add("fetch", cmd_fetch, "download and cache API payloads")
    add("analyse", cmd_analyse, "run the analysis and write results")
    add("all", cmd_all, "fetch then analyse")
    add("poster", cmd_poster, "build the one-page graphical abstract")
    demo = add("demo", cmd_analyse, "run the whole pipeline on simulated data")
    demo.set_defaults(demo=True)

    args = parser.parse_args(argv)
    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )
    cfg = load_config(args.config)
    return args.func(args, cfg)


if __name__ == "__main__":
    raise SystemExit(main())
