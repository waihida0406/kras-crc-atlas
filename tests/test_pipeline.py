"""End-to-end checks against a cohort whose true answers are known.

The point of the fixture is that the generator knows how many KRAS-mutant
samples it created. Any discrepancy between that and what the pipeline reports
is a plumbing bug, not sampling noise.
"""

import json
from pathlib import Path

import numpy as np
import pytest

from krascrc.analysis import analyse_cohort, make_design_matrix, meta_analyse
from krascrc.config import load_config
from krascrc.fixtures import SYNTHETIC_STUDY_ID, FixtureClient


@pytest.fixture(scope="module")
def cfg():
    return load_config()


@pytest.fixture(scope="module")
def result(cfg):
    client = FixtureClient(n_samples=600, seed=99)
    res = analyse_cohort(client, SYNTHETIC_STUDY_ID, "Synthetic", cfg)
    return client, res


class TestFrequency:
    def test_matches_generator_exactly(self, result):
        client, res = result
        assert res.frequency["n_altered"] == client.truth["n_kras_mutant"]
        assert res.frequency["n_profiled"] == client.truth["n_samples"]
        assert res.frequency["frequency_pct"] == pytest.approx(
            client.truth["kras_frequency_pct"], abs=0.01
        )

    def test_interval_brackets_estimate(self, result):
        _, res = result
        f = res.frequency
        assert f["ci_lower_pct"] <= f["frequency_pct"] <= f["ci_upper_pct"]

    def test_denominator_is_profiled_not_mutation_rows(self, result):
        _, res = result
        assert res.frequency["n_profiled"] == len(res.frame)


class TestVariants:
    def test_percentages_sum_sensibly(self, result):
        _, res = result
        # One dominant variant per sample, so shares of KRAS-mutant sum to 100.
        assert res.variants["pct_of_mutant"].sum() == pytest.approx(100.0, abs=0.5)

    def test_spectrum_resembles_published_crc(self, result):
        """G12D should lead, and G12C should be a few per cent of mutants."""
        _, res = result
        top = res.variants.iloc[0]
        assert top["variant"] == "G12D"
        g12c = res.variants[res.variants["variant"] == "G12C"].iloc[0]
        assert 2.0 < g12c["pct_of_mutant"] < 15.0

    def test_silent_calls_never_enter_the_spectrum(self, result):
        _, res = result
        assert not res.variants["variant"].str.contains("=").any()


class TestComutation:
    def test_braf_is_mutually_exclusive(self, result):
        _, res = result
        braf = res.comutation.set_index("gene").loc["BRAF"]
        assert braf["odds_ratio"] < 1.0
        assert braf["q_value"] < 0.05

    def test_q_values_present_for_every_partner(self, result):
        _, res = result
        assert res.comutation["q_value"].notna().all()
        assert (res.comutation["q_value"] >= res.comutation["p_value"] - 1e-12).all()


class TestSurvival:
    def test_curves_and_test_produced(self, result):
        _, res = result
        assert set(res.km) == {"KRAS mutant", "KRAS wild-type"}
        assert res.logrank is not None and 0 <= res.logrank.p_value <= 1

    def test_cox_adjusts_for_configured_covariates(self, result, cfg):
        _, res = result
        assert res.cox is not None and res.cox.converged
        assert any(n.startswith("kras_group=") for n in res.cox.names)
        assert any(n.startswith("stage_group=") for n in res.cox.names)
        assert any(n.startswith("braf_group=") for n in res.cox.names)

    def test_stage_effect_recovered(self, result):
        """Stage IV carries a large simulated hazard; it must come through."""
        _, res = result
        frame = res.cox.to_frame().set_index("covariate")
        assert frame.loc["stage_group=IV (vs I)", "hazard_ratio"] > 2.0

    def test_underpowered_subgroups_flagged_not_tested(self, result):
        _, res = result
        small = res.subgroups[~res.subgroups["tested"]]
        assert small["hazard_ratio"].isna().all()
        assert small["note"].str.contains("underpowered").all()


class TestDesignMatrix:
    def test_reference_levels_named_in_columns(self, result):
        _, res = result
        usable = res.frame[res.frame["survival_usable"]]
        _, names, _ = make_design_matrix(usable, ["kras_group", "stage_group"])
        assert "kras_group=KRAS mutant (vs KRAS wild-type)" in names
        # Stage I is the reference, so it gets no column of its own; the other
        # three levels each do, and every one names what it is compared with.
        stages = {n.split("=", 1)[1].split(" ")[0] for n in names
                  if n.startswith("stage_group=")}
        assert stages == {"II", "III", "IV"}
        assert all(n.endswith("(vs I)") for n in names if n.startswith("stage_group="))

    def test_complete_case_rows_reported(self, result):
        _, res = result
        usable = res.frame[res.frame["survival_usable"]]
        X, _, idx = make_design_matrix(usable, ["age", "stage_group"])
        assert X.shape[0] == len(idx) <= len(usable)


class TestMetaAnalysis:
    def test_pools_consistent_estimates(self):
        est = [
            {"study_id": "a", "log_hr": np.log(1.3), "se": 0.1},
            {"study_id": "b", "log_hr": np.log(1.35), "se": 0.12},
            {"study_id": "c", "log_hr": np.log(1.25), "se": 0.15},
        ]
        out = meta_analyse(est)
        assert 1.25 < out["fixed_hr"] < 1.35
        assert out["I2_pct"] < 50          # consistent cohorts, low heterogeneity

    def test_detects_heterogeneity(self):
        est = [
            {"study_id": "a", "log_hr": np.log(0.6), "se": 0.08},
            {"study_id": "b", "log_hr": np.log(2.5), "se": 0.08},
        ]
        out = meta_analyse(est)
        assert out["I2_pct"] > 75
        assert out["Q_p"] < 0.05
        # Random effects must be the wider interval when cohorts disagree.
        fixed_width = out["fixed_ci"][1] / out["fixed_ci"][0]
        random_width = out["random_ci"][1] / out["random_ci"][0]
        assert random_width > fixed_width

    def test_single_cohort_not_pooled(self):
        out = meta_analyse([{"study_id": "a", "log_hr": 0.2, "se": 0.1}])
        assert out["k"] == 1 and "note" in out


class TestCliSmoke:
    def test_demo_run_writes_expected_outputs(self, tmp_path, monkeypatch, cfg):
        from krascrc import cli

        monkeypatch.chdir(tmp_path)
        (tmp_path / "config").mkdir()
        (tmp_path / "src").mkdir()
        import shutil
        shutil.copy(cfg["_config_path"], tmp_path / "config" / "cohorts.yaml")

        rc = cli.main(["demo", "--n", "260"])
        assert rc == 0

        tables = tmp_path / "results" / "tables"
        figures = tmp_path / "results" / "figures"
        assert (tables / "kras_frequency.csv").exists()
        assert (tables / "run_manifest.json").exists()
        assert (tmp_path / "results" / "LIMITATIONS.md").exists()
        assert any(figures.glob("fig1_kras_frequency.*"))
        assert any(figures.glob("fig4_km_os_*.png"))

        truth = json.loads((tables / "synthetic_ground_truth.json").read_text())
        assert "SYNTHETIC" in truth["warning"]
        # Per-sample records must not land in the published results tree.
        assert not list(tables.glob("cohort_frame_*.csv"))


class TestPoster:
    """Guard against the panel-card zorder bug that rendered every panel blank.

    Figure-level patches are listed after axes in ``Figure.get_children``, so an
    opaque card at the same zorder as the axes inside it paints over that
    axes' contents. The failure is silent: the file is written, it just has
    nothing in it.
    """

    def test_panels_are_not_painted_over(self):
        from matplotlib.figure import Figure
        from PIL import Image

        from krascrc.poster import _panel

        fig = Figure(figsize=(4, 3))
        ax = _panel(fig, 0.1, 0.1, 0.8, 0.8, "Title")
        ax.axis("off")
        ax.text(0.05, 0.5, "CONTENT", fontsize=20, color="#000000")

        out = Path("/tmp/_panel_check.png")
        fig.savefig(out, dpi=100, facecolor="#ffffff")
        ink = int((np.array(Image.open(out).convert("L")) < 128).sum())
        assert ink > 200, "panel content is not visible: the card is covering it"
