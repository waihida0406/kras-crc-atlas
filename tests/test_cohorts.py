"""Clinical vocabulary harmonisation - where silent data errors hide."""

import numpy as np
import pandas as pd
import pytest

from krascrc.cohorts import (
    build_cohort_frame,
    harmonise_msi,
    harmonise_os_status,
    harmonise_sex,
    harmonise_sidedness,
    harmonise_stage,
    pivot_clinical,
    resolve_attributes,
)


class TestStage:
    @pytest.mark.parametrize("raw,expected", [
        ("Stage IIA", "II"), ("STAGE IV", "IV"), ("Stage IIIB", "III"),
        ("stage i", "I"), ("Stage 3", "III"), ("IV", "IV"),
    ])
    def test_collapses_to_major_stage(self, raw, expected):
        assert harmonise_stage(raw) == expected

    @pytest.mark.parametrize("raw", ["[Not Available]", "", "UNKNOWN", None, np.nan])
    def test_missing_markers_become_nan(self, raw):
        assert pd.isna(harmonise_stage(raw))

    def test_iv_not_misread_as_i(self):
        """Prefix matching must try IV before I, or stage IV collapses to I."""
        assert harmonise_stage("Stage IV") == "IV"
        assert harmonise_stage("Stage III") == "III"


class TestOverallSurvivalStatus:
    @pytest.mark.parametrize("raw", ["1:DECEASED", "DECEASED", "Dead", "1"])
    def test_death_codes(self, raw):
        assert harmonise_os_status(raw) == 1.0

    @pytest.mark.parametrize("raw", ["0:LIVING", "LIVING", "Alive", "0"])
    def test_censored_codes(self, raw):
        assert harmonise_os_status(raw) == 0.0

    def test_living_is_not_truthy(self):
        """'0:LIVING' is a non-empty string; treating it as truthy would mark
        every patient as an event and collapse the survival curve."""
        assert harmonise_os_status("0:LIVING") == 0.0

    def test_unknown_is_nan(self):
        assert pd.isna(harmonise_os_status("???"))


class TestMsi:
    def test_label_forms(self):
        row = pd.Series({"MSI_STATUS": "MSI-H"})
        assert harmonise_msi(row, "MSI_STATUS") == "MSI-H"
        assert harmonise_msi(pd.Series({"MSI_STATUS": "MSS"}), "MSI_STATUS") == "MSS"

    def test_msi_low_pooled_with_stable(self):
        assert harmonise_msi(pd.Series({"MSI_TYPE": "MSI-L"}), "MSI_TYPE") == "MSS"

    def test_mantis_score_threshold(self):
        assert harmonise_msi(pd.Series({"MSI_SCORE_MANTIS": "0.55"}), "MSI_SCORE_MANTIS") == "MSI-H"
        assert harmonise_msi(pd.Series({"MSI_SCORE_MANTIS": "0.21"}), "MSI_SCORE_MANTIS") == "MSS"

    def test_absent_attribute(self):
        assert pd.isna(harmonise_msi(pd.Series({"X": "1"}), None))


class TestSidedness:
    @pytest.mark.parametrize("raw,expected", [
        ("Cecum", "Right colon"), ("Ascending Colon", "Right colon"),
        ("Transverse Colon", "Right colon"), ("Sigmoid Colon", "Left colon"),
        ("Descending Colon", "Left colon"), ("Rectum", "Rectum"),
    ])
    def test_maps_sites(self, raw, expected):
        assert harmonise_sidedness(raw) == expected

    def test_rectosigmoid_is_rectum_not_sigmoid(self):
        """'Rectosigmoid Junction' contains 'sigmoid'; rectum must win."""
        assert harmonise_sidedness("Rectosigmoid Junction") == "Rectum"

    def test_bare_colon_too_coarse_to_assign(self):
        assert pd.isna(harmonise_sidedness("Colon"))


class TestSex:
    def test_normalises(self):
        assert harmonise_sex("MALE") == "Male"
        assert harmonise_sex("f") == "Female"
        assert pd.isna(harmonise_sex("Unspecified"))


class TestResolution:
    def test_picks_first_available_candidate(self):
        res = resolve_attributes(
            {"OS_MONTHS", "SEX"},
            {"os_months": ["OVERALL_SURVIVAL_MONTHS", "OS_MONTHS"],
             "sex": ["SEX"], "msi": ["MSI_STATUS"]},
            "study_x",
        )
        assert res.resolved["os_months"] == "OS_MONTHS"
        assert "msi" in res.missing

    def test_reports_rather_than_guesses(self):
        res = resolve_attributes(set(), {"stage": ["AJCC"]}, "s")
        assert res.missing == ["stage"]
        rows = res.to_rows()
        assert rows[0]["status"] == "unavailable"


class TestPivotAndFrame:
    def test_pivot_long_to_wide(self):
        records = [
            {"patientId": "P1", "clinicalAttributeId": "AGE", "value": "60"},
            {"patientId": "P1", "clinicalAttributeId": "SEX", "value": "Male"},
            {"patientId": "P2", "clinicalAttributeId": "AGE", "value": "70"},
        ]
        wide = pivot_clinical(records, "patientId")
        assert set(wide.columns) == {"patientId", "AGE", "SEX"}
        assert len(wide) == 2

    def _frame(self, max_followup=None):
        res = resolve_attributes(
            {"OS_MONTHS", "OS_STATUS"},
            {"os_months": ["OS_MONTHS"], "os_status": ["OS_STATUS"]}, "s",
        )
        patient = pd.DataFrame({
            "patientId": ["P1", "P2", "P3"],
            "OS_MONTHS": ["10", "200", "50"],
            "OS_STATUS": ["1:DECEASED", "1:DECEASED", "0:LIVING"],
        })
        matrix = pd.DataFrame(
            {"KRAS": [1, 0, 1], "BRAF": [0, 1, 0]},
            index=pd.Index(["P1-01", "P2-01", "P3-01"], name="sampleId"),
        )
        return build_cohort_frame(
            sample_ids=["P1-01", "P2-01", "P3-01"],
            patient_clinical=patient, sample_clinical=pd.DataFrame(),
            sample_to_patient={"P1-01": "P1", "P2-01": "P2", "P3-01": "P3"},
            resolution=res, alteration_matrix=matrix,
            study_id="s", study_label="S", max_followup_months=max_followup,
        )

    def test_groups_derived(self):
        df = self._frame()
        assert list(df["kras_group"]) == ["KRAS mutant", "KRAS wild-type", "KRAS mutant"]
        assert list(df["braf_group"]) == [
            "BRAF wild-type", "BRAF mutant", "BRAF wild-type"]

    def test_administrative_censoring(self):
        df = self._frame(max_followup=120).set_index("sampleId")
        # P2 died at 200 months; past the horizon it becomes a censored
        # observation at 120, not a death.
        assert df.loc["P2-01", "os_months"] == 120
        assert df.loc["P2-01", "os_event"] == 0.0
        assert bool(df.loc["P2-01", "administratively_censored"])
        assert df.loc["P1-01", "os_event"] == 1.0

    def test_survival_usable_flag(self):
        assert self._frame()["survival_usable"].all()


class TestConfigPaths:
    """A supplied relative path must resolve against the working directory.

    Resolving it against the repository root instead breaks every caller that
    runs from a subdirectory - a notebook passing '../config/cohorts.yaml'
    produced '<root>/../config/cohorts.yaml' and a FileNotFoundError.
    """

    def test_relative_path_resolves_against_cwd(self, tmp_path, monkeypatch):
        from krascrc.config import load_config

        cfg_dir = tmp_path / "cfg"
        cfg_dir.mkdir()
        (cfg_dir / "x.yaml").write_text("api: {cache_dir: d}\noutput: {figures_dir: f, tables_dir: t}\n")
        work = tmp_path / "work"
        work.mkdir()
        monkeypatch.chdir(work)
        cfg = load_config("../cfg/x.yaml")
        assert cfg["api"]["cache_dir"] == "d"

    def test_default_found_from_subdirectory(self, monkeypatch):
        from krascrc.config import load_config, repo_root

        monkeypatch.chdir(repo_root() / "src")
        assert load_config()["genes"]["primary"] == "KRAS"

    def test_missing_config_is_explicit(self, tmp_path):
        from krascrc.config import load_config

        with pytest.raises(FileNotFoundError):
            load_config(tmp_path / "nope.yaml")
