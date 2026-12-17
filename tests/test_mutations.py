"""Variant parsing, denominators and the co-mutation screen."""

import numpy as np
import pandas as pd
import pytest

from krascrc.mutations import (
    annotate_mutations,
    build_alteration_matrix,
    comutation_table,
    kras_variant_summary,
    parse_protein_change,
)
from krascrc.stats_utils import benjamini_hochberg, clopper_pearson, wilson


class TestProteinChangeParsing:
    @pytest.mark.parametrize(
        "raw,ref,codon,alt",
        [
            ("G12D", "G", 12, "D"),
            ("p.G12D", "G", 12, "D"),
            ("p.A146T", "A", 146, "T"),
            ("Q61H", "Q", 61, "H"),
            ("G12C", "G", 12, "C"),
        ],
    )
    def test_parses_standard_forms(self, raw, ref, codon, alt):
        p = parse_protein_change(raw)
        assert (p.ref_aa, p.codon, p.alt_aa) == (ref, codon, alt)

    def test_preserves_unparseable_rather_than_dropping(self):
        p = parse_protein_change("weird_annotation")
        assert p.codon is None
        assert p.short == "weird_annotation"

    def test_handles_missing(self):
        assert parse_protein_change(None).codon is None
        assert parse_protein_change(float("nan")).codon is None


@pytest.fixture
def mutation_frame():
    return pd.DataFrame([
        {"sampleId": "S1", "hugoGeneSymbol": "KRAS", "proteinChange": "G12D",
         "mutationType": "Missense_Mutation"},
        {"sampleId": "S2", "hugoGeneSymbol": "KRAS", "proteinChange": "G12C",
         "mutationType": "Missense_Mutation"},
        {"sampleId": "S3", "hugoGeneSymbol": "KRAS", "proteinChange": "G12=",
         "mutationType": "Silent"},
        {"sampleId": "S4", "hugoGeneSymbol": "BRAF", "proteinChange": "V600E",
         "mutationType": "Missense_Mutation"},
        {"sampleId": "S1", "hugoGeneSymbol": "TP53", "proteinChange": "R175H",
         "mutationType": "Missense_Mutation"},
    ])


class TestAnnotation:
    def test_flags_silent_as_not_protein_altering(self, mutation_frame):
        out = annotate_mutations(mutation_frame)
        assert not out.loc[out["sampleId"] == "S3", "is_protein_altering"].iloc[0]

    def test_hotspot_only_for_kras_coding_changes(self, mutation_frame):
        out = annotate_mutations(mutation_frame)
        assert out.loc[out["proteinChange"] == "G12D", "is_hotspot"].iloc[0]
        # Codon 600 of BRAF is a hotspot biologically, but not a KRAS hotspot.
        assert not out.loc[out["hugoGeneSymbol"] == "BRAF", "is_hotspot"].iloc[0]

    def test_targetable_annotation(self, mutation_frame):
        out = annotate_mutations(mutation_frame)
        assert "sotorasib" in out.loc[out["proteinChange"] == "G12C", "targetable"].iloc[0]
        assert pd.isna(out.loc[out["hugoGeneSymbol"] == "BRAF", "targetable"].iloc[0])


class TestAlterationMatrix:
    def test_every_profiled_sample_is_a_row(self, mutation_frame):
        """Samples with no mutation must stay in the denominator."""
        samples = [f"S{i}" for i in range(1, 9)]
        mat = build_alteration_matrix(
            annotate_mutations(mutation_frame), samples, ["KRAS", "BRAF", "TP53"]
        )
        assert len(mat) == 8
        assert mat["KRAS"].sum() == 2          # S3 is silent, so excluded
        assert mat.loc["S5":"S8", "KRAS"].sum() == 0

    def test_silent_included_when_requested(self, mutation_frame):
        samples = [f"S{i}" for i in range(1, 9)]
        mat = build_alteration_matrix(
            annotate_mutations(mutation_frame), samples, ["KRAS"],
            protein_altering_only=False,
        )
        assert mat["KRAS"].sum() == 3

    def test_empty_mutation_table(self):
        mat = build_alteration_matrix(pd.DataFrame(), ["A", "B"], ["KRAS"])
        assert mat.shape == (2, 1) and mat["KRAS"].sum() == 0


class TestVariantSummary:
    def test_two_denominators_are_distinct(self, mutation_frame):
        out = kras_variant_summary(annotate_mutations(mutation_frame), n_profiled=100)
        g12d = out[out["variant"] == "G12D"].iloc[0]
        assert g12d["pct_of_mutant"] == pytest.approx(50.0)    # 1 of 2 KRAS-mutant
        assert g12d["pct_of_profiled"] == pytest.approx(1.0)   # 1 of 100 profiled

    def test_silent_excluded_from_spectrum(self, mutation_frame):
        out = kras_variant_summary(annotate_mutations(mutation_frame), n_profiled=100)
        assert "G12=" not in set(out["variant"])


class TestComutation:
    def test_detects_perfect_mutual_exclusivity(self):
        mat = pd.DataFrame({
            "KRAS": [1] * 30 + [0] * 30,
            "BRAF": [0] * 30 + [1] * 30,
            "TP53": [1] * 20 + [0] * 10 + [1] * 20 + [0] * 10,
        })
        out = comutation_table(mat).set_index("gene")
        assert out.loc["BRAF", "odds_ratio"] == 0.0
        assert out.loc["BRAF", "q_value"] < 0.05
        assert out.loc["BRAF", "pattern"] == "mutual exclusivity"
        assert out.loc["TP53", "pattern"] == "no evidence"

    def test_requires_primary_gene(self):
        with pytest.raises(KeyError):
            comutation_table(pd.DataFrame({"BRAF": [0, 1]}))


class TestStatsUtils:
    def test_clopper_pearson_boundaries(self):
        assert clopper_pearson(0, 10)[0] == 0.0
        assert clopper_pearson(0, 10)[1] == pytest.approx(0.3085, abs=1e-3)
        assert clopper_pearson(10, 10)[0] == pytest.approx(0.6915, abs=1e-3)
        assert clopper_pearson(10, 10)[1] == 1.0

    def test_exact_interval_contains_point_estimate(self):
        for k, n in [(4, 180), (33, 100), (1, 7)]:
            lo, hi = clopper_pearson(k, n)
            assert lo <= k / n <= hi

    def test_wilson_stays_in_unit_interval(self):
        lo, hi = wilson(1, 200)
        assert 0.0 <= lo <= hi <= 1.0

    def test_bh_known_case(self):
        q = benjamini_hochberg([0.01, 0.02, 0.03, 0.04, 0.05])
        assert np.allclose(q, 0.05)

    def test_bh_is_monotone_and_bounded(self):
        p = np.array([0.001, 0.2, 0.7, 0.04, 0.9])
        q = benjamini_hochberg(p)
        assert np.all(q >= p - 1e-12)
        assert np.all(q <= 1.0)

    def test_bh_handles_nan(self):
        q = benjamini_hochberg([0.01, np.nan, 0.5])
        assert np.isnan(q[1]) and np.isfinite(q[0])


class TestSampleIdFetch:
    """Guard the empty-cohort bug.

    cBioPortal's /studies/{id}/sample-lists does not populate `sampleIds` at
    any projection level. Reading them from there returns an empty list, so
    every cohort silently has zero samples and the run dies with
    "returned no sample IDs". The client must fall back to the dedicated
    /sample-lists/{id}/sample-ids endpoint.
    """

    def _client(self, embed_ids):
        from krascrc.api import CBioPortalClient

        client = CBioPortalClient(cache_dir="/tmp/_krascrc_test_cache", offline=False)
        calls = []

        def fake_request(method, path, params=None, body=None, use_cache=True):
            calls.append(path)
            if path.endswith("/sample-lists"):
                entry = {"sampleListId": "s_sequenced", "studyId": "s", "sampleCount": 0}
                if embed_ids:
                    entry["sampleIds"] = ["A", "B", "C"]
                return [entry]
            if path == "/sample-lists/s_sequenced/sample-ids":
                return ["A", "B", "C"]
            raise AssertionError(f"unexpected path {path}")

        client._request = fake_request
        return client, calls

    def test_falls_back_to_dedicated_endpoint(self):
        client, calls = self._client(embed_ids=False)
        assert client.sample_ids("s", "s_sequenced") == ["A", "B", "C"]
        assert "/sample-lists/s_sequenced/sample-ids" in calls

    def test_uses_embedded_ids_when_present(self):
        client, calls = self._client(embed_ids=True)
        assert client.sample_ids("s", "s_sequenced") == ["A", "B", "C"]
        assert "/sample-lists/s_sequenced/sample-ids" not in calls

    def test_count_falls_back_to_len_when_unreported(self):
        client, _ = self._client(embed_ids=False)
        assert client.sample_count("s", "s_sequenced") == 3


class TestRecordNormalisation:
    """Guard the nested-gene bug.

    cBioPortal nests the gene symbol: a Mutation has `entrezGeneId` at the top
    level but `hugoGeneSymbol` inside a `gene` object. Reading it from the top
    level raises KeyError on every record and kills the whole run.
    """

    def test_lifts_symbol_out_of_gene_object(self):
        from krascrc.mutations import normalise_mutation_records

        records = [{
            "sampleId": "S1", "entrezGeneId": 3845,
            "gene": {"entrezGeneId": 3845, "hugoGeneSymbol": "KRAS"},
            "proteinChange": "G12D", "mutationType": "Missense_Mutation",
        }]
        out, dropped = normalise_mutation_records(records)
        assert dropped == 0
        assert out[0]["hugoGeneSymbol"] == "KRAS"
        assert "gene" not in out[0]

    def test_recovers_symbol_from_entrez_when_gene_absent(self):
        from krascrc.mutations import normalise_mutation_records

        records = [{"sampleId": "S1", "entrezGeneId": 673, "proteinChange": "V600E"}]
        out, dropped = normalise_mutation_records(records, {673: "BRAF"})
        assert dropped == 0 and out[0]["hugoGeneSymbol"] == "BRAF"

    def test_counts_unresolvable_records_instead_of_crashing(self):
        from krascrc.mutations import normalise_mutation_records

        out, dropped = normalise_mutation_records(
            [{"sampleId": "S1", "entrezGeneId": 999999}], {673: "BRAF"}
        )
        assert out == [] and dropped == 1

    def test_existing_top_level_symbol_is_kept(self):
        from krascrc.mutations import normalise_mutation_records

        out, _ = normalise_mutation_records([{"sampleId": "S1", "hugoGeneSymbol": "TP53"}])
        assert out[0]["hugoGeneSymbol"] == "TP53"

    def test_fixture_emits_the_portal_shape(self):
        """The fixture must mirror the real payload, or it tests nothing."""
        from krascrc.fixtures import FixtureClient

        rec = FixtureClient(n_samples=40, seed=1).mutations("p", "s", [3845])[0]
        assert "hugoGeneSymbol" not in rec
        assert rec["gene"]["hugoGeneSymbol"] == "KRAS"
