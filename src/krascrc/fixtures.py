"""Synthetic cohort generator for offline runs, CI and teaching.

Why this exists
---------------
Three reasons, in order of importance:

1. **The pipeline must be runnable by a reader who has no network**, and by
   CI, which should never depend on a public research server being up.
2. **Correctness of the plumbing can be tested against known truth.** With a
   real cohort you cannot check that the frequency calculation is right,
   because you do not know the answer. Here the generator knows exactly how
   many KRAS-mutant samples it created.
3. It lets someone learn the workflow before committing to a download.

What it is not
--------------
This is simulated data. It is drawn to resemble published colorectal
marginals (KRAS ~40%, G12D the commonest variant, BRAF largely exclusive of
KRAS, MSI-H enriched on the right side) so that figures look plausible, but
**no number produced from it is a research finding**. Every artefact
generated in this mode is stamped ``SYNTHETIC``, and the CLI refuses to write
a report from it without that banner.

``FixtureClient`` deliberately mimics :class:`krascrc.api.CBioPortalClient`
method for method, returning payloads in cBioPortal's own JSON shape. The
analysis code therefore exercises the identical parsing path offline and
online -- a fixture that bypassed the parser would test nothing.
"""

from __future__ import annotations

import numpy as np

__all__ = ["SYNTHETIC_STUDY_ID", "FixtureClient"]

SYNTHETIC_STUDY_ID = "synthetic_crc_demo"

# Spectrum of KRAS protein changes, weighted to published CRC series
# (codon 12 ~72-75% of mutants; G12D commonest; G12C a few per cent).
_KRAS_SPECTRUM = {
    "G12D": 0.33, "G12V": 0.22, "G13D": 0.18, "G12C": 0.07,
    "G12A": 0.05, "G12S": 0.04, "G12R": 0.02, "Q61H": 0.02,
    "A146T": 0.04, "K117N": 0.01, "G13C": 0.01, "Q61L": 0.01,
}

_SITES = {
    "Right colon": ["Cecum", "Ascending Colon", "Hepatic Flexure", "Transverse Colon"],
    "Left colon": ["Splenic Flexure", "Descending Colon", "Sigmoid Colon"],
    "Rectum": ["Rectum", "Rectosigmoid Junction"],
}


class FixtureClient:
    """Drop-in stand-in for the live API client, backed by simulated data."""

    def __init__(self, n_samples: int = 420, seed: int = 20261216):
        self.rng = np.random.default_rng(seed)
        self.n = n_samples
        self.digests: dict[str, str] = {}
        self.offline = True
        self.truth: dict[str, float] = {}
        self._build()

    # ------------------------------------------------------------------
    def _build(self) -> None:
        rng = self.rng
        n = self.n
        self._sample_ids = [f"SYN-{i:04d}-01" for i in range(n)]
        self.patient_ids = [f"SYN-{i:04d}" for i in range(n)]

        # --- tumour side, then MSI conditioned on side -------------------
        side = rng.choice(
            ["Right colon", "Left colon", "Rectum"], size=n, p=[0.38, 0.34, 0.28]
        )
        p_msi = np.where(side == "Right colon", 0.26, 0.06)
        msi_h = rng.random(n) < p_msi

        # --- KRAS, conditioned on side (higher on the right) -------------
        p_kras = np.where(side == "Right colon", 0.45, 0.37)
        kras = rng.random(n) < p_kras

        # --- BRAF: largely exclusive of KRAS, enriched in MSI-H right ----
        p_braf = np.where(msi_h, 0.30, 0.055)
        p_braf = np.where(side == "Right colon", p_braf * 1.6, p_braf * 0.5)
        braf = (rng.random(n) < np.clip(p_braf, 0, 1)) & ~kras

        nras = (rng.random(n) < 0.045) & ~kras & ~braf
        tp53 = rng.random(n) < np.where(kras, 0.62, 0.70)
        apc = rng.random(n) < np.where(msi_h, 0.55, 0.80)
        pik3ca = rng.random(n) < np.where(kras, 0.26, 0.14)
        smad4 = rng.random(n) < 0.13
        fbxw7 = rng.random(n) < np.where(msi_h, 0.22, 0.08)
        erbb2 = rng.random(n) < 0.03

        stage = rng.choice(["I", "II", "III", "IV"], size=n, p=[0.14, 0.31, 0.33, 0.22])
        age = np.clip(rng.normal(66, 12, n), 26, 94).round(0)
        sex = rng.choice(["Male", "Female"], size=n, p=[0.54, 0.46])

        # --- survival: stage dominates; KRAS effect deliberately modest --
        log_h = (
            np.select(
                [stage == "I", stage == "II", stage == "III", stage == "IV"],
                [np.log(0.35), np.log(0.6), 0.0, np.log(2.4)],
            )
            + 0.016 * (age - 66)
            + np.log(1.18) * kras          # true HR 1.18: small, like the literature
            + np.log(1.85) * braf
            + np.log(0.72) * msi_h
        )
        baseline_rate = 0.011
        t_event = rng.exponential(1.0 / (baseline_rate * np.exp(log_h)))
        t_cens = rng.uniform(6, 150, n)
        os_months = np.minimum(t_event, t_cens).round(1)
        os_event = (t_event <= t_cens).astype(int)

        # Ground truth of the generating process. Printed next to the
        # estimates so a reader can see how far a single cohort of this size
        # lands from a known answer -- the point of having a fixture at all.
        self.truth = {
            "n_samples": n,
            "n_kras_mutant": int(kras.sum()),
            "kras_frequency_pct": round(100 * float(kras.mean()), 2),
            "true_hazard_ratios": {
                "kras_group=KRAS mutant (vs KRAS wild-type)": 1.18,
                "braf_group=BRAF mutant (vs BRAF wild-type)": 1.85,
                "msi_group=MSI-H (vs MSS)": 0.72,
                "stage_group=II (vs I)": round(0.6 / 0.35, 3),
                "stage_group=III (vs I)": round(1.0 / 0.35, 3),
                "stage_group=IV (vs I)": round(2.4 / 0.35, 3),
                "age": round(float(np.exp(0.016)), 4),
            },
            "no_true_effect": ["sex", "sidedness"],
        }

        self._side, self._msi_h, self._stage = side, msi_h, stage
        self._age, self._sex = age, sex
        self._os_months, self._os_event = os_months, os_event
        self._genes = {
            "KRAS": kras, "NRAS": nras, "BRAF": braf, "PIK3CA": pik3ca,
            "TP53": tp53, "APC": apc, "SMAD4": smad4, "FBXW7": fbxw7,
            "ERBB2": erbb2,
        }
        self._mutations = self._make_mutations()

    def _make_mutations(self) -> list[dict]:
        rng = self.rng
        variants = list(_KRAS_SPECTRUM)
        weights = np.array(list(_KRAS_SPECTRUM.values()))
        weights = weights / weights.sum()

        partner_variants = {
            "BRAF": ["V600E"] * 8 + ["D594G", "G469A"],
            "NRAS": ["Q61K", "Q61R", "G12D", "G13D"],
            "PIK3CA": ["E545K", "H1047R", "E542K"],
            "TP53": ["R175H", "R248Q", "R273H", "R282W", "Y220C"],
            "APC": ["R1450*", "R876*", "Q1338*", "E1309fs*4"],
            "SMAD4": ["D351H", "R361H", "Q311*"],
            "FBXW7": ["R505C", "R479Q", "R465H"],
            "ERBB2": ["S310F", "V842I"],
        }
        entrez = {
            "KRAS": 3845, "NRAS": 4893, "BRAF": 673, "PIK3CA": 5290,
            "TP53": 7157, "APC": 324, "SMAD4": 4089, "FBXW7": 55294, "ERBB2": 2064,
        }

        out: list[dict] = []
        for idx, (sid, pid) in enumerate(zip(self._sample_ids, self.patient_ids)):
            for gene, flags in self._genes.items():
                if not flags[idx]:
                    continue
                if gene == "KRAS":
                    change = str(rng.choice(variants, p=weights))
                    mtype = "Missense_Mutation"
                else:
                    change = str(rng.choice(partner_variants[gene]))
                    mtype = (
                        "Nonsense_Mutation" if change.endswith("*")
                        else "Frame_Shift_Del" if "fs" in change
                        else "Missense_Mutation"
                    )
                out.append(
                    {
                        "sampleId": sid,
                        "patientId": pid,
                        "studyId": SYNTHETIC_STUDY_ID,
                        "molecularProfileId": f"{SYNTHETIC_STUDY_ID}_mutations",
                        # The portal nests the symbol inside `gene`; the
                        # fixture must do the same or it tests a shape that
                        # does not exist.
                        "entrezGeneId": entrez[gene],
                        "gene": {
                            "entrezGeneId": entrez[gene],
                            "hugoGeneSymbol": gene,
                            "type": "protein-coding",
                        },
                        "proteinChange": change,
                        "mutationType": mtype,
                        "variantType": "SNP",
                        "mutationStatus": "Somatic",
                    }
                )

            # A handful of silent KRAS calls: the pipeline must exclude these
            # from the driver definition, and the fixture must contain some so
            # that exclusion is actually exercised.
            if rng.random() < 0.03:
                out.append(
                    {
                        "sampleId": sid, "patientId": pid, "studyId": SYNTHETIC_STUDY_ID,
                        "molecularProfileId": f"{SYNTHETIC_STUDY_ID}_mutations",
                        "entrezGeneId": 3845,
                        "gene": {"entrezGeneId": 3845, "hugoGeneSymbol": "KRAS",
                                 "type": "protein-coding"},
                        "proteinChange": "G12=", "mutationType": "Silent",
                        "variantType": "SNP", "mutationStatus": "Somatic",
                    }
                )
        return out

    # ------------------------------------------------------------------
    # CBioPortalClient-compatible surface
    # ------------------------------------------------------------------
    def studies(self):
        return [self.study(SYNTHETIC_STUDY_ID)]

    def study(self, study_id: str):
        return {
            "studyId": SYNTHETIC_STUDY_ID,
            "name": "Synthetic colorectal cohort (SIMULATED DATA - not a real study)",
            "description": "Generated by krascrc.fixtures for offline testing.",
            "allSampleCount": self.n,
            "sequencedSampleCount": self.n,
            "citation": "Simulated; no publication.",
            "pmid": None,
        }

    def molecular_profiles(self, study_id: str):
        return [
            {
                "molecularProfileId": f"{SYNTHETIC_STUDY_ID}_mutations",
                "molecularAlterationType": "MUTATION_EXTENDED",
                "name": "Simulated mutations",
                "studyId": SYNTHETIC_STUDY_ID,
            }
        ]

    def mutation_profile_id(self, study_id: str):
        return f"{SYNTHETIC_STUDY_ID}_mutations"

    def sample_lists(self, study_id: str):
        return [
            {
                "sampleListId": f"{SYNTHETIC_STUDY_ID}_sequenced",
                "name": "Samples with mutation data",
                "sampleCount": self.n,
                "sampleIds": list(self._sample_ids),
                "studyId": SYNTHETIC_STUDY_ID,
            }
        ]

    def sequenced_sample_list_id(self, study_id: str):
        return f"{SYNTHETIC_STUDY_ID}_sequenced"

    def sample_list(self, study_id: str, sample_list_id: str):
        return self.sample_lists(study_id)[0]

    def sample_ids(self, study_id: str, sample_list_id: str):
        return list(self._sample_ids)

    def sample_count(self, study_id: str, sample_list_id: str) -> int:
        return len(self._sample_ids)

    def genes(self, symbols):
        table = {
            "KRAS": 3845, "NRAS": 4893, "BRAF": 673, "PIK3CA": 5290,
            "TP53": 7157, "APC": 324, "SMAD4": 4089, "FBXW7": 55294, "ERBB2": 2064,
        }
        return {s: table[s] for s in symbols if s in table}

    def mutations(self, molecular_profile_id, sample_list_id, entrez_gene_ids):
        wanted = set(entrez_gene_ids)
        return [m for m in self._mutations if m["entrezGeneId"] in wanted]

    # NB: records are returned in the portal's nested shape on purpose, so
    # that krascrc.mutations.normalise_mutation_records is exercised offline.

    def clinical_attributes(self, study_id: str):
        ids = [
            "OS_MONTHS", "OS_STATUS", "AGE", "SEX",
            "AJCC_PATHOLOGIC_TUMOR_STAGE", "PRIMARY_SITE", "MSI_STATUS",
        ]
        patient_level = {"OS_MONTHS", "OS_STATUS", "AGE", "SEX"}
        return [
            {
                "clinicalAttributeId": i,
                "studyId": SYNTHETIC_STUDY_ID,
                "patientAttribute": i in patient_level,
            }
            for i in ids
        ]

    def clinical_data(self, study_id: str, data_type: str = "PATIENT"):
        rows = []
        if data_type == "PATIENT":
            for i, pid in enumerate(self.patient_ids):
                rows += [
                    {"patientId": pid, "clinicalAttributeId": "OS_MONTHS",
                     "value": str(self._os_months[i])},
                    {"patientId": pid, "clinicalAttributeId": "OS_STATUS",
                     "value": "1:DECEASED" if self._os_event[i] else "0:LIVING"},
                    {"patientId": pid, "clinicalAttributeId": "AGE",
                     "value": str(int(self._age[i]))},
                    {"patientId": pid, "clinicalAttributeId": "SEX",
                     "value": self._sex[i]},
                ]
        else:
            for i, sid in enumerate(self._sample_ids):
                detailed = str(self.rng.choice(_SITES[self._side[i]]))
                rows += [
                    {"sampleId": sid, "patientId": self.patient_ids[i],
                     "clinicalAttributeId": "AJCC_PATHOLOGIC_TUMOR_STAGE",
                     "value": f"Stage {self._stage[i]}"},
                    {"sampleId": sid, "patientId": self.patient_ids[i],
                     "clinicalAttributeId": "PRIMARY_SITE", "value": detailed},
                    {"sampleId": sid, "patientId": self.patient_ids[i],
                     "clinicalAttributeId": "MSI_STATUS",
                     "value": "MSI-H" if self._msi_h[i] else "MSS"},
                ]
        for r in rows:
            r["studyId"] = SYNTHETIC_STUDY_ID
        return rows
