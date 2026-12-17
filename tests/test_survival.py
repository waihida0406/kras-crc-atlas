"""Validate the survival estimators against published reference values.

The Freireich 6-mercaptopurine trial is the standard worked example for
Kaplan-Meier and the log-rank test, and R's ``survival::coxph`` output for it
is widely published. Checking against it is the difference between code that
runs and code that is right.
"""

import numpy as np
import pytest
from scipy.stats import norm

from krascrc.survival import (
    CoxPH,
    concordance_index,
    kaplan_meier,
    logrank_test,
)

# Remission duration in weeks; 1 = relapse, 0 = censored.
MP_TIME = [6, 6, 6, 7, 10, 13, 16, 22, 23, 6, 9, 10, 11, 17, 19, 20, 25, 32, 32, 34, 35]
MP_EVENT = [1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
PLACEBO_TIME = [1, 1, 2, 2, 3, 4, 4, 5, 5, 8, 8, 8, 8, 11, 11, 12, 12, 15, 17, 22, 23]
PLACEBO_EVENT = [1] * 21


@pytest.fixture
def pooled():
    time = np.array(MP_TIME + PLACEBO_TIME, float)
    event = np.array(MP_EVENT + PLACEBO_EVENT, int)
    group = np.array(["6-MP"] * 21 + ["placebo"] * 21)
    return time, event, group


class TestKaplanMeier:
    def test_medians_match_published(self):
        assert kaplan_meier(MP_TIME, MP_EVENT).median == 23.0
        assert kaplan_meier(PLACEBO_TIME, PLACEBO_EVENT).median == 8.0

    def test_survival_at_ten_weeks(self):
        """Published S(10) for the 6-MP arm is 0.753."""
        assert kaplan_meier(MP_TIME, MP_EVENT).survival_at(10) == pytest.approx(0.7529, abs=1e-3)

    def test_confidence_band_brackets_estimate(self):
        km = kaplan_meier(MP_TIME, MP_EVENT)
        assert np.all(km.lower <= km.survival + 1e-12)
        assert np.all(km.survival <= km.upper + 1e-12)
        assert np.all((km.lower >= 0) & (km.upper <= 1))

    def test_survival_is_non_increasing(self):
        km = kaplan_meier(MP_TIME, MP_EVENT)
        assert np.all(np.diff(km.survival) <= 1e-12)

    def test_no_events_gives_no_median(self):
        km = kaplan_meier([5, 10, 15], [0, 0, 0])
        assert np.isnan(km.median)
        assert km.n_events == 0

    def test_at_risk_counts(self):
        km = kaplan_meier(MP_TIME, MP_EVENT)
        assert km.at_risk_table([0])[0] == 21

    def test_rejects_bad_event_coding(self):
        with pytest.raises(ValueError):
            kaplan_meier([1, 2, 3], [0, 1, 2])


class TestLogRank:
    def test_matches_published_chi_square(self, pooled):
        """Published: chi-square 16.79 on 1 df, p = 4.17e-05."""
        res = logrank_test(*pooled)
        assert res.chi2 == pytest.approx(16.79, abs=0.01)
        assert res.p_value == pytest.approx(4.17e-5, rel=0.02)
        assert res.df == 1

    def test_observed_totals(self, pooled):
        res = logrank_test(*pooled)
        assert list(res.events_per_group) == [9, 21]

    def test_identical_groups_give_no_signal(self):
        rng = np.random.default_rng(0)
        t = rng.exponential(10, 200)
        e = rng.integers(0, 2, 200)
        g = np.array(["a"] * 100 + ["b"] * 100)
        assert logrank_test(t, e, g).p_value > 0.05

    def test_needs_two_groups(self):
        with pytest.raises(ValueError):
            logrank_test([1, 2], [1, 1], ["a", "a"])


class TestCoxPH:
    @pytest.fixture
    def design(self, pooled):
        time, event, group = pooled
        return (group == "placebo").astype(float).reshape(-1, 1), time, event

    def test_efron_matches_r_coxph(self, design):
        """R coxph(ties='efron'): coef 1.5721, se 0.4124, HR 4.817."""
        fit = CoxPH(ties="efron").fit(*design, names=["placebo"])
        assert fit.coef[0] == pytest.approx(1.5721, abs=1e-3)
        assert fit.se[0] == pytest.approx(0.4124, abs=1e-3)
        assert fit.hr[0] == pytest.approx(4.817, abs=1e-2)
        assert fit.converged

    def test_breslow_matches_r_coxph(self, design):
        """R coxph(ties='breslow'): coef 1.5092, se 0.4096, HR 4.523."""
        fit = CoxPH(ties="breslow").fit(*design, names=["placebo"])
        assert fit.coef[0] == pytest.approx(1.5092, abs=1e-3)
        assert fit.se[0] == pytest.approx(0.4096, abs=1e-3)

    def test_likelihood_ratio_and_concordance(self, design):
        fit = CoxPH().fit(*design, names=["placebo"])
        assert fit.lr_statistic == pytest.approx(16.35, abs=0.05)
        assert fit.concordance == pytest.approx(0.690, abs=0.005)

    def test_confidence_interval_consistent_with_se(self, design):
        # The exact 97.5th normal quantile, not the rounded 1.96.
        z = norm.ppf(0.975)
        fit = CoxPH().fit(*design, names=["placebo"])
        assert fit.ci_lower[0] == pytest.approx(np.exp(fit.coef[0] - z * fit.se[0]), rel=1e-9)
        assert fit.ci_upper[0] == pytest.approx(np.exp(fit.coef[0] + z * fit.se[0]), rel=1e-9)

    def test_ph_diagnostic_reported(self, design):
        fit = CoxPH().fit(*design, names=["placebo"])
        chi2, p = fit.ph_test["placebo"]
        assert np.isfinite(chi2) and 0.0 <= p <= 1.0

    def test_rejects_unidentifiable_model(self):
        with pytest.raises(ValueError):
            CoxPH().fit(np.eye(3), [1, 2, 3], [1, 1, 1])

    def test_rejects_zero_events(self):
        with pytest.raises(ValueError):
            CoxPH().fit(np.zeros((10, 1)), np.arange(1, 11), np.zeros(10))

    def test_recovers_known_effect_in_large_sample(self):
        """With 20k patients the estimate should sit on the true log hazard."""
        rng = np.random.default_rng(11)
        n = 20_000
        x = rng.normal(size=n)
        true_beta = 0.7
        t_event = rng.exponential(1.0 / (0.05 * np.exp(true_beta * x)))
        t_cens = rng.exponential(20, n)
        time = np.minimum(t_event, t_cens)
        event = (t_event <= t_cens).astype(int)
        fit = CoxPH().fit(x.reshape(-1, 1), time, event, names=["x"])
        assert fit.ci_lower[0] < np.exp(true_beta) < fit.ci_upper[0]


class TestConcordance:
    @staticmethod
    def _naive(t, p, e):
        t, p, e = np.asarray(t, float), np.asarray(p, float), np.asarray(e, int)
        num = den = 0.0
        for i in range(len(t)):
            for j in range(len(t)):
                if t[i] < t[j] and e[i] == 1:
                    den += 1
                    num += 1.0 if p[i] < p[j] else (0.5 if p[i] == p[j] else 0.0)
        return num / den if den else float("nan")

    @pytest.mark.parametrize("seed", range(6))
    def test_fast_path_matches_definition_under_heavy_ties(self, seed):
        rng = np.random.default_rng(seed)
        n = int(rng.integers(40, 150))
        t = rng.integers(1, 12, n).astype(float)    # many tied times
        p = rng.integers(1, 6, n).astype(float)     # many tied predictions
        e = rng.integers(0, 2, n)
        assert concordance_index(t, p, e) == pytest.approx(self._naive(t, p, e), abs=1e-12)

    def test_perfect_and_reversed_ordering(self):
        t = np.arange(1, 11, dtype=float)
        e = np.ones(10, int)
        assert concordance_index(t, t, e) == pytest.approx(1.0)
        assert concordance_index(t, -t, e) == pytest.approx(0.0)

    def test_constant_prediction_is_chance(self):
        t = np.arange(1, 11, dtype=float)
        assert concordance_index(t, np.zeros(10), np.ones(10, int)) == pytest.approx(0.5)
