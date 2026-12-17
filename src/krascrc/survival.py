"""Survival analysis implemented from first principles.

Scope
-----
* :func:`kaplan_meier`   - product-limit estimator, Greenwood variance,
  log-log confidence band, median with Brookmeyer-Crowley interval,
  numbers-at-risk table.
* :func:`logrank_test`   - Mantel-Haenszel log-rank, two or more groups,
  with optional stratification.
* :class:`CoxPH`         - Cox proportional hazards by Newton-Raphson on the
  Efron partial likelihood, with Wald inference, Harrell's concordance and a
  Grambsch-Therneau test of the proportional-hazards assumption.

Conventions
-----------
``time``   non-negative follow-up duration.
``event``  1 if the endpoint was observed, 0 if right-censored.

Every estimator here is checked in ``tests/test_survival.py`` against the
Freireich 6-mercaptopurine trial, the textbook reference dataset for which
published values exist (log-rank chi-square 16.79, Cox hazard ratio ~4.52).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np
from scipy import stats

__all__ = [
    "CoxPH",
    "CoxResult",
    "KMResult",
    "LogRankResult",
    "kaplan_meier",
    "logrank_test",
]


# ---------------------------------------------------------------------------
# Kaplan-Meier
# ---------------------------------------------------------------------------
@dataclass
class KMResult:
    """Product-limit survival estimate and its uncertainty."""

    time: np.ndarray            # distinct event times
    survival: np.ndarray        # S(t) at those times
    lower: np.ndarray           # log-log CI lower bound
    upper: np.ndarray           # log-log CI upper bound
    at_risk: np.ndarray         # n at risk just before each time
    events: np.ndarray          # events at each time
    censored: np.ndarray        # censorings in each interval
    n: int
    n_events: int
    median: float               # nan when the curve never reaches 0.5
    median_ci: tuple[float, float]
    alpha: float = 0.05

    def survival_at(self, t: float) -> float:
        """Step-function lookup: S(t) using the last event time <= t."""
        if len(self.time) == 0 or t < self.time[0]:
            return 1.0
        idx = int(np.searchsorted(self.time, t, side="right") - 1)
        return float(self.survival[idx])

    def at_risk_table(self, ticks: Sequence[float]) -> list[int]:
        """Numbers still at risk at the given axis ticks, for KM plot annotation."""
        out = []
        for t in ticks:
            out.append(int(np.sum(self._times_raw >= t)))
        return out

    _times_raw: np.ndarray = field(default_factory=lambda: np.array([]), repr=False)


def _clean(time, event):
    time = np.asarray(time, dtype=float)
    event = np.asarray(event, dtype=float)
    if time.shape != event.shape:
        raise ValueError("time and event must have the same length")
    keep = np.isfinite(time) & np.isfinite(event) & (time >= 0)
    time, event = time[keep], event[keep]
    if not np.all(np.isin(event, (0.0, 1.0))):
        raise ValueError("event must be coded 0 (censored) or 1 (event)")
    return time, event.astype(int)


def kaplan_meier(time, event, alpha: float = 0.05) -> KMResult:
    """Estimate S(t) by the product-limit method.

    Confidence bounds use the log-log (log-minus-log) transform, which keeps
    the band inside [0, 1] and behaves better in the tails than a plain
    Greenwood band -- the relevant property here, because cancer cohorts are
    heavily censored at the right-hand end.
    """
    time, event = _clean(time, event)
    n = len(time)
    if n == 0:
        empty = np.array([])
        return KMResult(empty, empty, empty, empty, empty, empty, empty,
                        0, 0, float("nan"), (float("nan"), float("nan")), alpha,
                        _times_raw=empty)

    event_times = np.unique(time[event == 1])
    surv, lower, upper = [], [], []
    at_risk, n_events, n_cens = [], [], []

    s = 1.0
    cum_var_term = 0.0  # running sum d / (n (n - d)) for Greenwood
    z = stats.norm.ppf(1 - alpha / 2)

    for t in event_times:
        n_t = int(np.sum(time >= t))
        d_t = int(np.sum((time == t) & (event == 1)))
        c_t = int(np.sum((time == t) & (event == 0)))
        s *= 1.0 - d_t / n_t
        if n_t > d_t:
            cum_var_term += d_t / (n_t * (n_t - d_t))
        else:
            cum_var_term += np.inf

        # log-log band: CI on log(-log S), back-transformed
        if 0.0 < s < 1.0 and np.isfinite(cum_var_term):
            se_loglog = np.sqrt(cum_var_term) / abs(np.log(s))
            lo = s ** np.exp(z * se_loglog)
            hi = s ** np.exp(-z * se_loglog)
        else:
            lo, hi = (0.0, 1.0) if s <= 0.0 else (s, s)

        surv.append(s)
        lower.append(max(0.0, lo))
        upper.append(min(1.0, hi))
        at_risk.append(n_t)
        n_events.append(d_t)
        n_cens.append(c_t)

    surv = np.asarray(surv)
    lower = np.asarray(lower)
    upper = np.asarray(upper)

    median = float(event_times[np.argmax(surv <= 0.5)]) if np.any(surv <= 0.5) else float("nan")

    # Brookmeyer-Crowley: the median CI is the set of times whose confidence
    # band still contains S = 0.5.
    contains_half = (lower <= 0.5) & (upper >= 0.5)
    if np.any(contains_half):
        idx = np.where(contains_half)[0]
        med_lo = float(event_times[idx[0]])
        med_hi = float(event_times[idx[-1]])
        if idx[-1] == len(event_times) - 1 and upper[-1] >= 0.5:
            med_hi = float("nan")  # upper bound not reached
    else:
        med_lo = med_hi = float("nan")

    return KMResult(
        time=event_times, survival=surv, lower=lower, upper=upper,
        at_risk=np.asarray(at_risk), events=np.asarray(n_events),
        censored=np.asarray(n_cens), n=n, n_events=int(event.sum()),
        median=median, median_ci=(med_lo, med_hi), alpha=alpha,
        _times_raw=time,
    )


# ---------------------------------------------------------------------------
# Log-rank
# ---------------------------------------------------------------------------
@dataclass
class LogRankResult:
    chi2: float
    p_value: float
    df: int
    observed: np.ndarray
    expected: np.ndarray
    group_labels: list
    n_per_group: list[int]
    events_per_group: list[int]

    @property
    def summary(self) -> str:
        return f"chi2({self.df}) = {self.chi2:.3f}, p = {self.p_value:.3g}"


def _logrank_core(time, event, group, labels):
    """Accumulate observed-minus-expected and its covariance over event times."""
    k = len(labels)
    obs = np.zeros(k)
    exp = np.zeros(k)
    var = np.zeros((k, k))

    for t in np.unique(time[event == 1]):
        at_risk = time >= t
        n_t = int(at_risk.sum())
        d_t = int(((time == t) & (event == 1)).sum())
        if n_t <= 1 or d_t == 0:
            continue
        n_g = np.array([int((at_risk & (group == lab)).sum()) for lab in labels], float)
        d_g = np.array(
            [int(((time == t) & (event == 1) & (group == lab)).sum()) for lab in labels],
            float,
        )
        prop = n_g / n_t
        obs += d_g
        exp += d_t * prop
        # Multivariate hypergeometric covariance
        corr = d_t * (n_t - d_t) / (n_t - 1)
        var += corr * (np.diag(prop) - np.outer(prop, prop))
    return obs, exp, var


def logrank_test(
    time, event, group, strata=None, alpha: float = 0.05
) -> LogRankResult:
    """Mantel-Haenszel log-rank test across two or more groups.

    The test compares the *whole* curves and makes no proportional-hazards
    assumption, but it also adjusts for nothing. When groups differ in stage
    or MSI status -- which, in colorectal cohorts, they do -- a significant
    log-rank result is a description of the cohort, not a causal claim. Pass
    ``strata`` for a stratified test, or fit :class:`CoxPH` for adjustment.
    """
    time = np.asarray(time, dtype=float)
    event = np.asarray(event, dtype=float)
    group = np.asarray(group)

    keep = np.isfinite(time) & np.isfinite(event) & (time >= 0)
    time, event, group = time[keep], event[keep].astype(int), group[keep]
    if strata is not None:
        strata = np.asarray(strata)[keep]

    labels = sorted(set(group.tolist()))
    k = len(labels)
    if k < 2:
        raise ValueError("log-rank needs at least two groups with data")

    if strata is None:
        obs, exp, var = _logrank_core(time, event, group, labels)
    else:
        obs = np.zeros(k)
        exp = np.zeros(k)
        var = np.zeros((k, k))
        for stratum in np.unique(strata):
            m = strata == stratum
            if m.sum() == 0 or (event[m] == 1).sum() == 0:
                continue
            o, e, v = _logrank_core(time[m], event[m], group[m], labels)
            obs += o
            exp += e
            var += v

    # Drop one group for identifiability; the statistic is invariant to which.
    d = (obs - exp)[:-1]
    Vr = var[:-1, :-1]
    try:
        chi2 = float(d @ np.linalg.solve(Vr, d))
    except np.linalg.LinAlgError:
        chi2 = float(d @ np.linalg.pinv(Vr) @ d)
    chi2 = max(chi2, 0.0)
    df = k - 1
    p = float(stats.chi2.sf(chi2, df))

    return LogRankResult(
        chi2=chi2, p_value=p, df=df, observed=obs, expected=exp,
        group_labels=labels,
        n_per_group=[int((group == lab).sum()) for lab in labels],
        events_per_group=[int(((group == lab) & (event == 1)).sum()) for lab in labels],
    )


# ---------------------------------------------------------------------------
# Cox proportional hazards
# ---------------------------------------------------------------------------
@dataclass
class CoxResult:
    names: list[str]
    coef: np.ndarray
    se: np.ndarray
    hr: np.ndarray
    ci_lower: np.ndarray
    ci_upper: np.ndarray
    z: np.ndarray
    p: np.ndarray
    loglik: float
    loglik_null: float
    n: int
    n_events: int
    concordance: float
    ph_test: dict[str, tuple[float, float]]
    converged: bool
    iterations: int

    @property
    def lr_statistic(self) -> float:
        return 2.0 * (self.loglik - self.loglik_null)

    @property
    def lr_p_value(self) -> float:
        return float(stats.chi2.sf(self.lr_statistic, len(self.names)))

    def to_frame(self):
        import pandas as pd

        return pd.DataFrame(
            {
                "covariate": self.names,
                "coef": self.coef,
                "se": self.se,
                "hazard_ratio": self.hr,
                "hr_ci_lower": self.ci_lower,
                "hr_ci_upper": self.ci_upper,
                "z": self.z,
                "p_value": self.p,
                "ph_p_value": [self.ph_test.get(n, (np.nan, np.nan))[1] for n in self.names],
            }
        )


class CoxPH:
    """Cox model fitted by Newton-Raphson on the Efron partial likelihood.

    Efron's approximation is used for tied event times. Breslow's is simpler
    but biases coefficients toward zero when ties are common, and ties are
    very common in clinical data recorded in whole months -- which is exactly
    how cBioPortal reports ``OS_MONTHS``.
    """

    def __init__(
        self,
        alpha: float = 0.05,
        max_iter: int = 100,
        tol: float = 1e-9,
        ties: str = "efron",
    ):
        if ties not in ("efron", "breslow"):
            raise ValueError("ties must be 'efron' or 'breslow'")
        self.ties = ties
        self.alpha = alpha
        self.max_iter = max_iter
        self.tol = tol

    # -- partial likelihood, score and information -------------------------
    @staticmethod
    def _efron_terms(beta, X, time, event, event_times, ties="efron"):
        p = X.shape[1]
        theta = X @ beta
        theta = theta - theta.max()          # overflow guard; cancels in ratios
        exp_theta = np.exp(theta)

        loglik = 0.0
        grad = np.zeros(p)
        info = np.zeros((p, p))

        for t in event_times:
            risk = time >= t
            died = risk & (time == t) & (event == 1)
            d = int(died.sum())
            if d == 0:
                continue

            er = exp_theta[risk]
            Xr = X[risk]
            Z0 = er.sum()
            Z1 = er @ Xr
            Z2 = (Xr * er[:, None]).T @ Xr

            ed = exp_theta[died]
            Xd = X[died]
            W0 = ed.sum()
            W1 = ed @ Xd
            W2 = (Xd * ed[:, None]).T @ Xd

            loglik += theta[died].sum()
            grad += Xd.sum(axis=0)

            # Breslow treats all d tied events as sharing one risk set;
            # Efron averages over the d orderings they could have occurred in.
            tie_steps = range(1) if ties == "breslow" else range(d)
            for step in tie_steps:
                frac = 0.0 if ties == "breslow" else step / d
                phi0 = Z0 - frac * W0
                phi1 = Z1 - frac * W1
                phi2 = Z2 - frac * W2
                if phi0 <= 0:
                    continue
                mu = phi1 / phi0
                weight = d if ties == "breslow" else 1
                loglik -= weight * np.log(phi0)
                grad -= weight * mu
                info += weight * (phi2 / phi0 - np.outer(mu, mu))

        return loglik, grad, info

    def fit(self, X, time, event, names: list[str] | None = None) -> CoxResult:
        X = np.asarray(X, dtype=float)
        if X.ndim == 1:
            X = X[:, None]
        time = np.asarray(time, dtype=float)
        event = np.asarray(event, dtype=float)

        keep = (
            np.isfinite(time) & np.isfinite(event) & (time >= 0)
            & np.all(np.isfinite(X), axis=1)
        )
        X, time, event = X[keep], time[keep], event[keep].astype(int)
        n, p = X.shape
        names = names or [f"x{i}" for i in range(p)]
        if int(event.sum()) == 0:
            raise ValueError("Cox model needs at least one observed event")
        if n <= p:
            raise ValueError(f"{n} usable rows for {p} covariates: model not identifiable")

        # Centre covariates for numerical conditioning. Coefficients of a Cox
        # model are invariant to centring (the baseline hazard absorbs it), so
        # nothing needs undoing afterwards.
        centre = X.mean(axis=0)
        Xc = X - centre

        event_times = np.unique(time[event == 1])
        beta = np.zeros(p)
        loglik_null, _, _ = self._efron_terms(beta, Xc, time, event, event_times, self.ties)

        loglik = loglik_null
        converged = False
        iterations = 0
        for iteration in range(1, self.max_iter + 1):
            iterations = iteration
            loglik, grad, info = self._efron_terms(
                beta, Xc, time, event, event_times, self.ties
            )
            try:
                step = np.linalg.solve(info, grad)
            except np.linalg.LinAlgError:
                step = np.linalg.pinv(info) @ grad

            # Step halving keeps the iteration monotone on hard likelihoods.
            scale = 1.0
            for _ in range(20):
                candidate = beta + scale * step
                cand_ll, _, _ = self._efron_terms(
                    candidate, Xc, time, event, event_times, self.ties
                )
                if cand_ll >= loglik - 1e-12:
                    break
                scale /= 2.0
            beta = beta + scale * step
            if np.max(np.abs(scale * step)) < self.tol:
                converged = True
                loglik, grad, info = self._efron_terms(
                    beta, Xc, time, event, event_times, self.ties
                )
                break

        try:
            cov = np.linalg.inv(info)
        except np.linalg.LinAlgError:
            cov = np.linalg.pinv(info)
        se = np.sqrt(np.clip(np.diag(cov), 0, None))

        with np.errstate(divide="ignore", invalid="ignore"):
            z = np.where(se > 0, beta / se, np.nan)
        pvals = 2.0 * stats.norm.sf(np.abs(z))
        zq = stats.norm.ppf(1 - self.alpha / 2)

        risk = Xc @ beta
        return CoxResult(
            names=names,
            coef=beta,
            se=se,
            hr=np.exp(beta),
            ci_lower=np.exp(beta - zq * se),
            ci_upper=np.exp(beta + zq * se),
            z=z,
            p=pvals,
            loglik=float(loglik),
            loglik_null=float(loglik_null),
            n=n,
            n_events=int(event.sum()),
            concordance=concordance_index(time, -risk, event),
            ph_test=self._ph_test(beta, Xc, time, event, event_times, cov, names),
            converged=converged,
            iterations=iterations,
        )

    # -- proportional-hazards diagnostic -----------------------------------
    @staticmethod
    def _ph_test(beta, X, time, event, event_times, cov, names):
        """Grambsch-Therneau test on scaled Schoenfeld residuals.

        A small p-value means the hazard ratio for that covariate is not
        constant over follow-up, so a single pooled HR is a poor summary. In
        colorectal cohorts stage often violates this. Reporting the diagnostic
        is the difference between an honest model and a decorative one.
        """
        theta = X @ beta
        theta -= theta.max()
        exp_theta = np.exp(theta)

        resid, times = [], []
        for t in event_times:
            risk = time >= t
            died = risk & (time == t) & (event == 1)
            er = exp_theta[risk]
            Xr = X[risk]
            Z0 = er.sum()
            if Z0 <= 0:
                continue
            mu = (er @ Xr) / Z0
            for row in X[died]:
                resid.append(row - mu)
                times.append(t)

        d = len(resid)
        out: dict[str, tuple[float, float]] = {}
        if d < 3:
            return {nm: (float("nan"), float("nan")) for nm in names}

        R = np.asarray(resid)                      # d x p raw Schoenfeld
        scaled = beta + d * (R @ cov)              # Grambsch-Therneau scaling
        g = stats.rankdata(np.asarray(times, float))
        g = g - g.mean()
        denom_g = float(g @ g)

        for i, nm in enumerate(names):
            v = float(cov[i, i])
            if denom_g <= 0 or v <= 0:
                out[nm] = (float("nan"), float("nan"))
                continue
            num = float(g @ (scaled[:, i] - scaled[:, i].mean())) ** 2
            chi2 = num / (d * v * denom_g)
            out[nm] = (chi2, float(stats.chi2.sf(chi2, 1)))
        return out


class _Fenwick:
    """Binary indexed tree over prediction ranks; prefix counts in O(log n)."""

    __slots__ = ("size", "tree")

    def __init__(self, size: int) -> None:
        self.size = size
        self.tree = [0] * (size + 1)

    def add(self, i: int) -> None:
        i += 1
        while i <= self.size:
            self.tree[i] += 1
            i += i & -i

    def prefix(self, i: int) -> int:
        """Number of inserted items with rank <= i (0-based, inclusive)."""
        i += 1
        total = 0
        while i > 0:
            total += self.tree[i]
            i -= i & -i
        return total


def concordance_index(time, predicted, event) -> float:
    """Harrell's c-index in O(n log n).

    ``predicted`` must increase with survival time, so pass the negative of a
    risk score. 0.5 is chance, 1.0 is perfect discrimination.

    A pair is comparable when the two follow-up times differ and the earlier
    one is an observed event; that is the only situation in which the data
    reveal an ordering. Pairs tied on prediction score one half. Tied
    follow-up times are not comparable, matching the convention used by
    ``lifelines.concordance_index``.

    The naive form is a quadratic double loop, which is fine for a few hundred
    patients and unusable for a pooled multi-cohort frame. Sweeping times from
    longest to shortest and keeping already-seen predictions in a Fenwick tree
    gives the same number in log-linear time.
    """
    time = np.asarray(time, float)
    predicted = np.asarray(predicted, float)
    event = np.asarray(event, int)

    keep = np.isfinite(time) & np.isfinite(predicted) & np.isfinite(event)
    time, predicted, event = time[keep], predicted[keep], event[keep]
    if time.size < 2:
        return float("nan")

    # Dense ranks of the prediction, so the tree is indexed 0..m-1.
    ranks = stats.rankdata(predicted, method="dense").astype(int) - 1
    m = int(ranks.max()) + 1

    order = np.argsort(-time, kind="mergesort")   # longest follow-up first
    tree = _Fenwick(m)
    seen = 0
    concordant = 0.0
    comparable = 0

    i = 0
    n = len(order)
    while i < n:
        # Process one block of identical follow-up times at a time, so that
        # members of the block are never compared with each other.
        j = i
        t_now = time[order[i]]
        while j < n and time[order[j]] == t_now:
            j += 1
        block = order[i:j]

        for idx in block:
            if event[idx] != 1:
                continue
            r = ranks[idx]
            # Everything in the tree has a strictly longer follow-up time.
            le = tree.prefix(r)              # ranks <= r
            lt = tree.prefix(r - 1) if r > 0 else 0   # ranks <  r
            ties = le - lt
            greater = seen - le             # longer time AND higher prediction
            comparable += seen
            concordant += greater + 0.5 * ties

        for idx in block:
            tree.add(ranks[idx])
        seen += len(block)
        i = j

    return float(concordant / comparable) if comparable else float("nan")
