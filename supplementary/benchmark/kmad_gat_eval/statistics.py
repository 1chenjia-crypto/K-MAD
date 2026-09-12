"""Prespecified tests.

Disease support is a property of the pathway (|pathway INTERSECT reference| >= 2), not of
the method.  Two arms can therefore differ in supported fraction only through the pathways
they do NOT share, so the primary test is a Fisher exact test restricted to the symmetric
difference of their significant-pathway sets: "among the pathways only one arm finds, is
one arm's set more disease-supported?"  The marginal Fisher test on the supported fractions
is reported alongside it, never instead of it.  Scenario-level tables are pooled with
Cochran-Mantel-Haenszel.

Seed aggregation: median across runs, with the full range and the count of runs reaching
p < 0.05.  No run is selected, and variation from the GAT seed and from the Leiden seed is
reported separately and never averaged together.
"""
import numpy as np
from scipy.stats import chi2, fisher_exact


def bh(p):
    """Benjamini-Hochberg adjusted p-values, input order preserved."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, i in enumerate(order[::-1]):
        prev = min(prev, p[i] * n / (n - rank))
        q[i] = prev
    return q


def marginal_table(a_flags, b_flags):
    """2x2 of supported / not supported, one row per arm."""
    return np.array([[sum(a_flags.values()), len(a_flags) - sum(a_flags.values())],
                     [sum(b_flags.values()), len(b_flags) - sum(b_flags.values())]])


def discordant_table(a_flags, b_flags):
    """2x2 restricted to pathways found by exactly one of the two arms."""
    only_a = set(a_flags) - set(b_flags)
    only_b = set(b_flags) - set(a_flags)
    a1 = sum(a_flags[t] for t in only_a)
    b1 = sum(b_flags[t] for t in only_b)
    return np.array([[a1, len(only_a) - a1], [b1, len(only_b) - b1]])


def cochran_mantel_haenszel(tables):
    """CMH statistic and p-value over a list of 2x2 tables, continuity-corrected.

    Degenerate strata (fewer than two observations) contribute nothing; if every stratum is
    degenerate the result is NaN and must be reported as such rather than dropped.
    """
    numerator = variance = 0.0
    for t in tables:
        n = t.sum()
        if n <= 1:
            continue
        r1, r2, c1 = t[0].sum(), t[1].sum(), t[:, 0].sum()
        numerator += t[0, 0] - r1 * c1 / n
        variance += r1 * r2 * c1 * (n - c1) / (n * n * (n - 1))
    if variance <= 0:
        return float("nan"), float("nan")
    stat = (abs(numerator) - 0.5) ** 2 / variance
    return float(stat), float(chi2.sf(stat, 1))


def summarise_runs(p_values):
    """Median / range / count of runs below 0.05, for a set of repeated runs."""
    p = np.asarray(p_values, dtype=float)
    return dict(p_median=float(np.median(p)), p_min=float(p.min()), p_max=float(p.max()),
                n_runs=int(p.size), runs_p_lt_05=int((p < 0.05).sum()))


def compare(a_flags_per_run, b_flags):
    """One arm (repeated runs) against a fixed comparator.  Both tests, summarised."""
    marg, disc, odds = [], [], []
    for a in a_flags_per_run:
        marg.append(fisher_exact(marginal_table(a, b_flags))[1])
        o, p = fisher_exact(discordant_table(a, b_flags))
        disc.append(p)
        odds.append(o)
    out = {"marginal_" + k: v for k, v in summarise_runs(marg).items()}
    out.update({"discordant_" + k: v for k, v in summarise_runs(disc).items()})
    out["discordant_or_median"] = float(np.median(odds))
    return out
