"""Statistics for the main analysis.

Main comparison, per scenario:
    2 x 2 table, rows = method, columns = (disease-supported, not supported), counted over
    each method's de-duplicated set of significant Reactome pathways.  Two-sided Fisher
    exact test.  Benjamini-Hochberg is applied within one disease scenario's set of planned
    comparisons; the family and its size are recorded on every row.

Non-computable p-values stay NA.  They are excluded from the BH ranking, the family size
reported is the number of testable comparisons, and the NA rows are printed as NA -- never
silently replaced by 1.

The sets compared share genes and overlapping pathways, so the two proportions are not
independent samples.  The Fisher p-values are therefore reported as descriptive
comparisons under a stated independence assumption that does not strictly hold; that
limitation is carried in the output and must be carried into the text.
"""
import numpy as np
from scipy.stats import fisher_exact


def bh_with_na(p):
    """Benjamini-Hochberg over the testable entries; NA in, NA out.

    Returns (adjusted, n_testable).  The family size used for the correction is the number
    of non-NA p-values, which is what gets reported.
    """
    p = np.asarray(p, dtype=float)
    ok = ~np.isnan(p)
    q = np.full(p.shape, np.nan)
    n = int(ok.sum())
    if n == 0:
        return q, 0
    vals = p[ok]
    order = np.argsort(vals)
    adj = np.empty(n)
    prev = 1.0
    for rank, i in enumerate(order[::-1]):
        prev = min(prev, vals[i] * n / (n - rank))
        adj[i] = prev
    q[ok] = adj
    return q, n


def two_by_two(a_supported, a_total, b_supported, b_total):
    """Rows = method, columns = supported / not supported."""
    return np.array([[a_supported, a_total - a_supported],
                     [b_supported, b_total - b_supported]], dtype=int)


def fisher_row(name_a, name_b, a_sup, a_tot, b_sup, b_tot):
    """One planned comparison.  Returns counts, proportions, odds ratio and raw p."""
    t = two_by_two(a_sup, a_tot, b_sup, b_tot)
    if t.sum() == 0 or t[0].sum() == 0 or t[1].sum() == 0:
        odds, p = np.nan, np.nan
        note = "not testable: one method has no significant pathways"
    else:
        odds, p = fisher_exact(t, alternative="two-sided")
        note = ""
    return dict(
        method_a=name_a, method_b=name_b,
        a_supported=int(a_sup), a_unsupported=int(a_tot - a_sup), a_total=int(a_tot),
        b_supported=int(b_sup), b_unsupported=int(b_tot - b_sup), b_total=int(b_tot),
        a_fraction=round(a_sup / a_tot, 4) if a_tot else np.nan,
        b_fraction=round(b_sup / b_tot, 4) if b_tot else np.nan,
        odds_ratio=float(odds) if odds == odds else np.nan,
        p_raw=float(p) if p == p else np.nan,
        note=note)


def apply_bh(rows, family_label):
    """Attach BH-adjusted p-values and the family description to a set of planned rows."""
    q, n = bh_with_na([r["p_raw"] for r in rows])
    for r, qq in zip(rows, q):
        r["p_bh"] = float(qq) if qq == qq else np.nan
        r["bh_family"] = family_label
        r["bh_family_size_testable"] = n
        r["bh_family_size_planned"] = len(rows)
    return rows
