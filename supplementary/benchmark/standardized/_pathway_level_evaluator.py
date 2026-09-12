"""
Frozen pathway-level Core&Peel-style evaluator (DE-candidate-background primary口径).

Reproduces the corrected HCC benchmark:
    K-MAD HCC       = 113 / 151
    K-MAD Cirrhosis =  69 / 151

Evaluation unit : deduplicated significant Reactome pathway per (method, disease).
Background U    : scenario-specific DE candidate gene universe.
Significant     : module x Reactome hypergeometric enrichment within U, BH FDR<0.05,
                  BH scope = all module-pathway tests within each method.
Support         : a unique significant Reactome pathway is disease-supported if the
                  pathway gene set contains >= 2 OT ge1 high-confidence reference genes.
Deduplication   : denominator = unique Reactome terms with >=1 significant mapping;
                  numerator   = those unique terms that are OT-supported.

NO module discovery rerun. NO baseline re-tuning. NO membership edits.
"""
import numpy as np
from scipy.stats import hypergeom

Z = 1.959963984540054


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = np.empty(len(p))
    q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def wilson(k, n):
    if not n:
        return np.nan, np.nan
    p = k / n
    den = 1 + Z * Z / n
    c = (p + Z * Z / (2 * n)) / den
    h = Z * np.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n)) / den
    return c - h, c + h


def read_gmt(path):
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            z = line.rstrip("\n").split("\t")
            if len(z) >= 3:
                out.append((z[0], {x.strip().upper() for x in z[2:] if x.strip()}))
    return out


def evaluate(method_modules, universe, pathways, ot_refs,
             min_size=3, max_size=100, ot_geneset="full", boot_B=2000, seed=42,
             min_pw_in_U=3, min_overlap=2):
    """
    method_modules : {method: [(module_id, set(raw_genes)), ...]}
    universe       : set(genes)  (DE candidate universe U)
    pathways       : [(term, set(genes)), ...]
    ot_refs        : {ref_name: set(genes)}
    ot_geneset     : "full"  -> support counts OT genes in the FULL pathway gene set
                     "capU" -> support counts OT genes in pathway ∩ U
    Returns list of summary dicts.
    """
    U = {g.strip().upper() for g in universe}
    NU = len(U)
    # precompute pathway ∩ U; only pathways with >= min_pw_in_U genes in U are testable
    pw_capU = [(term, pw, pw & U) for term, pw in pathways if len(pw & U) >= min_pw_in_U]

    # OT support membership per pathway per reference (pathway-level, module-independent)
    def pw_support_count(pw_full, pw_cap, ref_genes):
        gs = pw_full if ot_geneset == "full" else pw_cap
        return len(gs & ref_genes)

    summaries = []
    detail_rows = []
    for method, mods in method_modules.items():
        # significance: FULL grid of (valid module) x (eligible pathway) hypergeometric
        # tests within U. BH scope = every module x eligible-pathway pair for this method
        # (pairs with zero overlap are included with p=1), matching the frozen HCC N.
        rows = []
        valid_mods = []
        for mid, genes in mods:
            M = {g.strip().upper() for g in genes} & U
            if not (min_size <= len(M) <= max_size):
                continue
            valid_mods.append((mid, M))
            for term, pw, pwU in pw_capU:
                ov = M & pwU
                k = len(ov)
                p = float(hypergeom.sf(k - 1, NU, len(pwU), len(M))) if k >= 1 else 1.0
                rows.append([mid, term, p, ov])
        if not rows:
            continue
        pvals = [r[2] for r in rows]
        fdr = bh(pvals)
        sig_terms = {}      # term -> best fdr
        term_modules = {}   # term -> set(mids)
        for (mid, term, p, ov), q in zip(rows, fdr):
            if q < 0.05:
                if term not in sig_terms or q < sig_terms[term]:
                    sig_terms[term] = q
                term_modules.setdefault(term, set()).add(mid)
        unique_sig = set(sig_terms)
        # pathway gene sets for support
        pw_map = {term: (pw, pwU) for term, pw, pwU in pw_capU}
        # collect module-overlap gene sets from SIGNIFICANT pairs (for module_overlap support)
        term_overlaps = {}
        for (mid, term, p, ov), q in zip(rows, fdr):
            if q < 0.05:
                term_overlaps.setdefault(term, []).append(ov)

        for ref, ref_genes in ot_refs.items():
            RG = {g.strip().upper() for g in ref_genes}
            supported = set()
            for term in unique_sig:
                if ot_geneset == "module_overlap":
                    # old Core&Peel-team rule: pathway supported if ANY significant
                    # module-pathway pair has >=2 OT genes among its overlap genes
                    if any(len(ov & RG) >= 2 for ov in term_overlaps.get(term, [])):
                        supported.add(term)
                else:
                    pw_full, pw_cap = pw_map[term]
                    if pw_support_count(pw_full, pw_cap, RG) >= 2:
                        supported.add(term)
            n = len(unique_sig)
            kk = len(supported)
            lo, hi = wilson(kk, n)
            # bootstrap over unique significant pathways
            sig_list = sorted(unique_sig)
            flags = np.array([1 if t in supported else 0 for t in sig_list])
            rng = np.random.RandomState(seed)
            vals = []
            if n:
                for _ in range(boot_B):
                    ix = rng.randint(0, n, size=n)
                    vals.append(flags[ix].mean())
            vals = np.asarray(vals)
            blo = float(np.percentile(vals, 2.5)) if len(vals) else np.nan
            bhi = float(np.percentile(vals, 97.5)) if len(vals) else np.nan
            summaries.append({
                "reference": ref, "method": method,
                "module_count": len(valid_mods),
                "unique_significant_pathways": n,
                "unique_supported_pathways": kk,
                "supported_fraction": kk / n if n else np.nan,
                "wilson_low": lo, "wilson_high": hi,
                "bootstrap_low": blo, "bootstrap_high": bhi,
            })
            for term in sorted(unique_sig):
                pw_full, pw_cap = pw_map[term]
                gs = pw_full if ot_geneset == "full" else pw_cap
                ot_hit = sorted(gs & RG)
                detail_rows.append({
                    "reference": ref, "method": method, "reactome_term": term,
                    "best_fdr": sig_terms[term],
                    "n_modules": len(term_modules[term]),
                    "ot_reference_gene_count": len(ot_hit),
                    "ot_reference_genes": ";".join(ot_hit),
                    "disease_supported": term in supported,
                })
    return summaries, detail_rows
