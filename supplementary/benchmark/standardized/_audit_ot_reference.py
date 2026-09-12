"""
Open Targets ge1 disease-reference audit.

Principle (per project owner): a gene enters the disease reference set if it has
>=1 ALLOWED non-literature high-confidence evidence source. Genes that ALSO have
literature evidence are NOT removed; genes supported ONLY by literature (or only
by pathway/expression/animal-model evidence) are excluded.

Per gene this emits: included_sources, literature_sources,
qualifying_nonliterature_sources, included_ge1, and a somatic-pan-cancer vs
germline/clinical breakdown for disease-specificity risk.

Verifies the invariant: included_ge1 == (n_qualifying_nonliterature >= 1).
"""
# --- K-MAD release: project-root resolution (added during packaging) -----------
import os as _os
PROJECT_ROOT = _os.environ.get('KMAD_PROJECT_ROOT', _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')))
# -------------------------------------------------------------------------------
import os
import pandas as pd

ROOT = PROJECT_ROOT
OUTDIR = ROOT + "/bib-kmad/benchmark/ot_reference_audit"
os.makedirs(OUTDIR, exist_ok=True)

# 12-source ge1 whitelist actually used by the frozen evaluator
QUALIFYING = ['gwasCredibleSets', 'geneBurden', 'eva', 'genomicsEngland', 'gene2Phenotype',
              'uniprotVariants', 'orphanet', 'clingen', 'cancerGeneCensus', 'intogen',
              'evaSomatic', 'cancerBiomarkers']
LITERATURE = ['uniprotLiterature', 'europepmc']
OTHER_NONQUALIFYING = ['reactome', 'expressionAtlas', 'impc', 'crispr', 'crisprScreen']

# specificity split among qualifying sources
SOMATIC_PANCANCER = {'cancerGeneCensus', 'intogen', 'evaSomatic', 'cancerBiomarkers'}
GERMLINE_CLINICAL = {'gwasCredibleSets', 'geneBurden', 'eva', 'genomicsEngland',
                     'gene2Phenotype', 'uniprotVariants', 'orphanet', 'clingen'}


def pos(v):
    if v in (None, "", "No data", "nan", "NaN", "None"):
        return False
    try:
        return float(v) > 0
    except (ValueError, TypeError):
        return False


def audit_raw(disease, path):
    d = pd.read_csv(path, sep="\t")
    d.columns = [str(c).strip() for c in d.columns]
    rows = []
    for _, r in d.iterrows():
        g = str(r["symbol"]).strip().upper()
        qual = [s for s in QUALIFYING if s in d.columns and pos(r[s])]
        lit = [s for s in LITERATURE if s in d.columns and pos(r[s])]
        other = [s for s in OTHER_NONQUALIFYING if s in d.columns and pos(r[s])]
        inc = len(qual) >= 1
        rows.append({
            "gene": g, "disease": disease,
            "included_ge1": inc,
            "n_qualifying_nonliterature": len(qual),
            "qualifying_nonliterature_sources": ";".join(qual),
            "literature_sources": ";".join(lit),
            "other_nonqualifying_sources": ";".join(other),
            "n_somatic_pancancer": sum(1 for s in qual if s in SOMATIC_PANCANCER),
            "n_germline_clinical": sum(1 for s in qual if s in GERMLINE_CLINICAL),
            "only_somatic_pancancer": inc and all(s in SOMATIC_PANCANCER for s in qual),
            "only_literature_would_be": (len(qual) == 0 and len(lit) >= 1),
        })
    return pd.DataFrame(rows)


def summarize(name, df):
    inc = df[df.included_ge1]
    # invariant
    bad = df[df.included_ge1 != (df.n_qualifying_nonliterature >= 1)]
    print(f"\n===== {name} =====")
    print(f"  raw target rows            : {len(df)}")
    print(f"  included_ge1 = TRUE genes   : {len(inc)}")
    print(f"  invariant violations        : {len(bad)}  (included_ge1 == qual>=1)")
    print(f"  genes ONLY somatic-pancancer: {int(inc.only_somatic_pancancer.sum())} "
          f"({inc.only_somatic_pancancer.mean()*100:.1f}% of reference)")
    print(f"  genes with >=1 germline/clin: {int((inc.n_germline_clinical>=1).sum())} "
          f"({(inc.n_germline_clinical>=1).mean()*100:.1f}%)")
    # excluded-because-literature-only (informative: shows we did NOT delete lit genes,
    # we simply never included genes lacking a qualifying source)
    lit_only = df[df.only_literature_would_be]
    print(f"  excluded literature-only    : {len(lit_only)} (never qualified; not 'deleted')")
    # per-source composition
    comp = []
    for s in QUALIFYING:
        has = inc["qualifying_nonliterature_sources"].apply(lambda z: s in z.split(";"))
        only = inc.apply(lambda r: r["qualifying_nonliterature_sources"].split(";") == [s], axis=1)
        comp.append({"source": s, "n_genes_with_source": int(has.sum()),
                     "n_genes_uniquely_from_source": int(only.sum())})
    cdf = pd.DataFrame(comp).sort_values("n_genes_with_source", ascending=False)
    print("  qualifying-source composition (genes_with / uniquely_from):")
    for _, r in cdf.iterrows():
        if r.n_genes_with_source:
            print(f"      {r['source']:18s} {int(r.n_genes_with_source):4d} / {int(r.n_genes_uniquely_from_source)}")
    return cdf


def main():
    targets = {
        "colorectal_adenoma": ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenoma.tsv",
        "colorectal_adenocarcinoma": ROOT + "/multi-disease/colorectal-adenoma/colorectal-adenocarcinoma.tsv",
        "melanocytic_nevus": ROOT + "/multi-disease/melanoma/melanocytic nevus.tsv",
        "melanoma": ROOT + "/multi-disease/melanoma/cutaneous melanoma.tsv",
    }
    comps = []
    for name, path in targets.items():
        df = audit_raw(name, path)
        df.to_csv(f"{OUTDIR}/{name}_gene_level_audit.tsv", sep="\t", index=False)
        cdf = summarize(name, df)
        cdf.insert(0, "disease", name)
        comps.append(cdf)
    pd.concat(comps, ignore_index=True).to_csv(f"{OUTDIR}/qualifying_source_composition.tsv", sep="\t", index=False)
    print(f"\nWrote per-gene audits + composition to {OUTDIR}")


if __name__ == "__main__":
    main()
