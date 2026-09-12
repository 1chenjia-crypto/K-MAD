# Local TSV Open Targets high-confidence reference audit

Inputs:
- `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark-dataset/open-target/hcc.tsv`
- `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark-dataset/open-target/cirrhosis.tsv`
- candidate universe: `${KMAD_PROJECT_ROOT}/GSE63898_cirrhosis_hcc/GSE63898_sig_genes_p0.01_logFC1.0.csv`

These references are built from local Open Targets web-export TSVs. They are not
called direct associations. `local_web_wide_all_symbols` is the full local web
export after symbol normalization. `local_highconf_ge1_source` and
`local_highconf_ge2_sources` retain genes with at least one or at least two
predefined high-confidence evidence-source columns with value > 0.

High-confidence evidence sources are genetic, curated disease/variant, and
somatic cancer sources. Literature, Reactome, expression, and animal-model
sources are excluded from the main reference definition.
