# Reviewer 2 Major Concern 5 reporting summary

Output directory: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c5/`.

## Complete partition reporting

- K-MAD: 12 modules; 191/605 genes assigned; 414 unassigned; input network 195 nodes / 752 edges.
- PPI-Leiden: 18 modules; 336/605 genes assigned; 269 unassigned; input network 352 nodes / 1070 edges.
- Louvain: 16 modules; 338/605 genes assigned; 267 unassigned; input network 352 nodes / 1070 edges.
- MCL: 45 modules; 293/605 genes assigned; 312 unassigned; input network 352 nodes / 1070 edges.
- ClusterONE: 60 modules; 320/605 genes assigned; 285 unassigned; input network 352 nodes / 1070 edges.
- MCODE: 7 modules; 69/605 genes assigned; 536 unassigned; input network 352 nodes / 1070 edges.

## Key conclusions
- The complete partition supplement can now be generated from `complete_partition_summary.tsv`, `complete_partition_all_modules.tsv`, and `unassigned_genes_by_method.tsv`.
- Baseline methods do not have comparable K-MAD/E-Agent confidence scores; these are marked not applicable rather than fabricated.
- I found no file evidence that the five representative modules were selected based on GSE25097 or TCGA survival significance. Because an explicit dated prespecification file was not recovered, avoid the word prespecified.
- Safest wording: representative modules were selected for detailed visualization to span distinct discovery-set biological programs and are illustrative examples only.
- The statement “all frozen K-MAD modules were evaluated uniformly in GSE25097 and TCGA-LIHC” is supported by the all-module revision_c4 outputs.
- Full reporting and module-selection audit requirements are substantially addressed; unrecovered item: explicit historical prespecification timestamp for the five representative modules.

## Evidence files
- Partition summary: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c5/complete_partition_summary.tsv`
- All modules: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c5/complete_partition_all_modules.tsv`
- K-MAD characterization: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c5/kmad_complete_module_characterization.tsv`
- Baseline benchmark reporting: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c5/complete_baseline_benchmark_reporting.tsv`
- Representative audit: `${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c5/representative_module_selection_audit.md`
