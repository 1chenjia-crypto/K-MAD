# Cell-Cycle Functional Sublayer Annotation Audit

Operational definition: a functional sublayer is a K-MAD module that belongs to the same broad biological process as another module, but forms a distinct gene subset with internally coherent and non-redundant functional annotations.

## Modules

- Cell-cycle execution: `seed42_r1_5_module_03` / `Leiden_r1_5_Module_3`, fixed K-MAD partition, resolution=1.5.
- Checkpoint-brake: `seed42_r1_5_module_11` / `Leiden_r1_5_Module_11`, fixed K-MAD partition, resolution=1.5.

## Quantitative support

| Dimension | Cell-cycle execution | Checkpoint-brake | Interpretation |
|---|---:|---:|---|
| Semantic coherence observed mean | 0.9854 | 1 | Both are internally coherent relative to size-matched null. |
| Semantic coherence null mean | 0.3619 | 0.361 | Null sampled from same eligible candidate universe. |
| Semantic coherence BH-FDR | 0.0002 | 0.0005333 | Multiple testing corrected across all frozen K-MAD modules. |
| Significant GO/KEGG/Hallmark terms | 31 | 27 | Reactome excluded from internal evaluation. |
| Strongest enrichment | Hallmark: G2-M Checkpoint | KEGG: Cell cycle | Distinct strongest terms despite shared cell-cycle axis. |
| Size-adjusted enrichment BH-FDR | 0.00015 | 0.00015 | Strongest enrichment exceeds size-matched random expectation. |

## Redundancy

- Significant-term Jaccard: 0.0935.
- Shared significant terms: 23.
- Mean cross-term underlying gene-set Jaccard: 0.02754.
- Mean cross enriched-overlap-gene Jaccard: 0.

The pair shares broad cell-cycle annotations, which is expected for modules in the same biological axis. The low overall Jaccard and distinct module-specific term lists support non-redundant functional roles: execution/mitotic progression versus checkpoint/restraint regulation.

## Safe wording

Recommended claim: "K-MAD resolved functionally distinct submodules within selected broad biological axes, as illustrated quantitatively by the cell-cycle execution and checkpoint-regulation modules."

Avoid stronger wording such as "K-MAD systematically provides finer functional resolution across all modules" unless supported by additional axes and independent criteria.
