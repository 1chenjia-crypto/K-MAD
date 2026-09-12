# Output fields

Every field E-Agent writes. Values are per module unless stated.

## module_definitions.tsv

| field | meaning |
|---|---|
| `module_id` | identifier from the partition CSV |
| `n_genes` | genes assigned to the module |
| `n_genes_in_graph` | of those, how many appear in the edge file |
| `n_internal_edges` | edges with both endpoints inside the module |
| `weighted_density` | `2 × Σ internal W_final / (n(n−1))`; undirected, weighted |
| `conductance` | `boundary weight / (boundary + 2 × internal)`; lower is tighter |
| `auto_name_primary_theme` | best-adjusted-p term in the largest theme cluster |
| `secondary_themes` | up to two non-redundant themes, `|`-separated |
| `theme_databases` | databases contributing to the **primary theme cluster** |
| `module_databases` | databases contributing ≥1 significant term to the **module** — this is the breadth measure |
| `annotation_confidence` | `high` (≥2 DBs and coherent), `moderate`, `low`, `single-term`, `none` |
| `theme_score` | share of the term pool held by the primary cluster |
| `coherence_margin` | in-cluster mean minus out-of-cluster mean, centred space |
| `curated_label` | your hand-written manuscript label; blank unless supplied |
| `genes` | full membership, `;`-separated |

## module_evaluation.tsv

| field | meaning |
|---|---|
| `n_significant_terms` | terms at FDR < 0.05 across the three databases |
| `best_p_bh` | smallest BH-adjusted p for the module |
| `n_databases` | size of `module_databases` |
| `qualifies` | `yes` if the module carries ≥1 term at FDR < 0.05 |
| `qualification_note` | why, in words — including "below testable size", which is not a defect |
| `flags` | `no_significant_term`, `weak_topology`, `weak_enrichment` |
| `rules` | which of R1–R6 fired for this module |
| `EnrichmentScore` `TopologyScore` `SemanticScore` `CompositeScore` | **extended mode only**; min-max within the partition, advisory ranking aid |

## parameter_advice.tsv

| field | meaning |
|---|---|
| `scope` | `partition` (R1, R2) or `module` (R3–R6) |
| `module_id` | affected modules, `;`-separated; `-` for partition scope |
| `rule` | R1–R6 |
| `meaning` | what the rule indicates |
| `parameter` | which knob to inspect |
| `direction` | which way to move it |
| `binding` | always `advisory_only` |

## enrichment_significant.tsv

One row per significant term per module: `database`, `term`, `overlap`,
`term_size`, `module_size_in_background`, `background_size`, `p_raw`, `p_bh`,
`significant`, `fold_enrichment`.

`fold_enrichment` is `(overlap / module size in background) / (term size /
background size)`. `module_size_in_background` is the module restricted to genes
that database covers at all, which is why it can differ between databases.

## partition_verdict.json

| field | meaning |
|---|---|
| `n_modules` `n_genes_assigned` `n_qualifying` | partition totals |
| `criteria[]` | each absolute criterion with `observed`, `required`, `passed` |
| `partition_qualifies` | all criteria passed |
| `recommended_action` | `ACCEPT`, `ADJUST_RESOLUTION_UP`, `ADJUST_RESOLUTION_DOWN`, `REVIEW_MANUALLY` |
| `feedback_target` | which agent the advice concerns, or null |
| `reason` | one sentence |
| `rules_triggered` | union of partition- and module-level rules |
| `advice[]` | rule, meaning, parameter, direction |
| `composite_ranking` `composite_note` | extended mode only |
| `binding` | always `advisory_only - no parameter was changed and nothing was re-run` |

## run_manifest.json

Mode, run label, timestamp; input paths with SHA-256; databases, exclusions,
universe mode, per-database background sizes, GMT checksums, statistical method,
correction, FDR and any gene-set size bounds; theme settings; evaluation
thresholds; environment and seed; runtime.

`evaluation.composite_score` is `null` in manuscript mode — that is how you tell
from the manifest alone which mode produced a directory.

## Statistics

Hypergeometric survival function, `P(X ≥ k)` with `M` = background,
`n` = term size within background, `N` = module size within background.
Benjamini–Hochberg is applied **within each module × database**, matching
Methods 2.6. No gene-set size bound is applied by default, also matching
Methods 2.6; set `KMAD_MIN_GENE_SET` / `KMAD_MAX_GENE_SET` to enable one.
