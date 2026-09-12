# Held-Out Disease-Relevance Protocol v1.0

Freeze date: 2026-08-21

Status: frozen protocol before resource download and before benchmark execution.

Scope: independent disease-relevance benchmark for the fixed HCC module collections used in the six-method controlled benchmark. This protocol is intended to address circularity concerns by using a disease-gene evidence resource that was not used by K-Agent, node-priority, DEWR, E-Agent, enrichment characterization, parameter selection, or manual module selection.

No held-out resource has been downloaded or scored under this protocol yet.

## Rationale

The GSE25097 external validation demonstrated expression-pattern replication but showed a ceiling effect across methods. GO/KEGG/Reactome/Hallmark enrichment provides functional characterization, but those resources are already part of module evaluation and interpretation. Therefore, a separate held-out disease-gene evidence resource is needed to evaluate whether module gene sets are enriched for independent HCC disease evidence.

## Fixed Module Collections

Modules are fixed before opening the held-out disease resource:

- Leiden: fixed modules from `hcc_benchmark_v1`
- Louvain: fixed modules from `hcc_benchmark_v1`
- MCODE: fixed standardized Cytoscape MCODE modules from `new_baseline/results/mcode`
- MCL: fixed modules from `new_baseline/results/mcl`
- ClusterONE: fixed modules from `new_baseline/results/clusterone`
- K-MAD: fixed A6 full K-MAD modules at resolution 1.5

Input module file:

`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/hcc_benchmark_v1/benchmark_all_modules.csv`

No module rediscovery, relabeling, resolution tuning, or module filtering based on held-out results is allowed.

## Primary Held-Out Resource

Primary candidate: **DisGeNET disease-gene associations**.

Reason:

- Local resource audit v1 found no use of DisGeNET in K-Agent, node-priority, DEWR, E-Agent, functional enrichment, benchmark metrics, or manuscript interpretation.
- It provides disease-gene associations suitable for module-level enrichment.
- It is more directly disease-gene oriented than COSMIC Cancer Gene Census and easier to map to HCC-specific disease terms than broad cancer-driver resources.

Required before execution:

- exact DisGeNET release/version,
- access date,
- source URL or local frozen file path,
- file SHA256 checksum,
- license/access note,
- disease identifiers used for hepatocellular carcinoma,
- gene identifier mapping procedure.

If DisGeNET cannot be accessed or licensed for this use, the prespecified fallback resource is **Open Targets disease-target associations**, using a static export with version/date/checksum. COSMIC Cancer Gene Census can be used only as secondary broad cancer-driver evidence, not as the primary HCC-specific disease relevance resource.

## HCC Disease Identifiers

The primary disease concept is hepatocellular carcinoma.

Disease identifiers must be fixed before scoring. Candidate identifiers to verify in the selected resource:

- hepatocellular carcinoma
- liver hepatocellular carcinoma
- liver cell carcinoma
- HCC

For DisGeNET, preferred identifiers should be selected from the disease table using exact disease-name or synonym matching. If multiple hepatocellular carcinoma identifiers are present, the benchmark will use the union of disease-gene associations across prespecified HCC identifiers. Generic liver cancer, liver neoplasm, or carcinoma terms should not be mixed into the primary HCC set unless explicitly justified and recorded as a sensitivity analysis.

Unresolved until resource inspection:

- exact DisGeNET disease ID(s) for hepatocellular carcinoma.

## Gene Universe

Primary background universe:

`GSE63898 candidate PPI genes`, i.e. the 352 genes present in the common STRING-derived candidate PPI used in the six-method HCC benchmark.

Reason:

- All compared module collections derive from or are evaluated against this candidate PPI context.
- It avoids unfair enrichment caused by using all human genes while modules were selected from a DEG/PPI-restricted universe.

Sensitivity background:

- `all 605 GSE63898 DEGs`, if a clean DEG list is available and gene mapping is stable.

The primary manuscript result should use the 352-gene candidate PPI background. The 605-DEG background may be reported as supplementary sensitivity only.

## Disease-Gene Set Construction

After downloading/freezing the resource:

1. Map disease-gene records to official gene symbols.
2. Retain records matching the prespecified HCC disease identifiers.
3. If the resource provides evidence scores, freeze one primary threshold before analysis.
4. Intersect disease genes with the primary 352-gene universe.
5. Record:
   - number of disease genes before mapping,
   - number after mapping,
   - number in 352-gene background,
   - identifiers and synonyms used,
   - evidence-score threshold.

Default evidence rule:

- If DisGeNET provides a numerical gene-disease score, use all HCC-associated genes with score > 0 as the primary inclusive set.
- Report a sensitivity analysis using a stricter score threshold only if the threshold is prespecified after inspecting score distribution but before module scoring.

Unresolved until resource inspection:

- whether score > 0 creates an overly broad gene set within the 352-gene background.
- exact stricter threshold, if needed.

## Module-Level Statistics

For each module:

- `module_size`
- `covered_module_genes`
- `heldout_hcc_gene_overlap`
- `overlap_fraction`
- `odds_ratio`
- `Fisher exact P`
- `BH-FDR`
- `overlap_genes`

Primary module-level test:

- one-sided Fisher exact test for enrichment of held-out HCC disease genes in the module, using the 352-gene candidate PPI background.

Multiple testing:

- BH-FDR across all modules from all methods in the held-out benchmark.

Primary module positivity rule:

- `BH-FDR < 0.05` and `overlap >= 2`.

The `overlap >= 2` rule prevents single-gene tiny modules from being counted as disease-relevant solely because of one known disease gene.

## Method-Level Metrics

For each method:

- number of modules,
- number of evaluable modules,
- median module gene coverage in the 352-gene universe,
- held-out disease-relevant module count,
- held-out disease-relevant module rate,
- median overlap fraction,
- median odds ratio among evaluable modules,
- median `-log10(FDR)` among evaluable modules,
- unique held-out disease genes captured,
- fraction of all held-out HCC genes in the 352-gene universe captured by at least one module.

For overlapping methods such as ClusterONE:

- module-level enrichment is computed per module.
- unique disease-gene coverage is computed using unique genes across all modules.
- global partition metrics such as modularity or ARI are not used here.

## Pairwise Method Comparison

Primary comparisons:

- K-MAD vs Leiden
- K-MAD vs Louvain
- K-MAD vs MCODE
- K-MAD vs MCL
- K-MAD vs ClusterONE

For module-level continuous metrics:

- Mann-Whitney U test, two-sided.

For disease-relevant module rates:

- Fisher exact test or bootstrap confidence interval for proportions.

Multiple testing:

- BH-FDR within this held-out disease-relevance benchmark.

No composite score will be computed.

## Reporting Rules

Allowed claims:

- K-MAD modules are enriched/not enriched for independent HCC disease-gene evidence.
- K-MAD shows comparable or higher/lower held-out disease relevance relative to baselines, depending on results.
- Held-out disease relevance is independent of GO/KEGG/Reactome/Hallmark enrichment resources.

Not allowed:

- Claiming causal disease mechanisms from database overlap.
- Claiming global methodological superiority if only one metric favors K-MAD.
- Changing disease identifiers, score thresholds, or background genes after seeing method-level results.

## Planned Outputs

Output directory:

`${KMAD_PROJECT_ROOT}/bib-kmad/new_baseline/results/heldout_disease_relevance_v1`

Files:

- `heldout_resource_manifest.json`
- `heldout_hcc_disease_identifiers.csv`
- `heldout_hcc_gene_set.csv`
- `heldout_module_relevance_metrics.csv`
- `heldout_method_summary.csv`
- `heldout_pairwise_statistics.csv`
- `heldout_disease_relevance_notes_v1.md`

## Dependencies

Use the existing Python environment:

- `<python-env>`
- dependency path: `${KMAD_PROJECT_ROOT}/bib-kmad/pydeps`
- required packages: pandas, numpy, scipy

## Manual Verification Before Execution

Before running the benchmark, manually verify:

- DisGeNET access/license is compatible with manuscript supplementary reporting.
- disease identifier(s) correspond specifically to hepatocellular carcinoma.
- gene identifiers are mapped consistently to official symbols.
- the frozen resource file and protocol are archived with SHA256 checksum.

