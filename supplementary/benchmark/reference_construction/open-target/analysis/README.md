# Open Targets Wide Association Sanity Check

This analysis uses Open Targets disease page Associated Targets TSV exports as wide association sets.
The current files are not labeled direct associations because disease-page exports may include ontology-propagated direct and indirect associations.

Interpretation: pipeline validation plus external-reference sanity check, not the final formal HCC benchmark.
Candidate universe: ${KMAD_PROJECT_ROOT}/GSE63898_cirrhosis_hcc/GSE63898_sig_genes_p0.01_logFC1.0.csv
Universe size: 605
Methods included: K-MAD;Leiden;Louvain;MCODE;MCL;ClusterONE
HCC score > 0 coverage in universe: 537/605 = 0.8876
Cirrhosis score > 0 coverage in universe: 265/605 = 0.4380
Reactome benchmark status: run

Primary module-level statistics use N=605 as the hypergeometric background.
The wide HCC reference is saturated at score > 0, so HCC enrichment absence should not be interpreted as module failure.
Strict Open Targets direct associations or DisGeNET curated genes are still needed for the formal benchmark.
