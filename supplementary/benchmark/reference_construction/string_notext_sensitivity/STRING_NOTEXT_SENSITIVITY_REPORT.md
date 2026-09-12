# STRING text-mining exclusion sensitivity report

This is an added robustness/sensitivity analysis. It does not replace or overwrite the frozen primary N_full analysis.

## A. STRING evidence composition
- Frozen network: 195 nodes / 752 edges.
- textmining > 0: 751/752 (99.9%).
- textmining-only with other six channels equal to zero: 9/752 (1.2%).
- N_notext high-confidence retained edges after recomputed no-text score >= 700: 418/752 (55.6%).
- Fixed 195-node universe retained: non-isolated 139, isolated/unassigned due to no retained no-text edge 56.
- Important: the small number of textmining-only edges should not be interpreted as text-mining affecting only those edges; text-mining contributes to the combined score of nearly all frozen edges.

## B. Structural robustness
- ARI_all_195: 0.2614
- NMI_all_195: 0.5848
- ARI_common_assigned: 0.6355
- NMI_common_assigned: 0.7839
- Mean/median best-match Jaccard: 0.3960 / 0.3675.
- Modules with Jaccard >=0.25 / >=0.50 / >=0.75: 9 / 4 / 1 of 12.
- Coverage: N_full assigned 191; N_notext assigned 125; common assigned 125; N_notext unassigned 70.

## Representative module preservation
- cell-cycle execution: seed42_r1_5_module_03 -> seed42_r1_5_module_02; Jaccard 0.6429; retained 18/28 (64.3%).
- checkpoint-brake: seed42_r1_5_module_11 -> seed42_r1_5_module_03; Jaccard 0.3333; retained 5/6 (83.3%).
- CYP detoxification: seed42_r1_5_module_01 -> seed42_r1_5_module_01; Jaccard 0.7059; retained 24/30 (80.0%).
- amino-acid / one-carbon metabolism: seed42_r1_5_module_07 -> seed42_r1_5_module_07; Jaccard 0.5000; retained 6/12 (50.0%).
- bile-acid / sterol: seed42_r1_5_module_10 -> seed42_r1_5_module_01; Jaccard 0.0606; retained 2/7 (28.6%).
- lipoprotein / cholesterol: seed42_r1_5_module_09 -> seed42_r1_5_module_14; Jaccard 0.3750; retained 3/8 (37.5%).
- ECM / fibrosis / invasion: seed42_r1_5_module_05 -> seed42_r1_5_module_08; Jaccard 0.1818; retained 4/21 (19.0%).
- chemokine recruitment: seed42_r1_5_module_02 -> seed42_r1_5_module_04; Jaccard 0.4643; retained 13/28 (46.4%).
- stress-responsive transcription: seed42_r1_5_module_04 -> seed42_r1_5_module_05; Jaccard 0.3600; retained 9/24 (37.5%).

## C. Disease-support robustness
- HCC: significant Reactome pathways 151 -> 109; supported pathways 113 -> 82; supported fraction 0.748344 -> 0.752294 (delta +0.003949).
- Cirrhosis: significant Reactome pathways 151 -> 109; supported pathways 69 -> 49; supported fraction 0.456954 -> 0.449541 (delta -0.007412).
- N_notext bootstrap HCC: point 0.752294, mean 0.764663, 95% CI [0.613618, 0.945502].
- N_notext bootstrap Cirrhosis: point 0.449541, mean 0.475140, 95% CI [0.346667, 0.737340].

## D. Interpretation
STRING text-mining evidence influenced module boundaries, but several major disease-associated modules and external disease-support patterns remained identifiable.

Use wording: STRING evidence-channel sensitivity analysis; robustness to exclusion of text-mining evidence; reduced dependence on literature-derived interaction evidence. Avoid: fully independent validation, eliminated circularity, proved no information leakage.

## Outputs
- primary_configuration_freeze.json
- notext_network_summary.tsv
- notext_edge_table.tsv
- full_vs_notext_partition_metrics.tsv
- full_vs_notext_module_bestmatch.tsv
- representative_module_preservation.tsv
- notext_corepeel_opentarget_benchmark.tsv
- notext_bootstrap.tsv
- run_manifest.json
