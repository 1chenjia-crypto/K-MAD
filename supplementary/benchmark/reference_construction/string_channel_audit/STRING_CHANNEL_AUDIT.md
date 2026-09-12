# STRING channel feasibility audit

Scope: independent audit only. No K-MAD workflow files or frozen result files were modified; no DEWR, M-Agent, E-Agent, or MACP rerun was performed.

## Local STRING files
- STRING_local/9606.protein.links.detailed.v12.0.txt: exists=True, size_bytes=868510907.0, header=protein1 protein2 neighborhood fusion cooccurence coexpression experimental database textmining combined_score
- STRING_local/9606.protein.links.full.v12.0.txt: exists=False, size_bytes=, header=
- STRING_local/9606.protein.links.detailed.v12.0.txt.gz: exists=False, size_bytes=, header=
- STRING_local/9606.protein.links.full.v12.0.txt.gz: exists=False, size_bytes=, header=
- STRING_local/9606.protein.info.v12.0.txt: exists=True, size_bytes=6257901.0, header=#string_protein_id	preferred_name	protein_size	annotation
- STRING_local/9606.protein.info.v12.0.txt.gz: exists=False, size_bytes=, header=

The local detailed file has neighborhood, fusion, cooccurence, coexpression, experimental, database, textmining, and combined_score. The local full file is absent, so this audit cannot distinguish direct evidence from transferred/interolog evidence. Therefore experimental is reported only as STRING detailed experimental evidence, not direct experimental-only evidence.

## Mapping
- Frozen DEWR core edge set reconstructed from the raw core CSV by filtering to KAgent genes_order and undirected deduplication: 752 edges on 195 fixed core nodes.
- unique: 752
- unmatched: 0
- ambiguous: 0

## Evidence composition among frozen 752 edges
- neighborhood > 0: 29 (3.9%)
- fusion > 0: 6 (0.8%)
- cooccurence > 0: 72 (9.6%)
- coexpression > 0: 706 (93.9%)
- experimental > 0: 345 (45.9%)
- database > 0: 363 (48.3%)
- textmining > 0: 751 (99.9%)
- experimental_gt0_or_database_gt0: 528 (70.2%)
- experimental_gt0_and_database_gt0: 180 (23.9%)
- textmining_only_other_six_zero: 9 (1.2%)
- no_textmining_but_other_evidence_gt0: 1 (0.1%)

## Candidate network sizes on fixed 195-node universe
- N_full_frozen: edges=752, retention=100.0%, nonisolated_nodes=195, isolated_nodes=0, components=2, LCC=187, mean_degree=7.71, median_degree=5.0
- N_notext_recomputed_ge700: edges=418, retention=55.6%, nonisolated_nodes=139, isolated_nodes=56, components=68, LCC=57, mean_degree=4.29, median_degree=2.0
- N_exp_strict_experimental_gt0: edges=345, retention=45.9%, nonisolated_nodes=151, isolated_nodes=44, components=54, LCC=98, mean_degree=3.54, median_degree=2.0
- N_exp_strict_experimental_ge400: edges=81, retention=10.8%, nonisolated_nodes=59, isolated_nodes=136, components=146, LCC=27, mean_degree=0.83, median_degree=0.0
- N_exp_strict_experimental_ge700: edges=53, retention=7.0%, nonisolated_nodes=39, isolated_nodes=156, components=166, LCC=9, mean_degree=0.54, median_degree=0.0
- N_exp_db_recomputed_ge400: edges=391, retention=52.0%, nonisolated_nodes=146, isolated_nodes=49, components=59, LCC=53, mean_degree=4.01, median_degree=2.0
- N_exp_db_recomputed_ge700: edges=237, retention=31.5%, nonisolated_nodes=120, isolated_nodes=75, components=90, LCC=45, mean_degree=2.43, median_degree=1.0

## Notes
- Subset combined scores use prior p=0.041 with prior removal, probabilistic channel combination, and prior re-addition. These are channel-subset sensitivity recomputation scores and are not claimed to be a byte-exact reproduction of STRING full combined_score.
- No final threshold is recommended in this Step 0 audit.
