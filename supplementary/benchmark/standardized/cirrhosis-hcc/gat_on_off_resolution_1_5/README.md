# GAT ON/OFF fixed-resolution benchmark bundle

This directory organizes existing cirrhosis-HCC GAT ON/OFF rerun outputs for fair component comparison.

Policy: use only Leiden resolution=1.5 outputs. The source runs also contain best_resolution metadata
(GAT_ON=0.8, GAT_OFF=2.5), but those values are not used here for benchmark comparison.

Files:

- gat_on_resolution_1_5_modules.csv: copied from the GAT ON r=1.5 M-Agent module summary.
- gat_off_resolution_1_5_modules.csv: copied from the GAT OFF r=1.5 M-Agent module summary.
- gat_on_eagent_resolution_1_5.csv: E-Agent rows filtered to Resolution == 1.5 from the GAT ON run.
- gat_off_eagent_resolution_1_5.csv: E-Agent rows filtered to Resolution == 1.5 from the GAT OFF run.
- gat_on_off_resolution_1_5_summary.tsv: compact index and counts for this fixed-resolution bundle.
- manifest.json: source paths and policy metadata.

Membership check against main r=1.5:

- gat_off_vs_main_r1_5_membership_check.tsv confirms GAT OFF r=1.5 and the main DEWR_result_main r=1.5 have identical 12 module gene sets.
- Edge/weight metrics are not identical for every row; modules 1-2 differ in Num_Edges/Mean_Edge_Weight, so do not describe the rerun metric table as a byte-identical copy of the final main module summary.
