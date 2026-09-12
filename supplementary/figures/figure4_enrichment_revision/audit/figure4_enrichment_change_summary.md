# Corrected vs historical enrichment — impact summary

Historical background: a single fixed ~20,000-gene constant for every database (Enrichr default; no `background=` was passed). Corrected: the database-specific gene union of each local GMT (GO BP 14,697; KEGG 8,078; Hallmark 4,383).

**Overall: 1914 significant terms under the historical background -> 1309 corrected (-31.6%).**

| Module | Database | legacy sig | corrected sig | remains | loses | newly |
|---|---|---|---|---|---|---|
| CYP/xenobiotic detoxification module | GO_BP | 62 | 57 | 57 | 5 | 0 |
| CYP/xenobiotic detoxification module | KEGG | 26 | 21 | 21 | 5 | 0 |
| CYP/xenobiotic detoxification module | Hallmark | 3 | 3 | 3 | 0 | 0 |
| Chemokine recruitment module | GO_BP | 342 | 258 | 258 | 84 | 0 |
| Chemokine recruitment module | KEGG | 32 | 16 | 16 | 16 | 0 |
| Chemokine recruitment module | Hallmark | 5 | 4 | 4 | 1 | 0 |
| Cell-cycle execution module | GO_BP | 121 | 102 | 102 | 19 | 0 |
| Cell-cycle execution module | KEGG | 12 | 7 | 7 | 5 | 0 |
| Cell-cycle execution module | Hallmark | 10 | 4 | 4 | 6 | 0 |
| Stress-responsive transcription module | GO_BP | 246 | 118 | 118 | 128 | 0 |
| Stress-responsive transcription module | KEGG | 53 | 21 | 21 | 32 | 0 |
| Stress-responsive transcription module | Hallmark | 12 | 5 | 5 | 7 | 0 |
| ECM/fibrosis/invasion module | GO_BP | 278 | 153 | 153 | 125 | 0 |
| ECM/fibrosis/invasion module | KEGG | 15 | 5 | 5 | 10 | 0 |
| ECM/fibrosis/invasion module | Hallmark | 12 | 5 | 5 | 7 | 0 |
| GH-IGF/JAK-STAT signaling module | GO_BP | 202 | 155 | 155 | 47 | 0 |
| GH-IGF/JAK-STAT signaling module | KEGG | 22 | 15 | 15 | 7 | 0 |
| GH-IGF/JAK-STAT signaling module | Hallmark | 5 | 0 | 0 | 5 | 0 |
| Amino acid/one-carbon/tryptophan metabolism module | GO_BP | 67 | 58 | 58 | 9 | 0 |
| Amino acid/one-carbon/tryptophan metabolism module | KEGG | 18 | 11 | 11 | 7 | 0 |
| Amino acid/one-carbon/tryptophan metabolism module | Hallmark | 3 | 0 | 0 | 3 | 0 |
| Epithelial/ductular marker module | GO_BP | 50 | 42 | 42 | 8 | 0 |
| Epithelial/ductular marker module | KEGG | 0 | 0 | 0 | 0 | 0 |
| Epithelial/ductular marker module | Hallmark | 1 | 0 | 0 | 1 | 0 |
| Lipoprotein/cholesterol remodeling module | GO_BP | 83 | 69 | 69 | 14 | 0 |
| Lipoprotein/cholesterol remodeling module | KEGG | 1 | 1 | 1 | 0 | 0 |
| Lipoprotein/cholesterol remodeling module | Hallmark | 0 | 0 | 0 | 0 | 0 |
| Bile acid/sterol transport module | GO_BP | 66 | 53 | 53 | 13 | 0 |
| Bile acid/sterol transport module | KEGG | 7 | 3 | 3 | 4 | 0 |
| Bile acid/sterol transport module | Hallmark | 1 | 1 | 1 | 0 | 0 |
| Checkpoint regulation module | GO_BP | 88 | 69 | 69 | 19 | 0 |
| Checkpoint regulation module | KEGG | 31 | 26 | 26 | 5 | 0 |
| Checkpoint regulation module | Hallmark | 7 | 0 | 0 | 7 | 0 |
| Glycerolipid/monoacylglycerol metabolism module | GO_BP | 20 | 20 | 20 | 0 | 0 |
| Glycerolipid/monoacylglycerol metabolism module | KEGG | 9 | 7 | 7 | 2 | 0 |
| Glycerolipid/monoacylglycerol metabolism module | Hallmark | 4 | 0 | 0 | 4 | 0 |

**Newly significant terms: 0.** The corrected universes are all smaller than 20,000, which raises every hypergeometric P value, so the corrected significant set is a strict subset of the historical one. Nothing gains significance.

Largest adjusted-P shifts (corrected minus legacy, log10 units), terms significant historically:

| Module | Database | Term | legacy BH | corrected BH | log10 shift |
|---|---|---|---|---|---|
| Stress-responsive transcription module | Hallmark | TNF-alpha Signaling via NF-kB | 1.04e-25 | 3.21e-16 | +9.49 |
| Cell-cycle execution module | Hallmark | G2-M Checkpoint | 2.23e-24 | 5.43e-16 | +8.39 |
| CYP/xenobiotic detoxification module | KEGG | Chemical carcinogenesis | 1.62e-24 | 2.19e-18 | +6.13 |
| Cell-cycle execution module | Hallmark | E2F Targets | 1.05e-14 | 8.53e-09 | +5.91 |
| CYP/xenobiotic detoxification module | KEGG | Metabolism of xenobiotics by cytochrome P450 | 6.76e-28 | 2.6e-22 | +5.58 |
| CYP/xenobiotic detoxification module | KEGG | Drug metabolism | 1.02e-25 | 3.8e-20 | +5.57 |
| Cell-cycle execution module | Hallmark | Mitotic Spindle | 4.25e-13 | 1.02e-07 | +5.38 |
| CYP/xenobiotic detoxification module | KEGG | Retinol metabolism | 2.74e-24 | 2.58e-19 | +4.97 |
| Chemokine recruitment module | KEGG | Chemokine signaling pathway | 6.88e-18 | 2.19e-13 | +4.50 |
| CYP/xenobiotic detoxification module | KEGG | Steroid hormone biosynthesis | 1.36e-22 | 4.11e-18 | +4.48 |
| Chemokine recruitment module | KEGG | Cytokine-cytokine receptor interaction | 1.32e-15 | 3.83e-11 | +4.46 |
| Chemokine recruitment module | KEGG | Viral protein interaction with cytokine and cytokine | 3.75e-19 | 5.89e-15 | +4.20 |
