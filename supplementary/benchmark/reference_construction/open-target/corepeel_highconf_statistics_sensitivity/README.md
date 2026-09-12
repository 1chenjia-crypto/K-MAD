# Core&Peel-style benchmark statistics and sensitivity

Adds uncertainty quantification and robustness checks to the frozen six-method benchmark.
Bootstrap iterations: 2000
Bootstrap seed: 20260827
Primary reference: local_highconf_ge1_source
Primary pathway support threshold: at least 2 disease genes per significant Reactome pathway.

Notes:
- Wilson and Fisher/two-proportion tests treat significant pathways as independent.
- Module bootstrap resamples modules and recomputes BH FDR as a dependence-aware robustness check.
- Multi-seed, GAT on/off, and feedback on/off are audited as unavailable unless new frozen runs are generated.
