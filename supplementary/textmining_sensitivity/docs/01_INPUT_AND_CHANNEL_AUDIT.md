# Input and channel-reconstruction audit

## 1. What STRING resources exist here

| item | value |
|---|---|
| channel-resolved file | `STRING_local/9606.protein.links.detailed.v12.0.txt`, 13,715,404 rows |
| SHA-256 | `4587c8c1df62c91e2f6af06e6039e84579455e4a94cd44a96c89075ac19d6451` |
| identifier map | `9606.protein.info.v12.0.txt`, SHA-256 `a65e5274…d0a7ad` |
| release / species | v12.0, 9606 *Homo sapiens* |
| channels present | neighborhood, fusion, cooccurence, coexpression, experimental, database, textmining |
| **`links.full` present?** | **no** |
| symbol-level table the pipeline reads | `human_string_all.tsv` (gene1, gene2, combined_score), built from the detailed file by `STRING_local/string_all.py` |

All 13,715,404 rows map to gene symbols, so no interaction is lost at the mapping step.

## 2. Why the obvious removal methods are wrong

STRING does not form `combined_score` additively, so **deleting the text-mining column,
subtracting it from `combined_score`, or dropping every edge that carries any text-mining
evidence are all invalid.** The third would also discard interactions that have strong
experimental support and merely happen to be mentioned in the literature as well.

The documented combination removes a random prior *p* from each channel, combines the
corrected channel probabilities as independent evidence, and adds the prior back:

    s'_c = max(0, (s_c − p) / (1 − p))
    S'   = 1 − Π_c (1 − s'_c)
    S    = S' · (1 − p) + p                    with p = 0.041

**This was validated, not assumed.** Recombining all seven channels and comparing with the
published `combined_score` over the whole file:

| check | result |
|---|---|
| exact match | 50.3% of edges |
| within ±1 (score units of 1000) | **99.91%** |
| maximum absolute difference | **2** |
| median absolute difference | 0 |

The residual is rounding. The same procedure over the six non-text-mining channels is
therefore a valid reconstruction, and it is the one used.

## 3. Transferred evidence — what can and cannot be separated

In `links.detailed` each channel score already merges direct and homology-transferred
evidence. Dropping the text-mining column therefore removes **direct and transferred
text-mining together**, which is what a channel-removal analysis should do.

**The gap, recorded rather than worked around:** because `links.full` is not available
locally, direct and transferred text-mining cannot be separated. An analysis that needed
"direct text mining only", or that needed to check whether transferred evidence in the other
six channels was itself seeded by text mining in another organism, cannot be done with the
files present. No approximation was substituted for it.

## 4. Effect of the removal on the interactome

At the ≥ 700 threshold used throughout, over the whole human network:

| | edges |
|---|---:|
| Full STRING | 473,860 |
| STRING without text mining | 266,562 |
| retained by both | 266,544 |
| lost | **207,316 (43.8%)** |
| gained | 18 |

Text mining supports close to half of the high-confidence human interactome.

## 5. Per-scenario candidate networks, and the control

The candidate PPI is the STRING subgraph induced on that scenario's DEG gene list; the
≥ 700 filter is applied downstream, as in the frozen pipeline.

| scenario | branch | undirected edges | nodes | edges ≥ 700 | reproduces the frozen file |
|---|---|---:|---:|---:|---|
| HCC | Full (published) | 19,557 | 543 | 1,070 | **yes, SHA-256 identical** |
| HCC | Full (recombined) | 19,557 | 543 | 1,070 | — |
| HCC | no text mining | 19,557 | 543 | **570 (53.3%)** | — |
| CRC | Full (published) | 36,823 | 821 | 1,532 | **yes, SHA-256 identical** |
| CRC | Full (recombined) | 36,823 | 821 | 1,535 | — |
| CRC | no text mining | 36,823 | 821 | **382 (24.9%)** | — |
| melanoma | Full (published) | 85,552 | 1,549 | 3,299 | **yes, SHA-256 identical** |
| melanoma | Full (recombined) | 85,552 | 1,549 | 3,309 | — |
| melanoma | no text mining | 85,552 | 1,549 | **1,462 (44.3%)** | — |

**The reconstruction step is not perfectly neutral.** The ±1 rounding moves 0 edges across
the threshold in HCC, 3 in CRC and 10 in melanoma. In melanoma that is enough to change the
final partition, so both Full comparators are carried through and reported
(`tables/T3b_full_comparator_sensitivity.tsv`).

## 6. Downstream stages re-run, and the controls they passed

Everything from the confidence filter onwards depends on which edges survive, so node
prioritisation, the DEWR topology and evidence components, GAT training, fusion and Leiden
were all re-run per branch. K-Agent outputs were reused unchanged: embeddings, the semantic
prior and the sentence evidence do not depend on the STRING channel composition.

Full-branch controls, all exact:

| scenario | candidate ≥700 | node-priority core | DEWR network | frozen values |
|---|---|---|---|---|
| HCC | 352 n / 1,070 e | 213 n / 864 e | 195 n / 752 e | identical |
| CRC | 457 n / 1,532 e | 236 n / 1,239 e | 124 n / 526 e | identical |
| melanoma | 1,075 n / 3,299 e | 613 n / 2,540 e | 491 n / 1,795 e | identical |

The DEWR component check (frozen `W_final` reproduced from the frozen components) is ≤ 1.2e-07
on every branch. The Full branch also reproduces the main analysis end to end: supported
fraction 0.4225 (HCC), 0.3636 (CRC), 0.2407 (melanoma), matching `revision_main_analysis`.
