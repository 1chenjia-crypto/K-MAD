# Results, and replacement text

## 1. What changes and what does not

All numbers are the single main-analysis run per branch: GAT seed 42, Leiden seed 42,
resolution 1.5.

| scenario | branch | DEWR network | modules | genes assigned | supported / significant | fraction |
|---|---|---|---:|---:|---|---|
| HCC | Full | 195 n / 752 e | 12 | 193 | 109 / 258 | 0.4225 |
| HCC | no text mining | **116 n / 401 e** | 11 | **110** | 101 / 245 | 0.4122 |
| CRC | Full | 124 n / 526 e | 12 | 118 | 56 / 154 | 0.3636 |
| CRC | no text mining | **66 n / 96 e** | 10 | **52** | 54 / 162 | 0.3333 |
| melanoma | Full | 491 n / 1,795 e | 20 | 479 | 103 / 428 | 0.2407 |
| melanoma | no text mining | **323 n / 728 e** | 28 | **285** | 120 / 502 | 0.2390 |

**Stable:** the supported-pathway fraction. Differences are 0.010, 0.030 and 0.002; none is
significant (Fisher exact, BH ≥ 1.00 across the three comparisons). Using the recombined Full
comparator instead changes nothing (BH ≥ 0.86).

**Not stable:** everything about the network the modules are built from. The DEWR network
loses 34–47% of its nodes and 47–82% of its edges, and module gene coverage falls by 43%
(HCC), 56% (CRC) and 41% (melanoma). **In colorectal adenocarcinoma the reconstructed network
collapses to 66 nodes and 96 edges, and only 52 genes are assigned to modules.** Module
detection on a network that small is close to uninformative, and the colorectal result should
be read as a limit case rather than as a replication.

**Not stable:** which pathways are recovered. The similar fractions conceal substantial
turnover:

| scenario | found by both | Full only | no-text only |
|---|---|---|---|
| HCC | 193 (45% supported) | 65 (34%) | 52 (27%) |
| CRC | 89 (22%) | 65 (55%) | 73 (47%) |
| melanoma | 349 (28%) | 79 (**8%**) | 153 (15%) |

In colorectal adenocarcinoma fewer than half the significant pathways are shared. In melanoma
the pathways unique to the Full branch are the least disease-supported of any set (8%), while
the shared set is the most supported (28%) — so the near-identical overall fraction is the
result of offsetting changes, not of the same pathways being recovered.

**Partially stable:** the partition. Adjusted Rand index between the two branches is 0.63
(HCC), 0.43 (CRC) and 0.43 (melanoma) over genes present in both networks; restricting to
genes assigned in both branches gives 0.66, 0.50 and 0.47. NMI is higher throughout
(0.73–0.81), as expected when many small modules are preserved but their boundaries move.
Both scopes are reported because they answer different questions and the second is always the
more favourable.

## 2. Replacement Supplementary Methods

> **STRING text-mining channel sensitivity.** To assess how much of the reconstruction depends
> on STRING's text-mining evidence, the confidence score was recomputed from the remaining six
> channels. STRING combines evidence channels multiplicatively after removing a random prior,
> so the text-mining column was not deleted or subtracted; instead each retained channel score
> was prior-corrected as s′ = max(0, (s − p)/(1 − p)) with p = 0.041, the corrected values were
> combined as 1 − Π(1 − s′), and the prior was restored. Recombining all seven channels
> reproduced the published combined score to within one score unit for 99.91% of the 13,715,404
> human interactions (maximum difference 2), which validates the procedure; that all-channel
> recombination is also reported as a control, because in melanoma the residual rounding moves
> ten edges across the confidence threshold.
>
> In `9606.protein.links.detailed` each channel score already merges direct and
> homology-transferred evidence, so removing the text-mining column removes both. The
> corresponding `links.full` file, which would allow direct and transferred text mining to be
> separated, was not available, and no approximation was substituted.
>
> The recomputed score was thresholded at the same value of 700 and the pipeline was re-run
> from that point: candidate network induction, node prioritisation, the DEWR topology and
> evidence components, graph-attention refinement (seed 42), edge-weight fusion and Leiden
> clustering (seed 42, resolution 1.5, minimum module size 3). K-Agent outputs — embeddings,
> the semantic prior and the sentence evidence — were reused unchanged, since they do not
> depend on the STRING channel composition. The Full branch of this re-run reproduced the
> frozen candidate network, node-priority core and DEWR network exactly in all three scenarios
> and returned the same supported-pathway fractions as the main analysis. Enrichment resources,
> background, thresholds and the disease-support definition were unchanged. The three
> Full-versus-no-text comparisons form their own Benjamini–Hochberg family, separate from the
> benchmark and ablation families.

## 3. Replacement main-text sentence

> Removing the STRING text-mining channel and rebuilding the network from the remaining six
> channels reduced the reconstructed network by 34–47% of its nodes and left the
> supported-pathway fraction essentially unchanged in all three scenarios (0.422 → 0.412 in
> HCC, 0.364 → 0.333 in colorectal adenocarcinoma, 0.241 → 0.239 in melanoma; all
> non-significant). The recovered pathway sets and the partitions themselves changed
> substantially, however, with adjusted Rand indices of 0.43–0.63 and fewer than half the
> significant pathways shared in colorectal adenocarcinoma (Supplementary Figure Sx,
> Supplementary Tables Sx1–Sx5). The stability of the aggregate metric therefore does not imply
> that the same modules or the same pathways were recovered.

## 4. Replacement response text

> **Reviewer 2, Major Concern 2 — literature evidence appearing on both sides.**
>
> We have quantified the contribution of the STRING text-mining channel rather than assert
> that it is small. The channel cannot be removed by deleting a column or subtracting a score,
> because STRING combines channels multiplicatively after removing a random prior, so we
> recomputed the confidence score from the remaining six channels using STRING's documented
> procedure. We validated the procedure before using it: recombining all seven channels
> reproduces the published combined score to within one unit for 99.91% of the 13.7 million
> human interactions. We also report the all-channel recombination as a control, because in
> melanoma the residual rounding moves ten edges across the threshold and slightly changes the
> partition.
>
> Text mining supports a large share of the high-confidence human interactome: at the
> threshold we use, 473,860 edges become 266,562, a loss of 43.8%. We therefore re-ran every
> stage that depends on which edges survive — network induction, node prioritisation, the DEWR
> components, graph-attention refinement, fusion and clustering — and verified that the Full
> branch of this re-run reproduces the frozen networks and the main-analysis results exactly.
>
> **What is stable.** The supported-pathway fraction changes by 0.010, 0.030 and 0.002 in the
> three scenarios and none of the differences is significant.
>
> **What changes.** The network and the module gene coverage shrink substantially (module
> coverage −43%, −56% and −41%), the partitions only partly agree (adjusted Rand 0.43–0.63),
> and the recovered pathway sets turn over: in colorectal adenocarcinoma fewer than half the
> significant pathways are shared between branches, and in melanoma the near-identical
> aggregate fraction results from offsetting gains and losses rather than from the same
> pathways being recovered. In colorectal adenocarcinoma the reconstructed network collapses to
> 66 nodes and 96 edges, and we report that scenario as a limit case rather than as a
> replication.
>
> **What this does not show.** This experiment isolates one STRING evidence channel. The
> K-Agent literature semantics — the disease corpus, the embeddings and the semantic prior —
> are retained in both branches, so it does not remove literature evidence from the framework
> and it does not eliminate the circularity the Reviewer raises. The dependence of node
> selection and edge weighting on disease-specific literature remains, and we have described
> the affected evaluations as characterisation rather than independent validation, as
> requested. Separating direct from homology-transferred text mining would require STRING's
> `links.full` file, which we did not have; we state that limitation rather than approximate
> it.
>
> We have not extended these results to the downstream expression, correlation or survival
> analyses. Those were computed on the Full-STRING partition, and because module membership
> changes under the no-text branch we do not claim that they are unaffected.

## 5. Provenance of the earlier HCC sensitivity numbers

The submitted Supplementary figure reported an HCC text-mining sensitivity of 102/237 (Full)
versus 124/306 (no text mining), Δ fraction −0.025, with ARI 0.261 / 0.636 and NMI 0.585 /
0.784. Those values came from the earlier pipeline — before the sparse semantic term was
re-implemented and before graph-attention refinement was on the primary path — and from a
differently constructed no-text branch. They are retained as a historical record and **must
not be presented as output of the current pipeline.** The corresponding current values are
109/258 versus 101/245, Δ −0.010, ARI 0.627 / 0.663 and NMI 0.779 / 0.808.
