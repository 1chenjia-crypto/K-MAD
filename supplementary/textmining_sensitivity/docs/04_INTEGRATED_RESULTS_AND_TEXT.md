# Integrated results and replacement text

Supersedes `02_RESULTS_AND_TEXT.md`, which is kept unchanged. Numbers come from `v2_floor/`
(truncation rule) with **Full_recombined as the primary comparator** and Full_published as
the control. Not merged into the manuscript.

## 1. Results

| scenario | branch | DEWR network | modules | genes assigned | supported / significant | fraction |
|---|---|---|---:|---:|---|---|
| HCC | Full (published, control) | 195 n / 752 e | 12 | 193 | 109 / 258 | 0.4225 |
| HCC | **Full (recombined, primary)** | 195 n / 752 e | 12 | 193 | 109 / 258 | 0.4225 |
| HCC | no text mining | 116 n / 401 e | 11 | 110 | 101 / 245 | 0.4122 |
| CRC | Full (published, control) | 124 n / 526 e | 12 | 118 | 56 / 154 | 0.3636 |
| CRC | **Full (recombined, primary)** | 124 n / 526 e | 12 | 118 | 56 / 154 | 0.3636 |
| CRC | no text mining | 66 n / 96 e | 10 | 52 | 54 / 162 | 0.3333 |
| melanoma | Full (published, control) | 491 n / 1,795 e | 20 | 479 | 103 / 428 | 0.2407 |
| melanoma | **Full (recombined, primary)** | 491 n / 1,797 e | 20 | 479 | 101 / 437 | 0.2311 |
| melanoma | no text mining | 323 n / 728 e | 28 | 285 | 120 / 502 | 0.2390 |

**Supported-pathway fraction, primary comparator.** Differences (no text − Full) are −0.010
(HCC), −0.030 (colorectal adenocarcinoma) and **+0.008 (melanoma)**; Fisher exact, BH = 0.86
for all three within this family of three. The direction is not consistent across scenarios,
and with these counts the comparison cannot distinguish a difference of this size from none.
Against the published control the corresponding differences are −0.010, −0.030 and −0.002,
BH = 1.00.

**Network and module coverage.** The reconstructed network loses 40.5% of its nodes in HCC,
46.8% in colorectal adenocarcinoma and 34.2% in melanoma; edges fall by 46.7%, 81.7% and
59.4%. Genes assigned to modules fall from 193 to 110, 118 to 52 and 479 to 285. **In
colorectal adenocarcinoma the network is reduced to 66 nodes and 96 edges and 52 genes are
assigned to ten modules**; module sizes there are close to the minimum retained size of three,
and the partition is reported as such rather than compared on equal footing with the others.

**Which pathways are recovered** (primary comparator):

| scenario | found by both | Full only | no-text only |
|---|---|---|---|
| HCC | 193 (45.1% supported) | 65 (33.8%) | 52 (26.9%) |
| CRC | 89 (22.5%) | 65 (55.4%) | 73 (46.6%) |
| melanoma | 359 (26.5%) | 78 (7.7%) | 143 (17.5%) |

The aggregate fraction and the recovered set behave differently. In colorectal adenocarcinoma
fewer than half the significant pathways are common to both branches. In melanoma the
pathways unique to the Full branch have the lowest supported fraction of any set (7.7%) and
those unique to the no-text branch a higher one (17.5%), so the small aggregate difference is
the net of offsetting changes rather than recovery of the same pathways.

**Partition agreement** (primary comparator): adjusted Rand index 0.627 (HCC), 0.434 (CRC),
0.434 (melanoma) over genes present in both networks with unassigned genes given singleton
labels; 0.663, 0.503 and 0.469 over genes assigned in both branches. NMI is 0.779/0.808,
0.758/0.754 and 0.725/0.719. Both scopes are reported; the second is always the more
favourable and is not reported alone.

## 2. Replacement Supplementary Methods

> **STRING text-mining channel sensitivity.** STRING combines evidence channels
> multiplicatively after removing a random prior, so the text-mining channel cannot be removed
> by deleting a column, subtracting a score, or discarding every edge that carries any
> text-mining evidence. Each retained channel score was prior-corrected as
> s′ = max(0, (s − p)/(1 − p)) with p = 0.041, the corrected values were combined as
> 1 − Π(1 − s′), the prior was restored, and the result truncated to an integer. Truncation
> rather than rounding was established empirically: over all 13,715,404 human interactions,
> recombining the seven channels reproduces the published combined score exactly for 83.3% of
> edges and to within one unit for 99.9985% under truncation, against 50.3% and 99.91% under
> rounding, and rounding introduces a one-sided bias at the confidence threshold. A residual
> of one to two units remains under any rule because STRING computes at a different internal
> precision.
>
> Because of that residual, the primary comparison is between two branches that pass through
> the same reconstruction — all seven channels versus the six non-text-mining channels — so
> that the contrast isolates the removed channel. The frozen main-analysis network, built from
> the published combined score, is carried as a control; it reproduces the frozen candidate
> network, node-priority core and DEWR network exactly in all three scenarios. In melanoma the
> reconstruction residual moves three edges across the confidence threshold, which propagates
> into the node-priority core and the final partition; that is why the control and the primary
> comparator differ there and both are reported.
>
> In `9606.protein.links.detailed` each channel score already merges direct and
> homology-transferred evidence, so removing the text-mining column removes both. The
> `links.full` file, which would separate them, was not available and no approximation was
> substituted.
>
> The recomputed score was thresholded at 700 and the pipeline re-run from that point:
> candidate network induction, node prioritisation, the DEWR topology and evidence components,
> graph-attention refinement (seed 42), fusion and Leiden clustering (seed 42, resolution 1.5,
> minimum module size 3). K-Agent outputs were reused unchanged. Enrichment resources,
> background, thresholds and the disease-support definition were unchanged. The three
> Full-versus-no-text comparisons form their own Benjamini–Hochberg family.

## 3. Replacement Results paragraph

> Removing the STRING text-mining channel reduced the reconstructed network by 34–47% of its
> nodes and 47–82% of its edges, and the genes assigned to modules by 43%, 56% and 41% in HCC,
> colorectal adenocarcinoma and melanoma. The supported-pathway fraction changed by −0.010,
> −0.030 and +0.008; the direction was not consistent across scenarios and with these counts
> the comparisons cannot resolve differences of this size (Fisher exact, BH = 0.86 for all
> three). The recovered pathway sets and the partitions did change: adjusted Rand indices were
> 0.43–0.63, fewer than half the significant pathways were common to both branches in
> colorectal adenocarcinoma, and in melanoma the small aggregate difference was the net of
> offsetting gains and losses, with the Full-only pathways the least disease-supported of any
> set. In colorectal adenocarcinoma the reconstructed network was reduced to 66 nodes and 96
> edges, and that scenario is reported as a boundary case (Supplementary Figure Sx,
> Supplementary Tables Sx1–Sx5).

## 4. Replacement response text

> **Reviewer 2, Major Concern 2 — literature evidence appearing on both sides.**
>
> We quantified the contribution of the STRING text-mining channel rather than assert that it
> is small, and we validated the removal procedure before using it. STRING combines channels
> multiplicatively after removing a random prior, so we recomputed the confidence score from
> the remaining six channels using that procedure. Recombining all seven channels reproduces
> the published combined score exactly for 83.3% of the 13.7 million human interactions and to
> within one unit for 99.9985%; we also determined that STRING truncates rather than rounds,
> since rounding introduces a one-sided bias at the confidence threshold.
>
> Because a one- to two-unit residual is unavoidable, our primary comparison places the same
> reconstruction on both sides — seven channels versus six — so that only the removed channel
> differs. The frozen main-analysis network is carried as a control and reproduces the frozen
> candidate network, node-priority core and DEWR network exactly in all three scenarios. In
> melanoma the residual moves three edges across the threshold, which changes the node-priority
> core and the final partition; we report the control and the primary comparator separately
> rather than average over that difference.
>
> Text mining supports a large share of the high-confidence human interactome: at our threshold
> 473,860 edges become 266,358. We re-ran every stage that depends on which edges survive.
>
> **What did not change detectably.** The supported-pathway fraction differs by −0.010, −0.030
> and +0.008 across the three scenarios, with BH = 0.86 for all three. The direction is not
> consistent and the comparison is not powered to resolve differences of this size, so we draw
> no conclusion about the aggregate metric in either direction.
>
> **What did change.** The network loses 34–47% of its nodes and module gene coverage falls by
> 43%, 56% and 41%. The partitions agree only partly (adjusted Rand 0.43–0.63). The recovered
> pathway sets turn over substantially: in colorectal adenocarcinoma fewer than half the
> significant pathways are shared, and in melanoma the near-equal aggregate fraction results
> from offsetting changes rather than from the same pathways being recovered. In colorectal
> adenocarcinoma the reconstructed network is reduced to 66 nodes and 96 edges, and we present
> that scenario as a boundary case.
>
> **What this does not establish.** The experiment isolates one STRING evidence channel. The
> K-Agent literature semantics — the disease corpus, the embeddings and the semantic prior —
> are retained in both branches, so it does not remove literature evidence from the framework
> and does not resolve the circularity the Reviewer raises. We have described the affected
> evaluations as characterisation rather than independent validation. Separating direct from
> homology-transferred text mining would require STRING's `links.full` file, which we did not
> have; we state that limitation rather than approximate it. We have not extended these results
> to the downstream expression, correlation or survival analyses, which were computed on the
> Full-STRING partition; module membership changes under the no-text branch, so we make no
> claim that those results are unaffected.

## 5. Provenance of the earlier HCC sensitivity numbers

The submitted Supplementary figure reported HCC 102/237 (Full) versus 124/306 (no text
mining), Δ −0.025, ARI 0.261 / 0.636, NMI 0.585 / 0.784. Those came from the earlier pipeline,
before the sparse semantic term was re-implemented and before graph-attention refinement was on
the primary path, and from a differently built no-text branch. They are a historical record and
**must not be presented as output of the current pipeline.** Current values: 109/258 versus
101/245, Δ −0.010, ARI 0.627 / 0.663, NMI 0.779 / 0.808.

## 6. What was superseded within this experiment

`resources/`, `runs/`, `tables/`, `figure/`, `docs/01`, `docs/02` are the first build
(round-half, Full_published as the only comparator). They are retained unchanged. `v2_floor/`
and `docs/03`, `docs/04` are current.
