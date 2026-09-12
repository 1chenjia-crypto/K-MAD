# Integrated audit — channel reconstruction and the Full_recombined control

Supersedes `01_INPUT_AND_CHANNEL_AUDIT.md` for the reconstruction rule and the comparator
choice. The earlier document is kept unchanged; its numbers were produced with round-half
and are superseded, not deleted. Current results are under `v2_floor/`.

## 1. Formula completeness and score scale

Every channel and `combined_score` in `9606.protein.links.detailed.v12.0.txt` is an integer
on 0–1000 (`combined_score` minimum 150, maximum 999). The formula divides by 1000 before the
prior correction and multiplies back afterwards:

    s'_c = max(0, (s_c/1000 − p)/(1 − p))     S' = 1 − Π_c (1 − s'_c)     S = S'(1 − p) + p

with p = 0.041. Seven channels enter it: neighborhood, fusion, cooccurence, coexpression,
experimental, database, textmining. No channel is omitted and none is weighted.

**Monotonicity check.** Dropping a non-negative channel can never raise the recombined score.
Over all 13,715,404 edges the six-channel reconstruction exceeds the seven-channel
reconstruction in **0** cases, maximum excess 0. The implementation is consistent with the
formula.

## 2. Rounding — the earlier build used the wrong rule

STRING publishes integers. Which rule reproduces them:

| rule | exact match | within ±1 | max \|diff\| | mean \|diff\| |
|---|---:|---:|---:|---:|
| round-half (used in the first build) | 50.34% | 99.909% | 2 | 0.497 |
| **truncation (floor)** | **83.28%** | **99.9985%** | 2 | **0.167** |
| ceil | 13.26% | 92.87% | 3 | 0.939 |

STRING truncates. The consequence at the threshold is not cosmetic:

| | round-half | truncation |
|---|---:|---:|
| edges disagreeing with the published ≥ 700 status | 860 | 260 |
| …of which published < 700 but reconstructed ≥ 700 | **860** | 154 |
| …of which published ≥ 700 but reconstructed < 700 | **0** | 106 |

Round-half produced a **one-sided** bias that pushed edges upward across the threshold;
truncation leaves a small two-sided residual. All results were rebuilt with truncation
(`v2_floor/`).

No rule reproduces the published integers exactly, because STRING computes at a different
internal precision. A residual of ±1–2 units is unavoidable, and that is the reason the
comparator choice in §4 matters.

## 3. The "gained" edges

First build: 18 edges below 700 under the published score reached ≥ 700 after text mining was
removed — which is impossible if the reconstruction is monotone.

Resolved: **all 18 carry text-mining = 0**, published score exactly 699, and both the
six-channel and seven-channel reconstructions give exactly 700. They cross the threshold
because the reconstruction sits one unit above the published value, not because removing a
channel added evidence. Under truncation this drops to 6 edges against the published score,
and to **0 against the recombined Full comparator**, where the two sides share a
reconstruction and monotonicity holds exactly.

## 4. Where melanoma's Full and Full_recombined diverge

Stage by stage, under truncation:

| stage | HCC | colorectal adenocarcinoma | melanoma |
|---|---|---|---|
| 1 candidate edge set | identical | identical | identical |
| 1 candidate score values | 7,324 edges differ by ≤ 1 | 12,846 differ | 31,490 differ |
| 2 **≥ 700 filter** | **identical** | 1 edge differs | **3 edges differ** (1 published-only, 2 recombined-only) |
| 3 node-priority core | identical | differs | differs |
| 4 DEWR network | identical | **identical** (124 n / 526 e) | **differs** (491 n / 1,795 e vs 491 n / 1,797 e) |
| 5 partition and result | identical, 0.4225 | identical, 0.3636 | **differs, 0.2407 vs 0.2311** |

**The divergence originates at the ≥ 700 confidence filter**, from a handful of edges whose
reconstructed score lands on the other side of the threshold; it then propagates through node
prioritisation into the DEWR network and the partition. Truncation reduced melanoma from ten
such edges to three, but three is still enough to move the melanoma partition. HCC and
colorectal adenocarcinoma are unaffected at the level of the final result.

## 5. Comparator choice

Because the reconstruction cannot be bit-identical to the published score, a Full branch that
uses the published score and a no-text branch that uses a reconstruction differ by two things
at once. The primary contrast therefore uses **Full_recombined**, which passes through the
same reconstruction as the no-text branch, so the only difference is the removed channel.
**Full_published** is retained as the control that ties the experiment to the frozen main
analysis, and both are reported in full (`v2_floor/tables/T3_full_vs_notext_significance.tsv`).

Control status of Full_published, all exact: candidate PPI reproduces the frozen K-Agent file
byte for byte in all three scenarios (SHA-256 identical); node-priority core 213/864,
236/1239, 613/2540; DEWR network 195/752, 124/526, 491/1795; supported fraction 0.4225,
0.3636, 0.2407 — the main-analysis values.

## 6. Recorded limitation

`links.full` is not present locally, so direct and homology-transferred text-mining evidence
cannot be separated. In `links.detailed` each channel already merges the two, so removing the
text-mining column removes both — which is what a channel-removal analysis should do, but it
means "direct text mining only" cannot be tested here. No approximation was substituted.
