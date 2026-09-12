# Manuscript Wording Guidance For Reviewer Benchmark

## Recommended Main Result Wording

Using a prespecified high-confidence Open Targets reference and a Core&Peel-style
pathway validation strategy, K-MAD showed the numerically highest fraction of
HCC-supported Reactome pathways among the six tested methods. The same trend was
observed for the cirrhosis transition-context reference. However, pairwise
proportion tests and module-bootstrap confidence intervals did not support a
claim of statistically significant outperformance.

## Recommended Ablation Wording

In the A0-A6 ablation benchmark, the full K-MAD model showed a modest numerical
increase over the topology-only DEWR variant in both HCC-supported and
cirrhosis-supported pathway fractions. This supports a contribution of semantic
disease knowledge relative to topology-only weighting, while indicating that the
full model should be interpreted as an integrated design rather than as the
single best variant on every individual benchmark metric.

## Avoid

- "K-MAD significantly outperformed all baselines"
- "K-MAD consistently outperformed all ablations"
- "Each component removal reduced performance"
- "Open Targets direct associations" for the local web-export TSV benchmark
- "canonical cores" unless specifically defined and justified
- "prognostic relevance" unless backed by survival or outcome analysis

## Prefer

- "numerically highest supported fraction"
- "higher supported fraction in the primary point estimate"
- "trend observed under the high-confidence reference"
- "modest numerical increase over topology-only DEWR"
- "local Open Targets web-export high-confidence evidence subset"
- "external disease-knowledge support"

## Feedback And GAT Handling

No explicit frozen GAT on/off or MACP feedback on/off benchmark output was found
in the current result tree. Unless dedicated contrasts are generated, GAT and
feedback should not be presented as directly ablated components in the revised
benchmark. If MACP feedback did not trigger in the main analysis, describe it as
an optional safeguard or proposed capability rather than as a demonstrated source
of the reported benchmark gains.
