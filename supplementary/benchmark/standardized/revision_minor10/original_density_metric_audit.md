# BIB-26-1116 — Reviewer 2, Minor Comment 10
## Part A: audit and reproduction of the original density metric

**Manuscript not modified. Module discovery not rerun. Modules not redefined.**

---

## 1. Where the historical numbers come from

| Item | Path |
|---|---|
| Original script | `runs/PPI_verify/code/ppi_module_structure_analysis.py` |
| Historical result file | `runs/PPI_verify/module/ppi_module_structure_results/permutation_results.csv` |
| Module-level stats | `runs/PPI_verify/module/ppi_module_structure_results/module_network_stats.csv` |
| Frozen network | `runs/PPI_verify/module/dewr_main_reconstructed_edges.csv` |

## 2. The six questions that had to be settled before touching the null

### 2.1 Exact density definition

The original script defines **two** densities (lines 163–173):

```python
def compute_pair_density(n_nodes, n_edges):
    return 2.0 * n_edges / (n_nodes * (n_nodes - 1))

def compute_weighted_density(n_nodes, total_weight):
    return 2.0 * total_weight / (n_nodes * (n_nodes - 1))
```

- `PairDensity`  = 2·E_M / (|M|·(|M|−1)) — unweighted internal edge density.
- `WeightedDensity` = 2·Σw_internal / (|M|·(|M|−1)) = **sum of internal edge weights divided by the
  number of possible undirected node pairs**.

**The metric behind the reported fold-enrichment figures is `WeightedDensity`**, not the unweighted
one: the reported column is `Fold_WeightedDensity_vs_Random`, the reported P is
`Empirical_P_WeightedDensity`, and the figure generator (`plot_permutation_summary`, Figure 8c)
plots `Observed_WeightedDensity` against `Random_Mean_WeightedDensity`. `WeightedDensity` is
therefore carried forward here as the **primary** metric, exactly as specified.

### 2.2 Which network

`runs/PPI_verify/module/dewr_main_reconstructed_edges.csv` — the K-MAD reconstructed DEWR graph.
Verified on load: **195 nodes, 752 edges**, matching the frozen primary network.

### 2.3 Weighted or unweighted

Weighted. The weight column is selected by `pick_weight_col` from the preference list
`["W_final", "weight_clipped", "weight", "score_norm"]`; the edge file contains `W_final`, so
**w = `W_final`** (the full manuscript-aligned K-MAD edge weight).

### 2.4 Self-loops

**Excluded.** `read_edge_file` drops every row with `gene1 == gene2` before any statistic is
computed. The frozen edge file in fact contains no self-loops, so this rule is a no-op here, but it
is preserved verbatim.

Also preserved: undirected pairs are canonicalised (`u = min`, `v = max`) and duplicated pairs are
collapsed to a single edge **keeping the maximum weight**.

### 2.5 Denominator

`|M|·(|M|−1)/2` — the number of possible **undirected** node pairs. (Written in the code as
`2·x / (n·(n−1))`, which is the same thing.) The denominator depends only on module size, never on
the number of observed edges.

### 2.6 How the original null was sampled

```python
background = sorted(G.nodes())          # all 195 network nodes
sampled = random.sample(background, n)  # size-matched, no replacement, NOTHING else matched
```

- **Size-matched only.** No degree, strength or any other topology constraint.
- Background = the full 195-node DEWR node set.
- `N_PERMUTATION = 1000`, `RANDOM_SEED = 42`.
- `P = (1 + #(null ≥ observed)) / (1 + B)`, one-sided — the same formula the reviewer asks for.
- **Only 5 representative modules were run**, not all 12.

---

## 3. Reproduction of the historical observed densities

Recomputed from the frozen network with the definitions above
(`original_density_reproduction_check.tsv`):

| Module | n | Internal edges (hist. / repro) | Weighted density (hist. / repro) | \|Δ\| |
|---|---:|---|---|---:|
| Cell-cycle execution | 28 | 219 / **219** | 0.395688951032 / **0.395688951032** | 5.6e−17 |
| Checkpoint-brake | 6 | 7 / **7** | 0.240902418000 / **0.240902418000** | 0 |
| CYP detoxification | 30 | 152 / **152** | 0.153244320775 / **0.153244320775** | 0 |
| Stress-responsive transcription | 24 | 66 / **66** | 0.122111270000 / **0.122111270000** | 0 |
| ECM/fibrosis/invasion | 21 | 25 / **25** | 0.044465934286 / **0.044465934286** | 0 |

**The original observed density metric is reproduced exactly** (internal edge counts identical;
maximum absolute difference in weighted density 5.55 × 10⁻¹⁷, i.e. double-precision noise). The same
values also appear independently in the frozen partition file
(`revision_frozen_benchmark_r1_5_20260901/.../all_modules.csv`, columns `Internal_Density` =
PairDensity and `Weighted_Density`), giving a second, independent confirmation.

**No metric was replaced.** The degree-/strength-matched analysis in Part C/D reuses this exact
observed statistic; only the null-sampling rule changes.

---

## 4. One discrepancy that must be stated

The historical fold range recoverable from the frozen files is **2.2648 – 19.4842×**
(ECM/fibrosis/invasion → cell-cycle execution), at B = 1000, seed 42. The range quoted in the
revision task, **"2.25 – 19.29× random"**, does not correspond to any file recovered in this
workspace.

The explanation is mechanical, not a data problem: **the fold enrichment divides the fixed observed
density by a Monte-Carlo estimate of the null mean**, so the fold itself is a random quantity that
moves with B and with the seed. Reproducing the original size-matched rule at B = 10,000 with the
same seed 42 gives **2.2146 – 20.0011×** for the same five modules — same ordering, slightly
different endpoints. The "2.25–19.29" figures are consistent with a run at a different permutation
count or seed.

**Practical consequence for the manuscript: a fold enrichment quoted to two decimals from a
1000-permutation null is not a stable number and should not be quoted as though it were.** This is
an additional reason to report the null mean, SD and percentiles alongside the fold, as the reviewer
asks.

---

## 5. Historical results being re-evaluated

From `permutation_results.csv` (B = 1000, size-matched only, 5 modules):

| Module | Fold (weighted density) | Empirical P |
|---|---:|---:|
| Cell-cycle execution | 19.48 | 0.000999 |
| Checkpoint-brake | 11.70 | 0.002997 |
| CYP detoxification | 7.95 | 0.000999 |
| Stress-responsive transcription | 5.97 | 0.000999 |
| ECM/fibrosis/invasion | 2.26 | 0.035964 |

These are the claims re-tested in `density_null_summary.md` under degree- and strength-matched
nulls, extended to all 12 frozen modules and B = 10,000.
