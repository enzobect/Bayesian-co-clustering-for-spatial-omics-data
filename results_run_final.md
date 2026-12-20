# Results of the final run (β sweep), 18/12/2026

Full log: `logs/final_2026-12-18_16-55-36.log`. Tables in [`../posterior_loss_final/`](../posterior_loss_final/), figures in [`../figures_final/`](../figures_final/).

## Summary

- **No value of β converges.** Within the first ~100 iterations, each of the 4 chains of every β settles on a different partition and never leaves it.
  - Agreement between chains (ARI) of 0.47-0.64.
  - Median R-hat of μ between 21 and 74, no block below 1.1.
- **β only controls how compact the map is.** The fraction of neighbours with the same label rises from 0.43 (β = 2) to 0.68 (β = 33).
- **The number of spot clusters is not estimated.** It is always at the cap R = 20 set by the model.
- **β does not improve the fit to the data.** The Moran's I of the residuals stays around 0.30-0.33 for every β, against 0.70 on the data.
- **The diagnostics cannot be used to choose β.** It can only be chosen for interpretability.
- **The main problem is that the chains get stuck, not the value of β.**

## Settings

| | |
|---|---|
| Data | Visium HD, human ovarian carcinoma tissue: 124,504 hexagonal bins × 500 genes (top by variance), log1p + global centering |
| Model | normal co-clustering with NIG prior (μ₀ = 0, λ = 1, α₀ = 1, β₀ = 1), Potts on the spots (6 neighbours), multinomial on the genes, horseshoe shrinkage |
| Cluster caps | R = 20 spot clusters, K = 20 gene clusters |
| β | 2, 5, 10, 20, 33 (critical β of the prior alone, 20-state Potts on the triangular lattice: 1.1) |
| Chains | 4 per β, 3000 iterations, GPU sampler (RTX 4060) |
| Post-processing | 50% burn-in, thin 10 (150 draws per chain), SALSO (VI loss) and relabelling |

**Run times:**
- sampler: 53 min in total (16:55 → 17:48);
- colormap for every chain: 67 min;
- colormap for the merged chains: 1 h 44 min;
- caterpillar, beta_sweep and convergence: about 2 min;
- total: 3 h 45 min.

## 1. Convergence between chains

Source: `convergence_summary.csv` and [`convergence_vs_beta.png`](../figures_final/convergence_vs_beta.png).

| β | spot ARI (mean / min) | gene ARI (mean / min) | blocks | R-hat μ (median / max) | R-hat < 1.1 |
|---|---|---|---|---|---|
| 2 | 0.60 / 0.49 | 0.65 / 0.56 | 266 | 48 / 233 | 0% |
| 5 | 0.62 / 0.53 | 0.59 / 0.52 | 240 | 54 / 266 | 0% |
| 10 | 0.64 / 0.54 | 0.53 / 0.44 | 260 | 74 / 596 | 0% |
| 20 | 0.61 / 0.54 | 0.56 / 0.51 | 260 | 21 / 198 | 0% |
| 33 | 0.47 / 0.42 | 0.65 / 0.60 | 280 | 60 / 462 | 0% |

**What the caterpillar plots show** (`states_beta*_merged_caterpillars.png`):
- μ, σ² and the block sizes stabilise at once, but every chain at different values.
- There are only a few step-like jumps. For example, in chain 3 of β = 20 a gene cluster empties around iteration 300 and fills again around 1600. It is the only chain with a non-negligible VI loss: 0.58 on the spots and 0.22 on the genes.

**Interpretation:**
- The huge R-hat values come from different modes in the chains, not from too few iterations.
- With β = 33 the agreement on the spots gets worse: a stronger Potts makes it even harder to leave the solution where a chain stops.
- The earlier test sweep (3000 iterations) gave similar values: R-hat 20-600, ARI 0.47-0.64. More iterations or more chains do not solve the problem.

## 2. Effect of β

Source: `beta_summary.csv` and [`beta_sweep.png`](../figures_final/beta_sweep.png). Values are medians over the 4 chains.

| β | spot clusters (SALSO) | gene clusters (SALSO) | spot VI loss within a chain | neighbours with the same label |
|---|---|---|---|---|
| 2 | 19.5 | 16.5 | 0.18 | 0.43 |
| 5 | 20 | 14 | 0.17 | 0.47 |
| 10 | 20 | 17 | 0.14 | 0.53 |
| 20 | 20 | 15.5 | 0.14 | 0.62 |
| 33 | 20 | 17 | 0.08 | 0.68 |

**Spots:**
- The number of clusters is always at the cap R = 20. SALSO warns that `maxNClusters` constrains the choice, so the number of spot clusters is set by R.
- Even with β = 33, i.e. 30 times the critical β, only 68% of neighbours share a label. With 500 genes per spot the likelihood weighs much more than the Potts term, which is at most 6β.

**Genes and partitions:**
- There are 13 to 18 gene clusters out of K = 20, and they vary more between chains than between values of β.
- Within a chain the gene partition does not move: the VI loss is about 0 in 17 chains out of 20.
- SALSO and relabelling agree on every single chain, with ARI ≥ 0.99, because the chains do not move.

## 3. Merged chains

| β | spot clusters | spot VI loss | gene VI loss | ARI SALSO vs relabel (spots) |
|---|---|---|---|---|
| 2 | 19 | 1.31 | 0.94 | 0.79 |
| 5 | 19 | 1.23 | 1.02 | 0.88 |
| 10 | 20 | 1.25 | 1.32 | 0.82 |
| 20 | 18 | 1.40 | 1.18 | 0.92 |
| 33 | 12 | 1.92 | 0.91 | 0.58 |

- The VI loss of the merged chains (1.2-1.9) is about 10 times that of a single chain: merging the chains mixes different solutions.
- These estimates show how different the chains are from each other; they are not an estimate of the partition. The single chains are what should be presented as results.

## 4. Model diagnostics

**Moran's I of the genes** (`gene_moran.csv`):
- All 500 genes have strong spatial autocorrelation. The highest is IFI6 with I = 0.86, followed by B2M, BST2, MMP11, CFB, COL11A1, MSLN, LY6E, CD74 and IFI27, all with I ≈ 0.84-0.86.
- Values are slightly higher on the transformed data than on the raw counts.

**Residuals** (merged, per β):

| β | Moran's I of the residuals (median over genes) | excess kurtosis (median over blocks) |
|---|---|---|
| 2 | 0.300 | 0.34 |
| 5 | 0.311 | 0.29 |
| 10 | 0.311 | 0.16 |
| 20 | 0.313 | 0.24 |
| 33 | 0.325 | 0.17 |

- The block structure lowers Moran's I from 0.70 (data) to 0.30, but β adds nothing: the residual rises slightly with β.
- Autocorrelation remains within the spot clusters: in chain 1 of β = 10 the median is 0.17 and 66% of the gene × cluster pairs have I > 0.1.

**Normality of the blocks** (example: chain 1 of β = 10):
- The median excess kurtosis is 0.26 and the skewness 0.16.
- However, 21% of the blocks have |kurtosis| > 1 and 23% have |skewness| > 1.
- The QQ plots are step-shaped, because the data are log1p of integer counts, and have a heavy left tail due to the zeros.

**Block posteriors** (same chain):
- The posterior sd of μ is about 0.001 and only 2 of 340 95% intervals contain 0. This uncertainty is conditional on a partition that does not move, with hundreds of thousands of values per block, and it strongly underestimates the real uncertainty, which is the one between chains.
- The horseshoe shrinkage has no effect: all weights are ≤ 0.17, almost all about 1e-6. With blocks this large the prior does not move μ.

**Sequencing depth** (`block_means` heatmap):
- Some spot clusters (3, 9 and 12 in chain 1 of β = 10) are low on every gene group, with μ ≈ -1.2. After global centering a 0 is worth about -1.29.
- These clusters probably separate spots with few counts rather than tissue types, because the data are not normalised per spot.

## Conclusions and next steps

1. **Choice of β.** The diagnostics cannot choose it, because every β gives the same fit to the data. It can be fixed for interpretability of the map, or given a prior. The latter is hard, because the normalising constant of the Potts model cannot be computed.
2. **The problem is mixing.** Proposals:
   - split-merge moves on the clusters;
   - parallel chains at different temperatures (tempering);
   - start every chain from the same partition (e.g. k-means) to see whether they stay close.
3. **Per-spot normalisation.** Per-spot centering (`"centering": "spot"`) or a normalisation by number of counts would remove the clusters due to sequencing depth.
4. **R = 20 is too low or must be justified.** With 124,504 spots the likelihood would always use more clusters.
5. **In the report:**
   - present the single chains and describe the uncertainty as variability between chains;
   - state that the uncertainty within a chain is underestimated.
