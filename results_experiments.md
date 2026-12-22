# Results of the experiments after the final run, 19-21/12/2026

Eight experiments run with `run_experiments.ps1` (exp. 8 through `run_multistart.ps1`), to understand the problems found in the final run ([results_run_final.md](results_run_final.md)):
- the chains do not converge;
- some clusters follow sequencing depth;
- the number of spot clusters is always at the cap R.

Experiments 1-3 ran on 19/12. After the log-posterior comparison (section 5), experiments 4 and 5 ran on 20/12 to complete the picture from the k-means start. Experiments 6 and 7 ran on 21/12 to test whether the chains converge (section 6). In the afternoon of 21/12 a multi-start screening of 32 k-means starts chose the starts of experiment 8 (section 7).

Logs in `logs/`: `experiments_2026-12-19_09-44-24.log`, `experiments_2026-12-20_18-38-50.log`, `experiments_2026-12-21_11-11-41.log`, `multistart_2026-12-21_16-16-30.log` and one per experiment. Tables in `../posterior_loss_<experiment>/`, figures in `../figures_<experiment>/`.

## Summary

- **Multi-start screening finds better modes (experiment 8, section 7).**
  - 32 k-means starts were run for 1000 iterations at β = 2 and 10, and the best 4 per β for 6000.
  - The best chain is 99,000 higher than the best of exp. 6 at β = 2, and 26,000 higher at β = 10. Against the single exp. 2 start the gain is 307,000 and 230,000.
  - The screening ranking held: after 6000 iterations the 4 chains are in the same order as after 1000.
  - The chains still do not converge: they are 41,000-115,000 apart (β = 2), median R-hat about 40. Screening finds a better mode; it does not fix mixing.
- **The chains do not converge, from any start (experiments 6 and 7, section 6).**
  - Four chains started from four different k-means partitions never meet. After 6000 iterations they are in four different modes, 70,000-370,000 apart on the log-posterior. Median R-hat is about 50 and gene ARI is 0.5-0.6: as bad as from random starts.
  - The good diagnostics of exp. 2 and 4 come from the shared start, not from convergence.
  - Running longer does not help. Random chains at β = 2 do not move at all between iterations 500 and 10,000. At β = 10 they climb by 1,000-5,000 per 1,000 iterations, while they are 0.8-2 million below the best chain.
  - The mode is decided by the start: the ranking of the chains at iterations 500-1000 is already the final one, in every run.
  - The best mode found so far comes from a k-means start other than the exp. 2 one (about 200,000 higher at β = 2 and 10, 145,000 at β = 33).
- **From the same start the chains stay together.**
  - From the same start (k-means) with R = 20, the 4 chains stay in agreement at every β: ARI 0.89-0.99 and median R-hat of μ between 1.07 and 1.51.
  - From random starts the ARI is 0.4-0.9 and the R-hat between 17 and 75.
  - So the posterior has many modes, and the sampler stays in the mode it enters at the start without moving to the others.
- **The mode reached from the k-means start is much better than every mode reached from random starts** (log-posterior, section 5).
  - At the same β and R the difference is between 0.4 and 3.0 million on the log scale: the modes of the random starts have practically zero posterior probability.
  - This holds at all five β values and at both R = 20 and R = 30.
  - Almost all of the difference comes from the likelihood of the data. From random starts gene clusters are lost (13-19 of 20 remain) and never recovered.
- **With R = 30 the k-means start is not enough to hold the chains together.** The chains end up in nearby but different sub-modes (40,000-180,000 apart, median R-hat 1.2-7.3), and the gene partitions differ more between chains (ARI 0.66-0.86).
- **The number of spot clusters is not estimated.** With R = 30 the chains use 30 clusters out of 30, as with R = 20 they use 20 out of 20.
- **Per-spot centering removes part of the effect of sequencing depth.**
  - The median Moran's I of the genes drops from 0.70 to 0.49: about a third of the spatial structure of the genes was depth, common to all genes.
  - There are no longer clusters that are low on every gene. The Moran's I of the residuals, however, stays around 0.30 in every experiment.
- **β still only controls how compact the map is.** At high β mixing gets worse, from any start.

## Experiments

All eight use log1p and per-spot centering (`"centering": "spot"`), 4 chains per β, horseshoe and K = 20, and 3000 iterations except exp. 6 and 8 (6000) and 7 (10,000). Burn-in is always half the iterations. The other settings are those of the final run. The configs are in `configs/`.

| | Config | Change | β | Question |
|---|---|---|---|---|
| 1 | `exp1_spot.json` | per-spot centering (same seeds as the final run) | 2, 5, 10, 20, 33 | do the clusters that follow sequencing depth disappear? |
| 2 | `exp2_spot_kmeans.json` | + `"init": "kmeans"`: every chain starts from the same k-means partition of spots and genes | 2, 10, 33 | starting together, do the chains stay together? |
| 3 | `exp3_spot_R30.json` | + R = 30 (random start) | 2, 10, 33 | does the number of spot clusters stay at the cap? |
| 4 | `exp4_spot_kmeans_b5_20.json` | as exp. 2, other β values | 5, 20 | completes the β series from k-means (with exp. 2: 2, 5, 10, 20, 33) |
| 5 | `exp5_spot_R30_kmeans.json` | as exp. 3, with `"init": "kmeans"` | 2, 10, 33 | from k-means with R = 30: still every cluster used, better mode than exp. 3? |
| 6 | `exp6_spot_kmeans_per_chain.json` | as exp. 2, but `"init": "kmeans_per_chain"`: chain r starts from its own k-means partition (seed 20261219 + r − 1; chain 1 has the exp. 2 start); 6000 iterations | 2, 10, 33 | starting apart, do the chains meet? |
| 7 | `exp7_spot_random_long.json` | as exp. 1 (random start, same seeds), 10,000 iterations | 2, 10 | given more time, do random chains reach the k-means level? |
| 8 | `exp8_best_starts.json` (written by `run_multistart.ps1`) | as exp. 6, but `"init": "kmeans_seeds"`: the 4 best of 32 k-means starts per β, chosen by a 1000-iteration screening (`screening_kmeans_starts.json`); 6000 iterations | 2, 10 | does screening find a better mode? |

**Run times** (sampler + post-processing):

| Experiment | Sampler | Total |
|---|---|---|
| 1 | 21 min | 3 h 16 min |
| 2 | 11 min | 1 h 33 min |
| 3 | 15 min | 3 h 6 min |
| 4 | 6 min | 1 h 4 min |
| 5 | 10 min | 2 h 7 min |
| 6 | 30 min | 2 h 13 min |
| 7 | 20 min | 1 h 45 min |
| Screening (64 chains × 1000 it.) | 20 min | 22 min |
| 8 | 12 min | 1 h 26 min (1 h 56 min with screening and comparison) |

The slowest step is `colormap.jl merged`: 29-113 min per experiment.

## 1. Convergence between chains

Source: `convergence_summary.csv` and `convergence_vs_beta.png` of each experiment. In the R-hat columns the first number is the median, the second the maximum.

**Random starts:**

| β | Final run (global centering), ARI spots / genes | R-hat μ | Exp. 1 (spot), ARI spots / genes | R-hat μ | Exp. 3 (spot + R = 30), ARI spots / genes | R-hat μ |
|---|---|---|---|---|---|---|
| 2 | 0.60 / 0.65 | 48 / 233 | 0.89 / 0.62 | 36 / 238 | 0.66 / 0.53 | 35 / 475 |
| 5 | 0.62 / 0.59 | 54 / 266 | 0.75 / 0.61 | 46 / 372 | | |
| 10 | 0.64 / 0.53 | 74 / 596 | 0.75 / 0.62 | 47 / 433 | 0.75 / 0.63 | 17 / 275 |
| 20 | 0.61 / 0.56 | 21 / 198 | 0.54 / 0.62 | 54 / 471 | | |
| 33 | 0.47 / 0.65 | 60 / 462 | 0.42 / 0.78 | 45 / 323 | 0.40 / 0.62 | 35 / 302 |

From random starts no block has R-hat below 1.1, at any β.

**k-means start:**

| β | R = 20 (exp. 2 and 4), ARI spots / genes | R-hat μ | R-hat < 1.1 | R = 30 (exp. 5), ARI spots / genes | R-hat μ | R-hat < 1.1 |
|---|---|---|---|---|---|---|
| 2 | **0.98 / 0.99** | **1.07** / 12 | 56% | 0.95 / 0.86 | 1.22 / 127 | 39% |
| 5 | **0.99 / 0.99** | **1.08** / 15 | 56% | | | |
| 10 | **0.97 / 0.97** | **1.22** / 21 | 33% | 0.92 / 0.85 | 3.28 / 230 | 4% |
| 20 | **0.94 / 0.97** | **1.51** / 127 | 16% | | | |
| 33 | **0.89 / 1.00** | **1.41** / 7.7 | 14% | 0.87 / 0.78 | 7.29 / 320 | 4% |

**Interpretation:**
- From random starts each chain stops in a different mode and never moves again; neither per-spot centering nor a larger R changes this. Per-spot centering slightly improves agreement at low β (at β = 2 the spot ARI rises from 0.60 to 0.89).
- From the same start with R = 20, the chains stay in the same mode and the diagnostics become good, best at low β. Exp. 6 (section 6) shows that this is only because they share the start: from different k-means starts the diagnostics are as bad as from random ones.
- With R = 30 the same start is not enough: the chains drift apart into nearby sub-modes, especially on the genes (gene ARI 0.66-0.86), and the R-hat values grow quickly with β. More clusters seem to give the sampler more ways to split the spots and more places to get stuck.
- **This alone does not mean that the sampler converges to the posterior.** The chains from k-means explore the same mode (or nearby ones). The log-posterior comparison (section 5) shows that this mode is far better than those found from random starts. There may still be even better modes that no chain has visited.
- Even within the k-means mode the chains are not fully stationary (`figures_exp2_spot_kmeans/states_beta10_merged_caterpillars.png`). μ, σ² and the number of spots per block are still drifting slowly at iteration 3000, and one chain holds a slightly different level on some blocks.
- At high β the map is stiffer and the sampler moves less: agreement and R-hat get worse with β in every experiment.

## 2. Effect of β and number of clusters

Source: `beta_summary.csv`. Values are medians over the 4 chains; in brackets, the gene clusters of each chain.

| β | Exp. 1: spot clusters | gene clusters | neighbours with the same label | Exp. 2 + 4: spot clusters | gene clusters | neighbours with the same label | Exp. 3: spot clusters | gene clusters | neighbours with the same label | Exp. 5: spot clusters | gene clusters | neighbours with the same label |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 20 | 16 (16, 18, 16, 15) | 0.48 | 20 | 20 (all) | 0.49 | **30** | 15.5 (17, 16, 14, 15) | 0.42 | **30** | 20 (all) | 0.43 |
| 5 | 20 | 16 (16, 16, 14, 19) | 0.55 | 20 | 20 (all) | 0.55 | | | | | | |
| 10 | 20 | 16.5 (18, 16, 17, 16) | 0.63 | 20 | 20 (all) | 0.64 | **30** | 16 (17, 15, 14, 19) | 0.61 | **30** | 20 (all) | 0.61 |
| 20 | 20 | 15 (15, 17, 15, 13) | 0.73 | 20 | 20 (all) | 0.71 | | | | | | |
| 33 | 20 | 16 (16, 16, 16, 17) | 0.78 | 20 | 20 (all) | 0.75 | **30** | 16 (16, 17, 15, 16) | 0.76 | **30** | 20 (all) | 0.74 |

**Spot clusters:**
- The number always equals R: 20 with R = 20 and 30 with R = 30, in every chain, at every β and from either start.
- The model uses every cluster it has, so the number of spot clusters is a choice of the modeller, not an estimate from the data.

**Gene clusters:**
- From random starts some empty in the first iterations and stay empty: 13-19 of 20 are used.
- From k-means all 20 are full from the start and stay full, at R = 20 and at R = 30.
- So the number of gene clusters also depends on the start, not on the data.

**Neighbours with the same label:**
- They rise with β as in the final run, and with per-spot centering they are slightly higher (0.48 → 0.78, against 0.43 → 0.68). The start and R barely change them.
- The spot VI loss within a chain falls with β (experiment 1: from 0.27 at β = 2 to 0.08 at β = 33; exp. 2 + 4: from 0.24 to 0.05): at high β the chains move less.

**Merged chains:**
- From random starts the same caveats as in the final run apply: VI loss 0.6-2.6, and at β = 33 SALSO finds only 8-9 spot clusters.
- From k-means with R = 20 (exp. 2 and 4) the VI loss of the merged chains is low (0.22-0.57 on the spots, 0-0.08 on the genes) and SALSO agrees with relabelling (ARI 0.97-0.999). Here the merged estimates are reliable.
- From k-means with R = 30 (exp. 5) the VI loss is higher (0.40 / 0.46 / 0.71 on the spots and 0.25 / 0.37 / 0.55 on the genes at β = 2 / 10 / 33), with ARI SALSO vs relabel 0.94-0.997. Usable, but the merged estimate mixes the sub-modes of the chains.

## 3. Per-spot centering and sequencing depth

**Moran's I of the genes** (`gene_moran.csv`):
- The median drops from 0.70 to 0.49.
- At the top there are now stromal and extracellular-matrix genes (COL11A1 0.87, PROK1, MMP11, FOXD1, INHA, TNXB, TIMP3, SPARC, C7, COL3A1). In the final run they were mostly interferon-response genes (IFI6, B2M, BST2, IFI27).

**Block heatmap** (`figures_exp1_spot/states_beta10_chain1_*_block_means.png`):
- There are no longer spot clusters that are low on every gene group (μ ≈ -1.2 in the final run).
- Two groups of spot clusters with opposite patterns appear:
  - clusters 1, 4, 8, 11, 17, 19: high on gene groups 11 and 16, low on 7, 9 and 10;
  - clusters 2, 3, 5, 13, 16: very high on group 17 (up to 4.4), high on 15.
- Clusters 6 and 10 are close to 0 on every gene. They are probably spots with few counts: after log1p and per-spot centering, a spot with almost all zeros becomes a flat profile. Depth still matters, then, but only for these two clusters.

**Residuals** (merged, medians):

| | β | Moran's I data | Moran's I residuals | Moran's I within clusters | excess kurtosis |
|---|---|---|---|---|---|
| Final run (global) | 2 / 10 / 33 | 0.70 | 0.30 / 0.31 / 0.33 | 0.17 / 0.17 / 0.24 | 0.34 / 0.16 / 0.17 |
| Exp. 1 (spot) | 2 / 10 / 33 | 0.49 | 0.31 / 0.31 / 0.32 | 0.14 / 0.16 / 0.22 | 0.23 / 0.14 / 0.17 |
| Exp. 2 (spot + k-means) | 2 / 10 / 33 | 0.49 | 0.30 / 0.30 / 0.30 | 0.15 / 0.16 / 0.17 | 0.47 / 0.40 / 0.23 |
| Exp. 4 (spot + k-means) | 5 / 20 | 0.49 | 0.30 / 0.30 | 0.14 / 0.17 | 0.46 / 0.28 |
| Exp. 3 (spot + R = 30) | 2 / 10 / 33 | 0.49 | 0.32 / 0.32 / 0.32 | 0.13 / 0.15 / 0.22 | 0.16 / 0.12 / 0.15 |
| Exp. 5 (spot + R = 30 + k-means) | 2 / 10 / 33 | 0.49 | 0.30 / 0.30 / 0.30 | 0.13 / 0.15 / 0.16 | 0.28 / 0.34 / 0.27 |
| Exp. 6 (spot + k-means per chain) | 2 / 10 / 33 | 0.49 | 0.30 / 0.30 / 0.30 | 0.15 / 0.16 / 0.18 | 0.42 / 0.47 / 0.36 |
| Exp. 7 (spot, random, 10,000 it.) | 2 / 10 | 0.49 | 0.31 / 0.31 | 0.14 / 0.16 | 0.23 / 0.16 |
| Exp. 8 (spot + best k-means starts) | 2 / 10 | 0.49 | 0.30 / 0.30 | 0.15 / 0.17 | 0.40 / 0.43 |

- The Moran's I of the residuals (about 0.30-0.32) does not change with preprocessing, β, start or R. From k-means it is slightly lower than from random starts (0.30 against 0.31-0.32), in line with the better fit.
- In the final run the block structure seemed to explain more autocorrelation (from 0.70 to 0.30), but part of it was the depth common to all genes.
- With per-spot centering the autocorrelation explained by the block structure goes from 0.49 to 0.30.
- 10 more clusters (R = 30) do not reduce the residual: what is left is not explained by adding blocks.

## 4. Speed and GPU memory

With the memory cleanup added to `simulation_gpu.jl`, the sampler of experiment 1 took 21 min (53 in the final run, with the same β values and chains).

| Experiment | first two batches of 4 chains | from the third batch |
|---|---|---|
| 1 | 40-48 ms/iter, GPU 5.9 GB | 85-102 ms/iter, GPU 8.0 GB (full) |
| 2 | 42-50 ms/iter, GPU 6.3 GB | 89-91 ms/iter, GPU 8.0 GB |
| 3 | 46-54 ms/iter, GPU 5.8 GB | 145-149 ms/iter, GPU 8.0 GB |
| 6 | 41-60 ms/iter, GPU 5.9-6.0 GB | 149-166 ms/iter, GPU 8.0 GB |
| 7 | 43 ms/iter, GPU 5.9 GB | (only two batches) |
| 8 | 43-53 ms/iter, GPU 4.8-8.0 GB | (only two batches) |
| Screening | 41-59 ms/iter, GPU 5.7-6.7 GB | 40-57 ms/iter, GPU up to 8.0 GB (16 batches) |

- The slowdown always starts from the third batch of chains, in every experiment, at any β. It coincides with GPU memory reaching its limit. Exp. 7 has only 8 chains, so it never slows down: 10,000 iterations took 20 min.
- The screening (1000 iterations, no μ and σ² history) did not slow down over 16 batches: 64 chains took 20 min. The slowdown seems to need long runs that store the full history.
- With 10,000 iterations the stored history takes up to 5.6 GB of RAM per process (2.1 GB with 6000).
- With the memory full, every new allocation has to wait for the garbage collector.
- It can be fixed by limiting the memory (environment variable `JULIA_CUDA_SOFT_MEMORY_LIMIT`) or by running 3 chains at a time instead of 4. It is not urgent: the sampler is now about 10% of the total time.

## 5. Log-posterior of the modes (20/12/2026)

Computed with `post-processing/log_posterior.jl`, run by `run_log_posterior.ps1`. Last run: log `logs/log_posterior_2026-12-20_21-59-11.log`, 24 min for every run and comparison, no warnings.

**What is computed.** Every 10 iterations of every chain:

log p(w, z | y, β) = log p(y | w, z) + β · (neighbouring pairs with the same label) + Σ_j log π_{z_j} + constant

- log p(y | w, z) is the marginal likelihood: μ and σ² are integrated out with the NIG prior of the config, so it depends only on the two partitions.
- With the horseshoe the integral has no closed form, and the fixed `lambda` (= 1) is used. This approximation shifts the value by a few thousand at most, much less than the differences below.
- The constant depends on β and R: **only chains with the same β, the same R and the same preprocessing are compared.**

Output: `log_posterior[_compare].csv` and `log_posterior[_compare]_summary.csv` in `../posterior_loss_<experiment>/`, `log_posterior[_compare]_traces.png` in `../figures_<experiment>/`.

"Gap" = mean log-posterior after burn-in minus that of the best chain with the same β and R (0 = the best). Standard deviation within a chain: from 60 (β = 2) to a few thousand (β = 33).

The tables in this section are from the run of 20/12. On 21/12 the R = 20 comparison was run again with exp. 6 and 7 added (`logs/log_posterior_2026-12-21_15-10-13.log`). The file `posterior_loss_exp1_spot/log_posterior_compare_summary.csv` now holds the new version, where the gaps are measured from a better chain of exp. 6 (section 6).

### R = 20: random start (exp. 1) vs k-means (exp. 2 and 4)

Source: `posterior_loss_exp1_spot/log_posterior_compare_summary.csv` and `figures_exp1_spot/log_posterior_compare_traces.png`.

| β | k-means (exp. 2 / 4), gap of the 4 chains | gene clusters | random (exp. 1), gap of the 4 chains | gene clusters |
|---|---|---|---|---|
| 2 | 0 / −9 / −276 / −6,992 | 20, 20, 20, 20 | −745,040 / −1,248,037 / −1,344,978 / −1,502,177 | 18, 15, 16, 16 |
| 5 | 0 / −6 / −71 / −155 | 20, 20, 20, 20 | −954,637 / −1,057,503 / −1,468,664 / −1,895,282 | 19, 16, 16, 14 |
| 10 | 0 / −744 / −2,132 / −2,616 | 20, 20, 20, 20 | −377,332 / −1,158,829 / −1,299,734 / −1,348,424 | 18, 16, 17, 16 |
| 20 | 0 / −5,371 / −6,640 / −8,244 | 20, 20, 20, 20 | −1,106,017 / −1,650,502 / −2,110,041 / −3,035,794 | 17, 15, 15, 13 |
| 33 | 0 / −1,875 / −3,505 / −9,721 | 20, 20, 20, 20 | −1,467,583 / −1,720,639 / −1,736,109 / −2,178,835 | 17, 16, 16, 16 |

### R = 30: random start (exp. 3) vs k-means (exp. 5)

Source: `posterior_loss_exp3_spot_R30/log_posterior_compare_summary.csv` and `figures_exp3_spot_R30/log_posterior_compare_traces.png`.

| β | k-means (exp. 5), gap of the 4 chains | gene clusters | random (exp. 3), gap of the 4 chains | gene clusters |
|---|---|---|---|---|
| 2 | 0 / −39,122 / −41,666 / −106,846 | 20, 20, 20, 20 | −1,029,912 / −1,362,806 / −1,475,599 / −2,620,519 | 17, 15, 16, 14 |
| 10 | 0 / −590 / −87,502 / −139,944 | 20, 20, 20, 20 | −1,121,561 / −1,449,058 / −1,477,999 / −2,054,571 | 19, 17, 15, 14 |
| 33 | 0 / −89,218 / −131,494 / −178,606 | 20, 20, 20, 20 | −1,605,528 / −1,747,983 / −1,954,557 / −2,445,727 | 17, 16, 16, 15 |

**What it shows:**
- **The k-means mode is better than every mode found from random starts, at every β and both R, with gaps between 0.4 and 3.0 million.** The ratio of posterior probabilities is about e^(−10⁶): the modes of the random starts count for nothing in the posterior. Even the worst k-means chain is far above the best random chain.
- **With R = 20 the 4 k-means chains are in the same mode.** They are as far apart as they fluctuate (at β = 2 chain 1, at −7,000, is in a nearby sub-mode). At β = 20 and 33 the distances are slightly larger, consistent with the lower ARI (0.89-0.94).
- **With R = 30 the k-means chains split into sub-modes** 40,000-180,000 apart. This is far less than the gap to the random starts, but much more than the fluctuations within a chain (sd 70-3,400): the chains do not visit each other's sub-modes. Only at β = 10 are two chains in the same sub-mode (gap −590).
- **The randomly started chains are stuck.** In the plots they stay on flat, different levels for 3000 iterations. Now and then they jump up (at β = 10 around iterations 750 and 950), but they never reach the k-means level.
- **The difference comes from the likelihood of the data.** At the same β and R the random chains have a marginal likelihood lower by 0.35-3.2 million. The Potts term differs much less: at high β the random chains even have a higher one (β = 33, R = 20: +250,000-370,000, slightly more compact maps), at β = 2 a slightly lower one.
- **The lost gene clusters explain most of the gap.** The k-means chains always use 20 gene clusters; the random ones 13-19. Within a random-start run, the best chain is almost always the one with the most gene clusters. A gene cluster that empties is never repopulated by the Gibbs sampler: the chain is left with fewer gene groups than the data would want.
- **R = 30 vs R = 20 (likelihood only).** The log-posteriors at different R cannot be compared, because the Potts constant depends on R. The marginal likelihood alone, from k-means, is higher with R = 30 by about 550,000 (β = 2), 480,000 (β = 10) and 300,000 (β = 33). More clusters always fit the data better, which is why the model uses all R clusters. This is not a model comparison: choosing R needs a penalty or a prior on the number of clusters.

### The final run, on its own

| Run | Preprocessing, R | Gap between the chains per β | Gene clusters (from best to worst) |
|---|---|---|---|
| Final run | global, R = 20 | β 2: down to −498,000; β 5: −960,000; β 10: −1,493,000; β 20: −1,073,000; β 33: −847,000 | β 5: 17, 13, 14, 14; β 10: 18, 17, 17, 14; β 20: 17, 16, 15, 13 |

The pattern is the same as in exp. 1 and 3: from random starts each chain stays in its own mode and the best chain has more gene clusters. (These values cannot be compared with the tables above: different preprocessing.)

## 6. Convergence tests (21/12/2026)

Run with `run_convergence_tests.ps1`: exp. 6, exp. 7, then the log-posterior. Logs: `logs/experiments_2026-12-21_11-11-41.log`, `logs/log_posterior_2026-12-21_15-10-13.log`. No errors.

- **Exp. 6:** like exp. 2, but each chain starts from its own k-means partition. Chain 1 has the same start as in exp. 2. Question: if the chains start apart, do they meet?
- **Exp. 7:** exp. 1 (random starts, same seeds) run for 10,000 iterations instead of 3000. Question: given more time, do the random chains reach the k-means level?

### Diagnostics between chains

Source: `convergence_summary.csv`. Each cell: ARI spots / genes (mean over pairs of chains); median R-hat of μ.

| β | Exp. 2: same k-means start, 3000 it. | Exp. 6: different k-means starts, 6000 it. | Exp. 1: random, 3000 it. | Exp. 7: random, 10,000 it. |
|---|---|---|---|---|
| 2 | 0.98 / 0.99; 1.07 | 0.63 / 0.60; 47 | 0.89 / 0.62; 36 | 0.88 / 0.62; 36 |
| 10 | 0.97 / 0.97; 1.22 | 0.72 / 0.58; 51 | 0.75 / 0.62; 47 | 0.71 / 0.62; 38 |
| 33 | 0.89 / 1.00; 1.41 | 0.68 / 0.62; 47 | 0.42 / 0.78; 45 | |

- In exp. 6 and 7 no block has R-hat below 1.1, at any β.
- From different k-means starts, the chains agree as little as from random starts.
- Within each chain of exp. 6 everything looks as in exp. 2:
  - 20 spot clusters and 20 gene clusters in every chain;
  - spot VI loss 0.23-0.31 at β = 2, 0.13-0.15 at β = 10 and 0.05-0.06 at β = 33;
  - gene VI loss 0.
  
  Each chain is stable, but in its own mode.
- The merged estimates of exp. 6 are not usable:
  - VI loss 0.95-1.21 on the spots and 1.06-1.16 on the genes;
  - ARI between SALSO and relabelling 0.79-0.86 on the spots;
  - SALSO finds 19 spot clusters.

### Log-posterior

Source: `posterior_loss_exp1_spot/log_posterior_compare_summary.csv` (21/12 version) and `figures_exp1_spot/log_posterior_compare_traces.png`. The gap is measured from the best of all R = 20 chains with the same β (exp. 1, 2, 4, 6 and 7).

| β | Exp. 6, chains 1 / 2 / 3 / 4 | Exp. 2 (4 chains) | Exp. 7 (best ... worst) | Exp. 1 (best ... worst) |
|---|---|---|---|---|
| 2 | −214,991 / **0** / −280,606 / −71,872 | −208,010 ... −215,002 | −952,977 ... −1,710,192 | −953,051 ... −1,710,188 |
| 10 | −199,719 / **0** / −367,771 / −210,346 | −203,632 ... −206,247 | −759,033 ... −2,044,345 | −580,964 ... −1,552,056 |
| 33 | −140,805 / −133,487 / −273,582 / **0** | −145,468 ... −155,189 | | −1,613,050 ... −2,324,302 |

**Change of the log-posterior over the run** (mean over iterations 500-1000 → mean over the last 1000 iterations; standard deviation within a chain 60-2,800):

| | chain 1 | chain 2 | chain 3 | chain 4 |
|---|---|---|---|---|
| Exp. 7, β = 2 (up to it. 10,000) | +10 | +217 | +1 | −28 |
| Exp. 7, β = 10 (up to it. 10,000) | +29,949 | +67,324 | +85,089 | +13,822 |
| Exp. 6, β = 2 (up to it. 6000) | +651 | +144 | −20 | +385 |
| Exp. 6, β = 10 (up to it. 6000) | +13,410 | +24,157 | +10,145 | +12,487 |
| Exp. 6, β = 33 (up to it. 6000) | +21,339 | +25,691 | +28,060 | +23,855 |

### Does each chain converge on its own?

Only the kept samples (second half of the run) are used, from `log_posterior.csv` of exp. 6 and 7 (20 chains). Drift = mean log-posterior over the last half of the kept samples minus the mean over their first 10%. It is also given in units of the chain's own standard deviation over that last half.

| β | Drift | Drift / sd | Stationary? |
|---|---|---|---|
| 2 | −30 to +30 in 6 of 8 chains; +172 (exp. 7 chain 2) and +328 (exp. 6 chain 4) | 0.2-0.5 (1.4 and 4.9) | yes |
| 10 | +1,400 to +19,500, always upwards | 4-10 | no, still climbing |
| 33 | +4,500 to +7,400, always upwards | 4-8 | no, still climbing |

- At β = 2 every chain settles within a few hundred iterations and then only fluctuates (sd 60-125). The two exceptions made one small jump to a nearby state.
- At β = 10 and 33 all chains are still improving their partition after burn-in, by 4-10 standard deviations: half the run is not enough burn-in. At β = 10 the drift goes on even after 10,000 iterations (exp. 7).
- **Stationary does not mean converged.** Even a chain that looks stationary stays in a single local mode. Other chains show modes 70,000 to 2 million higher on the log scale, so almost all of the posterior probability lies elsewhere. Within a mode, the chains are stationary at low β but not yet at high β. Across modes, they have not converged.

### Trace plots

**Log-posterior, all R = 20 runs** (`figures_exp1_spot/log_posterior_compare_traces.png`):
- At every β each chain jumps up in the first 100-300 iterations and then runs almost flat.
- The k-means chains (exp. 2, 4, 6) are within about 0.4 million of the best chain. The random chains (exp. 1, 7) are 0.6-3 million below, and no line ever crosses into the other group.
- At β = 2 the lines of exp. 7 lie exactly on those of exp. 1 and stay flat up to iteration 10,000.

**Log-posterior, exp. 6** (`figures_exp6_spot_kmeans_per_chain/log_posterior_traces.png`):
- At β = 2 there are four horizontal lines at 0, −72,000, −215,000 and −280,000: each chain settles within about 200 iterations and stays there.
- At β = 10 and 33 the order is the same, but every line still slopes upward after burn-in, most visibly at β = 33.
- No line ever crosses another: the ranking is fixed from the start.

**Log-posterior, exp. 7** (`figures_exp7_spot_random_long/log_posterior_traces.png`):
- At β = 2 the lines are perfectly flat, 500,000-750,000 apart, from iteration 300 to 10,000.
- At β = 10 they climb slowly, with a few small steps (chain 3 around iteration 1,300, chain 2 around 5,800). None comes near chain 4.

**Parameter traces, exp. 6, β = 2** (`figures_exp6_spot_kmeans_per_chain/states_beta2_merged_caterpillars.png`, after relabelling across chains):
- Within each chain, μ, σ², the spots per block and the genes per block are flat noise around one level: each chain mixes well inside its mode.
- The four chains sit at clearly different levels. μ of block (2, 1) is 0.19 in one chain and 0.30-0.33 in the others. Gene cluster 1 has 71 genes in chain 1, 59 in chain 3 and 57 in chains 2 and 4. These are different partitions, not the same partition with different labels.
- There are occasional single steps, for example chain 4 on block (4, 1) around iteration 4,400. They are small moves to a nearby state, never a jump to the level of another chain.

This is the typical picture of chains stuck in separate modes: flat noise within each chain, separate levels between chains. Diagnostics computed within one chain (trace plots, effective sample size) would call each chain converged. Only comparing chains with different starts shows the problem. Suggested report figures: the exp. 6 log-posterior traces and caterpillars at β = 2.

### Label switching

**Within a chain there is no label switching.**
- The μ and σ² traces of every block are flat. A swap of two clusters would show up as two traces exchanging levels abruptly, and that never happens.
- SALSO and relabelling (ECR) give the same estimate within every chain of exp. 6 and 7: ARI 0.997-0.9999 on the spots, 1.0 on the genes (`beta_summary.csv`). Relabelling within a chain has almost nothing to undo.
- The reason is the same as for the lack of convergence. Swapping two whole clusters needs thousands of spots to move together, and the single-site Gibbs sampler never does that.

**Single spots do change label, but only locally.**
- The spot VI loss within a chain is 0.23-0.31 at β = 2 and about 0.05 at β = 33: spots on the boundaries between clusters keep switching between neighbouring clusters. This is the posterior uncertainty at the boundaries, and it is what the chain should describe.
- One spot changes the log-posterior by a few units at most, while the modes are 70,000-2,000,000 apart. A single change cannot carry a chain to another mode.
- Reaching another mode would take thousands of coordinated moves, each of which lowers the posterior on its own. The Gibbs sampler never makes them.

**Between chains the labels are arbitrary, but the differences are real.**
- Chain 1's cluster 3 is not chain 2's cluster 3, so chains have to be relabelled before they are merged. This is the only place where label switching matters here, and relabelling handles it.
- The different levels in the merged caterpillars are not a labelling artefact. The log-posterior does not depend on how clusters are numbered, so chains that differed only in their labels would have the same log-posterior. Instead it differs by hundreds of thousands.
- The ARI between chains (0.5-0.7), which also does not depend on labels, confirms that the partitions are different.

**For the report:** label switching is not the problem. Within a chain it is absent, and between chains it is handled by relabelling before merging. The problem is that the chains are stuck in different modes: each is stable, but in its own partition.

### What it shows

- **Starting apart, the chains never meet.** Each k-means start leads to its own mode, 70,000-370,000 away from the others. This is less than the distance to the random modes (more than 0.5 million), but 100 times more than the fluctuations within a chain.
  - The good R-hat and ARI of exp. 2 and 4 measured four copies of the same mode, not convergence.
- **The start decides the mode.**
  - Exp. 6 chain 1 has the same start and seed as exp. 2 chain 1 and reaches the same value: within 11 at β = 2, 4,700 at β = 10, 6,500 at β = 33.
  - Chain 3 is the worst at every β.
  - In every run (exp. 6 and 7, every β), the ranking of the chains at iterations 500-1000 is already the final one.
- **The exp. 2 start is not the best one.** Exp. 6 chain 2 is 208,000 (β = 2) and 204,000 (β = 10) above every exp. 2 chain; at β = 33 chain 4 is 145,000 above. All k-means modes are still far above all random modes.
- **Running longer does not help.**
  - At β = 2 the random chains are frozen. Exp. 7 uses the same seeds as exp. 1 and reproduces it chain by chain: the same log-posterior within 100, and the same gene clusters (16, 18, 16, 15). From iteration 500 to 10,000 nothing changes.
  - At β = 10 the random chains still climb, but slowly: 1,000-5,000 per 1,000 iterations over the last 7,000 iterations. At that rate, closing the gap to the k-means modes (0.8-2 million) would take at least 350,000 more iterations.
  - The β = 10 chains of exp. 7 took different paths from those of exp. 1, even with the same seeds. The cause is not clear; possibly floating-point sums on the GPU are not reproducible. They did not end up better: the best is at −759,000, against −581,000 for exp. 1.
- **At high β even the k-means chains are not stationary.** At β = 10 and 33 they gain 10,000-28,000 between iterations 500-1000 and 5000-6000, and they are still climbing after burn-in (previous subsection). A burn-in of half the run (1,500 iterations in exp. 2) is short at high β.
- The fit is the same as in exp. 2: residual Moran's I 0.30 (section 3).

**Conclusion of the tests.** The Gibbs sampler does not sample the posterior: it climbs to the local mode closest to its start and stays there. The summaries of one chain (or of several chains from the same start) describe the uncertainty within that mode, not the full posterior. This has to be stated in the report.

## 7. Multi-start screening and experiment 8 (21/12/2026)

`run_multistart.ps1`, 16:16-18:12 (log `multistart_2026-12-21_16-16-30.log`):
1. **Screening:** 32 k-means starts (seeds 20261219-20261250) × β = 2 and 10, 1000 iterations each. 64 chains in 20 min.
2. **Ranking:** each start is ranked by its mean log-posterior over iterations 500-1000.
3. **Exp. 8:** the best 4 starts per β, 6000 iterations, full post-processing.
4. **Comparison:** log-posterior of exp. 2, 6 and 8.

Tables in `../posterior_loss_screening_kmeans_starts/` and `../posterior_loss_exp8_best_starts/` (`log_posterior_compare_summary.csv` holds the comparison). Figures in `../figures_exp8_best_starts/`.

### Screening

Gap of each start from the best start of the screening, at the same β:

| β | Best start | 2nd / 3rd / 4th | Median of 32 | Worst |
|---|---|---|---|---|
| 2 | 20261244 | −84,923 / −98,921 / −114,522 | −320,000 | −857,005 |
| 10 | 20261228 | −25,915 / −65,311 / −104,288 | −265,000 | −833,433 |

- Chosen starts: β = 2: 20261244, 20261228, 20261220, 20261226; β = 10: 20261228, 20261226, 20261250, 20261220.
- The k-means starts are very unequal. The worst ones are 0.8 million below the best, almost as far as the random starts (1-1.8 million below).
- The four exp. 6 starts (20261219-22) rank 3rd, 6th, 15th and 20th of 32 at β = 2 (4th, 6th, 11th and 23rd at β = 10). The exp. 2 start (20261219) is in the middle of the ranking.
- A good start at one β is mostly good at the other: 20261220, 20261226 and 20261228 are in the top 4 at both. The best start at β = 2 (20261244), however, is only 8th at β = 10.
- All 64 chains keep 20 spot and 20 gene clusters.

### Exp. 8: log-posterior

Mean log-posterior after burn-in (iterations 3000-6000). Gap from the best exp. 8 chain at the same β:

| β | Exp. 8, chains 1 / 2 / 3 / 4 | Best exp. 6 chain | Exp. 2 (4 chains) |
|---|---|---|---|
| 2 | **0** / −41,333 / −103,220 / −114,516 | −98,752 | −306,761 ... −313,755 |
| 10 | **0** / −25,344 / −66,247 / −87,166 | −26,465 | −230,092 ... −232,712 |

- **Screening works.** The best exp. 8 chain is the best mode found so far at both β: 99,000 above exp. 6 at β = 2 and 26,000 above at β = 10. It is 307,000 and 230,000 above the single exp. 2 start.
- **The ranking of the screening holds.** After 6000 iterations the four chains are in exactly the order of the 1000-iteration screening, at both β.
- **The screening value is a good estimate of the final one.** In 6 of 8 chains the exp. 8 mean over iterations 500-1000 is within 4,300 of the screening value. The exceptions:
  - start 20261228 at β = 2 is 43,500 higher in exp. 8;
  - start 20261220 at β = 10 is 14,500 higher in exp. 8.
  
  Exp. 8 uses different sampler seeds from the screening, so the same start can lead to a nearby but different mode. The same is seen with exp. 6: start 20261220 gives −98,752 (exp. 6, chain 2) and −103,220 (exp. 8, chain 3) at β = 2. At β = 10 the two runs from that start differ by 61,000.

### Exp. 8: convergence

| β | ARI spots / genes between chains | Median R-hat of μ | Blocks with R-hat < 1.1 | Drift after burn-in (drift / sd) |
|---|---|---|---|---|
| 2 | 0.67 / 0.68 | 42 | 0 of 400 | −5 to +7 (0.1) |
| 10 | 0.75 / 0.65 | 40 | 0 of 400 | +2,200 to +3,700 (2-5) |

Drift is computed as in section 6.

- **The chains still do not converge.** The best four starts lead to four different modes, 25,000-115,000 apart. The diagnostics between chains are as bad as in exp. 6 (ARI 0.63-0.72, R-hat about 50). The merged estimates are not usable:
  - VI loss 1.12 (spots) / 0.86 (genes) at β = 2, 0.89 / 0.92 at β = 10;
  - ARI between SALSO and relabelling 0.83 / 0.82 at β = 2, 0.90 / 0.82 at β = 10.
- **Within each chain everything is stable**, as in exp. 6:
  - spot VI loss 0.23-0.24 at β = 2 and 0.16-0.17 at β = 10, gene VI loss 0;
  - SALSO vs relabelling ARI 0.999 on the spots, 1.0 on the genes;
  - 20 spot and 20 gene clusters in every chain.
- At β = 2 every chain is flat after burn-in (drift below 10, sd 50-65).
- At β = 10 every chain still climbs, by 2-5 sd over the kept samples and by 14,000-15,000 between iterations 500-1000 and 5000-6000. This is the same as in exp. 6: 6000 iterations are not enough for stationarity at β = 10.
- **The fit is unchanged.** The residual Moran's I is 0.30 at both β, the same as every k-means run (section 3). A 100,000 higher log-posterior is a better partition in the likelihood, but it does not explain more spatial structure.
- Same-label neighbour fraction 0.49 at β = 2 and 0.64 at β = 10, as in exp. 6.

### What it shows

- Multi-start screening is a cheap and reliable way to find a better mode: 20 min of screening and the ranking at 1000 iterations is already the final one.
- It does not change the main conclusion of section 6: each chain stays in the mode it enters. The best chain is one mode among many, not the posterior.
- For the report, the best chain per β is now **exp. 8 chain 1** (start 20261244 at β = 2, start 20261228 at β = 10). β = 33 was not screened: exp. 6 chain 4 is still the best there.
- The gains get smaller: from exp. 2 to exp. 6 (4 starts) +208,000 at β = 2, from exp. 6 to exp. 8 (32 starts) +99,000. Many more starts would probably add little.

## Conclusions and next steps

1. **The posterior has many modes and the sampler stays in the first mode it enters.** This should be written in the report:
   - the diagnostics of experiments 2 and 4 show that, from the same start, the chains stay together;
   - those from random starts show that the modes are many and far apart;
   - exp. 6 shows that this also holds between k-means starts. Exp. 7 shows that more iterations do not fix it (section 6).
2. **The k-means modes are by far the best of those found (sections 5 and 6): use k-means starts for every final analysis.** The main reason is that from random starts gene clusters empty and the sampler never recovers them.
   - Different k-means seeds give different modes. Present the chain with the highest log-posterior: exp. 8 chain 1 at β = 2 and 10 (section 7), exp. 6 chain 4 at β = 33.
   - Exp. 2 + 4 remain a consistent series over β = 2, 5, 10, 20, 33 from one start, but not from the best start.
   - Report the uncertainty as within-mode uncertainty.
3. **Multi-start screening (cheap, no change to the model).** The ranking of the chains is fixed by iteration 500-1000, so:
   - run many k-means seeds (for example 16-32, with `kmeans_per_chain` and more `n_chains_per_beta`) for about 1000 iterations at the chosen β;
   - keep the seeds with the highest log-posterior;
   - run only those for 6000 iterations.
   
   This finds a better mode. It does not make the sampler converge.
   
   **Done (exp. 8, section 7):** 32 starts, 1000 iterations, best 4 run for 6000. The screening ranking held exactly. The best mode is 99,000 above exp. 6 at β = 2 and 26,000 at β = 10, but the 4 chains are still in 4 different modes. If β = 33 (or another β) goes in the report, screen it the same way: `run_multistart.ps1` with that β in `screening_kmeans_starts.json`.
4. **R = 20 or R = 30.** With R = 30 the fit to the data improves, but the chains no longer agree, even from the same start, and the merged estimates mix sub-modes. R = 20 gives stable, reproducible results. Unless there is a biological reason for more clusters, R = 20 is the safer choice for the report.
5. **Improve moves between modes**, for example with split-merge moves or tempering (parallel chains at different temperatures). After exp. 6 and 7 this is the only way to get a sampler that converges. Running longer is not one. It would also help with R = 30. It is a substantial change to the sampler.
6. **Number of clusters.** The model always uses all R clusters, and the likelihood always prefers more. The alternatives:
   - fix R and justify it (biology, interpretability, stability of the chains);
   - put a prior on the number of clusters, which changes the model.
7. **Preprocessing.** Use per-spot centering for the final analyses: it removes the part of the spatial structure due to depth and gives groups that are biologically easier to read (stroma vs the rest). Spots with few counts still form 1-2 flat clusters; they could be filtered out before the model.
8. **β.** The conclusions of the final run still hold: it should be chosen for interpretability of the map. High β values make mixing worse; from k-means, β = 2-10 give the best agreement between chains.
