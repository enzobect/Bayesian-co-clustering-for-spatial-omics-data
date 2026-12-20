# Results of the experiments after the final run, 19-20/12/2026

Five experiments run in a queue with `run_experiments.ps1`, to understand the problems found in the final run ([results_run_final.md](results_run_final.md)):
- the chains do not converge;
- some clusters follow sequencing depth;
- the number of spot clusters is always at the cap R.

Experiments 1-3 ran on 19/12. After the log-posterior comparison (section 5), experiments 4 and 5 ran on 20/12 to complete the picture from the k-means start.

Logs in `logs/`: `experiments_2026-12-19_09-44-24.log`, `experiments_2026-12-20_18-38-50.log` and one per experiment. Tables in `../posterior_loss_<experiment>/`, figures in `../figures_<experiment>/`.

## Summary

- **The lack of convergence depends on the starting point.**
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

All five use log1p and per-spot centering (`"centering": "spot"`), 4 chains per β, 3000 iterations, horseshoe and K = 20. The other settings are those of the final run. The configs are in `configs/`.

| | Config | Change | β | Question |
|---|---|---|---|---|
| 1 | `exp1_spot.json` | per-spot centering (same seeds as the final run) | 2, 5, 10, 20, 33 | do the clusters that follow sequencing depth disappear? |
| 2 | `exp2_spot_kmeans.json` | + `"init": "kmeans"`: every chain starts from the same k-means partition of spots and genes | 2, 10, 33 | starting together, do the chains stay together? |
| 3 | `exp3_spot_R30.json` | + R = 30 (random start) | 2, 10, 33 | does the number of spot clusters stay at the cap? |
| 4 | `exp4_spot_kmeans_b5_20.json` | as exp. 2, other β values | 5, 20 | completes the β series from k-means (with exp. 2: 2, 5, 10, 20, 33) |
| 5 | `exp5_spot_R30_kmeans.json` | as exp. 3, with `"init": "kmeans"` | 2, 10, 33 | from k-means with R = 30: still every cluster used, better mode than exp. 3? |

**Run times** (sampler + post-processing):

| Experiment | Sampler | Total |
|---|---|---|
| 1 | 21 min | 3 h 16 min |
| 2 | 11 min | 1 h 33 min |
| 3 | 15 min | 3 h 6 min |
| 4 | 6 min | 1 h 4 min |
| 5 | 10 min | 2 h 7 min |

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
- From the same start with R = 20, the chains stay in the same mode and the diagnostics become good, best at low β.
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

- The slowdown always starts from the third batch of chains, in every experiment, at any β. It coincides with GPU memory reaching its limit.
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

## Conclusions and next steps

1. **The posterior has many modes and the sampler stays in the first mode it enters.** This should be written in the report:
   - the diagnostics of experiments 2 and 4 show that, from the same start, the chains stay together;
   - those from random starts show that the modes are many and far apart.
2. **The k-means mode is by far the best of those found (section 5): use the k-means start for every final analysis.** The results to present are those of exp. 2 + 4 (R = 20, β = 2, 5, 10, 20, 33). The main reason is that from random starts gene clusters empty and the sampler never recovers them.
3. **R = 20 or R = 30.** With R = 30 the fit to the data improves, but the chains no longer agree, even from the same start, and the merged estimates mix sub-modes. R = 20 gives stable, reproducible results. Unless there is a biological reason for more clusters, R = 20 is the safer choice for the report.
4. **Improve moves between modes**, for example with split-merge moves or tempering (parallel chains at different temperatures). This would also help with R = 30. It is a substantial change to the sampler.
5. **Number of clusters.** The model always uses all R clusters, and the likelihood always prefers more. The alternatives:
   - fix R and justify it (biology, interpretability, stability of the chains);
   - put a prior on the number of clusters, which changes the model.
6. **Preprocessing.** Use per-spot centering for the final analyses: it removes the part of the spatial structure due to depth and gives groups that are biologically easier to read (stroma vs the rest). Spots with few counts still form 1-2 flat clusters; they could be filtered out before the model.
7. **β.** The conclusions of the final run still hold: it should be chosen for interpretability of the map. High β values make mixing worse; from k-means, β = 2-10 give the best agreement between chains.
