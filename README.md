# Bayesian Co-Clustering for Spatial Omics Data

## Requirement

This project uses the R version 4.6.2 and Julia v1.13.4 programming languages with dependencies. To install all packages for Julia, run file `install_dependencies.jl` from the root:

```
...\Bayesian-co-clustering-for-spatial-omics-data> julia .\install_dependencies.jl
```

To resolve dependencies R package dependencies, run the code from file `install_dependencies.R` in a R terminal.

## How to Run

### How to Configure

The whole configuration is done in the JSON file `config.json` structured in this way:

- `hyper_parameters`: parameters of the statistical model used for the MCMC
  - `R`: number of spot (row) clusters
  - `K`: number of gene (column) clusters
  - `mu_0`, `lambda`, `alpha_0`, `beta_0`: hyper parameters from the Normal-Inverse-Gamma (NIG) prior $\mu_{rk} \mid \sigma^2_{rk} \sim \mathcal{N}(\mu_0, \sigma^2_{rk}/\lambda)$, $\sigma^2_{rk} \sim \mathcal{IG}(\alpha_0, \beta_0)$. On centred data use `mu_0 = 0`; `lambda` sets how much the block means are pulled towards `mu_0` (larger = more trust in the prior)
  - `beta`: parameter from the Pott's Model, can be specified as a list in order to test different values in parallel
  - `pi`: prior distribution of gene clusters, if `null` then gives the uniform distribution
  - `shrinkage`: `"none"` (fixed `lambda`) or `"horseshoe"` (shrinkage prior on the block means, see below)
  - `tau2`: horseshoe global variance $\tau^2$; `null` learns it with $\tau \sim \mathcal{C}^+(0,1)$
- `paths`: paths to data sources and target directories for outputs (relative paths start from the script's folder; absolute paths such as `D:/...` also work, with forward slashes)
  - `path_to_values`: path to the file containing the data matrix
  - `path_to_adjecency`: path to the file containing the adjacency lists
  - `path_to_history_files`: path to the directory for the chains iterations
  - `path_to_final_figures`: path to the figures obtained after postprocessing
  - `path_to_diagnostics`: path to postprocessed files
  - `path_to_bin_centers`: file containing $XY$ coordinates of spots (bin centers)
- `sampler`: configuration for the Gibbs sampler
  - `n_chains_per_beta`: number of chains; if several beta are provided, it can be specified as a list of respective number of chains per beta
  - `n_iter`: total number of iterations done by each Gibbs sampler chain
  - `save_mu_sigma2`: boolean, if true, saves values of block means and variances for each iteration (needed for the relabelled posterior summaries, the trace plots and Moran's I of the residuals over the draws)
  - `use_gpu`: boolean, if true, uses CUDA cores to run the iterations of the Gibbs sampler if available
  - `init` (optional, `simulation_gpu.jl` only): `"random"` (default, own random labels in every chain), `"kmeans"` (every chain starts from the same k-means partition of spots and genes; `init_seed` optional), `"kmeans_per_chain"` (chain r starts from its own k-means partition, seed `init_seed + r - 1`) or `"kmeans_seeds"` (chain r starts from the k-means partition with seed `init_seeds[r]`; `init_seeds` is a list, or an object with one list per β such as `{"2": [...], "10": [...]}`, written by `run_multistart.ps1`). The k-means seed of every chain is saved in its history file (`init_seed`) and appears in the `log_posterior.jl` tables. With a common start, chains that still separate point to a multimodal posterior; with different k-means starts, chains that meet are a convergence test
- `postprocessing`: post-processing configuration
  - `burn_in_frac`: fraction (between 0 and 1) of first Gibbs sampler iterations to discard
  - `thin`: keeping every `thin`-th iterations
  - `final_partition`: `"salso"` or `"relabel"`, partition used for the block statistics and the residual diagnostics
  - `moran_draws`: number of posterior draws used for the distribution of Moran's I of the residuals (0 to skip)
  - `n_qq_blocks`: number of (largest) blocks shown in the normality QQ plots
- `misc`: data preprocessing, shared by the samplers and the post-processing (`Pott's Model simulation/data_setup.jl`); the preprocessing is saved in every history file and post-processing warns if `config.json` changed since the run
  - `transform_data`: boolean, if true, applies $\log(1+x_{i,j})$ to the counts
  - `centering`: `"global"` (default) subtracts the mean over all the elements of the matrix, so that 0 is neither over- nor under-expression: $$x_{i,j} \mapsto y_{i,j}=\log(1+x_{i,j})-\frac{1}{I \times J}\sum_{i',j'} \log(1+x_{i',j'})$$ other options: `"gene"` (mean of each gene), `"spot"` (mean of each spot), `"none"`
  - `scaling`: `"none"` (default), `"global"` (divide by the standard deviation of the matrix) or `"gene"` (of each gene)
- `plot`: configuration for final plots
  - `base_colors`: a list of colors used for clusters, automatically completed if there are more clusters than colors
  - `hex_scale`: by default at 1.0, <1 shrinks hexagons slightly to leave gaps
  - `flip_y`: boolean, if true, flips the $y$ axis from up to down

### Pipeline

The whole pipeline (sampler on every β and chain of `config.json`, then all the post-processing) runs with one command from the repository root; it stops at the first failing step and writes the output to `logs/final_<timestamp>.log`:

```
powershell -ExecutionPolicy Bypass -File .\run_final.ps1                # -Threads 8 for more Julia threads
powershell -ExecutionPolicy Bypass -File .\run_final.ps1 -SkipSampler   # post-processing only, on the existing chains
powershell -ExecutionPolicy Bypass -File .\run_final.ps1 -Config configs\exp1_spot.json   # another config file instead of config.json
```

Several experiments in a row: `run_experiments.ps1` runs `run_final.ps1` on every `configs/exp*.json` (in name order; if one fails the next one still runs). Each config has its own output folders, so the results do not mix; relative paths inside them start from the script's folder, as in `config.json`. The file is passed to Julia through the environment variable `COCLUST_CONFIG`.

```
powershell -ExecutionPolicy Bypass -File .\run_experiments.ps1
powershell -ExecutionPolicy Bypass -File .\run_experiments.ps1 -Configs "configs\exp2_spot_kmeans.json,configs\exp3_spot_R30.json"   # only some of them
powershell -ExecutionPolicy Bypass -File .\run_experiments.ps1 -SkipDone   # only those whose history folder has no .jld2 files yet
```

| Config | Change from the final run (`config.json`) | Question |
|---|---|---|
| `exp1_spot.json` | `centering = "spot"`, β = 2, 5, 10, 20, 33 | do clusters that follow sequencing depth disappear? |
| `exp2_spot_kmeans.json` | + `init = "kmeans"`, β = 2, 10, 33 | do chains from the same start stay together (start-dependence) or separate (multimodality)? |
| `exp3_spot_R30.json` | + R = 30, β = 2, 10, 33 | is the number of spot clusters still at the cap? |
| `exp4_spot_kmeans_b5_20.json` | as exp2, β = 5, 20 | completes the β series from the k-means start |
| `exp5_spot_R30_kmeans.json` | as exp3 with `init = "kmeans"` | R = 30 from the k-means start: still every cluster used, better mode than exp3? |
| `exp6_spot_kmeans_per_chain.json` | as exp2 with `init = "kmeans_per_chain"`, 6000 iterations, thin 20 | chains started from different k-means partitions: do they converge to the same mode? |
| `exp7_spot_random_long.json` | as exp1, β = 2, 10, 10000 iterations, thin 30 | do randomly started chains ever reach the k-means mode? |
| `exp8_best_starts.json` | written by `run_multistart.ps1`: as exp6, β = 2, 10, from the 4 best of 32 k-means starts (`init = "kmeans_seeds"`) | a better mode than exp2 and exp6? do the best starts end in the same mode? |

The convergence tests (exp6, exp7, then the log-posterior of every R = 20 run) in one command, about 5-6 h:

```
powershell -ExecutionPolicy Bypass -File .\run_convergence_tests.ps1
```

Multi-start, about 2.5 h. It runs 32 k-means starts (seeds 20261219-20261250) at β = 2 and 10 for 1000 iterations each (`configs/screening_kmeans_starts.json`, sampler only) and ranks them by log-posterior. For each β it writes the best 4 into `configs/exp8_best_starts.json`, runs that config in full (6000 iterations and all the post-processing) and compares the log-posterior of exp2, exp6 and exp8. Steps already done are skipped. The screening config is not named `exp*`, so `run_experiments.ps1` never runs it in full.

```
powershell -ExecutionPolicy Bypass -File .\run_multistart.ps1
powershell -ExecutionPolicy Bypass -File .\run_multistart.ps1 -Best 4 -Threads 4
```

The single steps, in the same order. Every command starts from the repository root, moves into the script's folder (the scripts read `../config.json`), runs it and comes back (`-t` = number of Julia threads). They work as they are in PowerShell and bash:

```
cd "Pott's Model simulation"; julia -t 4 simulation_gpu.jl; cd ..   # or simulation.jl (CPU reference version)
cd post-processing; julia -t 4 gene_moran.jl; cd ..                # optional: Moran's I of every gene on the normalised data
cd post-processing; julia -t 4 colormap.jl chains; cd ..           # partitions, relabelling, posterior summaries, diagnostics, every chain
cd post-processing; julia -t 4 colormap.jl merged; cd ..           # the same, chains with the same β merged
cd post-processing; julia -t 4 caterpillar.jl merged; cd ..        # relabelled trace plots (needs save_mu_sigma2 = true)
cd post-processing; julia beta_sweep.jl; cd ..                     # after colormap.jl chains on the runs of a β sweep
cd post-processing; julia -t 4 convergence.jl; cd ..               # agreement between chains (ARI) and R-hat of μ, σ² for every β
cd post-processing; julia -t 4 log_posterior.jl; cd ..             # log-posterior of every chain: which mode is better
```

Without an argument, `colormap.jl` and `caterpillar.jl` ask which history file(s) to process; the last option merges the chains with the same β. The argument skips the menu: `chains` (every chain separately), `merged` (chains with the same β merged) or the number of one file in the menu. `beta_sweep.jl` uses the single-chain rows of `beta_summary.csv`. For every run, `colormap.jl` writes in `path_to_final_figures` (`<run>_*.svg/png`) and `path_to_diagnostics` (`<run>_*.csv/txt`):

| Output | Content |
|---|---|
| `salso.svg`, `relabel.svg` | spot partitions: SALSO and relabelling (alternative to SALSO). To save OneDrive space, the maps of the runs up to 21/12/2026 are compressed in `maps_svg.zip` in each figures folder |
| `bicluster_posterior.csv`, `block_means.png` | relabelled posterior mean, sd, 95% interval of $\mu_{rk}$, $\sigma^2_{rk}$ for every bicluster (+ horseshoe shrinkage weight) |
| `spot_cluster_contrasts.csv` | posterior of $\mu_{ak}-\mu_{bk}$ for every pair of spot clusters and every gene cluster |
| `block_statistics.csv`, `block_qq.png` | empirical block statistics on the final partition, with skewness / excess kurtosis and QQ plots (normality check) |
| `residual_moran_by_cluster.csv/png` | Moran's I of the residuals of every gene inside every spot cluster of the final partition |
| `residual_moran_draws.csv/png` | Moran's I of the residuals over posterior draws vs Moran's I of the data |
| `posterior_loss.txt`, `beta_summary.csv` | report of the run, one summary row per run (to compare β) |

`caterpillar.jl` also plots the number of spots and of genes of every block: steps of $\mu$, $\sigma^2$ at the same iterations are reallocations, not label switching. `convergence.jl` (needs at least 2 chains per β) writes `convergence_summary.csv`, `convergence_blocks_beta<β>.csv` and `convergence_vs_beta.png`: pairwise ARI between the relabelling partitions of the chains and split $\hat R$ of the relabelled block parameters. Chains stuck at different levels after relabelling give $\hat R \gg 1.1$: a mixing problem (local modes of the partition), not label switching.

`log_posterior.jl` tells which of those modes is better. Every `thin` iterations of every chain it computes $\log p(w, z \mid y, \beta)$ up to a constant: the marginal likelihood with $\mu$, $\sigma^2$ integrated out under the NIG prior (closed form from the block sums), plus $\beta \times$ (neighbouring pairs with the same label) and $\sum_j \log \pi_{z_j}$. The Potts normalising constant depends on $\beta$ and $R$, so values are comparable only between chains with the same $\beta$, $R$ and preprocessing. It writes `log_posterior.csv` (every evaluated iteration), `log_posterior_summary.csv` (one row per chain, with the gap to the best chain of the same $\beta$) and `log_posterior_traces.png`. With folders as arguments it compares the chains of several experiments (outputs `log_posterior_compare*`), using the config of one of them:

```
$env:COCLUST_CONFIG = (Resolve-Path configs\exp1_spot.json).Path
cd post-processing; julia -t 4 log_posterior.jl D:/Personal/Titti/potts_history_exp1_spot D:/Personal/Titti/potts_history_exp2_spot_kmeans; cd ..
Remove-Item Env:COCLUST_CONFIG
```

`run_log_posterior.ps1` does all of this for the runs already done, without the sampler: random vs k-means start compared (R = 20: exp1 vs exp2 + exp4; R = 30: exp3 vs exp5), then exp1 to exp5 and the final run (`config.json`) one by one. A run whose history folder is missing is skipped, and a failure does not stop the next job. Log in `logs\log_posterior_<timestamp>.log`, with the list of output files at the end:

```
powershell -ExecutionPolicy Bypass -File .\run_log_posterior.ps1
```

### Methods notes

- **Label switching.** The raw labels are not comparable across iterations or chains, so posterior means, variances and trace plots of $\mu_{rk}, \sigma^2_{rk}$ are only computed after relabelling (`post-processing/label_switching.jl`): every draw is permuted to best match a pivot partition (linear assignment, Hungarian algorithm), and the pivot is updated to the most frequent relabelled label of every spot/gene until it stops changing. The final pivot is a point estimate alternative to SALSO. SALSO itself works on label-invariant quantities and needs no relabelling.
- **Shrinkage prior.** With `shrinkage = "horseshoe"`: $\mu_{rk} \mid \sigma^2_{rk}, \lambda_{rk}, \tau^2 \sim \mathcal{N}(\mu_0, \sigma^2_{rk}\tau^2\lambda_{rk})$, $\sqrt{\lambda_{rk}} \sim \mathcal{C}^+(0,1)$, $\tau \sim \mathcal{C}^+(0,1)$. The half-Cauchy priors are written as inverse-gamma mixtures with auxiliary variables (Makalic & Schmidt, 2016), so the model stays conditionally conjugate and the sampler stays a Gibbs sampler (`Pott's Model simulation/shrinkage.jl`). Note that $\lambda_{rk}$ here is a variance, while the NIG `lambda` is a precision.
- **Moran's I** is always computed on the preprocessed data (or its residuals), with binary neighbour weights (`post-processing/moran.jl`). It is invariant to adding or multiplying by a constant, so only the log transform (and spot-wise centring) changes it.
- **β of the Potts prior.** `beta_sweep.jl` plots the number of clusters, the VI loss and the spatial coherence against β, with the prior-only critical value $\beta_c = \log(1+v)$, $v^3+3v^2=R$ (triangular lattice) as a reference; with data the relevant threshold is larger, since the likelihood of a spot sums over all the genes.