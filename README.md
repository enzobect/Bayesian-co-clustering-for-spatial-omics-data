# Bayesian Co-Clustering for Spatial Omics Data

## Context

A group project supervised by [Pr. Sottosanti](https://andreasottosanti.github.io/) from the Bayesian Statistics course of [Pr. Gugliemi](https://guglielmi.faculty.polimi.it/) at Politecnico di Milano during a.y. 2026/2027.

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
- `paths`: paths to data sources and target directories for outputs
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

Run the sampler from `Pott's Model simulation/`, then the post-processing from `post-processing/` (`-t` = number of Julia threads):

```
julia -t 4 simulation_gpu.jl     # or simulation.jl (CPU reference version)
julia -t 4 gene_moran.jl         # optional: Moran's I of every gene on the normalised data
julia -t 4 colormap.jl           # partitions, relabelling, posterior summaries, diagnostics
julia -t 4 caterpillar.jl        # relabelled trace plots (needs save_mu_sigma2 = true)
julia beta_sweep.jl              # after colormap.jl on the runs of a β sweep
```

`colormap.jl` and `caterpillar.jl` ask which history file(s) to process; the last option merges the chains with the same β. For every run, `colormap.jl` writes in `path_to_final_figures` (`<run>_*.svg/png`) and `path_to_diagnostics` (`<run>_*.csv/txt`):

| Output | Content |
|---|---|
| `salso.svg`, `relabel.svg` | spot partitions: SALSO and relabelling (alternative to SALSO) |
| `bicluster_posterior.csv`, `block_means.png` | relabelled posterior mean, sd, 95% interval of $\mu_{rk}$, $\sigma^2_{rk}$ for every bicluster (+ horseshoe shrinkage weight) |
| `spot_cluster_contrasts.csv` | posterior of $\mu_{ak}-\mu_{bk}$ for every pair of spot clusters and every gene cluster |
| `block_statistics.csv`, `block_qq.png` | empirical block statistics on the final partition, with skewness / excess kurtosis and QQ plots (normality check) |
| `residual_moran_by_cluster.csv/png` | Moran's I of the residuals of every gene inside every spot cluster of the final partition |
| `residual_moran_draws.csv/png` | Moran's I of the residuals over posterior draws vs Moran's I of the data |
| `posterior_loss.txt`, `beta_summary.csv` | report of the run, one summary row per run (to compare β) |

### Methods notes

- **Label switching.** The raw labels are not comparable across iterations or chains, so posterior means, variances and trace plots of $\mu_{rk}, \sigma^2_{rk}$ are only computed after relabelling (`post-processing/label_switching.jl`): every draw is permuted to best match a pivot partition (linear assignment, Hungarian algorithm), and the pivot is updated to the most frequent relabelled label of every spot/gene until it stops changing. The final pivot is a point estimate alternative to SALSO. SALSO itself works on label-invariant quantities and needs no relabelling.
- **Shrinkage prior.** With `shrinkage = "horseshoe"`: $\mu_{rk} \mid \sigma^2_{rk}, \lambda_{rk}, \tau^2 \sim \mathcal{N}(\mu_0, \sigma^2_{rk}\tau^2\lambda_{rk})$, $\sqrt{\lambda_{rk}} \sim \mathcal{C}^+(0,1)$, $\tau \sim \mathcal{C}^+(0,1)$. The half-Cauchy priors are written as inverse-gamma mixtures with auxiliary variables (Makalic & Schmidt, 2016), so the model stays conditionally conjugate and the sampler stays a Gibbs sampler (`Pott's Model simulation/shrinkage.jl`). Note that $\lambda_{rk}$ here is a variance, while the NIG `lambda` is a precision.
- **Moran's I** is always computed on the preprocessed data (or its residuals), with binary neighbour weights (`post-processing/moran.jl`). It is invariant to adding or multiplying by a constant, so only the log transform (and spot-wise centring) changes it.
- **β of the Potts prior.** `beta_sweep.jl` plots the number of clusters, the VI loss and the spatial coherence against β, with the prior-only critical value $\beta_c = \log(1+v)$, $v^3+3v^2=R$ (triangular lattice) as a reference; with data the relevant threshold is larger, since the likelihood of a spot sums over all the genes.