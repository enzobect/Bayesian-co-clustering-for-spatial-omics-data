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
  - `mu_0`, `lambda`, `alpha_0`, `beta_0`: hyper parameters from the Normal-Inverse-Gamma (NIG) prior
  - `beta`: parameter from the Pott's Model, can be specified as a list in order to test different values in parallel
  - `pi`: prior distribution of gene clusters, if `null` then gives the uniform distribution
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
  - `save_mu_sigma2`: boolean, if true, saves values of block means and variances for each iteration
  - `use_gpu`: boolean, if true, uses CUDA cores to run the iterations of the Gibbs sampler if available
- `postprocessing`: post-processing configuration
  - `burn_in_frac`: fraction (between 0 and 1) of first Gibbs sampler iterations to discard
  - `thin`: keeping every `thin`-th iterations
- `misc`: miscellaneous parameters
  - `transform_data`: boolean, if true, applies the centred log transform to the data: $$x_{i,j} \mapsto y_{i,j}=\log(1+x_{i,j})-\frac{1}{I \times J}\sum_{i',j'} \log(1+x_{i',j'})$$
- `plot`: configuration for final plots
  - `base_colors`: a list of colors used for clusters, automatically completed if there are more clusters than colors
  - `hex_scale`: by default at 1.0, <1 shrinks hexagons slightly to leave gaps
  - `flip_y`: boolean, if true, flips the $y$ axis from up to down

### Run the Gibbs Sampler

The file to run is in `Pott's Model simulation\Potts_MCMC_sampler.jl`. To run it with `N` threads:
```
...\Bayesian-co-clustering-for-spatial-omics-data\Pott's Model simulation> julia -- threads N .\simulation_gpu.jl
```

Advice: `N` should be at least the number of chains. It can be replaced by the keyword auto to let Julia choose automatically the number of threads [as detailed in the documentation](https://docs.julialang.org/en/v1/manual/command-line-interface/#command-line-interface).

### Run the post-processing

The file to run is in `post-processing\colormap.jl`. To run it:
```
...\Bayesian-co-clustering-for-spatial-omics-data\Pott's Model simulation> julia .\colormap.jl
```