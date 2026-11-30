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