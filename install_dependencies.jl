using Pkg

Pkg.add([
    "CSV",
    "JSON",
    "JLD2",
    "Dates",
    "DataFrames",
    "Term",
    "CUDA",
    "Random", 
    "Distributions", 
    "LinearAlgebra",
    "Statistics",
    "Printf",
    "RCall",
    "NearestNeighbors",
    "Clustering",
    "CairoMakie",
    "LaTeXStrings",
    "Hungarian"      # label switching: optimal relabelling of the MCMC draws
])