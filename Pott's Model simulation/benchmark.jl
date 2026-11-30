using BenchmarkTools

@benchmark include("simulation_gpu.jl") evals=1 samples=5