using JSON
using JLD2
using Printf

include("../Pott's Model simulation/Potts_MCMC_sampler.jl")   # MCMC_State, so JLD2 can load the history
include("../Pott's Model simulation/data_setup.jl")           # load_expression, load_adjacency (same preprocessing as the sampler)

# Another config file can be given with the environment variable COCLUST_CONFIG
# (used by run_experiments.ps1); relative paths inside it still start from this folder.
const CONFIG_FILE_PATH = get(ENV, "COCLUST_CONFIG", "../config.json")

const config = JSON.parsefile(CONFIG_FILE_PATH)

const FIGURES_DIR = config.paths.path_to_final_figures
const DIAGNOSTICS_DIR = config.paths.path_to_diagnostics
const COORDS_FILE = config.paths.path_to_bin_centers
const RESULTS_DIR = config.paths.path_to_history_files

const POSTPROCESSING = get(config, "postprocessing", Dict{String,Any}())
const BURN_IN_FRAC = Float64(get(POSTPROCESSING, "burn_in_frac", 0.5))  # discard the first iterations of every chain
const THIN = Int(get(POSTPROCESSING, "thin", 10))                       # keep every THIN-th iteration after burn-in

function history_files()
    isdir(RESULTS_DIR) || error("History directory does not exist: $(abspath(RESULTS_DIR))")
    files = filter(
        path -> isfile(path) && lowercase(splitext(path)[2]) == ".jld2",
        readdir(RESULTS_DIR; join=true)
    )
    sort!(files)
    isempty(files) && error("No .jld2 history files found in $(abspath(RESULTS_DIR))")
    return files
end

function choose_history_files()
    files = history_files()
    println("Which history file should be processed?")
    println("0. All files")
    for (index, path) in enumerate(files)
        println("$index. $(basename(path))")
    end

    choice = try
        parse(Int, strip(readline()))
    catch error
        throw(ArgumentError("Please enter a number between 0 and $(length(files))."))
    end

    if choice == 0
        return files
    elseif 1 <= choice <= length(files)
        return [files[choice]]
    end

    throw(ArgumentError("Please enter a number between 0 and $(length(files))."))
end

# Menu for colormap.jl and caterpillar.jl. Returns groups of files; each group is processed
# together (one SALSO run on the pooled draws).
#   0     -> every file on its own
#   1..N  -> that file on its own
#   N+1   -> all files, chains with the same β pooled
# The choice can also be given on the command line, to run without the menu:
#   julia colormap.jl chains    (= 0, every chain separately)
#   julia colormap.jl merged    (= N+1, chains with the same β merged)
#   julia colormap.jl 3         (= that file only)
function choose_history_groups(args=ARGS)
    files = history_files()
    N = length(files)
    answer = if isempty(args)
        println("Which history file should be processed?")
        println("0. All files, each chain separately")
        for (index, path) in enumerate(files)
            println("$index. $(basename(path))")
        end
        println("$(N + 1). All files, chains with the same β merged")
        strip(readline())
    else
        a = lowercase(strip(args[1]))
        a == "chains" ? "0" : a == "merged" ? string(N + 1) : a
    end

    choice = tryparse(Int, answer)
    if choice == 0
        return [[f] for f in files]
    elseif choice isa Int && 1 <= choice <= N
        return [[files[choice]]]
    elseif choice == N + 1
        return group_by_beta(files)
    end
    throw(ArgumentError("Please enter a number between 0 and $(N + 1) (or \"chains\" / \"merged\"), got \"$answer\"."))
end

function load_history(path::AbstractString)
    history = jldopen(f -> f["history"], path, "r")
    return history
end

# β / seed / replicate / preprocessing stored by the simulation scripts (missing for older files)
function load_run_info(path::AbstractString)
    jldopen(path, "r") do f
        get_key(k) = haskey(f, k) ? f[k] : missing
        return (beta=get_key("beta"), seed=get_key("seed"), replicate=get_key("replicate"),
            preprocessing=get_key("preprocessing"), init_seed=get_key("init_seed"))
    end
end

# The diagnostics recompute residuals from the data, so they must use the preprocessing
# of the run (log1p, centring, scaling). Warn if config.json changed since the run.
function check_preprocessing(infos)
    current = preprocessing_tag(preprocessing_settings(config))
    for info in infos
        if ismissing(info.preprocessing)
            @warn "History without preprocessing information (older run): assuming the current config ($current)."
        elseif info.preprocessing != current
            @warn "The chain was run with preprocessing $(info.preprocessing) but config.json now gives $current: " *
                  "block statistics and residual diagnostics will be computed on different data than the model saw."
        end
    end
end

# Horseshoe traces (nothing if the run used the plain NIG prior)
function load_shrinkage(path::AbstractString)
    jldopen(path, "r") do f
        tau2 = haskey(f, "tau2_trace") ? f["tau2_trace"] : nothing
        lv = haskey(f, "local_variance_trace") ? f["local_variance_trace"] : nothing
        return (tau2=tau2, local_var=(lv === nothing || isempty(lv)) ? nothing : lv)
    end
end

function label_matrix(history, cols, field::Symbol)::Matrix{UInt8}
    M = Matrix{UInt8}(undef, length(getfield(history[1], field)), length(cols))
    for (s, t) in enumerate(cols)
        M[:, s] .= getfield(history[t], field)
    end
    return M
end

function stack_matrices(mats, cols)::Array{Float64,3}
    R, K = size(mats[first(cols)])
    A = Array{Float64,3}(undef, R, K, length(cols))
    for (s, t) in enumerate(cols)
        A[:, :, s] .= mats[t]
    end
    return A
end

"""
Burn-in and thinning in every chain, then the chains are put one after the other.
Labels are stored as UInt8 (R, K ≤ 255) to keep memory low on large images.
Returns a NamedTuple with
  w, z          spot (N×S) and gene (G×S) labels of the kept draws
  μ, σ2         R×K×S block parameters, `nothing` if the run did not save them
  local_var     R×K×S horseshoe local variances, or `nothing`
  tau2          horseshoe global variance of every kept draw, or `nothing`
  chain         chain index (1, 2, ...) of every kept draw
  iteration     iteration number (within its chain) of every kept draw
  n_iter        number of iterations of every chain
"""
function collect_samples(history_paths; burn_in_frac::Real=BURN_IN_FRAC, thin::Int=THIN)
    w_parts = Matrix{UInt8}[]
    z_parts = Matrix{UInt8}[]
    μ_parts = Array{Float64,3}[]
    σ2_parts = Array{Float64,3}[]
    lv_parts = Array{Float64,3}[]
    tau2 = Float64[]
    chain = Int[]
    iteration = Int[]
    n_iter = Int[]
    has_params = has_local = has_tau2 = true

    for (c, path) in enumerate(history_paths)
        history = load_history(path)
        isempty(history) && error("Empty history: $path")
        T = length(history)
        burn = floor(Int, burn_in_frac * T)
        cols = (burn+1):thin:T
        isempty(cols) && error("No samples remain after burn-in and thinning in $path")
        @printf("   %s: %d iterations; keeping %d samples (burn-in %d, thin %d)\n", basename(path), T, length(cols), burn, thin)

        push!(w_parts, label_matrix(history, cols, :w))
        push!(z_parts, label_matrix(history, cols, :z))
        has_params &= size(history[1].μ) != (1, 1)   # 1×1 placeholders: save_mu_sigma2 = false
        if has_params
            push!(μ_parts, stack_matrices([s.μ for s in history], cols))
            push!(σ2_parts, stack_matrices([s.σ2 for s in history], cols))
        end

        sh = load_shrinkage(path)
        has_tau2 &= sh.tau2 !== nothing
        has_tau2 && append!(tau2, sh.tau2[cols])
        has_local &= sh.local_var !== nothing
        has_local && push!(lv_parts, stack_matrices(sh.local_var, cols))

        append!(chain, fill(c, length(cols)))
        append!(iteration, cols)
        push!(n_iter, T)
    end

    return (w=reduce(hcat, w_parts), z=reduce(hcat, z_parts),
        μ=has_params ? cat(μ_parts...; dims=3) : nothing,
        σ2=has_params ? cat(σ2_parts...; dims=3) : nothing,
        local_var=has_local ? cat(lv_parts...; dims=3) : nothing,
        tau2=has_tau2 ? tau2 : nothing,
        chain=chain, iteration=iteration, n_iter=n_iter)
end

# Group history files by β, so that the replicate chains of the same β can be pooled.
# Files without a stored β (older runs) each form their own group.
function group_by_beta(paths)
    groups = Dict{Any,Vector{String}}()
    for p in paths
        β = load_run_info(p).beta
        push!(get!(groups, ismissing(β) ? p : β, String[]), p)
    end
    # β in increasing order, files without β at the end
    return [sort(v) for (_, v) in sort(collect(groups); by=g -> g[1] isa Real ? (0, g[1], "") : (1, 0.0, g[1]))]
end

function states_to_cluster_mat(history)::Matrix{Int}
    tmp_state = history[1].w
    N = size(tmp_state)[1]
    iters = size(history)[1]
    res = zeros(Int, N, iters)

    for (i, s) in enumerate(history)
        res[:, i] = s.w
    end
    return res
end

function coclustering_distance(group_iter::Matrix{Int}, cols)
    N = size(group_iter, 1)
    ns = length(cols)
    T = ns <= typemax(UInt16) ? UInt16 : UInt32
    C = zeros(T, N, N)
    for c in cols
        lab = @view group_iter[:, c]
        members = [Int[] for _ in 1:(maximum(lab)+1)]
        for i in 1:N
            push!(members[lab[i]+1], i)
        end
        for idx in members                      # idx is sorted -> column-wise access
            @inbounds for j in idx, i in idx
                C[i, j] += one(T)
            end
        end
    end
    D = Matrix{Float64}(undef, N, N)
    @inbounds for j in 1:N, i in 1:N
        D[i, j] = 1.0 - C[i, j] / ns
    end
    return D, ns
end
