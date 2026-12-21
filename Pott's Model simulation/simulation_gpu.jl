# GPU version of the Potts co-clustering Gibbs sampler.
#
# Usage (from this folder):
#     julia -t 4 simulation_gpu.jl
# (-t = Julia threads; chains run concurrently on the GPU, see "n_concurrent_chains")
#
# One-time setup:
#     julia -e 'using Pkg; Pkg.add("CUDA")'
#
# Same config.json and same output format (.jld2 files with `history`) as
# simulation.jl, so the post-processing scripts work unchanged.
# If no working CUDA GPU is found, it falls back to CPU arrays (still
# vectorised, so usually faster than the original loops).
#
# Optional key in config.json under "sampler":
#   "save_mu_sigma2": false  (true: also save μ and σ2 of every iteration, needed by
#                            post-processing/caterpillar.jl; files get much larger)
#
# Differences from simulation.jl:
#   * all likelihood terms are computed with matrix products (one-hot cluster matrices)
#   * z | rest : all genes are conditionally independent given w -> sampled in one shot
#   * w | rest : chromatic Gibbs. Spots are split into colour classes such that no two
#                spots in a class are neighbours; each class is sampled in parallel.
#                (Still a valid Gibbs sampler for the Potts model.)
#   * categorical draws use the Gumbel-max trick
#   * μ, σ² (only R×K values) are sampled on the CPU from sufficient statistics
#     computed on the GPU
#   * several chains run concurrently on the single GPU: each chain is a Julia task, and
#     CUDA.jl gives every task its own stream and its own (task-local) RNG, so kernels of
#     different chains overlap and the CPU parts (μ, σ² sampling) run on different threads.
#     "n_concurrent_chains" in config.json (default: number of Julia threads).
#
# β sweep: set "beta" in config.json to a list (e.g. [1, 2, 4, 8]) and
# "n_chains_per_beta" in "sampler"; every chain gets its own seed. Each output file
# stores `history`, `beta`, `seed`, `replicate` and `preprocessing` (plus `tau2_trace`
# and `local_variance_trace` with the horseshoe prior), and β is also in the file name.
#
# Start: "init" in "sampler", "random" (default), "kmeans" = same k-means partition in
# every chain, "kmeans_per_chain" = a different k-means partition per chain, or
# "kmeans_seeds" = the k-means seeds listed in "init_seeds" (see initialization.jl).
# Data: log1p + centring/scaling as set in "misc" (see data_setup.jl).
# Shrinkage: hyper_parameters.shrinkage = "horseshoe" (see shrinkage.jl).

include("Potts_MCMC_sampler.jl")   # Observed_Data, Hyper_Parameters, MCMC_State, shrinkage
include("chains_setup.jl")         # Chain_Job, chain_jobs, history_file_path, save_history
include("data_setup.jl")           # load_observed_data, load_hyper_parameters, preprocessing
using CUDA
using CSV, JSON, JLD2, Dates, DataFrames
using Random, Distributions, LinearAlgebra

# Another config file can be given with the environment variable COCLUST_CONFIG
# (used by run_experiments.ps1); relative paths inside it still start from this folder.
const CONFIG_FILE_PATH = get(ENV, "COCLUST_CONFIG", "../config.json")
const SEED = hash("MCMC sampler for the Pott's Model")


const config = JSON.parsefile(CONFIG_FILE_PATH)
const PREPROCESSING_TAG = preprocessing_tag(preprocessing_settings(config))

const FT = Float32
const GPU_AVAILABLE = CUDA.functional()
const USE_GPU = config.sampler.use_gpu && GPU_AVAILABLE
const AT = USE_GPU ? CuArray : Array

# ---------------------------------------------------------------------------
# Device data
# ---------------------------------------------------------------------------
struct Device_Data{M<:AbstractMatrix{FT},V<:AbstractVector{Int32},IM<:AbstractMatrix{Int32}}
    N::Int
    G::Int
    Y::M                 # N×G  preprocessed values (log1p, centred)
    Y2::M                # N×G  squared values
    colors::Vector{V}    # spots of each colour class
    colors_adj::Vector{IM}  # adjacency rows of those spots; padding 0 -> N+1 (dummy spot)
end

"""
Greedy graph colouring: no two neighbouring spots get the same colour.
Neighbourhoods are symmetrised, so it is safe even if the adjacency file is not.
A hexagonal grid needs 3 colours; greedy uses at most 7.
"""
function color_graph(adj::Matrix{Int}, N::Int)::Vector{Vector{Int}}
    nbrs = [Int[] for _ in 1:N]
    for n in 1:N, m in view(adj, n, :)
        if m != 0 && m != n
            push!(nbrs[n], m)
            push!(nbrs[m], n)
        end
    end
    color = zeros(Int, N)
    for n in 1:N
        used = Set(color[m] for m in nbrs[n])
        c = 1
        while c in used
            c += 1
        end
        color[n] = c
    end
    return [findall(==(c), color) for c in 1:maximum(color)]
end

function to_device(data::Observed_Data)
    classes = color_graph(data.adjecency, data.N)
    adj_pad = replace(data.adjecency, 0 => data.N + 1)
    Y = AT(FT.(data.y))
    return Device_Data(data.N, data.G, Y, Y .^ 2,
        [AT(Int32.(idx)) for idx in classes],
        [AT(Int32.(adj_pad[idx, :])) for idx in classes])
end

mutable struct Device_State{V<:AbstractVector{Int32},M<:AbstractMatrix{FT}}
    w::V    # N spot labels
    z::V    # G gene labels
    μ::M    # R×K
    σ2::M   # R×K
    shrink::Union{Nothing,Shrinkage_State}   # horseshoe variables (CPU), nothing = plain NIG
end

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
# one-hot matrix: labels (length n) -> n×L, label 0 gives an all-zero row
onehot(labels::AbstractVector{Int32}, L::Int) = FT.(labels .== AT(Int32.(1:L))')

# Memory: every iteration creates large temporary GPU arrays (N×R, N×K, ...). Left to
# Julia's garbage collector, with several chains on one GPU the memory pool fills up and
# allocations start waiting for collections, which slows the chains down over a long run.
# release! gives a temporary back to the pool as soon as it is no longer needed (only
# for arrays used by this task; no-op on CPU arrays).
release!(xs...) = (USE_GPU && foreach(x -> x isa CuArray && CUDA.unsafe_free!(x), xs); nothing)

# GPU memory in use on the whole device (all chains), and live Julia heap, for the log
function memory_info()
    ram = round(Base.gc_live_bytes() / 2^30, digits=2)
    USE_GPU || return "RAM $ram GB"
    gpu = round((CUDA.total_memory() - CUDA.free_memory()) / 2^30, digits=2)
    return "GPU $gpu GB, RAM $ram GB"
end

# Sample one category per row of a matrix of (unnormalised) log-probabilities
function gumbel_argmax(logp::AbstractMatrix)
    U = rand!(similar(logp))
    U .= clamp.(U, floatmin(FT), prevfloat(one(FT)))
    noisy = logp .- log.(.-log.(U))
    best = argmax(noisy, dims=2)
    labels = Int32.(vec(map(I -> I[2], best)))
    release!(U, noisy, best)
    return labels
end

include("initialization.jl")   # k-means starts (sampler.init = "kmeans", "kmeans_per_chain", "kmeans_seeds")

# Terms that appear in both z and w full conditionals:
#   Σ (y-μ)²/σ² + n log σ²  =  Σy²·A - 2Σy·B + n·C
function precision_terms(st::Device_State)
    A = 1 ./ st.σ2
    B = st.μ .* A
    C = st.μ .^ 2 .* A .+ log.(st.σ2)
    return A, B, C
end

# ---------------------------------------------------------------------------
# Gibbs updates
# ---------------------------------------------------------------------------
function update_μ_and_σ2_gpu!(st::Device_State, hp::Hyper_Parameters, d::Device_Data, W, Z)
    # block sufficient statistics (R×K), computed on the GPU, moved to CPU in Float64
    YZ, Y2Z = d.Y * Z, d.Y2 * Z      # N×K
    S1 = Float64.(Array(W' * YZ))
    S2 = Float64.(Array(W' * Y2Z))
    release!(YZ, Y2Z)
    nr = Float64.(Array(vec(sum(W, dims=1))))
    nk = Float64.(Array(vec(sum(Z, dims=1))))
    m = nr * nk'

    μ = similar(S1)
    σ2 = similar(S1)
    for i in eachindex(S1)
        κ = prior_precision(hp, st.shrink, i)   # fixed λ, or 1/(τ² λ_rk) with the horseshoe
        if m[i] == 0  # empty block: posterior = prior
            λs, μs, αs, βs = κ, hp.μ0, hp.α0, hp.β0
        else
            ȳ = S1[i] / m[i]
            ss = max(S2[i] - m[i] * ȳ^2, 0.0)
            λs = κ + m[i]
            μs = (κ * hp.μ0 + m[i] * ȳ) / λs
            αs = hp.α0 + m[i] / 2
            βs = hp.β0 + ss / 2 + (κ * m[i] / (2 * λs)) * (ȳ - hp.μ0)^2
        end
        σ2[i] = rand(InverseGamma(αs, βs))
        μ[i] = rand(Normal(μs, sqrt(σ2[i] / λs)))
    end
    st.shrink === nothing || update_shrinkage!(st.shrink, μ, σ2, hp)
    st.μ = AT(FT.(μ))
    st.σ2 = AT(FT.(σ2))
    return nothing
end

function update_z_gpu!(st::Device_State, d::Device_Data, W, logπ)
    A, B, C = precision_terms(st)
    nr = vec(sum(W, dims=1))     # R
    T1 = W' * d.Y                # R×G
    T2 = W' * d.Y2               # R×G
    logp = logπ' .- FT(0.5) .* (T2' * A .- 2 .* (T1' * B) .+ (nr' * C))   # G×K
    st.z = gumbel_argmax(logp)
    return nothing
end

function update_w_gpu!(st::Device_State, hp::Hyper_Parameters, d::Device_Data, Z)
    A, B, C = precision_terms(st)
    nk = vec(sum(Z, dims=1))     # K
    S1 = d.Y * Z                 # N×K
    S2 = d.Y2 * Z                # N×K
    # data part of the log full conditional, N×R (does not depend on w)
    D = FT(-0.5) .* (S2 * A' .- 2 .* (S1 * B') .+ (C * nk)')
    β = FT(hp.β)
    pad = AT(Int32[0])

    for c in shuffle(1:length(d.colors))
        idx = d.colors[c]
        adj = d.colors_adj[c]
        wpad = vcat(st.w, pad)
        Wpad = onehot(wpad, hp.R)              # (N+1)×R, last row = 0 (padding)
        counts = Wpad[adj[:, 1], :]
        for j in 2:size(adj, 2)
            nb = Wpad[adj[:, j], :]
            counts .+= nb
            release!(nb)
        end
        logp = D[idx, :] .+ β .* counts
        st.w[idx] = gumbel_argmax(logp)
        release!(wpad, Wpad, counts, logp)
    end
    release!(D, S1, S2)
    return nothing
end

# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
# start: nothing -> random labels; (w, z) -> a copy of that common partition (initialization.jl)
function init_state(d::Device_Data, hp::Hyper_Parameters, start=nothing)
    w = start === nothing ? AT(Int32.(rand(1:hp.R, d.N))) : copy(start.w)
    z = start === nothing ? AT(Int32.(rand(1:hp.K, d.G))) : copy(start.z)
    return Device_State(w, z, AT(ones(FT, hp.R, hp.K)), AT(ones(FT, hp.R, hp.K)),
        make_shrinkage(hp))
end

# Copy the device state to the host for the saved history.
#   save_mu_sigma2 = false: only w and z (μ, σ2 replaced by 1×1 placeholders) -> small files
#   save_mu_sigma2 = true : also μ and σ2 (needed for relabelled posterior summaries,
#                           trace plots and Moran's I of the residuals) -> larger files
# Array transfers the values to CPU memory and creates a snapshot.
summarize(st::Device_State) =
    MCMC_State(UInt8.(Array(st.w)), UInt8.(Array(st.z)), [0.0;;], [0.0;;], Auxiliary_Vars())
full_state(st::Device_State) =
    MCMC_State(UInt8.(Array(st.w)), UInt8.(Array(st.z)),
        Float64.(Array(st.μ)), Float64.(Array(st.σ2)), Auxiliary_Vars())

function run_chain_gpu(config, d::Device_Data, hp::Hyper_Parameters, job::Chain_Job, n_iter::Int, start=nothing)
    Random.seed!(job.seed)
    USE_GPU && CUDA.seed!(job.seed)

    st = init_state(d, hp, start)
    logπ = AT(FT.(log.(hp.π)))
    history = MCMC_State[]

    # Choose which information to preserve at every iteration.
    save_parameters = Bool(get(config.sampler, "save_mu_sigma2", false))
    snapshot = save_parameters ? full_state : summarize
    trace = st.shrink === nothing ? nothing : Shrinkage_Trace()

    t0 = time()
    for i in 1:n_iter
        W = onehot(st.w, hp.R)
        Z = onehot(st.z, hp.K)
        update_μ_and_σ2_gpu!(st, hp, d, W, Z)
        update_z_gpu!(st, d, W, logπ)
        release!(W, Z)
        Z = onehot(st.z, hp.K)             # with the new z
        update_w_gpu!(st, hp, d, Z)
        release!(Z)

        # Store a separate snapshot of this iteration.
        push!(history, snapshot(st))
        trace === nothing || record!(trace, st.shrink, save_parameters)
        if i % 100 == 0 || i == n_iter
            GC.gc(false)                   # quick collection of what release! does not cover
            el = time() - t0
            println("chain $(job.id) (β = $(hp.β), rep $(job.replicate)): iter $i/$n_iter  ($(round(el / i * 1000, digits=1)) ms/iter, ",
                "ETA $(round((n_iter - i) * el / i / 60, digits=1)) min; $(memory_info()))")
        end
    end

    extras = Dict{String,Any}("preprocessing" => PREPROCESSING_TAG)
    start === nothing || (extras["init_seed"] = start.seed)    # k-means seed of the start
    trace === nothing || merge!(extras, shrinkage_extras(trace))
    save_history(config, history, job, extras)
end

function main()
    data = load_observed_data(config)
    d = to_device(data)

    println(GPU_AVAILABLE ? "CUDA GPU found: $(CUDA.name(CUDA.device()))" :
            "No working CUDA GPU found")
    println(USE_GPU ? "Running on GPU" :
            "Running vectorised version on CPU")
    println("N = $(d.N) spots, G = $(d.G) genes, $(length(d.colors)) colour classes, precision $FT")

    n_iter = Int(config.sampler.n_iter)
    jobs = chain_jobs(config, SEED)
    print_jobs(jobs)

    starts = initial_partition(config, d, Int(config.hyper_parameters.R), Int(config.hyper_parameters.K))
    starts === nothing && println("Random start in every chain")

    n_workers = clamp(Int(get(config.sampler, "n_concurrent_chains", Threads.nthreads())), 1, length(jobs))
    println("Running $n_workers chains concurrently ($(Threads.nthreads()) Julia threads)")
    USE_GPU && CUDA.synchronize()   # device data ready before other tasks/streams read it

    queue = Channel{Chain_Job}(length(jobs))
    foreach(j -> put!(queue, j), jobs)
    close(queue)
    @sync for _ in 1:n_workers
        Threads.@spawn for job in queue
            # each chain seeds its own task-local RNGs (CPU and GPU) inside run_chain_gpu
            hp = load_hyper_parameters(config, job.β)
            run_chain_gpu(config, d, hp, job, n_iter, starts === nothing ? nothing : starts[(job.β, job.replicate)])
            # the chain's history (~0.4 GB of RAM) is saved and no longer referenced:
            # free it and give the unused GPU pool memory back before the next chain
            GC.gc(true)
            USE_GPU && CUDA.reclaim()
        end
    end
end

if abspath(PROGRAM_FILE) in (@__FILE__, string(@__DIR__, "\\"))
    main()
end
