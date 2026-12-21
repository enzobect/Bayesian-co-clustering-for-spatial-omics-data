# Starting partition of the chains (simulation_gpu.jl), config.json "sampler":
#   "init": "random"   every chain starts from its own random labels (default)
#   "init": "kmeans"   every chain starts from the SAME partition: k-means of the spots
#                      (rows of the preprocessed matrix, R clusters) and of the genes
#                      (columns, K clusters), with a fixed seed ("init_seed", optional).
#   "init": "kmeans_per_chain"
#                      chain r starts from its OWN k-means partition, seed init_seed + r - 1
#                      (chain 1 = the "kmeans" start). Different but sensible starts: the
#                      setting for a convergence test (R-hat needs chains started apart).
#   "init": "kmeans_seeds"
#                      chain r starts from the k-means partition with seed init_seeds[r].
#                      "init_seeds" is a list (same seeds at every β) or an object with one
#                      list per β, e.g. {"2.0": [20261220, ...], "10.0": [...]}; every list
#                      has n_chains_per_beta seeds. Written by run_multistart.ps1 with the
#                      best seeds of a short screening run.
# With "kmeans" the chains differ only by the random numbers of their own seed. If they
# still end up in different partitions, the posterior is really multimodal; if they stay
# together, the disagreement of random-start chains comes from where they start.
# The k-means seed of each chain is saved in its history file as "init_seed".
#
# Included by simulation_gpu.jl (uses its AT, FT and onehot, and betas_from_config and
# n_chains_per_beta of chains_setup.jl).

using Random

const DEFAULT_INIT_SEED = 20261219

"""
k-means (k-means++ seeding, then Lloyd iterations) of the rows of X (n×p, CPU or GPU array).
Returns the labels (Vector{Int32} on the same device as X) and the number of iterations.
"""
function kmeans_rows(X::AbstractMatrix, k::Int; rng::AbstractRNG, max_iter::Int=100)
    n = size(X, 1)
    x2 = vec(sum(X .^ 2, dims=2))                         # n

    # k-means++ seeding: each new centre drawn with probability ∝ squared distance
    centres = Vector{Int}(undef, k)
    centres[1] = rand(rng, 1:n)
    mind = fill!(similar(x2), Inf)
    for j in 2:k
        c = X[centres[j-1], :]                            # p
        d2 = max.(x2 .- 2 .* (X * c) .+ sum(c .^ 2), zero(eltype(X)))
        mind .= min.(mind, d2)
        w = Float64.(Array(mind))
        s = sum(w)
        centres[j] = s > 0 ? something(findfirst(>=(rand(rng) * s), cumsum(w)), n) : rand(rng, 1:n)
    end
    C = X[AT(centres), :]                                 # k×p

    labels = similar(x2, Int32, n)
    fill!(labels, Int32(0))
    iters = 0
    for it in 1:max_iter
        iters = it
        D = .-2 .* (X * C') .+ vec(sum(C .^ 2, dims=2))'  # n×k (‖x‖² dropped: same for every centre)
        new = Int32.(vec(map(I -> I[2], argmin(D, dims=2))))
        changed = sum(new .!= labels)
        labels = new
        changed == 0 && break
        L = onehot(labels, k)                             # n×k
        counts = Array(vec(sum(L, dims=1)))
        sums = L' * X                                     # k×p
        Ccpu, Scpu = Array(C), Array(sums)
        for j in 1:k
            counts[j] > 0 && (Ccpu[j, :] .= Scpu[j, :] ./ counts[j])   # empty cluster: keep its centre
        end
        C = AT(Ccpu)
    end
    return labels, iters
end

"""
k-means partition (w, z) of the spots and of the genes, with its own seed.
"""
function kmeans_partition(d, R::Int, K::Int, seed::Int, what::AbstractString)
    rng = Random.Xoshiro(seed)
    t0 = time()
    w, it_w = kmeans_rows(d.Y, R; rng=rng)
    Yt = permutedims(d.Y)                                 # genes as rows
    z, it_z = kmeans_rows(Yt, K; rng=rng)
    Yt = nothing
    nw = sort(counts_of(Array(w), R); rev=true)
    nz = sort(counts_of(Array(z), K); rev=true)
    println("$what (k-means, seed $seed, $(round(time() - t0, digits=1)) s): ",
        "spots $it_w iterations, cluster sizes $nw; genes $it_z iterations, cluster sizes $nz")
    return (w=w, z=z, seed=seed)
end

"""
k-means seed of every chain: a Dict β => vector of n seeds (one per replicate).
"""
function start_seeds(config, init::AbstractString, betas::Vector{Float64}, n::Int)
    seed0 = Int(get(config.sampler, "init_seed", DEFAULT_INIT_SEED))
    init == "kmeans" && return Dict(β => fill(seed0, n) for β in betas)
    # chain r: seed init_seed + r - 1 (chain 1 = the common start of "kmeans")
    init == "kmeans_per_chain" && return Dict(β => [seed0 + r - 1 for r in 1:n] for β in betas)
    init == "kmeans_seeds" ||
        error("sampler.init must be \"random\", \"kmeans\", \"kmeans_per_chain\" or \"kmeans_seeds\", got \"$init\"")

    raw = get(config.sampler, "init_seeds", nothing)
    raw === nothing && error("sampler.init = \"kmeans_seeds\" needs sampler.init_seeds")
    function check(list, what)
        s = Int.(collect(list))
        length(s) == n || error("sampler.init_seeds$what has $(length(s)) seeds, n_chains_per_beta is $n")
        return s
    end
    raw isa AbstractVector && return Dict(β => check(raw, "") for β in betas)
    seeds = Dict{Float64,Vector{Int}}()
    for (key, list) in pairs(raw)
        seeds[parse(Float64, string(key))] = check(list, "[\"$key\"]")
    end
    for β in betas
        haskey(seeds, β) || error("sampler.init_seeds has no seeds for β = $β (keys: $(join(keys(raw), ", ")))")
    end
    return seeds
end

"""
Starting (w, z, seed) of every chain: a Dict (β, replicate) => (w, z, seed), or `nothing`
for random starts. The replicate is the chain index within a β. A partition used by
several chains (same seed) is computed once and shared: run_chain_gpu copies it.
"""
function initial_partition(config, d, R::Int, K::Int)
    init = String(get(config.sampler, "init", "random"))
    init == "random" && return nothing
    betas = betas_from_config(config)
    n = n_chains_per_beta(config)
    seeds = start_seeds(config, init, betas, n)
    by_seed = Dict{Int,Any}()
    starts = Dict{Tuple{Float64,Int},Any}()
    for β in betas, r in 1:n
        s = seeds[β][r]
        starts[(β, r)] = get!(() -> kmeans_partition(d, R, K, s, "Start seed $s"), by_seed, s)
    end
    for β in betas
        println("β = $β: chains 1-$n start from the k-means seeds $(seeds[β])")
    end
    return starts
end

counts_of(labels::AbstractVector, L::Int) = [count(==(l), labels) for l in 1:L]
