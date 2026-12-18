# Starting partition of the chains (simulation_gpu.jl), config.json "sampler":
#   "init": "random"   every chain starts from its own random labels (default)
#   "init": "kmeans"   every chain starts from the SAME partition: k-means of the spots
#                      (rows of the preprocessed matrix, R clusters) and of the genes
#                      (columns, K clusters), with a fixed seed ("init_seed", optional).
# With "kmeans" the chains differ only by the random numbers of their own seed. If they
# still end up in different partitions, the posterior is really multimodal; if they stay
# together, the disagreement of random-start chains comes from where they start.
#
# Included by simulation_gpu.jl (uses its AT, FT and onehot).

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
Starting (w, z) shared by every chain, or `nothing` for random starts.
"""
function initial_partition(config, d, R::Int, K::Int)
    init = String(get(config.sampler, "init", "random"))
    init == "random" && return nothing
    init == "kmeans" || error("sampler.init must be \"random\" or \"kmeans\", got \"$init\"")

    rng = Random.Xoshiro(Int(get(config.sampler, "init_seed", DEFAULT_INIT_SEED)))
    t0 = time()
    w, it_w = kmeans_rows(d.Y, R; rng=rng)
    Yt = permutedims(d.Y)                                 # genes as rows
    z, it_z = kmeans_rows(Yt, K; rng=rng)
    Yt = nothing
    nw = sort(counts_of(Array(w), R); rev=true)
    nz = sort(counts_of(Array(z), K); rev=true)
    println("Common start (k-means, $(round(time() - t0, digits=1)) s): ",
        "spots $it_w iterations, cluster sizes $nw; genes $it_z iterations, cluster sizes $nz")
    return (w=w, z=z)
end

counts_of(labels::AbstractVector, L::Int) = [count(==(l), labels) for l in 1:L]
