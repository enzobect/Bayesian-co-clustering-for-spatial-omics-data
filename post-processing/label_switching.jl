# Label switching: relabelling of the MCMC draws.
#
# Likelihood and priors are invariant to permutations of the spot-cluster labels (1..R) and
# of the gene-cluster labels (1..K): the raw label "r = 5" does not denote the same group of
# spots in different iterations, nor in different chains. So, BEFORE any posterior summary
# of the block parameters μ_rk, σ²_rk (posterior means, posterior variances, trace plots,
# averages over chains), all draws must be put on a common labelling.
#
# SALSO does not need this: it only uses label-invariant quantities (co-clustering), so its
# point estimate is not affected by label switching, but it gives no relabelled parameters.
#
# Here every draw is permuted to agree as much as possible with a pivot partition (ECR-type
# algorithm, Papastamoulis & Iliopoulos 2010; the optimal permutation solves a linear
# assignment problem), and the pivot is then updated to the most frequent relabelled label
# of every item, until it no longer changes. This gives
#   * one permutation per draw, to relabel μ, σ², the cluster sizes, the trace plots;
#     after relabelling, the posterior of every parameter of every cluster/bicluster is
#     expected to be unimodal;
#   * a point estimate of the partition ALTERNATIVE TO SALSO (the final pivot);
#   * relabelled posterior allocation probabilities of every item.
# Spots and genes are relabelled separately (μ[r, k] is permuted by both).
using Hungarian
using Statistics
using DataFrames

"""
Permutation that best matches one draw to a pivot partition (labels in 1:L).
perm[a] is the pivot label that draw-label `a` is renamed to; it maximises the number
of items i with perm[labels[i]] == pivot[i].
"""
function match_to_pivot(labels::AbstractVector{<:Integer}, pivot::AbstractVector{<:Integer}, L::Int)::Vector{Int}
    overlap = zeros(Int, L, L)
    @inbounds for i in eachindex(labels, pivot)
        overlap[labels[i], pivot[i]] += 1
    end
    assignment, _ = hungarian(maximum(overlap) .- overlap)   # min. cost = max. overlap
    return assignment
end

# One permutation per draw (column of `labels`): L × S matrix.
function permutations_to_pivot(labels::AbstractMatrix{<:Integer}, pivot::AbstractVector{<:Integer}, L::Int)::Matrix{Int}
    S = size(labels, 2)
    perms = Matrix{Int}(undef, L, S)
    Threads.@threads for s in 1:S
        perms[:, s] = match_to_pivot(view(labels, :, s), pivot, L)
    end
    return perms
end

"""
Relabel the draws of a label matrix (items × draws, values in 1:L).
Starting pivot: `pivot` if given, else the last draw. Returns
  perms      L × S, perms[a, s] = new label of label a in draw s
  partition  final pivot (labels in 1:L, not necessarily consecutive)
  probs      items × L relabelled posterior allocation probabilities
  converged  whether the pivot stopped changing within max_iter rounds
"""
function relabel_draws(labels::AbstractMatrix{<:Integer}, L::Int; pivot=nothing, max_iter::Int=50)
    n, S = size(labels)
    piv = Vector{Int}(pivot === nothing ? view(labels, :, S) : pivot)
    perms = Matrix{Int}(undef, L, S)
    freq = zeros(Int, n, L)
    converged = false
    for _ in 1:max_iter
        perms = permutations_to_pivot(labels, piv, L)
        fill!(freq, 0)
        @inbounds for s in 1:S, i in 1:n
            freq[i, perms[labels[i, s], s]] += 1
        end
        new_piv = [argmax(view(freq, i, :)) for i in 1:n]
        n_changed = count(new_piv .!= piv)
        piv = new_piv
        if n_changed == 0
            converged = true
            break
        end
    end
    if !converged
        # The last pivot update happened after these permutations were computed.
        # Recompute them against the pivot that will actually be returned.
        perms = permutations_to_pivot(labels, piv, L)
        fill!(freq, 0)
        @inbounds for s in 1:S, i in 1:n
            freq[i, perms[labels[i, s], s]] += 1
        end
    end
    converged || @warn "Relabelling: the pivot was still changing after $max_iter rounds"
    return (perms=perms, partition=piv, probs=freq ./ S, converged=converged)
end

"""
Renumber a partition 1, 2, ... by decreasing cluster size. Returns the new labels and
`ids`, with ids[c] = original label of new cluster c.
"""
function compact_partition(labels::AbstractVector{<:Integer})
    ids = unique(labels)
    sort!(ids; by=c -> -count(==(c), labels))
    remap = Dict(c => i for (i, c) in enumerate(ids))
    return [remap[c] for c in labels], ids
end

# Relabelled cluster sizes: L × S.
function relabelled_sizes(labels::AbstractMatrix{<:Integer}, perms::AbstractMatrix{Int}, L::Int)::Matrix{Int}
    S = size(labels, 2)
    sizes = zeros(Int, L, S)
    @inbounds for s in 1:S, i in axes(labels, 1)
        sizes[perms[labels[i, s], s], s] += 1
    end
    return sizes
end

# Relabelled block parameters: out[spot_perms[r, s], gene_perms[k, s], s] = θ[r, k, s].
function relabel_blocks(θ::AbstractArray{<:Real,3}, spot_perms::AbstractMatrix{Int}, gene_perms::AbstractMatrix{Int})
    R, K, S = size(θ)
    out = Array{Float64,3}(undef, R, K, S)
    @inbounds for s in 1:S, k in 1:K, r in 1:R
        out[spot_perms[r, s], gene_perms[k, s], s] = θ[r, k, s]
    end
    return out
end

function summary_stats(x::AbstractVector{Float64})
    isempty(x) && return (mean=NaN, sd=NaN, q025=NaN, q975=NaN)
    q = quantile(x, [0.025, 0.975])
    return (mean=mean(x), sd=length(x) > 1 ? std(x) : NaN, q025=q[1], q975=q[2])
end

"""
Posterior summaries of the relabelled block parameters, one row per bicluster (a, b),
where a / b number the spot / gene clusters of the relabelling partition (1 = largest)
and spot_ids[a] / gene_ids[b] are the corresponding relabelled labels.
Only draws in which the block is non-empty are used: in an empty block μ and σ² are draws
from the prior and carry no information on the data.
With the horseshoe prior, `shrinkage_weight` = 1 / (1 + m τ² λ) is the weight of the prior
mean μ0 in the posterior mean of μ (m = size of the block): ≈ 1 for shrunk ("uninteresting")
biclusters, ≈ 0 when the data dominate.
"""
function block_posterior_summary(μ̃, σ̃2, spot_sizes, gene_sizes, spot_ids, gene_ids;
    local_var=nothing, tau2=nothing)
    S = size(μ̃, 3)
    df = DataFrame(spot_cluster=Int[], gene_cluster=Int[], occupancy=Float64[],
        mean_n_spots=Float64[], mean_n_genes=Float64[],
        mu_mean=Float64[], mu_sd=Float64[], mu_q025=Float64[], mu_q975=Float64[],
        mu_ci_contains_zero=Bool[],
        sigma2_mean=Float64[], sigma2_sd=Float64[], sigma2_q025=Float64[], sigma2_q975=Float64[],
        local_var_mean=Float64[], shrinkage_weight=Float64[])
    for (a, r) in enumerate(spot_ids), (b, k) in enumerate(gene_ids)
        keep = [s for s in 1:S if spot_sizes[r, s] > 0 && gene_sizes[k, s] > 0]
        μs = summary_stats(μ̃[r, k, keep])
        σs = summary_stats(σ̃2[r, k, keep])
        lv_mean = sw = NaN
        if local_var !== nothing && !isempty(keep)
            lv_mean = mean(local_var[r, k, keep])
            if tau2 !== nothing
                sw = mean(1 / (1 + spot_sizes[r, s] * gene_sizes[k, s] * tau2[s] * local_var[r, k, s]) for s in keep)
            end
        end
        push!(df, (a, b, length(keep) / S,
            isempty(keep) ? NaN : mean(spot_sizes[r, keep]),
            isempty(keep) ? NaN : mean(gene_sizes[k, keep]),
            μs.mean, μs.sd, μs.q025, μs.q975, μs.q025 <= 0 <= μs.q975,
            σs.mean, σs.sd, σs.q025, σs.q975,
            lv_mean, sw))
    end
    return df
end

"""
Differences between spot clusters, gene cluster by gene cluster: for every pair of spot
clusters (a, c) and gene cluster b, the posterior of μ_ab - μ_cb, computed draw by draw on
the relabelled draws (draws in which both blocks are non-empty). Clusters are never merged,
so differences that only show up in some gene clusters stay visible.
"""
function spot_cluster_contrasts(μ̃, spot_sizes, gene_sizes, spot_ids, gene_ids)
    S = size(μ̃, 3)
    df = DataFrame(spot_cluster_a=Int[], spot_cluster_b=Int[], gene_cluster=Int[], n_draws=Int[],
        diff_mean=Float64[], diff_q025=Float64[], diff_q975=Float64[], prob_a_greater=Float64[])
    na = length(spot_ids)
    for a in 1:na, c in (a+1):na, (b, k) in enumerate(gene_ids)
        r1, r2 = spot_ids[a], spot_ids[c]
        keep = [s for s in 1:S if spot_sizes[r1, s] > 0 && spot_sizes[r2, s] > 0 && gene_sizes[k, s] > 0]
        d = μ̃[r1, k, keep] .- μ̃[r2, k, keep]
        st = summary_stats(d)
        push!(df, (a, c, b, length(keep), st.mean, st.q025, st.q975, isempty(d) ? NaN : mean(d .> 0)))
    end
    return df
end
