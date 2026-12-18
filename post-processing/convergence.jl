# Convergence across chains, for every β of a sweep.
#
# The trace plots after relabelling show every chain stuck at its own level: this is NOT
# label switching (the relabelling puts the chains on a common numbering), it is poor
# mixing: each chain settles in a different local mode of the partition and never leaves.
# This script measures it, for every group of chains with the same β:
#   * agreement of the partitions: adjusted Rand index (ARI) between the relabelling point
#     estimates of every pair of chains (1 = same partition), for spots and for genes;
#   * split R-hat (Gelman-Rubin) of μ_rk and σ²_rk, after relabelling all the draws of the
#     group to a common pivot. R-hat ≈ 1 means the chains sample the same distribution;
#     values >> 1.1 mean the chains disagree (between-chain variance >> within-chain).
# Expected: low β -> chains mix (ARI high, R-hat close to 1); high β -> the Potts prior
# freezes the spot labels and the chains disagree.
#
# Output (path_to_diagnostics / path_to_final_figures):
#   convergence_summary.csv        one row per β
#   convergence_blocks_beta<β>.csv R-hat of every bicluster
#   convergence_vs_beta.png        ARI and R-hat against β
#
# Needs sampler.save_mu_sigma2 = true and at least 2 chains per β. Run from this folder:
#     julia -t 4 convergence.jl
include("utils.jl")
include("label_switching.jl")
using Clustering   # randindex
using CSV, DataFrames, Statistics, Printf
using CairoMakie

const MIN_BLOCK_FRAC = 0.9   # R-hat only for blocks non-empty in at least this fraction of the draws

"""
Split R-hat (Gelman et al., BDA3) of draws x with chain index `chain`: every chain is cut in
two halves, then the classical potential scale reduction factor is computed.
"""
function split_rhat(x::AbstractVector{<:Real}, chain::AbstractVector{<:Integer})
    parts = Vector{Vector{Float64}}()
    for c in unique(chain)
        xc = Float64.(x[chain.==c])
        h = length(xc) ÷ 2
        h < 2 && continue
        push!(parts, xc[1:h], xc[end-h+1:end])
    end
    length(parts) < 2 && return NaN
    n = minimum(length, parts)
    parts = [p[1:n] for p in parts]
    means = mean.(parts)
    W = mean(var.(parts))
    B = n * var(means)
    W == 0 && return B == 0 ? 1.0 : Inf
    var_plus = (n - 1) / n * W + B / n
    return sqrt(var_plus / W)
end

# ARI between every pair of chains, from the relabelling point estimate of each chain.
function pairwise_ari(labels::AbstractMatrix{<:Integer}, chain::AbstractVector{<:Integer}, L::Int)
    chains = unique(chain)
    est = [compact_partition(relabel_draws(labels[:, chain.==c], L).partition)[1] for c in chains]
    aris = Float64[]
    for a in eachindex(est), b in (a+1):length(est)
        push!(aris, randindex(est[a], est[b])[1])
    end
    return aris
end

function convergence_group(paths)
    info = load_run_info(paths[1])
    β = info.beta
    println("\nβ = $β: $(length(paths)) chains")
    samples = collect_samples(paths)
    samples.μ === nothing && error("μ and σ² were not saved (sampler.save_mu_sigma2 = false): rerun the sampler.")
    R = Int(config.hyper_parameters.R)
    K = Int(config.hyper_parameters.K)

    # 1. agreement of the partitions between chains
    spot_ari = pairwise_ari(samples.w, samples.chain, R)
    gene_ari = pairwise_ari(samples.z, samples.chain, K)

    # 2. R-hat of the relabelled block parameters (common pivot for all chains)
    spot_rl = relabel_draws(samples.w, R)
    gene_rl = relabel_draws(samples.z, K)
    μ̃ = relabel_blocks(samples.μ, spot_rl.perms, gene_rl.perms)
    σ̃2 = relabel_blocks(samples.σ2, spot_rl.perms, gene_rl.perms)
    spot_sizes = relabelled_sizes(samples.w, spot_rl.perms, R)
    gene_sizes = relabelled_sizes(samples.z, gene_rl.perms, K)

    blocks = DataFrame(spot_cluster=Int[], gene_cluster=Int[], frac_nonempty=Float64[],
        mean_spots=Float64[], mean_genes=Float64[], rhat_mu=Float64[], rhat_sigma2=Float64[])
    for r in 1:R, k in 1:K
        nonempty = (spot_sizes[r, :] .> 0) .& (gene_sizes[k, :] .> 0)
        frac = mean(nonempty)
        frac < MIN_BLOCK_FRAC && continue
        keep = findall(nonempty)
        push!(blocks, (r, k, frac, mean(spot_sizes[r, keep]), mean(gene_sizes[k, keep]),
            split_rhat(μ̃[r, k, keep], samples.chain[keep]),
            split_rhat(log.(σ̃2[r, k, keep]), samples.chain[keep])))
    end
    sort!(blocks, :rhat_mu; rev=true)

    mkpath(DIAGNOSTICS_DIR)
    CSV.write(joinpath(DIAGNOSTICS_DIR, "convergence_blocks_beta$(replace(string(β), "." => "p")).csv"), blocks)

    finite(x) = filter(isfinite, x)
    rμ = finite(blocks.rhat_mu)
    row = (beta=Float64(β), n_chains=length(paths),
        spot_ari_mean=mean(spot_ari), spot_ari_min=minimum(spot_ari),
        gene_ari_mean=mean(gene_ari), gene_ari_min=minimum(gene_ari),
        n_blocks=nrow(blocks),
        rhat_mu_median=isempty(rμ) ? NaN : median(rμ),
        rhat_mu_max=isempty(rμ) ? NaN : maximum(rμ),
        frac_blocks_rhat_below_1p1=isempty(rμ) ? NaN : mean(rμ .< 1.1))
    @printf("   ARI between chains: spots %.3f (min %.3f), genes %.3f (min %.3f)\n",
        row.spot_ari_mean, row.spot_ari_min, row.gene_ari_mean, row.gene_ari_min)
    @printf("   R-hat of μ over %d blocks: median %.2f, max %.2f, %.0f%% below 1.1\n",
        row.n_blocks, row.rhat_mu_median, row.rhat_mu_max, 100 * row.frac_blocks_rhat_below_1p1)
    return row
end

function plot_convergence(path, df::DataFrame)
    fig = Figure(size=(900, 380))
    ax1 = Axis(fig[1, 1]; xlabel="β", ylabel="ARI between chains", xscale=log10,
        title="Agreement of the partitions")
    scatterlines!(ax1, df.beta, df.spot_ari_mean; label="spots (mean)")
    scatterlines!(ax1, df.beta, df.gene_ari_mean; label="genes (mean)")
    scatterlines!(ax1, df.beta, df.spot_ari_min; linestyle=:dash, label="spots (min)")
    scatterlines!(ax1, df.beta, df.gene_ari_min; linestyle=:dash, label="genes (min)")
    ylims!(ax1, -0.05, 1.05)
    axislegend(ax1; position=:lb)

    ax2 = Axis(fig[1, 2]; xlabel="β", ylabel="split R-hat of μ", xscale=log10, yscale=log10,
        title="R-hat of the block means")
    clip(x) = clamp(isfinite(x) ? x : 1e6, 1.0, 1e6)
    scatterlines!(ax2, df.beta, clip.(df.rhat_mu_median); label="median")
    scatterlines!(ax2, df.beta, clip.(df.rhat_mu_max); label="max")
    hlines!(ax2, [1.1]; color=:black, linestyle=:dash)
    axislegend(ax2; position=:lt)
    save(path, fig)
end

function main()
    groups = group_by_beta(history_files())
    rows = []
    for paths in groups
        if length(paths) < 2
            println("\nSkipping $(basename(paths[1])): convergence needs at least 2 chains with the same β")
            continue
        end
        push!(rows, convergence_group(paths))
    end
    isempty(rows) && error("No β with at least 2 chains.")
    df = DataFrame(rows)
    sort!(df, :beta)

    out_csv = joinpath(DIAGNOSTICS_DIR, "convergence_summary.csv")
    CSV.write(out_csv, df)
    println("\nSaved $(abspath(out_csv))")
    mkpath(FIGURES_DIR)
    out_png = joinpath(FIGURES_DIR, "convergence_vs_beta.png")
    plot_convergence(out_png, df)
    println("Saved $(abspath(out_png))")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
