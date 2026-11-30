# Figures of the post-processing (CairoMakie, saved as PNG).
using CairoMakie
using Printf
using Random
using Statistics
using DataFrames

"""
Heatmap of the posterior mean of μ for every bicluster (rows: spot clusters, columns: gene
clusters, numbered as in the relabelling partition). Diverging colours centred at 0:
on centred data red = over-expressed, blue = under-expressed; grey = no draw with that block.
"""
function plot_block_means(path, summary::DataFrame; title="Posterior mean of μ (relabelled)")
    R = maximum(summary.spot_cluster)
    K = maximum(summary.gene_cluster)
    M = fill(NaN, R, K)
    for row in eachrow(summary)
        M[row.spot_cluster, row.gene_cluster] = row.mu_mean
    end
    m = maximum(abs, filter(!isnan, M); init=1e-12)

    fig = Figure(size=(200 + 45K, 140 + 32R))
    ax = Axis(fig[1, 1]; title=title, xlabel="gene cluster", ylabel="spot cluster",
        xticks=1:K, yticks=1:R, yreversed=true)
    hm = heatmap!(ax, 1:K, 1:R, permutedims(M); colormap=Reverse(:RdBu), colorrange=(-m, m),
        nan_color=:lightgrey)
    for row in eachrow(summary)
        isnan(row.mu_mean) && continue
        text!(ax, row.gene_cluster, row.spot_cluster; text=@sprintf("%.2f", row.mu_mean),
            align=(:center, :center), fontsize=9)
    end
    Colorbar(fig[1, 2], hm; label="posterior mean of μ")
    save(path, fig)
end

"""
Normal QQ plots of the standardised values of the given blocks [(r, k), ...] of a final
partition (at most `max_points` values per block, sampled at random): points on the
diagonal = the normality assumption of the block holds.
"""
function plot_block_qq(path, y, spot_labels, gene_labels, blocks; max_points::Int=5000, seed::Int=1)
    isempty(blocks) && return
    rng = Xoshiro(seed)
    ncol = min(3, length(blocks))
    nrow = cld(length(blocks), ncol)
    fig = Figure(size=(330ncol, 310nrow))
    for (p, (r, k)) in enumerate(blocks)
        vals = vec(y[findall(==(r), spot_labels), findall(==(k), gene_labels)])
        n = length(vals)
        n > max_points && (vals = vals[randperm(rng, n)[1:max_points]])
        s = std(vals)
        s > 0 || continue
        zs = (vals .- mean(vals)) ./ s
        ax = Axis(fig[fld1(p, ncol), mod1(p, ncol)]; title="block ($r, $k), n = $n",
            xlabel="normal quantiles", ylabel="standardised values")
        qqnorm!(ax, zs; qqline=:identity, markersize=3)
    end
    save(path, fig)
end

# Box plot, per spot cluster, of the Moran's I of the residuals of every gene.
function plot_residual_moran(path, df::DataFrame; partition_name="final")
    ok = .!isnan.(df.I)
    fig = Figure(size=(max(500, 60 * length(unique(df.spot_cluster)) + 150), 420))
    ax = Axis(fig[1, 1]; xlabel="spot cluster ($partition_name partition)",
        ylabel="Moran's I of the residuals (one per gene)",
        title="Spatial autocorrelation left inside the spot clusters",
        xticks=sort(unique(df.spot_cluster)))
    boxplot!(ax, df.spot_cluster[ok], df.I[ok])
    hlines!(ax, [0.0]; color=:black, linestyle=:dash, linewidth=1)
    save(path, fig)
end

"""
Left: Moran's I of every gene in the data against the posterior mean of the Moran's I of
its residuals (below the diagonal = spatial dependence explained by the co-clustering).
Right: distribution of the residual Moran's I over genes and draws.
"""
function plot_moran_draws(path, data_I::AbstractVector, resid_I::AbstractMatrix)
    fig = Figure(size=(1000, 420))
    ax1 = Axis(fig[1, 1]; xlabel="Moran's I of the gene (data)",
        ylabel="posterior mean Moran's I of the residuals",
        title="Spatial autocorrelation before / after the model")
    scatter!(ax1, data_I, vec(mean(resid_I; dims=2)); markersize=8)
    ablines!(ax1, 0, 1; color=:grey, linestyle=:dash)
    hlines!(ax1, [0.0]; color=:black, linewidth=1)
    ax2 = Axis(fig[1, 2]; xlabel="Moran's I of the residuals", ylabel="density",
        title="Over genes and posterior draws ($(size(resid_I, 2)) draws)")
    hist!(ax2, filter(!isnan, vec(resid_I)); bins=60, normalization=:pdf)
    vlines!(ax2, [0.0]; color=:black, linestyle=:dash, linewidth=1)
    save(path, fig)
end
