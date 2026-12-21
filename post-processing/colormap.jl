# Main post-processing script. Run from this folder:
#     julia -t 4 colormap.jl [chains | merged | <file number>]   (no argument: menu)
# For every chain (or every group of chains with the same β, merged) it produces
#   * SALSO point estimates of the spot and gene partitions (label-invariant, no relabelling),
#   * the relabelling partition (label_switching.jl), an alternative point estimate to SALSO,
#     and its agreement with SALSO (adjusted Rand index),
#   * if μ, σ² were saved (sampler.save_mu_sigma2 = true): relabelled posterior summaries of
#     every bicluster, contrasts between spot clusters per gene cluster, heatmap of the means,
#     posterior distribution of Moran's I of the residuals,
#   * on the final partition (postprocessing.final_partition): block statistics with
#     normality checks, QQ plots, Moran's I of the residuals inside every spot cluster,
#   * honeycomb maps, a text report and one row in beta_summary.csv (to compare β values).
using Printf
using NearestNeighbors    # lattice spacing / orientation for the honeycomb
using Statistics
using CSV
using DataFrames
using JSON
using Dates

include("utils.jl")
include("clustering.jl")
include("salso.jl")
include("block_statistics.jl")
include("label_switching.jl")
include("moran.jl")
include("plots.jl")

const BASE_COLORS    = config.plot.base_colors
const HEX_SCALE      = config.plot.hex_scale        # <1 shrinks hexagons slightly to leave gaps
const FLIP_Y         = config.plot.flip_y           # true: y increases upwards, like a normal scatter plot

const FINAL_PARTITION = String(get(POSTPROCESSING, "final_partition", "salso"))  # "salso" or "relabel"
const MORAN_DRAWS     = Int(get(POSTPROCESSING, "moran_draws", 50))     # draws for the residual Moran's I (0 = skip)
const N_QQ_BLOCKS     = Int(get(POSTPROCESSING, "n_qq_blocks", 6))      # largest blocks shown in the QQ plots

FINAL_PARTITION in ("salso", "relabel") ||
    error("postprocessing.final_partition must be \"salso\" or \"relabel\", got \"$FINAL_PARTITION\"")

function hsl_hex(h, s, l)
    c = (1 - abs(2l - 1)) * s
    x = c * (1 - abs(mod(h / 60, 2) - 1))
    m = l - c / 2
    r, g, b = h < 60 ? (c, x, 0) : h < 120 ? (x, c, 0) : h < 180 ? (0, c, x) :
              h < 240 ? (0, x, c) : h < 300 ? (x, 0, c) : (c, 0, x)
    return @sprintf("#%02X%02X%02X", round(Int, 255 * (r + m)), round(Int, 255 * (g + m)), round(Int, 255 * (b + m)))
end

function cluster_colors(k)
    cols = copy(BASE_COLORS)
    for m in (length(cols)+1):k
        push!(cols, hsl_hex(mod((m - 1) * 137.508, 360), 0.65, isodd(m) ? 0.45 : 0.62))
    end
    return cols[1:k]
end

# ---------------------------------------------------------------------------
# 4a. honeycomb
#     Hexagon size and orientation are estimated from the data: the nearest-neighbour distance d of
#     a hexagonal lattice gives circumradius d/sqrt(3); neighbour directions are at theta0 + m*60deg
#     and the hexagon vertices point at theta0 + 30deg + m*60deg.
# ---------------------------------------------------------------------------
function hex_geometry(coords::Matrix{Float64})
    tree = KDTree(coords')
    idxs, dists = knn(tree, coords', 2, true)
    d = median([dists[i][2] for i in axes(coords, 1)])
    z = 0.0 + 0.0im
    for i in axes(coords, 1)
        j = idxs[i][2]
        z += exp(6im * atan(coords[j, 2] - coords[i, 2], coords[j, 1] - coords[i, 1]))
    end
    theta0 = angle(z) / 6
    return d / sqrt(3), theta0, d
end

function write_honeycomb_svg(path, coords, labels, colors; title = "")
    R, theta0, _ = hex_geometry(coords)
    R *= HEX_SCALE
    vang = [theta0 + pi / 6 + m * pi / 3 for m in 0:5]
    vx = R .* cos.(vang)
    vy = R .* sin.(vang)

    xmin, xmax = extrema(coords[:, 1]); ymin, ymax = extrema(coords[:, 2])
    pad = 1.2 * R
    plot_w = 900.0
    s = plot_w / (xmax - xmin + 2pad)
    plot_h = (ymax - ymin + 2pad) * s
    top = 40.0; legend_w = 170.0
    W = plot_w + legend_w + 20; H = max(plot_h, 30.0 + 22 * length(colors)) + top + 20

    tx(x) = (x - xmin + pad) * s
    ty(y) = FLIP_Y ? top + (ymax - y + pad) * s : top + (y - ymin + pad) * s

    k = length(colors)
    sizes = [count(==(c), labels) for c in 1:k]
    io = IOBuffer()
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="$(round(Int, W))" height="$(round(Int, H))" viewBox="0 0 $(round(Int, W)) $(round(Int, H))" font-family="sans-serif">""")
    println(io, """<rect width="100%" height="100%" fill="white"/>""")
    println(io, """<text x="10" y="26" font-size="18" font-weight="bold">$(title)</text>""")
    # one hexagon shape, centred at 0, reused for every spot with <use> (fill and stroke come
    # from the cluster's <g>): files are less than half the size of one <polygon> per spot
    fy = FLIP_Y ? -1 : 1
    hexd = "M" * join((@sprintf("%.2f,%.2f", vx[m] * s, fy * vy[m] * s) for m in 1:6), " L") * " Z"
    println(io, """<defs><path id="h" d="$hexd"/></defs>""")
    for c in 1:k
        println(io, """<g fill="$(colors[c])" stroke="$(colors[c])" stroke-width="0.5" stroke-linejoin="round">""")
        for i in findall(==(c), labels)
            @printf(io, "<use xlink:href=\"#h\" x=\"%.1f\" y=\"%.1f\"/>\n", tx(coords[i, 1]), ty(coords[i, 2]))
        end
        println(io, "</g>")
    end
    lx = plot_w + 20
    for c in 1:k
        y = top + 4 + 22 * (c - 1)
        println(io, """<rect x="$lx" y="$y" width="16" height="16" fill="$(colors[c])"/>""")
        println(io, """<text x="$(lx + 24)" y="$(y + 13)" font-size="13">cluster $c (n=$(sizes[c]))</text>""")
    end
    println(io, "</svg>")
    write(path, String(take!(io)))
end

function write_posterior_report(path::AbstractString, history_paths, info, res, block_stats)
    open(path, "w") do io
        for history_path in history_paths
            println(io, "history_file = $(abspath(history_path))")
        end
        println(io, "beta = $(info.beta)")
        println(io, "seed = $(info.seed)")
        println(io, "replicate = $(info.replicate)")
        println(io, "preprocessing = $(preprocessing_tag(preprocessing_settings(config)))")
        println(io, "spots = $(res.n_spots)")
        println(io, "iterations = $(join(res.n_iter, ", "))")
        println(io, "posterior_samples = $(res.n_samples)")
        println(io, "spot_clusters = $(res.spot_k)")
        println(io, "spot_posterior_expected_VI_loss = $(res.spot_loss)")
        println(io, "gene_clusters = $(res.gene_k)")
        println(io, "gene_posterior_expected_VI_loss = $(res.gene_loss)")
        println(io, "relabel_spot_clusters = $(res.rl_spot_k)")
        println(io, "relabel_gene_clusters = $(res.rl_gene_k)")
        println(io, "spot_ARI_salso_vs_relabel = $(res.spot_ari)")
        println(io, "gene_ARI_salso_vs_relabel = $(res.gene_ari)")
        println(io, "same_label_neighbour_frac = $(res.same_label_frac)")

        println(io, "\nBLOCK STATISTICS")
        println(io, "Empirical statistics conditional on the final $(res.partition_name) partitions.")
        println(io, "Means are sample averages; variances use denominator n - 1.")
        println(io, "Skewness and excess kurtosis are 0 for normal data (normality check of the blocks).")
        println(io, "The parameter prior is not directly used in these calculations.")
        println(io, "Cluster-assignment uncertainty is not included.")

        println(io, "\n" * join(names(block_stats), '\t'))
        for row in eachrow(block_stats)
            println(io, join(collect(row), '\t'))
        end
    end
end

# history_paths: one file, or several chains with the same β that are merged
function process_history(history_paths, ctx)
    println("\nProcessing $(join(basename.(history_paths), ", "))")
    infos = load_run_info.(history_paths)
    check_preprocessing(infos)
    info = (beta = infos[1].beta,
            seed = join([i.seed for i in infos], ", "),
            replicate = join([i.replicate for i in infos], ", "))
    println("   β = $(info.beta), seed = $(info.seed), replicate = $(info.replicate)")

    # burn-in and thinning in each chain, then the chains one after the other
    samples = collect_samples(history_paths)
    N, n_samples = size(samples.w)
    @assert size(ctx.coords, 1) == N "coordinates ($(size(ctx.coords, 1))) and samples ($N) disagree on the number of spots"
    @assert size(ctx.y, 1) == N "data ($(size(ctx.y, 1))) and samples ($N) disagree on the number of spots"
    cols = 1:n_samples
    R_MCMC = Int(config.hyper_parameters.R)
    K_MCMC = Int(config.hyper_parameters.K)

    stem = splitext(basename(history_paths[1]))[1]
    if length(history_paths) > 1
        stem = replace(stem, r"_chain.*" => "") * "_merged"
    end
    mkpath(FIGURES_DIR)
    mkpath(DIAGNOSTICS_DIR)
    fig_path(name) = joinpath(FIGURES_DIR, "$(stem)_$name")
    diag_path(name) = joinpath(DIAGNOSTICS_DIR, "$(stem)_$name")

    # distance as (1 - posterior prob. of i and j being in the same cluster)
    # D, ns = coclustering_distance(group_iter, cols)
    # TODO: use strategy to be able to switch the clustering algorithm
    # labels,k = preform_heirarchial_clustering(D,LINKAGE)

    # ---- 1. SALSO (label-invariant: no relabelling needed) ----
    labels, k, expected_loss = perform_salso(samples.w, cols; max_clusters=R_MCMC)
    println("SALSO selected $k spot clusters")
    println("Posterior expected VI loss: $expected_loss")
    gene_labels, gene_k, gene_loss = perform_salso(samples.z, cols; max_clusters=K_MCMC)
    println("SALSO selected $gene_k gene clusters")
    println("Gene posterior expected VI loss: $gene_loss")

    # ---- 2. label switching: relabel the draws, partition alternative to SALSO ----
    spot_rl = relabel_draws(samples.w, R_MCMC)
    gene_rl = relabel_draws(samples.z, K_MCMC)
    rl_labels, rl_spot_ids = compact_partition(spot_rl.partition)
    rl_gene_labels, rl_gene_ids = compact_partition(gene_rl.partition)
    spot_ari = randindex(labels, rl_labels)[1]
    gene_ari = randindex(gene_labels, rl_gene_labels)[1]
    println("Relabelling partition: $(length(rl_spot_ids)) spot clusters, $(length(rl_gene_ids)) gene clusters " *
            "(ARI with SALSO: spots $(round(spot_ari, digits=3)), genes $(round(gene_ari, digits=3)))")

    final = FINAL_PARTITION == "relabel" ?
            (spots=rl_labels, genes=rl_gene_labels, name="relabelling") :
            (spots=labels, genes=gene_labels, name="SALSO")

    # ---- 3. relabelled posterior of the block parameters (needs μ, σ²) ----
    if samples.μ !== nothing
        μ̃ = relabel_blocks(samples.μ, spot_rl.perms, gene_rl.perms)
        σ̃2 = relabel_blocks(samples.σ2, spot_rl.perms, gene_rl.perms)
        spot_sizes = relabelled_sizes(samples.w, spot_rl.perms, R_MCMC)
        gene_sizes = relabelled_sizes(samples.z, gene_rl.perms, K_MCMC)
        local_var = samples.local_var === nothing ? nothing :
                    relabel_blocks(samples.local_var, spot_rl.perms, gene_rl.perms)

        post = block_posterior_summary(μ̃, σ̃2, spot_sizes, gene_sizes, rl_spot_ids, rl_gene_ids;
            local_var=local_var, tau2=samples.tau2)
        CSV.write(diag_path("bicluster_posterior.csv"), post)
        contrasts = spot_cluster_contrasts(μ̃, spot_sizes, gene_sizes, rl_spot_ids, rl_gene_ids)
        CSV.write(diag_path("spot_cluster_contrasts.csv"), contrasts)
        plot_block_means(fig_path("block_means.png"), post;
            title="Posterior mean of μ (relabelled), β = $(info.beta)")
        println("Saved relabelled bicluster posterior and spot-cluster contrasts")
    else
        println("μ and σ2 were not saved (sampler.save_mu_sigma2 = false): " *
                "skipping relabelled posterior summaries and residual Moran's I over draws")
    end

    # ---- 4. diagnostics on the final partition ----
    block_stats = block_statistics(ctx.y, final.spots, final.genes)
    CSV.write(diag_path("block_statistics.csv"), block_stats)

    # normality: QQ plots of the largest blocks
    nonempty = filter(row -> row.n_values > 0, block_stats)
    largest = sort(nonempty, :n_values; rev=true)
    qq_blocks = [(row.spot_cluster, row.gene_cluster) for row in eachrow(first(largest, N_QQ_BLOCKS))]
    plot_block_qq(fig_path("block_qq.png"), ctx.y, final.spots, final.genes, qq_blocks)

    # spatial dependence left inside every spot cluster
    resid_moran = residual_moran_by_cluster(ctx.y, ctx.graph, final.spots, final.genes,
        block_mean_matrix(block_stats); gene_names=ctx.genes)
    CSV.write(diag_path("residual_moran_by_cluster.csv"), resid_moran)
    plot_residual_moran(fig_path("residual_moran_by_cluster.png"), resid_moran; partition_name=final.name)

    # posterior distribution of the residual Moran's I (whole graph)
    if samples.μ !== nothing && MORAN_DRAWS > 0
        draws = unique(round.(Int, range(1, n_samples; length=min(MORAN_DRAWS, n_samples))))
        resid_I = residual_moran_draws(ctx.y, ctx.graph, samples.w, samples.z, samples.μ, draws)
        nanquantile(x, p) = (v = filter(!isnan, x); isempty(v) ? NaN : quantile(v, p))
        CSV.write(diag_path("residual_moran_draws.csv"),
            DataFrame(gene=ctx.genes, data_I=ctx.gene_I,
                resid_I_mean=vec(mean(resid_I; dims=2)),
                resid_I_q05=[nanquantile(r, 0.05) for r in eachrow(resid_I)],
                resid_I_q95=[nanquantile(r, 0.95) for r in eachrow(resid_I)]))
        plot_moran_draws(fig_path("residual_moran_draws.png"), ctx.gene_I, resid_I)
    end

    # ---- 5. maps ----
    write_honeycomb_svg(fig_path("salso.svg"), ctx.coords, labels, cluster_colors(k);
        title="SALSO spot clusters (β = $(info.beta), chain $(info.replicate), k = $k)")
    write_honeycomb_svg(fig_path("relabel.svg"), ctx.coords, rl_labels, cluster_colors(length(rl_spot_ids));
        title="Relabelling spot clusters (β = $(info.beta), chain $(info.replicate), k = $(length(rl_spot_ids)))")

    # ---- 6. report and summary ----
    same_frac = same_label_fraction(ctx.graph, final.spots)
    res = (n_spots=N, n_iter=samples.n_iter, n_samples=n_samples,
        spot_k=k, spot_loss=expected_loss, gene_k=gene_k, gene_loss=gene_loss,
        rl_spot_k=length(rl_spot_ids), rl_gene_k=length(rl_gene_ids),
        spot_ari=spot_ari, gene_ari=gene_ari, same_label_frac=same_frac,
        partition_name=final.name)
    write_posterior_report(diag_path("posterior_loss.txt"), history_paths, info, res, block_stats)
    append_summary_row(DataFrame(file=stem, beta=info.beta, replicate=info.replicate,
        seed=info.seed, spot_clusters=k, spot_VI_loss=expected_loss,
        gene_clusters=gene_k, gene_VI_loss=gene_loss,
        relabel_spot_clusters=res.rl_spot_k, relabel_gene_clusters=res.rl_gene_k,
        spot_ARI_salso_vs_relabel=spot_ari, gene_ARI_salso_vs_relabel=gene_ari,
        same_label_neighbour_frac=same_frac))
    println("Saved figures in $(abspath(FIGURES_DIR))")
    println("Saved diagnostics in $(abspath(DIAGNOSTICS_DIR))")
end

# one row per processed chain: compare β values / chains at a glance
function append_summary_row(row::DataFrame)
    path = joinpath(DIAGNOSTICS_DIR, "beta_summary.csv")
    if isfile(path)
        header = strip(open(readline, path))
        if header != join(names(row), ",")
            backup = joinpath(DIAGNOSTICS_DIR, "beta_summary_old_$(Dates.format(now(), "yyyy-mm-dd_HH-MM-SS")).csv")
            mv(path, backup)
            println("beta_summary.csv had other columns (older version): moved to $(abspath(backup))")
        end
    end
    CSV.write(path, row; append = isfile(path))
    println("Appended to summary: $(abspath(path))")
end

function main()
    ex = load_expression(config)
    coords_df = CSV.read(COORDS_FILE, DataFrames.DataFrame)
    coords = Float64.(Matrix(coords_df[:, 2:3]))
    graph = spot_graph(load_adjacency(config))
    gene_I = [r.I for r in gene_morans_I(ex.y, graph)]   # Moran's I of every gene in the (preprocessed) data
    ctx = (y=ex.y, genes=ex.genes, coords=coords, graph=graph, gene_I=gene_I)

    for history_paths in choose_history_groups()
        process_history(history_paths, ctx)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
