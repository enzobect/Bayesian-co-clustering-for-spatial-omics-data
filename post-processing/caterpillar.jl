# Trace plots ("caterpillars") of the block parameters μ_rk and σ²_rk, AFTER relabelling.
#
# Raw labels switch during a run and between chains, so the trace of the raw μ[5, 5] mixes
# different biclusters. Here the post-burn-in draws (burn-in / thin from config.json) are
# relabelled (label_switching.jl), then every iteration, burn-in included, is permuted to the
# resulting pivot partitions and the traces of the N_BLOCKS largest biclusters are drawn, one
# colour per chain: chains with the same β are compared on the same labelling.
# Rows 3-4: number of spots and of genes in each block, to tell reallocations from switches.
# Iterations in which the bicluster is empty are left blank (μ, σ² are prior draws there).
#
# Needs sampler.save_mu_sigma2 = true. Run from this folder:
#     julia -t 4 caterpillar.jl [chains | merged | <file number>]   (no argument: menu)
include("utils.jl")
include("label_switching.jl")
using CairoMakie
using LaTeXStrings
using Statistics

const N_BLOCKS = 4      # number of biclusters shown (largest of the relabelling partition)
const TRACE_THIN = 1    # thinning used for the plot only

# Traces of block (r, k) (relabelled numbering) for one chain, streaming over its history.
function relabelled_traces(history, spot_pivot, gene_pivot, R, K, blocks)
    its = collect(1:TRACE_THIN:length(history))
    μ_tr = fill(NaN, length(blocks), length(its))
    σ_tr = fill(NaN, length(blocks), length(its))
    ns_tr = zeros(Int, length(blocks), length(its))   # spots in the block
    ng_tr = zeros(Int, length(blocks), length(its))   # genes in the block
    for (s, t) in enumerate(its)
        st = history[t]
        inv_sp = invperm(match_to_pivot(st.w, spot_pivot, R))   # relabelled -> raw label
        inv_gp = invperm(match_to_pivot(st.z, gene_pivot, K))
        n_spots = zeros(Int, R)
        n_genes = zeros(Int, K)
        for a in st.w
            n_spots[a] += 1
        end
        for b in st.z
            n_genes[b] += 1
        end
        for (p, (r, k)) in enumerate(blocks)
            rr, kk = inv_sp[r], inv_gp[k]
            ns_tr[p, s] = n_spots[rr]
            ng_tr[p, s] = n_genes[kk]
            if n_spots[rr] > 0 && n_genes[kk] > 0
                μ_tr[p, s] = st.μ[rr, kk]
                σ_tr[p, s] = st.σ2[rr, kk]
            end
        end
    end
    return its, μ_tr, σ_tr, ns_tr, ng_tr
end

function plot_caterpillars(paths)
    println("\nTrace plots for $(join(basename.(paths), ", "))")
    R = Int(config.hyper_parameters.R)
    K = Int(config.hyper_parameters.K)

    # pivots from the post-burn-in draws (same as colormap.jl, so the numbering agrees)
    post = collect_samples(paths)
    post.μ === nothing && error("The selected histories contain summarized states with μ and σ2 set to 1×1 placeholders. " *
                                "Set sampler.save_mu_sigma2 = true and rerun the sampler.")
    spot_rl = relabel_draws(post.w, R)
    gene_rl = relabel_draws(post.z, K)
    spot_labels, spot_ids = compact_partition(spot_rl.partition)
    gene_labels, gene_ids = compact_partition(gene_rl.partition)

    # largest biclusters (a, b) of the relabelling partition, in compact numbering
    spot_n = [count(==(a), spot_labels) for a in eachindex(spot_ids)]
    gene_n = [count(==(b), gene_labels) for b in eachindex(gene_ids)]
    ab = sort(vec([(a, b) for a in eachindex(spot_ids), b in eachindex(gene_ids)]);
        by=x -> -spot_n[x[1]] * gene_n[x[2]])
    ab = ab[1:min(N_BLOCKS, length(ab))]
    blocks = [(spot_ids[a], gene_ids[b]) for (a, b) in ab]   # relabelled labels in 1:R, 1:K

    fig = Figure(size=(380 * length(blocks), 1200))
    axes_μ = [Axis(fig[1, p]; title="spot cluster $a × gene cluster $b", ylabel=L"\mu", xlabel="iteration")
              for (p, (a, b)) in enumerate(ab)]
    axes_σ = [Axis(fig[2, p]; ylabel=L"\sigma^2", xlabel="iteration", yscale=log10)
              for p in eachindex(ab)]
    # block sizes: if the steps of μ, σ² coincide with steps here, they are reallocations of
    # spots/genes into or out of the block, not label switching
    axes_ns = [Axis(fig[3, p]; ylabel="# spots in block", xlabel="iteration")
               for p in eachindex(ab)]
    axes_ng = [Axis(fig[4, p]; ylabel="# genes in block", xlabel="iteration")
               for p in eachindex(ab)]
    for (c, path) in enumerate(paths)
        history = load_history(path)
        its, μ_tr, σ_tr, ns_tr, ng_tr = relabelled_traces(history, spot_rl.partition, gene_rl.partition, R, K, blocks)
        for p in eachindex(blocks)
            lines!(axes_μ[p], its, μ_tr[p, :]; linewidth=1, label="chain $c")
            lines!(axes_σ[p], its, σ_tr[p, :]; linewidth=1)
            stairs!(axes_ns[p], its, ns_tr[p, :]; step=:post, linewidth=1)
            stairs!(axes_ng[p], its, ng_tr[p, :]; step=:post, linewidth=1)
        end
        if c == 1   # end of the burn-in
            burn = floor(Int, BURN_IN_FRAC * length(history))
            for p in eachindex(blocks), ax in (axes_μ[p], axes_σ[p], axes_ns[p], axes_ng[p])
                vlines!(ax, [burn]; color=:black, linestyle=:dash, linewidth=1)
            end
        end
    end
    length(paths) > 1 && Legend(fig[5, 1:length(blocks)], axes_μ[1]; orientation=:horizontal, framevisible=false)

    mkpath(FIGURES_DIR)
    stem = splitext(basename(paths[1]))[1]
    length(paths) > 1 && (stem = replace(stem, r"_chain.*" => "") * "_merged")
    out = joinpath(FIGURES_DIR, "$(stem)_caterpillars.png")
    save(out, fig)
    println("Saved $(abspath(out))")
end

function main()
    for paths in choose_history_groups()
        plot_caterpillars(paths)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
