# Log-posterior of the chains, to compare the modes they end up in.
#
# convergence.jl shows that chains with random starts settle in different partitions and
# never leave them, while chains started from the same k-means partition agree. Which of
# these modes is better? This script computes, every `thin` iterations of every chain
# (burn-in included, to see how the chains climb),
#
#   log p(w, z | y, β) = log p(y | w, z) + log p(w | β) + log p(z) + constant
#
#   log p(y | w, z)  marginal likelihood: μ and σ² integrated out under the NIG prior
#                    (mu_0, lambda, alpha_0, beta_0 of the config), in closed form from the
#                    block sums, so it depends only on the two partitions. The horseshoe prior
#                    has no closed form: the fixed `lambda` is used instead. It enters only as
#                    ½ log(lambda / (lambda + n)) per block, small next to the data term.
#   log p(w | β)     β × (number of neighbouring pairs with the same label): the Potts prior
#                    without its normalising constant, which depends only on β and R.
#   log p(z)         Σ_j log π_{z_j}.
#
# Hence values can be compared between chains with the same β, the same R and the same data
# preprocessing, NOT across β or R. As a check, the log-likelihood at the sampled μ, σ² is
# also reported (when the run saved them).
#
# Output (path_to_diagnostics / path_to_final_figures of the config):
#   log_posterior.csv           one row per kept iteration of every chain
#   log_posterior_summary.csv   one row per chain: mean after burn-in and gap to the best
#                               chain with the same β and R (0 = best)
#   log_posterior_traces.png    traces per β, as difference from the best value at that β
#
# Run from this folder:
#     julia -t 4 log_posterior.jl                     chains in path_to_history_files
#     julia -t 4 log_posterior.jl <dir1> <dir2> ...   chains in these folders, compared
#                                                     (output files log_posterior_compare*)
# To compare two experiments use the config of one of them (same preprocessing and R), e.g.
# from the repository root, in PowerShell:
#     $env:COCLUST_CONFIG = (Resolve-Path configs\exp1_spot.json).Path
#     cd post-processing; julia -t 4 log_posterior.jl D:/Personal/Titti/potts_history_exp1_spot D:/Personal/Titti/potts_history_exp2_spot_kmeans; cd ..
#     Remove-Item Env:COCLUST_CONFIG
include("utils.jl")
include("moran.jl")     # spot_graph: the neighbouring pairs
using CSV, DataFrames, Statistics, Printf
using Distributions     # SpecialFunctions.loggamma
using CairoMakie

const loggamma = Distributions.SpecialFunctions.loggamma
const LOG2PI = log(2π)

# ---------------------------------------------------------------------------
# Block sums
# ---------------------------------------------------------------------------
# Row sums of y and y² over the genes of every gene cluster: N×K each (in place).
function gene_cluster_sums!(YZ, Y2Z, y::AbstractMatrix, z::AbstractVector)
    fill!(YZ, 0.0)
    fill!(Y2Z, 0.0)
    N = size(y, 1)
    @inbounds for j in axes(y, 2)
        k = Int(z[j])
        for i in 1:N
            v = y[i, j]
            YZ[i, k] += v
            Y2Z[i, k] += v * v
        end
    end
end

# Block sums S1 = Σ y, S2 = Σ y² and sizes n, R×K, from the gene-cluster sums.
function block_sums(YZ, Y2Z, w::AbstractVector, z::AbstractVector, R::Int, K::Int)
    S1 = zeros(R, K)
    S2 = zeros(R, K)
    @inbounds for k in 1:K, i in eachindex(w)
        r = Int(w[i])
        S1[r, k] += YZ[i, k]
        S2[r, k] += Y2Z[i, k]
    end
    nr = zeros(Int, R)
    nk = zeros(Int, K)
    foreach(r -> nr[Int(r)] += 1, w)
    foreach(k -> nk[Int(k)] += 1, z)
    return S1, S2, nr * nk'
end

# ---------------------------------------------------------------------------
# Terms of the log-posterior
# ---------------------------------------------------------------------------
# log of the NIG marginal likelihood of every non-empty block, summed
function log_marginal_likelihood(S1, S2, n, μ0, λ, α0, β0)
    total = 0.0
    for b in eachindex(n)
        m = n[b]
        m == 0 && continue
        ȳ = S1[b] / m
        ss = max(S2[b] - m * ȳ^2, 0.0)
        λn = λ + m
        αn = α0 + m / 2
        βn = β0 + ss / 2 + λ * m * (ȳ - μ0)^2 / (2λn)
        total += -m / 2 * LOG2PI + (log(λ) - log(λn)) / 2 +
                 α0 * log(β0) - αn * log(βn) + loggamma(αn) - loggamma(α0)
    end
    return total
end

# log-likelihood at given block parameters μ, σ² (R×K)
function log_likelihood_at(S1, S2, n, μ, σ2)
    total = 0.0
    for b in eachindex(n)
        m = n[b]
        m == 0 && continue
        total += -m / 2 * (LOG2PI + log(σ2[b])) - (S2[b] - 2μ[b] * S1[b] + m * μ[b]^2) / (2σ2[b])
    end
    return total
end

same_label_pairs(g::Spot_Graph, w) = count(e -> w[e[1]] == w[e[2]], g.edges)

# ---------------------------------------------------------------------------
# One chain
# ---------------------------------------------------------------------------
function chain_log_posterior(path, source, y, graph, hp_cfg)
    info = load_run_info(path)
    current = preprocessing_tag(preprocessing_settings(config))
    if !ismissing(info.preprocessing) && info.preprocessing != current
        @warn "Skipping $(basename(path)): run with preprocessing $(info.preprocessing), the config gives $current " *
              "(run this script with the config of that experiment)"
        return nothing
    end
    β = Float64(info.beta)
    history = load_history(path)
    T = length(history)
    its = unique(vcat(1:THIN:T, T))
    has_params = size(history[1].μ) != (1, 1)

    # R, K of the run: from the saved μ if available, otherwise from the config
    R = has_params ? size(history[1].μ, 1) : max(hp_cfg.R, maximum(maximum(s.w) for s in history))
    K = has_params ? size(history[1].μ, 2) : max(hp_cfg.K, maximum(maximum(s.z) for s in history))
    K == hp_cfg.K || @warn "$(basename(path)): K = $K but the config has K = $(hp_cfg.K); log p(z) uses π = 1/K"
    logπ = K == length(hp_cfg.π) ? log.(hp_cfg.π) : fill(-log(K), K)

    N = size(y, 1)
    rows = Vector{Any}(undef, length(its))
    chunks = collect(Iterators.partition(eachindex(its), cld(length(its), Threads.nthreads())))
    @sync for chunk in chunks
        Threads.@spawn begin
            YZ = zeros(N, K)
            Y2Z = zeros(N, K)
            z_prev = UInt8[]
            for idx in chunk
                s = history[its[idx]]
                if s.z != z_prev            # the gene partition changes rarely: reuse the sums
                    gene_cluster_sums!(YZ, Y2Z, y, s.z)
                    z_prev = copy(s.z)
                end
                S1, S2, n = block_sums(YZ, Y2Z, s.w, s.z, R, K)
                lml = log_marginal_likelihood(S1, S2, n, hp_cfg.μ0, hp_cfg.λ, hp_cfg.α0, hp_cfg.β0)
                pairs = same_label_pairs(graph, s.w)
                lpz = sum(logπ[Int(k)] for k in s.z)
                ll = has_params ? log_likelihood_at(S1, S2, n, s.μ, s.σ2) : missing
                rows[idx] = (source=source, file=splitext(basename(path))[1], beta=β, R=R,
                    replicate=ismissing(info.replicate) ? 0 : Int(info.replicate),
                    init_seed=ismissing(info.init_seed) ? missing : Int(info.init_seed), iteration=its[idx],
                    spot_clusters=length(unique(s.w)), gene_clusters=length(unique(s.z)),
                    log_marginal_lik=lml, same_label_pairs=pairs, log_potts=β * pairs,
                    log_prior_z=lpz, log_posterior=lml + β * pairs + lpz, loglik_sampled=ll)
            end
        end
    end
    @printf("   %-50s %d iterations, %d evaluated, log-posterior at the end %.1f\n",
        basename(path), T, length(its), rows[end].log_posterior)
    return DataFrame(rows)
end

# ---------------------------------------------------------------------------
# Summary and plot
# ---------------------------------------------------------------------------
function summarise(df::DataFrame)
    sm = combine(groupby(df, [:source, :file, :beta, :R, :replicate, :init_seed])) do g
        T = maximum(g.iteration)
        post = g[g.iteration.>floor(Int, BURN_IN_FRAC * T), :]
        (n_after_burn_in=nrow(post),
            log_posterior_mean=mean(post.log_posterior), log_posterior_sd=std(post.log_posterior),
            log_posterior_max=maximum(g.log_posterior), log_posterior_last=g.log_posterior[argmax(g.iteration)],
            log_marginal_lik_mean=mean(post.log_marginal_lik), log_potts_mean=mean(post.log_potts),
            spot_clusters=g.spot_clusters[argmax(g.iteration)], gene_clusters=g.gene_clusters[argmax(g.iteration)])
    end
    transform!(groupby(sm, [:beta, :R]), :log_posterior_mean => (x -> x .- maximum(x)) => :gap_to_best)
    sort!(sm, [:R, :beta, order(:log_posterior_mean; rev=true)])
    return sm
end

# colour-blind friendly palette (Wong)
const TRACE_COLORS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#000000"]

function plot_traces(path, df::DataFrame)
    groups = collect(groupby(df, [:R, :beta]; sort=true))
    sources = unique(df.source)
    colors = TRACE_COLORS
    fig = Figure(size=(430 * length(groups), 760))
    legend_axis = nothing
    for (c, g) in enumerate(groups)
        best = maximum(g.log_posterior)
        T = maximum(g.iteration)
        burn = floor(Int, BURN_IN_FRAC * T)
        ttl = "β = $(g.beta[1]), R = $(g.R[1])"
        ax1 = Axis(fig[1, c]; title=ttl, xlabel="iteration", ylabel=c == 1 ? "log-posterior − best" : "")
        ax2 = Axis(fig[2, c]; title="after burn-in", xlabel="iteration", ylabel=c == 1 ? "log-posterior − best" : "")
        c == 1 && (legend_axis = ax1)
        for (i, ch) in enumerate(groupby(g, [:source, :file]; sort=true))
            col = length(sources) > 1 ? colors[mod1(findfirst(==(ch.source[1]), sources), length(colors))] :
                  colors[mod1(i, length(colors))]
            lab = length(sources) > 1 ? ch.source[1] : "chain $(ch.replicate[1])"
            lines!(ax1, ch.iteration, ch.log_posterior .- best; color=col, label=lab)
            post = ch.iteration .> burn
            lines!(ax2, ch.iteration[post], ch.log_posterior[post] .- best; color=col, label=lab)
        end
        # the first iterations are far below: show the last 90 % of the trace
        late = g.log_posterior[g.iteration.>0.1T] .- best
        isempty(late) || ylims!(ax1, minimum(late) - 0.05 * abs(minimum(late)) - 1, 0.02 * abs(minimum(late)) + 1)
        vlines!(ax1, [burn]; color=:black, linestyle=:dash)
    end
    Legend(fig[3, :], legend_axis; merge=true, orientation=:horizontal, framevisible=false)
    save(path, fig)
end

function main()
    dirs = isempty(ARGS) ? [RESULTS_DIR] : collect(ARGS)
    suffix = isempty(ARGS) ? "" : "_compare"
    files = Tuple{String,String}[]
    for d in dirs
        isdir(d) || error("History directory does not exist: $(abspath(d))")
        fs = sort(filter(p -> isfile(p) && lowercase(splitext(p)[2]) == ".jld2", readdir(d; join=true)))
        isempty(fs) && @warn "No .jld2 files in $(abspath(d))"
        src = basename(rstrip(rstrip(d, '/'), '\\'))
        append!(files, [(src, f) for f in fs])
    end
    isempty(files) && error("No history files to process.")

    println("Data: $(config.paths.path_to_values)")
    y = load_expression(config).y
    graph = spot_graph(load_adjacency(config))
    hp = config.hyper_parameters
    K = Int(hp.K)
    π = isnothing(hp.pi) ? fill(1 / K, K) : Float64.(hp.pi)
    hp_cfg = (R=Int(hp.R), K=K, μ0=Float64(hp.mu_0), λ=Float64(hp.lambda),
        α0=Float64(hp.alpha_0), β0=Float64(hp.beta_0), π=π)
    get(hp, "shrinkage", "none") == "horseshoe" &&
        println("Horseshoe prior: the marginal likelihood uses the fixed NIG lambda = $(hp_cfg.λ)")
    println("$(graph.N) spots, $(length(graph.edges)) neighbouring pairs; $(length(files)) chains, every $THIN iterations\n")

    parts = DataFrame[]
    for (src, f) in files
        part = chain_log_posterior(f, src, y, graph, hp_cfg)
        part === nothing || push!(parts, part)
        GC.gc()
    end
    isempty(parts) && error("No chain could be evaluated (preprocessing different from the config?)")
    df = reduce(vcat, parts)
    sm = summarise(df)

    mkpath(DIAGNOSTICS_DIR)
    mkpath(FIGURES_DIR)
    out_csv = joinpath(DIAGNOSTICS_DIR, "log_posterior$suffix.csv")
    out_sum = joinpath(DIAGNOSTICS_DIR, "log_posterior$(suffix)_summary.csv")
    out_png = joinpath(FIGURES_DIR, "log_posterior$(suffix)_traces.png")
    CSV.write(out_csv, df)
    CSV.write(out_sum, sm)
    plot_traces(out_png, df)

    println("\nMean log-posterior after burn-in (gap to the best chain with the same β and R; 0 = best):")
    for g in groupby(sm, [:R, :beta]; sort=true)
        println("β = $(g.beta[1]), R = $(g.R[1])")
        for r in eachrow(g)
            @printf("   %-28s %-52s %16.1f   gap %12.1f   (marginal lik %.1f, Potts %.1f)\n",
                r.source, r.file, r.log_posterior_mean, r.gap_to_best, r.log_marginal_lik_mean, r.log_potts_mean)
        end
    end
    println("\nSaved $(abspath(out_csv))\nSaved $(abspath(out_sum))\nSaved $(abspath(out_png))")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
