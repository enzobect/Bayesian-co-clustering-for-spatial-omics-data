# Run from PowerShell: julia mcmc_diagnostics.jl
using CSV
using DataFrames
using JSON
using JLD2
using CairoMakie
using Dates

include(joinpath(@__DIR__, "..", "Pott's Model simulation", "Potts_MCMC_sampler.jl"))
include("diagnostic_helpers.jl")

const DIAGNOSTIC_BURN_IN = 0.5
const PROBE_PAIR_COUNT = 6
const PROBE_PAIR_SEED = 123

# Each index refers to the original spot/gene order used by the sampler.
const SPOT_PROBE_PAIRS = Tuple{Int,Int}[]
const GENE_PROBE_PAIRS = Tuple{Int,Int}[]

function validate_pairs(pairs, n)
    all(p -> 1 <= p[1] <= n && 1 <= p[2] <= n && p[1] != p[2], pairs) ||
        error("Probe pairs must have distinct valid indices in 1:$n.")
    return sort!(unique([minmax(a, b) for (a, b) in pairs]))
end

function read_metadata(path)
    println(path)
    jldopen(path, "r") do f
        haskey(f, "beta") || error("Missing beta metadata in $path. Do not guess which posterior it targets.")
        beta = f["beta"]
        beta isa Real && isfinite(beta) || error("Invalid beta metadata in $path.")
        return (
            path=path,
            beta=Float64(beta),
            seed=haskey(f, "seed") ? string(f["seed"]) : "unknown",
            replicate=haskey(f, "replicate") ? string(f["replicate"]) : "unknown"
        )
    end
end

function plot_trace_pages(outdir, summaries, names, burns, records)
    for start in 1:6:length(names)
        stop = min(start + 5, length(names))
        fig = Figure(size=(1250, 300 * cld(stop - start + 1, 2) + 90))
        for (panel, metric) in enumerate(start:stop)
            ax = Axis(fig[cld(panel, 2), mod1(panel, 2)],
                title=names[metric], xlabel="MCMC iteration (including burn-in)", ylabel="Value")
            for c in eachindex(summaries)
                n = size(summaries[c], 1)
                step = max(1, cld(n, 2500))
                idx = unique(vcat(collect(1:step:n), n))
                label = "chain $c (rep=$(records[c].replicate))"
                lines!(ax, idx, summaries[c][idx, metric]; label=label)
                vlines!(ax, [burns[c] + 0.5]; color=(:gray, 0.4), linestyle=:dash)
            end
            panel == 1 && axislegend(ax; position=:rt)
        end
        Label(fig[cld(stop - start + 1, 2) + 1, 1:2],
            "beta=$(records[1].beta); dashed lines: burn-in ends; counts/pairs are label-invariant")
        save(joinpath(outdir, "trace_page_$(cld(start, 6)).png"), fig)
    end
end

function diagnose_group(records, output_root)
    beta = records[1].beta
    seeds = [r.seed for r in records if r.seed != "unknown"]
    length(unique(seeds)) == length(seeds) || error("Repeated seeds for beta=$beta. Select distinct independent runs.")
    any(r -> r.seed == "unknown", records) && @warn "Some seeds are missing; confirm chains are independent." beta
    length(records) < 2 && @warn "Only one chain: between-chain Rhat is unavailable." beta

    summaries = Matrix{Float64}[]
    burns = Int[]
    names = String[]
    spot_pairs = Tuple{Int,Int}[]
    gene_pairs = Tuple{Int,Int}[]
    dimensions = nothing

    for (c, record) in enumerate(records)
        println("Reading chain $c: $(record.path)")
        history = JLD2.load(record.path, "history")
        isempty(history) && error("Empty history: $(record.path)")
        dims = (length(first(history).w), length(first(history).z))
        if c == 1
            dimensions = dims
            spot_pairs = isempty(SPOT_PROBE_PAIRS) ? diagnostic_pairs(dims[1]; count=PROBE_PAIR_COUNT, seed=PROBE_PAIR_SEED) : validate_pairs(SPOT_PROBE_PAIRS, dims[1])
            gene_pairs = isempty(GENE_PROBE_PAIRS) ? diagnostic_pairs(dims[2]; count=PROBE_PAIR_COUNT, seed=PROBE_PAIR_SEED + 1) : validate_pairs(GENE_PROBE_PAIRS, dims[2])
            names = metric_names(spot_pairs, gene_pairs)
        else
            dims == dimensions || error("Chains with the same beta have different data dimensions.")
        end
        push!(summaries, summarize_labels(history, spot_pairs, gene_pairs))
        push!(burns, floor(Int, DIAGNOSTIC_BURN_IN * length(history)))
        # Retain only scalar summary traces, not all chains' large state histories.
        history = nothing
        GC.gc()
    end

    kept = [size(summaries[c], 1) - burns[c] for c in eachindex(records)]
    n = minimum(kept)
    n >= 8 || error("At least 8 post-burn-in draws per chain are required.")
    length(unique(kept)) > 1 && @warn "Unequal lengths: numerical diagnostics use the first $n post-burn-in draws per chain; plots retain all iterations."
    stamp = Dates.format(now(), "yyyymmdd_HHMMSS_sss")
    outdir = joinpath(output_root, "beta_$(beta)_$stamp")
    mkpath(outdir)

    results = DataFrame(
        metric=String[], beta=Float64[], chains=Int[], draws_per_chain=Int[],
        rhat=Union{Missing,Float64}[], ess_bulk=Union{Missing,Float64}[],
        ess_tail=Union{Missing,Float64}[], status=String[])
    chain_stats = DataFrame(chain=Int[], metric=String[], mean=Float64[], sd=Float64[], minimum=Float64[], maximum=Float64[])

    for (j, name) in enumerate(names)
        x = hcat([summaries[c][burns[c]+1:burns[c]+n, j] for c in eachindex(records)]...)
        d = diagnose_metric(x)
        push!(results, (name, beta, length(records), n, d.rhat, d.ess_bulk, d.ess_tail, d.status))
        for c in eachindex(records)
            v = view(x, :, c)
            push!(chain_stats, (c, name, mean(v), std(v), minimum(v), maximum(v)))
        end
    end
    CSV.write(joinpath(outdir, "diagnostics.csv"), results)
    CSV.write(joinpath(outdir, "chain_summary.csv"), chain_stats)

    for c in eachindex(records)
        table = DataFrame(summaries[c], Symbol.(names))
        insertcols!(table, 1, :iteration => collect(1:size(table, 1)))
        CSV.write(joinpath(outdir, "chain_$(c)_traces.csv"), table)
    end
    manifest = DataFrame(
        chain=collect(eachindex(records)), file=[r.path for r in records],
        beta=[r.beta for r in records], seed=[r.seed for r in records],
        replicate=[r.replicate for r in records],
        iterations=[size(s, 1) for s in summaries], burn_in=burns,
        diagnostic_draws=fill(n, length(records)))
    CSV.write(joinpath(outdir, "chains.csv"), manifest)

    open(joinpath(outdir, "interpretation.txt"), "w") do io
        println(io, "Rank-normalized split-Rhat and bulk/tail ESS from MCMCDiagnosticTools.")
        println(io, "Burn-in fraction: $DIAGNOSTIC_BURN_IN. No thinning. Chains remain separate.")
        println(io, "Inspect Rhat >= 1.01 or ESS below 100 times the number of chains.")
        println(io, "These are diagnostic guidelines, not proof of convergence.")
        println(io, "Constant summaries have missing diagnostics; constant counts do not prove mixing.")
        println(io, "Random pair probes are reproducible but may miss poorly explored partitions.")
        println(io, "Add meaningful spot/gene pairs in SPOT_PROBE_PAIRS and GENE_PROBE_PAIRS.")
        println(io, "Trace pages include burn-in; CSV diagnostics exclude it.")
        println(io, "Same beta is necessary but not sufficient: all files must use the same data and other model settings.")
        println(io, "Do not place reruns with different priors/datasets in the same input folder.")
        println(io, "Spot pairs: $spot_pairs\nGene pairs: $gene_pairs")
    end
    plot_trace_pages(outdir, summaries, names, burns, records)
    println("\nSaved diagnostics: $outdir")
    show(stdout, MIME"text/plain"(), results)
    println()
    return results
end

function main()
    config_path = isempty(ARGS) ? normpath(joinpath(@__DIR__, "..", "config.json")) : abspath(ARGS[1])
    config = JSON.parsefile(config_path)
    history_dir = normpath(joinpath(
    dirname(config_path),
    "Pott's Model simulation",
    config["paths"]["path_to_history_files"]
))
    isdir(history_dir) || error("History folder does not exist: $history_dir")
    files = sort(filter(p -> isfile(p) && endswith(lowercase(p), ".jld2"), readdir(history_dir; join=true)))
    isempty(files) && error("No .jld2 histories found in $history_dir")
    records = read_metadata.(files)
    output_root = joinpath(dirname(history_dir), basename(history_dir) * "_diagnostics")
    println("Input histories: $history_dir")
    println("Only compare chains generated with identical data and model settings within each beta.")
    for beta in sort(unique([r.beta for r in records]))
        diagnose_group(filter(r -> r.beta == beta, records), output_root)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
