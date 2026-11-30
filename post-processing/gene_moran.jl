# Moran's I of every gene, computed on the NORMALISED data (log1p + centring/scaling from
# config.json "misc", the same matrix the sampler uses), next to the value on the raw counts
# for comparison. Large positive I = spatially variable gene.
# Output: <path_to_diagnostics>/gene_moran.csv, sorted by decreasing I.
#
# Run from this folder:
#     julia -t 4 gene_moran.jl
include("utils.jl")
include("moran.jl")
using CSV, DataFrames, Printf

function main()
    raw = load_raw_expression(config)
    p = preprocessing_settings(config)
    y = preprocess(raw.X, p)
    graph = spot_graph(load_adjacency(config))
    size(y, 1) == graph.N || error("data ($(size(y, 1)) spots) and adjacency ($(graph.N) spots) disagree")
    println("$(graph.N) spots, $(length(graph.edges)) neighbouring pairs, $(size(y, 2)) genes")
    println("Preprocessing: $(preprocessing_tag(p))")

    norm_res = gene_morans_I(y, graph)
    raw_res = gene_morans_I(raw.X, graph)
    df = DataFrame(gene=raw.genes,
        I=[r.I for r in norm_res], expected=[r.expected for r in norm_res], z=[r.z for r in norm_res],
        I_raw_counts=[r.I for r in raw_res])
    sort!(df, :I; rev=true)

    mkpath(DIAGNOSTICS_DIR)
    out = joinpath(DIAGNOSTICS_DIR, "gene_moran.csv")
    CSV.write(out, df)
    println("\nTop 20 genes by Moran's I (normalised data):")
    for row in eachrow(first(df, 20))
        @printf("  %-12s I = %.4f  (raw counts: %.4f)\n", row.gene, row.I, row.I_raw_counts)
    end
    println("Saved $(abspath(out))")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
