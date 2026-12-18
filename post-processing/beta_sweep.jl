# Tuning β of the Potts prior: compare the runs of a β sweep (rows of beta_summary.csv,
# written by colormap.jl) to find the range of β where the spot partition goes from
# fragmented (many clusters, low spatial coherence) to over-smoothed (few clusters).
#
# Reference value: for the q-state Potts model on the triangular lattice (hexagonal bins,
# 6 neighbours each) the PRIOR alone has its phase transition at β_c = log(1 + v), where
# v > 0 solves v³ + 3v² = q (Baxter, Temperley & Ashley 1978; Wu 1982). For q = R = 20,
# v = 2 and β_c = log 3 ≈ 1.10. With data, the log-likelihood of a spot is a sum over all
# the genes, so the β at which the prior starts to matter grows with the number of genes:
# β_c is only a lower reference, not the threshold itself.
#
# Run from this folder (after colormap.jl on the runs of the sweep):
#     julia beta_sweep.jl
include("utils.jl")
using CSV, DataFrames, Statistics
using CairoMakie

function potts_critical_beta(q::Real)
    f(v) = v^3 + 3v^2 - q
    lo, hi = 0.0, max(1.0, Float64(q))
    for _ in 1:200
        mid = (lo + hi) / 2
        if f(mid) > 0
            hi = mid
        else
            lo = mid
        end
    end
    return log1p((lo + hi) / 2)
end

function main()
    path = joinpath(DIAGNOSTICS_DIR, "beta_summary.csv")
    isfile(path) || error("$(abspath(path)) not found: run colormap.jl on the runs of the β sweep first")
    df = CSV.read(path, DataFrame)
    # points = single chains: drop the rows of merged runs (colormap.jl merged), unless
    # only merged rows are available
    single = filter(row -> !endswith(string(row.file), "_merged"), df)
    nrow(single) > 0 && (df = single)
    R = Int(config.hyper_parameters.R)
    β_c = potts_critical_beta(R)
    println("Prior-only critical β of the $R-state Potts model on the triangular lattice: $(round(β_c, digits=3))")

    metrics = [("spot_clusters", "spot clusters (SALSO)"),
        ("relabel_spot_clusters", "spot clusters (relabelling)"),
        ("gene_clusters", "gene clusters (SALSO)"),
        ("spot_VI_loss", "spot posterior expected VI loss"),
        ("same_label_neighbour_frac", "neighbour pairs with the same label")]
    metrics = filter(m -> m[1] in names(df), metrics)   # older summaries lack some columns

    fig = Figure(size=(360 * length(metrics), 380))
    for (p, (col, lab)) in enumerate(metrics)
        sub = dropmissing(df[:, ["beta", col]])
        sub = sub[sub.beta.>0, :]
        isempty(sub) && continue
        ax = Axis(fig[1, p]; xlabel="β", ylabel=lab, xscale=log10)
        scatter!(ax, sub.beta, sub[!, col]; markersize=8)
        med = sort(combine(groupby(sub, :beta), col => median => :m), :beta)
        lines!(ax, med.beta, med.m; linewidth=2)
        vlines!(ax, [β_c]; color=:black, linestyle=:dash, linewidth=1)
    end
    Label(fig[0, :], "β sweep (points: chains, line: median per β, dashed: prior-only critical β = $(round(β_c, digits=2)))")

    mkpath(FIGURES_DIR)
    out = joinpath(FIGURES_DIR, "beta_sweep.png")
    save(out, fig)
    println("Saved $(abspath(out))")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
