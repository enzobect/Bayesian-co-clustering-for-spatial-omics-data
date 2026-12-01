using Statistics
using Random
using MCMCDiagnosticTools

# Deterministic probes
function diagnostic_pairs(n::Int; count::Int=6, seed::Int=123)
    n >= 1 || error("Labels must contain at least one item.")
    target = min(count, n * (n - 1) ÷ 2)
    rng = MersenneTwister(seed)
    pairs = Set{Tuple{Int,Int}}()
    while length(pairs) < target
        a, b = rand(rng, 1:n, 2)
        a == b && continue
        push!(pairs, minmax(a, b))
    end
    return sort!(collect(pairs))
end

function label_summary(labels)
    isempty(labels) && error("Empty label vector.")
    counts = Dict{Int,Int}()
    for label in labels
        counts[Int(label)] = get(counts, Int(label), 0) + 1
    end
    sizes = collect(values(counts))
    n = length(labels)
    # Fraction of all distinct unordered item pairs sharing a cluster.
    fraction = n > 1 ? sum(c -> Float64(c) * (c - 1), sizes) / (Float64(n) * (n - 1)) : 0.0
    return (length(sizes), maximum(sizes) / n, fraction)
end

function metric_names(spot_pairs, gene_pairs)
    return vcat(
        ["spot_cluster_count", "spot_largest_cluster_fraction", "spot_pair_fraction",
         "gene_cluster_count", "gene_largest_cluster_fraction", "gene_pair_fraction"],
        ["spot_pair_$(a)_$(b)" for (a, b) in spot_pairs],
        ["gene_pair_$(a)_$(b)" for (a, b) in gene_pairs]
    )
end

function summarize_labels(history, spot_pairs, gene_pairs)
    isempty(history) && error("History contains no states.")
    n, g = length(first(history).w), length(first(history).z)
    result = Matrix{Float64}(undef, length(history), 6 + length(spot_pairs) + length(gene_pairs))
    for (iteration, state) in enumerate(history)
        length(state.w) == n && length(state.z) == g || error("Label dimensions change within a chain.")
        result[iteration, 1:3] .= label_summary(state.w)
        result[iteration, 4:6] .= label_summary(state.z)
        for (p, (a, b)) in enumerate(spot_pairs)
            result[iteration, 6 + p] = state.w[a] == state.w[b]
        end
        for (p, (a, b)) in enumerate(gene_pairs)
            result[iteration, 6 + length(spot_pairs) + p] = state.z[a] == state.z[b]
        end
    end
    return result
end

scalar_diagnostic(x::Number) = Float64(x)
scalar_diagnostic(x) = Float64(only(x))
finite_diagnostic(x) = isfinite(x) ? x : missing

# x has dimensions retained iterations × independent chains.
function diagnose_metric(x::AbstractMatrix{<:Real})
    draws, chains = size(x)
    blank(status) = (rhat=missing, ess_bulk=missing, ess_tail=missing, status=status)
    all(isfinite, x) || return blank("nonfinite_values")
    draws >= 8 || return blank("too_few_draws")

    constant = [all(==(x[1, c]), view(x, :, c)) for c in 1:chains]
    if all(constant)
        status = all(==(x[1, 1]), x) ? "constant_no_mixing_information" : "chains_stuck_at_different_values"
        return blank(status)
    elseif any(constant)
        return blank("constant_in_some_chains_inspect_traces")
    end

    # Explicit draws × chains × one metric layout, as required by the package.
    samples = reshape(Float64.(x), draws, chains, 1)
    bulk = finite_diagnostic(scalar_diagnostic(MCMCDiagnosticTools.ess(samples; kind=:bulk)))
    tail = finite_diagnostic(scalar_diagnostic(MCMCDiagnosticTools.ess(samples; kind=:tail)))
    rh = chains >= 2 ? finite_diagnostic(scalar_diagnostic(MCMCDiagnosticTools.rhat(samples; kind=:rank))) : missing

    status = if chains < 2
        "single_chain_no_between_chain_rhat"
    elseif any(ismissing, (rh, bulk, tail))
        "undefined_diagnostic_inspect_traces"
    elseif rh >= 1.01
        "inspect_rhat"
    elseif min(bulk, tail) < 100 * chains
        "inspect_ess"
    else
        "no_flag_for_this_summary_only"
    end
    return (rhat=rh, ess_bulk=bulk, ess_tail=tail, status=status)
end
