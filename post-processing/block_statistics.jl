using Statistics
using DataFrames

"""
Empirical statistics of every block (spot cluster × gene cluster) of a final partition.
Besides mean and variance, skewness and excess kurtosis of the values of the block check
the normality assumption of the model (both are 0 for normal data): within a block the model
says y_ij ~ N(μ_rk, σ²_rk) for every spot and every gene.
"""
function block_statistics(
    y::AbstractMatrix,
    spot_labels::AbstractVector,
    gene_labels::AbstractVector
)
    # Data rows must represent spots; columns must represent genes.
    size(y, 1) == length(spot_labels) ||
        error("Spot labels do not match the number of data rows.")

    size(y, 2) == length(gene_labels) ||
        error("Gene labels do not match the number of data columns.")

    results = DataFrame(
        spot_cluster=Int[],
        gene_cluster=Int[],
        n_spots=Int[],
        n_genes=Int[],
        n_values=Int[],
        mean_expression=Union{Missing,Float64}[],
        variance_expression=Union{Missing,Float64}[],
        skewness=Union{Missing,Float64}[],
        excess_kurtosis=Union{Missing,Float64}[]
    )

    for r in sort(unique(spot_labels))
        spots = findall(==(r), spot_labels)

        for k in sort(unique(gene_labels))
            genes = findall(==(k), gene_labels)

            # Collect all expression values in this block.
            values = vec(y[spots, genes])
            n = length(values)

            block_mean = block_variance = skew = kurt = missing
            if n > 0
                block_mean = mean(values)
                # central moments (denominator n)
                m2 = mean(x -> (x - block_mean)^2, values)
                # Sample variance uses the denominator n - 1.
                block_variance = n > 1 ? m2 * n / (n - 1) : missing
                if m2 > 0
                    skew = mean(x -> (x - block_mean)^3, values) / m2^1.5
                    kurt = mean(x -> (x - block_mean)^4, values) / m2^2 - 3
                end
            end

            push!(results, (
                Int(r),
                Int(k),
                length(spots),
                length(genes),
                n,
                block_mean,
                block_variance,
                skew,
                kurt
            ))
        end
    end

    return results
end

# Block means as a matrix m[r, k] (NaN for empty blocks), for residuals y_ij - m[r, k(j)].
function block_mean_matrix(block_stats::DataFrame)::Matrix{Float64}
    m = fill(NaN, maximum(block_stats.spot_cluster), maximum(block_stats.gene_cluster))
    for row in eachrow(block_stats)
        m[row.spot_cluster, row.gene_cluster] = coalesce(row.mean_expression, NaN)
    end
    return m
end
