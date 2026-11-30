# Moran's I spatial autocorrelation on the spot graph.
#
# Binary weights: w_ij = 1 if spots i and j are neighbours (adjacency file), 0 otherwise.
#   I = (n / S0) Σ_ij w_ij (x_i - x̄)(x_j - x̄) / Σ_i (x_i - x̄)²,     S0 = Σ_ij w_ij
# E[I] = -1/(n - 1); variance and z-score under the normality assumption (Cliff & Ord).
#
# Always computed on the PREPROCESSED expression (data_setup.jl: log1p + centring), or on
# residuals of it, never on raw counts. Note: I does not change if a constant is added to x
# or x is multiplied by a constant, so for one gene the global (or gene-wise) centring and
# scaling do not change I: what matters is the log transform (and spot-wise centring).
# For the same reason, inside one spot cluster the residuals y_ij - μ_{r k(j)} of a gene have
# the same I as y_ij itself; residuals make a difference on the whole graph, where the block
# mean changes from one spot cluster to the other.
using Statistics
using DataFrames

struct Spot_Graph
    N::Int
    edges::Vector{Tuple{Int,Int}}   # every undirected edge once, i < j
    S2::Float64                     # Σ_i (Σ_j w_ij + Σ_j w_ji)² = 4 Σ_i deg_i²
end

function Spot_Graph(N::Int, edges::Vector{Tuple{Int,Int}})
    deg = zeros(Int, N)
    for (i, j) in edges
        deg[i] += 1
        deg[j] += 1
    end
    return Spot_Graph(N, edges, 4.0 * sum(abs2, deg; init=0))
end

# Graph from the N × 6 neighbour matrix (0 = padding); symmetrised.
function spot_graph(adj::AbstractMatrix{<:Integer})::Spot_Graph
    N = size(adj, 1)
    E = Set{Tuple{Int,Int}}()
    for i in 1:N, j in view(adj, i, :)
        (j == 0 || j == i) && continue
        push!(E, minmax(i, Int(j)))
    end
    return Spot_Graph(N, sort!(collect(E)))
end

# Subgraph induced by the spots with keep[i] = true, re-indexed 1:count(keep)
# (edges leaving the subset are dropped).
function subgraph(g::Spot_Graph, keep::AbstractVector{Bool})::Spot_Graph
    newidx = cumsum(keep)
    edges = [(newidx[i], newidx[j]) for (i, j) in g.edges if keep[i] && keep[j]]
    return Spot_Graph(count(keep), edges)
end

# Fraction of neighbouring pairs with the same label (spatial coherence of a partition).
same_label_fraction(g::Spot_Graph, labels::AbstractVector) =
    isempty(g.edges) ? NaN : count(e -> labels[e[1]] == labels[e[2]], g.edges) / length(g.edges)

const MoranResult = NamedTuple{(:I, :expected, :variance, :z),NTuple{4,Float64}}
const MORAN_NAN = MoranResult((NaN, NaN, NaN, NaN))

# Core: x_i = f(i), i = 1..g.N (lets residuals be computed on the fly, without a copy).
function _morans_I(f, g::Spot_Graph)::MoranResult
    n = g.N
    nE = length(g.edges)
    (n < 3 || nE == 0) && return MORAN_NAN
    x̄ = 0.0
    for i in 1:n
        x̄ += f(i)
    end
    x̄ /= n
    den = 0.0
    for i in 1:n
        den += (f(i) - x̄)^2
    end
    den > 0 || return MORAN_NAN
    num = 0.0
    for (i, j) in g.edges
        num += (f(i) - x̄) * (f(j) - x̄)
    end
    S0 = 2.0 * nE                  # every edge counted as w_ij and w_ji
    S1 = 2.0 * S0                  # (1/2) Σ_ij (w_ij + w_ji)² for symmetric binary weights
    I = n / S0 * (2.0 * num) / den
    EI = -1 / (n - 1)
    n2 = Float64(n)^2
    VI = (n2 * S1 - n * g.S2 + 3 * S0^2) / ((n2 - 1) * S0^2) - EI^2
    z = VI > 0 ? (I - EI) / sqrt(VI) : NaN
    return MoranResult((I, EI, VI, z))
end

morans_I(x::AbstractVector{<:Real}, g::Spot_Graph) =
    (length(x) == g.N || error("length(x) = $(length(x)) but the graph has $(g.N) spots"); _morans_I(i -> x[i], g))

# Moran's I of every gene (column of Y) on the whole graph.
function gene_morans_I(Y::AbstractMatrix{<:Real}, g::Spot_Graph)::Vector{MoranResult}
    G = size(Y, 2)
    res = Vector{MoranResult}(undef, G)
    Threads.@threads for j in 1:G
        res[j] = morans_I(view(Y, :, j), g)
    end
    return res
end

"""
Residual spatial autocorrelation INSIDE every spot cluster of a final partition.
For spot cluster r and gene j the residuals e_ij = y_ij - m[r, k(j)] (m = block means,
k(j) = gene cluster of j) of the spots of cluster r are tested with Moran's I on the
subgraph of cluster r. If the spatial dependence is captured by the spot clusters, I is
close to E[I] = -1/(n_r - 1) ≈ 0; large positive values mean spatial structure is left
inside the cluster.
"""
function residual_moran_by_cluster(Y::AbstractMatrix{<:Real}, g::Spot_Graph,
    spot_labels::AbstractVector{<:Integer}, gene_labels::AbstractVector{<:Integer},
    block_mean::AbstractMatrix{<:Real}; gene_names=string.(1:size(Y, 2)))
    G = size(Y, 2)
    df = DataFrame(spot_cluster=Int[], gene=Int[], gene_name=String[], gene_cluster=Int[],
        n_spots=Int[], n_edges=Int[], I=Float64[], expected=Float64[], z=Float64[])
    for r in sort(unique(spot_labels))
        keep = spot_labels .== r
        idx = findall(keep)
        sub = subgraph(g, keep)
        res = Vector{MoranResult}(undef, G)
        Threads.@threads for j in 1:G
            m = block_mean[r, gene_labels[j]]
            res[j] = _morans_I(t -> Y[idx[t], j] - m, sub)
        end
        for j in 1:G
            push!(df, (Int(r), j, gene_names[j], Int(gene_labels[j]), length(idx), length(sub.edges),
                res[j].I, res[j].expected, res[j].z))
        end
    end
    return df
end

"""
Posterior distribution of the residual spatial autocorrelation. For each selected draw s,
residuals e_ij = y_ij - μ^(s)[w_i^(s), z_j^(s)] (block means and labels of that draw) and
Moran's I of every gene on the whole graph. The residuals of a draw do not depend on how
its clusters are labelled, so no relabelling is needed. Returns a G × length(draws) matrix.
"""
function residual_moran_draws(Y::AbstractMatrix{<:Real}, g::Spot_Graph,
    w::AbstractMatrix{<:Integer}, z::AbstractMatrix{<:Integer}, μ::AbstractArray{<:Real,3}, draws)
    G = size(Y, 2)
    out = Matrix{Float64}(undef, G, length(draws))
    for (d, s) in enumerate(draws)
        ws = view(w, :, s)
        μs = view(μ, :, :, s)
        Threads.@threads for j in 1:G
            k = z[j, s]
            out[j, d] = _morans_I(i -> Y[i, j] - μs[ws[i], k], g).I
        end
    end
    return out
end
