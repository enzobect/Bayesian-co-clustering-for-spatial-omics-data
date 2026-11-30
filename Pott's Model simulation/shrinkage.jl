# Horseshoe shrinkage prior on the block means μ_rk (config: hyper_parameters.shrinkage =
# "horseshoe"). Purpose: shrink towards μ0 (= 0 on centred data) the biclusters that carry
# no relevant signal, so that "uninteresting" blocks can be identified.
#
# Model (σ²-scaled horseshoe):
#   μ_rk | σ²_rk, λ_rk, τ²  ~ N(μ0, σ²_rk τ² λ_rk)
#   σ²_rk                   ~ IG(α0, β0)
#   √λ_rk ~ C⁺(0, 1)   (local shrinkage, one per bicluster)
#   √τ²   ~ C⁺(0, 1)   (global shrinkage; or fixed with hyper_parameters.tau2)
#
# Data augmentation (Makalic & Schmidt, 2016): a half-Cauchy is a scale mixture of
# inverse gammas,
#   λ_rk | ν_rk ~ IG(1/2, 1/ν_rk),  ν_rk ~ IG(1/2, 1)
#   τ²   | ξ    ~ IG(1/2, 1/ξ),     ξ    ~ IG(1/2, 1)
# so every full conditional is in closed form (a "double draw" per scale) and the sampler
# stays a pure Gibbs sampler, no Metropolis-Hastings step:
#   λ_rk | ·  ~ IG(1, 1/ν_rk + (μ_rk - μ0)² / (2 σ²_rk τ²))
#   ν_rk | ·  ~ IG(1, 1 + 1/λ_rk)
#   τ²   | ·  ~ IG((RK + 1)/2, 1/ξ + Σ_rk (μ_rk - μ0)² / (2 σ²_rk λ_rk))
#   ξ    | ·  ~ IG(1, 1 + 1/τ²)
# Given (λ, τ²), the prior of (μ_rk, σ²_rk) is still Normal-Inverse-Gamma, with precision
# multiplier κ_rk = 1 / (τ² λ_rk) in place of the fixed `lambda`, so the block update keeps
# its conjugate formulas (see prior_precision).
#
# Notation: λ_rk here is a local VARIANCE (large = little shrinkage), while the NIG `lambda`
# of config.json is a PRECISION multiplier (large = strong shrinkage). Without shrinkage
# μ_rk | σ²_rk ~ N(μ0, σ²_rk / lambda); with it, lambda is replaced by 1 / (τ² λ_rk).
#
# Caveat: a block has m = (#spots) × (#genes) observations, and the weight of the prior mean
# in the posterior mean of μ_rk is 1 / (1 + m τ² λ_rk). For large blocks this is ≈ 0 unless
# τ² λ_rk is tiny, so the shrinkage mostly acts on small blocks.
using Distributions

mutable struct Shrinkage_State
    local_var::Matrix{Float64}   # λ_rk, R×K
    ν::Matrix{Float64}           # auxiliary variables of λ_rk
    τ2::Float64                  # global variance
    ξ::Float64                   # auxiliary variable of τ²
end

# keeps the scales in a range where Float32 GPU computations cannot overflow
const SHRINK_MIN = 1e-8
const SHRINK_MAX = 1e8

learn_τ2(hp::Hyper_Parameters) = isnan(hp.τ2_fixed)

init_shrinkage(hp::Hyper_Parameters) =
    Shrinkage_State(ones(hp.R, hp.K), ones(hp.R, hp.K), learn_τ2(hp) ? 1.0 : hp.τ2_fixed, 1.0)

# `nothing` when the plain NIG prior (fixed lambda) is used
make_shrinkage(hp::Hyper_Parameters) = hp.shrinkage == :horseshoe ? init_shrinkage(hp) : nothing

"""
Precision multiplier κ of the Normal-Inverse-Gamma prior of a block:
μ | σ² ~ N(μ0, σ² / κ). Without shrinkage it is the fixed `lambda`.
`I` indexes the block (linear index or r, k).
"""
prior_precision(hp::Hyper_Parameters, ::Nothing, I...) = hp.λ
prior_precision(hp::Hyper_Parameters, sh::Shrinkage_State, I...) = 1 / (sh.τ2 * sh.local_var[I...])

"""
Gibbs updates of the shrinkage variables given the current block parameters.
μ and σ2 are R×K CPU matrices.
"""
function update_shrinkage!(sh::Shrinkage_State, μ::AbstractMatrix, σ2::AbstractMatrix, hp::Hyper_Parameters)
    # local scales
    for i in eachindex(sh.local_var)
        d2 = (μ[i] - hp.μ0)^2 / (2 * σ2[i])
        sh.local_var[i] = clamp(rand(InverseGamma(1.0, 1 / sh.ν[i] + d2 / sh.τ2)), SHRINK_MIN, SHRINK_MAX)
        sh.ν[i] = rand(InverseGamma(1.0, 1 + 1 / sh.local_var[i]))
    end

    # global scale
    if learn_τ2(hp)
        s = 0.0
        for i in eachindex(sh.local_var)
            s += (μ[i] - hp.μ0)^2 / (2 * σ2[i] * sh.local_var[i])
        end
        sh.τ2 = clamp(rand(InverseGamma((length(sh.local_var) + 1) / 2, 1 / sh.ξ + s)), SHRINK_MIN, SHRINK_MAX)
        sh.ξ = rand(InverseGamma(1.0, 1 + 1 / sh.τ2))
    end
    return nothing
end

# Traces saved next to the history (keys "tau2_trace", "local_variance_trace").
struct Shrinkage_Trace
    tau2::Vector{Float64}
    local_var::Vector{Matrix{Float64}}
end
Shrinkage_Trace() = Shrinkage_Trace(Float64[], Matrix{Float64}[])

function record!(tr::Shrinkage_Trace, sh::Shrinkage_State, save_local::Bool)
    push!(tr.tau2, sh.τ2)
    save_local && push!(tr.local_var, copy(sh.local_var))
    return nothing
end

shrinkage_extras(tr::Shrinkage_Trace) =
    Dict{String,Any}("tau2_trace" => tr.tau2, "local_variance_trace" => tr.local_var)
