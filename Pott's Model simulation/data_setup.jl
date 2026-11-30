# Shared set-up used by the samplers (simulation.jl, simulation_gpu.jl) AND by the
# post-processing scripts, so that the model and every diagnostic (block statistics,
# residuals, Moran's I, ...) always see exactly the same data matrix.
#
# Include it after Potts_MCMC_sampler.jl (it needs Observed_Data and Hyper_Parameters).
#
# Preprocessing, config.json section "misc":
#   "transform_data": true     -> y = log(1 + counts)
#   "centering": "global"      -> subtract a mean of log(1 + counts)
#        "none"   : no centring
#        "global" : mean over ALL the elements of the matrix (default)
#                   y_ij = log(1 + x_ij) - (1 / (N G)) Σ_i'j' log(1 + x_i'j')
#        "gene"   : mean of each gene (column)
#        "spot"   : mean of each spot (row)
#   "scaling": "none"          -> optionally divide by a standard deviation
#        "none" | "global" (sd of the whole matrix) | "gene" (sd of each gene)
# After centring, 0 means "average expression": positive values are over-expression,
# negative values under-expression. Hence mu_0 = 0 is the natural prior mean of the block
# means, and the value towards which `lambda` / the shrinkage prior pulls them.
using CSV, DataFrames, Statistics

const CENTERING_OPTIONS = ("none", "global", "gene", "spot")
const SCALING_OPTIONS = ("none", "global", "gene")

struct Preprocessing
    log_transform::Bool
    centering::String
    scaling::String
end

function preprocessing_settings(config)::Preprocessing
    misc = get(config, "misc", Dict{String,Any}())
    log_transform = Bool(get(misc, "transform_data", true))
    centering = String(get(misc, "centering", log_transform ? "global" : "none"))
    scaling = String(get(misc, "scaling", "none"))
    centering in CENTERING_OPTIONS ||
        error("misc.centering must be one of $(CENTERING_OPTIONS), got \"$centering\"")
    scaling in SCALING_OPTIONS ||
        error("misc.scaling must be one of $(SCALING_OPTIONS), got \"$scaling\"")
    return Preprocessing(log_transform, centering, scaling)
end

# Short description, saved in every history file so that post-processing can check that
# it uses the same preprocessing as the sampler.
preprocessing_tag(p::Preprocessing) =
    "log1p=$(p.log_transform);centering=$(p.centering);scaling=$(p.scaling)"

function preprocess(X::AbstractMatrix{<:Real}, p::Preprocessing)::Matrix{Float64}
    if p.log_transform
        minimum(X) > -1 || error("log1p needs values > -1 (raw counts); " *
                                 "set misc.transform_data = false for already-transformed data (e.g. the toy examples)")
        y = log1p.(Float64.(X))
    else
        y = Matrix{Float64}(X)
    end

    if p.centering == "global"
        y .-= mean(y)
    elseif p.centering == "gene"
        y .-= mean(y; dims=1)
    elseif p.centering == "spot"
        y .-= mean(y; dims=2)
    end

    if p.scaling == "global"
        s = std(y)
        s > 0 && (y ./= s)
    elseif p.scaling == "gene"
        s = std(y; dims=1)
        s[s.==0] .= 1.0
        y ./= s
    end
    return y
end

# Raw matrix (spots × genes) and gene names, as stored in path_to_values.
function load_raw_expression(config)
    df = DataFrame(CSV.File(config.paths.path_to_values))
    return (X=Matrix{Float64}(df), genes=String.(names(df)))
end

# Preprocessed matrix (spots × genes) and gene names.
function load_expression(config; preprocessing::Preprocessing=preprocessing_settings(config))
    raw = load_raw_expression(config)
    println("Expression data: $(config.paths.path_to_values)")
    println("Preprocessing: $(preprocessing_tag(preprocessing))")
    return (y=preprocess(raw.X, preprocessing), genes=raw.genes)
end

# N × 6 neighbour matrix, 0 = no neighbour (padding).
function load_adjacency(config)::Matrix{Int}
    df = DataFrame(CSV.File(config.paths.path_to_adjecency; header=false))
    return Int.(coalesce.(Matrix(df), 0))
end

function load_observed_data(config)::Observed_Data
    ex = load_expression(config)
    adj = load_adjacency(config)
    size(adj, 1) == size(ex.y, 1) ||
        error("the adjacency file has $(size(adj, 1)) rows but the data has $(size(ex.y, 1)) spots")
    return Observed_Data(size(ex.y, 1), size(ex.y, 2), ex.y, adj)
end

function load_hyper_parameters(config, β::Real)::Hyper_Parameters
    hp = config.hyper_parameters
    π = hp.pi
    if isnothing(π) # if weights not specified default to unif. dis'n
        π = fill(1 / hp.K, hp.K)
    end

    shrinkage = Symbol(get(hp, "shrinkage", "none"))
    shrinkage in (:none, :horseshoe) ||
        error("hyper_parameters.shrinkage must be \"none\" or \"horseshoe\", got \"$shrinkage\"")
    τ2 = get(hp, "tau2", nothing)

    return Hyper_Parameters(hp.R, hp.K,
        hp.mu_0, hp.lambda, hp.alpha_0, hp.beta_0,
        Float64(β),
        Float64.(π),
        shrinkage,
        isnothing(τ2) ? NaN : Float64(τ2))
end
