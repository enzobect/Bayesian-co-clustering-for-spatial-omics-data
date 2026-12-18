# CPU version of the Potts co-clustering Gibbs sampler (reference implementation;
# simulation_gpu.jl is the fast one). Run from this folder:
#     julia -t 4 simulation.jl
include("Potts_MCMC_sampler.jl")
include("chains_setup.jl")   # Chain_Job, chain_jobs, history_file_path, save_history (β sweep)
include("data_setup.jl")     # load_observed_data, load_hyper_parameters, preprocessing
using CSV
using JSON
using JLD2
using Dates
using DataFrames
using Term.Progress
# %%
# config paths ("../Data/...") are relative to this folder, so the config is one level up
# (or the file in the environment variable COCLUST_CONFIG, see run_experiments.ps1)
const CONFIG_FILE_PATH = get(ENV, "COCLUST_CONFIG", "../config.json")
const SEED = hash("MCMC sampler for the Pott's Model")
# %%

@inline function init_state(N::Int, G::Int, hyper_parameters::Hyper_Parameters)::MCMC_State
    R = hyper_parameters.R
    K = hyper_parameters.K
    return MCMC_State(sample(1:R,N), sample(1:K,G),
                      ones(R,K), ones(R,K),
                      Auxiliary_Vars())
end

# only labels: μ and σ2 replaced by 1×1 placeholders (sampler.save_mu_sigma2 = false)
function summarize_state(state::MCMC_State)::MCMC_State
    return MCMC_State(deepcopy(state.w),deepcopy(state.z), [0;;], [0;;], Auxiliary_Vars())
end

# labels and block parameters (sampler.save_mu_sigma2 = true)
function full_state(state::MCMC_State)::MCMC_State
    return MCMC_State(deepcopy(state.w), deepcopy(state.z), copy(state.μ), copy(state.σ2), Auxiliary_Vars())
end

function run_MCMC_single_chain(config, data::Observed_Data, chain::Chain_Job, job::ProgressJob)
    Random.seed!(chain.seed)
    hp = load_hyper_parameters(config, chain.β)
    state::MCMC_State = init_state(data.N,data.G,hp)
    shrink = make_shrinkage(hp)   # nothing unless hyper_parameters.shrinkage = "horseshoe"
    history = MCMC_State[] # TODO: takes too much space

    save_parameters = Bool(get(config.sampler, "save_mu_sigma2", false))
    snapshot = save_parameters ? full_state : summarize_state
    trace = shrink === nothing ? nothing : Shrinkage_Trace()

    for i in 1:config.sampler.n_iter
        Progress.update!(job)
        update_μ_and_σ2!(state,hp, data, shrink)
        update_z!(state,hp,data)
        update_w!(state,hp,data)

        push!(history, snapshot(state))
        trace === nothing || record!(trace, shrink, save_parameters)
        # TODO: save the history frequently to support early termination
    end

    extras = Dict{String,Any}("preprocessing" => preprocessing_tag(preprocessing_settings(config)))
    trace === nothing || merge!(extras, shrinkage_extras(trace))
    save_history(config, history, chain, extras)
end
function run_MCMC_multiple_chains(config, data::Observed_Data, chains::Vector{Chain_Job}, pbar::Progress.ProgressBar, pb_lock::ReentrantLock)
    for chain in chains
        job = nothing
        @lock pb_lock begin
            job = addjob!(pbar, N = convert(Int,config.sampler.n_iter), description="chain $(chain.id) (β=$(chain.β)) at worker #$(Threads.threadid() - 1)")
        end
        run_MCMC_single_chain(config, data, chain, job)
        @lock pb_lock begin
            removejob!(pbar, job)
        end
    end

end
# %%
function main()
    config = JSON.parsefile(CONFIG_FILE_PATH)
    data::Observed_Data = load_observed_data(config)

    n_threads = Threads.nthreads()

    jobs = chain_jobs(config, SEED)   # one per (β, replicate), each with its own seed
    print_jobs(jobs)

    ids_to_seeds = Dict{Int,Vector{Chain_Job}}()
    for i in 1:n_threads
        ids_to_seeds[i] = Chain_Job[]
    end
    for job in jobs
        push!(ids_to_seeds[job.id % n_threads + 1], job)
    end

    pbar = ProgressBar()
    pb_update_lock = ReentrantLock()
    with(pbar) do # the block makes sure the bars update while the threads are running
        @sync begin # ensure the process doesn't terminate before all chains finish execution
            for i in 1:n_threads
                Threads.@spawn run_MCMC_multiple_chains(config, data, ids_to_seeds[i], pbar, pb_update_lock)
            end
        end
    end
end

# %%
main()
