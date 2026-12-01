using Test
include(joinpath(@__DIR__, "..", "post-processing", "mcmc_diagnostics.jl"))
root = mktempdir()
folder = joinpath(root, "histories")
mkpath(folder)
for (beta, count) in [(1.0, 2), (2.0, 1)]
    for c in 1:count
        rng = MersenneTwister(c + Int(beta) * 123)
        history = [MCMC_State(UInt8.(rand(rng, 1:rand(rng, 2:4), 12)), UInt8.(rand(rng, 1:rand(rng, 2:3), 8)), [0.0;;], [0.0;;], Auxiliary_Vars()) for _ in 1:400]
        jldsave(joinpath(folder, "beta_$(beta)_chain_$(c).jld2"); history, beta, seed=c + Int(beta)*123, replicate=c)
    end
end
configpath = joinpath(root, "config.json")
open(configpath, "w") do io
    JSON.print(io, Dict("paths"=>Dict("path_to_history_files"=>"histories")))
end
empty!(ARGS)
push!(ARGS, configpath)
main()
output = joinpath(root, "histories_diagnostics")
groups = readdir(output; join=true)
@test length(groups) == 2
for group in groups
    table = CSV.read(joinpath(group,"diagnostics.csv"), DataFrame)
    @test nrow(table) == 18
    @test all(==(200), table.draws_per_chain)
    @test all(==(occursin("beta_1.0", group) ? 2 : 1), table.chains)
    @test isfile(joinpath(group, "trace_page_3.png"))
    @test nrow(CSV.read(joinpath(group,"chain_1_traces.csv"), DataFrame)) == 400
end
println("INTEGRATION OUTPUT: ", output)
