using Test
using Random
using Statistics
include(joinpath(@__DIR__, "..", "post-processing", "diagnostic_helpers.jl"))

@testset "Label invariance and probe selection" begin
    @test label_summary([1, 1, 2, 2]) == label_summary([2, 2, 1, 1])
    @test label_summary([1, 1, 2, 2]) == (2, 0.5, 1 / 3)
    @test diagnostic_pairs(1) == Tuple{Int,Int}[]
    @test length(diagnostic_pairs(3)) == 3
    @test diagnostic_pairs(100) == diagnostic_pairs(100)
    h = [(w=[1,1,2,2], z=[1,2,2]), (w=[2,2,1,1], z=[2,1,1])]
    values = summarize_labels(h, [(1,2),(1,3)], [(2,3)])
    @test values[1, :] == values[2, :]
    @test values[1, 7:9] == [1, 0, 1]
    @test length(metric_names([(1,2),(1,3)], [(2,3)])) == size(values, 2)
    @test_throws ErrorException summarize_labels([], [], [])
end

@testset "Convergence diagnostics distinguish important cases" begin
    rng = MersenneTwister(6543)
    iid = randn(rng, 4000, 4)
    good = diagnose_metric(iid)
    @test good.rhat < 1.01
    @test good.ess_bulk > 1000
    @test good.ess_tail > 1000
    @test good.status == "no_flag_for_this_summary_only"

    shifted = copy(iid)
    shifted[:, 1] .+= 4
    @test diagnose_metric(shifted).rhat > 1.1

    correlated = copy(iid)
    for c in axes(correlated, 2), t in 2:size(correlated, 1)
        correlated[t,c] = 0.95 * correlated[t-1,c] + iid[t,c]
    end
    @test diagnose_metric(correlated).ess_bulk < good.ess_bulk / 3

    @test ismissing(diagnose_metric(ones(100, 4)).rhat)
    @test diagnose_metric(ones(100, 4)).status == "constant_no_mixing_information"
    @test diagnose_metric(repeat([1.0 2.0], 100, 1)).status == "chains_stuck_at_different_values"
    mixed = copy(iid)
    mixed[:,1] .= 0
    @test diagnose_metric(mixed).status == "constant_in_some_chains_inspect_traces"
    single = diagnose_metric(iid[:, 1:1])
    @test ismissing(single.rhat)
    @test !ismissing(single.ess_bulk)
    @test diagnose_metric(ones(3, 4)).status == "too_few_draws"
end
