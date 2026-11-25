using GraphsOptim, Graphs, JuMP, HiGHS
using Test

mcis = GraphsOptim.maximum_common_induced_subgraph

@testset "Small Graphs" begin
    @test mcis(CompleteGraph(3), PathGraph(4)).objective_value == 2
    @test mcis(SimpleGraph(1), PathGraph(4)).objective_value == 1
    @test mcis(SimpleGraph(2), PathGraph(4)).objective_value == 2
    @test mcis(SimpleGraph(4), SimpleGraph(3)).objective_value == 3
end

@testset "Edgecases" begin
    G = SimpleGraph(0)
    H = SimpleGraph(1)
    @test mcis(G, H).objective_value == 0
end
