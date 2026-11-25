using GraphsOptim, Graphs, JuMP, HiGHS
using Test


all_formulations = [GraphsOptim.Basic, GraphsOptim.GreedyCliqueIs]

@testset "Small Graphs" begin
    for formulation in all_formulations
        mcis(G, H) = GraphsOptim.maximum_common_induced_subgraph(G, H; formulation=formulation)
        @test mcis(CompleteGraph(3), PathGraph(4)).objective_value == 2
        @test mcis(SimpleGraph(1), PathGraph(4)).objective_value == 1
        @test mcis(SimpleGraph(2), PathGraph(4)).objective_value == 2
        @test mcis(SimpleGraph(4), SimpleGraph(3)).objective_value == 3
    end
end

@testset "Edgecases" begin
    for formulation in all_formulations
        mcis(G, H) = GraphsOptim.maximum_common_induced_subgraph(G, H; formulation=formulation)
        G = SimpleGraph(0)
        H = SimpleGraph(1)
        @test mcis(G, H).objective_value == 0
    end
end
