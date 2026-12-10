"""Submodules housing implementation details of the MCIS solver"""
module MCIS_impl
using JuMP, HiGHS, Graphs
using ..GraphsOptim: maximum_weight_clique!

Variables = Matrix{VariableRef}

# different available formulations
abstract type MCISFormulation end
struct Basic <: MCISFormulation end
struct GreedyCliqueIs <: MCISFormulation end
struct CliqueIS <: MCISFormulation end

function create_model_vars!(model::Model, G::AbstractGraph, H::AbstractGraph)
    @variable(model, x[1:nv(G), 1:nv(H)], Bin)
    return Variables(model[:x])
end

function add_node_map_constraints!(
    model::Model, vars::Variables, G, H
)
    @constraint(model, [i in 1:nv(G)], sum(vars[i, :]) <= 1)
    @constraint(model, [j in 1:nv(H)], sum(vars[:, j]) <= 1)
    return nothing
end

function is_clique(G::AbstractGraph, nodes::Vector{Int})
    for i in 1:length(nodes)
        for j in i+1:length(nodes)
            if !has_edge(G, nodes[i], nodes[j])
                return false
            end
        end
    end
    return true
end

function is_independent_set(G::AbstractGraph, nodes::Vector{Int})
    for i in 1:length(nodes)
        for j in i+1:length(nodes)
            if has_edge(G, nodes[i], nodes[j])
                return false
            end
        end
    end
    return true
end

function add_clique_is_constraints!(
    model::Model,
    G::AbstractGraph,
    H::AbstractGraph,
    node_set_g::Vector{Int},
    node_set_h::Vector{Int},
    vars::Variables
)
    @assert (
        (is_clique(G, node_set_g) && is_independent_set(H, node_set_h)) || 
        (is_clique(H, node_set_h) && is_independent_set(G, node_set_g))
    )
    # TODO: do I want to check if the sets are maximal? I do believe that maximality is not required

    @constraint(model, sum(vars[node_set_g, node_set_h]) ≤ 1)
    return nothing
end

function add_clique_is_constraints!(
    model::Model,
    G::AbstractGraph,
    H::AbstractGraph,
    e::AbstractEdge,
    f::AbstractEdge,
    vars::Variables
)
    @constraint(model, sum(vars[[src(e), dst(e)], [src(f), dst(f)]]) ≤ 1)
    return nothing
end

function edge_covering_cliques(G; optimizer=HiGHS.Optimizer)
    # TODO: this implementation probably isn't the best. Perhaps a coloring-algorithm? Or
    # maintaining the missing edges within a graph?
    uncovered_edges = edges(G) |> collect |> Set
    cliques = Vector{Vector{Int}}()

    while length(uncovered_edges) > 0
        e = pop!(uncovered_edges)
        model = Model(optimizer)
        maximum_weight_clique!(model, G; var_name=:x)
        # ensure we cover this specific edge
        @constraint(model, [i in [src(e), dst(e)]], model[:x][i] == 1)
        set_silent(model)
        optimize!(model)
        clique_vertices = findall(v -> value(v) > 0.5, Vector(model[:x]))
        push!(cliques, clique_vertices)
        for i in 1:length(clique_vertices)
            for j in i+1:length(clique_vertices)
                delete!(uncovered_edges, Edge(clique_vertices[i] => clique_vertices[j]))
                delete!(uncovered_edges, Edge(clique_vertices[j] => clique_vertices[i]))
            end
        end
    end
    return cliques
end

# specific topology constraints
add_topology_constraints!(::Type{Basic}, model, G, H, vars) = add_topology_constraints!(CliqueIS, model, G, H, vars; oracle_cliques=Graphs.edges)
add_topology_constraints!(::Type{GreedyCliqueIs}, model, G, H, vars) = add_topology_constraints!(CliqueIS, model, G, H, vars; oracle_cliques=edge_covering_cliques)

"""
General topology constraints for CliqueIS inequalities.
"""
function add_topology_constraints!(::Type{CliqueIS}, model, G, H, vars; oracle_cliques)
    oracle_independent_sets(graph) = oracle_cliques(complement(graph))

    for (C, I) in Iterators.product(oracle_cliques(G), oracle_independent_sets(H))
        add_clique_is_constraints!(model, G, H, C, I, vars)
    end
    for (I, C) in Iterators.product(oracle_cliques(G), oracle_independent_sets(H))
        add_clique_is_constraints!(model, G, H, I, C, vars)
    end
    return nothing
end

function maximum_common_induced_subgraph!(
    model::Model,
    G::SimpleGraph,
    H::SimpleGraph;
    formulation::Type{<:MCISFormulation}=Basic,
    kwargs...
)
    vars = create_model_vars!(model, G, H)
    add_node_map_constraints!(model, vars, G, H)
    add_topology_constraints!(formulation, model, G, H, vars; kwargs...)
    @objective(model, Max, sum(vars))
    if num_variables(model) == 0
        # in this case, one or both of the graphs have no nodes.
        # For the solver to work, we add an unbounded dummy variable
        @variable(model, dummy)
    end
    return nothing
end

function maximum_common_induced_subgraph(
    G::SimpleGraph,
    H::SimpleGraph;
    optimizer=HiGHS.Optimizer,
    formulation::Type{<:MCISFormulation}=Basic,
    kwargs...
)
    model = Model(optimizer)
    set_silent(model)
    maximum_common_induced_subgraph!(model, G, H; formulation=formulation, kwargs...)
    optimize!(model)
    if termination_status(model) != OPTIMAL
        error("MCIS was not solved optimally.")
    end
    return (; objective_value=objective_value(model), node_matching=value.(model[:x]))
end

end

# exports
using .MCIS_impl: maximum_common_induced_subgraph, maximum_common_induced_subgraph!
using .MCIS_impl: MCISFormulation, Basic, CliqueIS, GreedyCliqueIs
