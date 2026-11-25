Variables = Matrix{VariableRef}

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

# TODO: can we simplify these two functions?
function generate_baseline_clique_is_pairs(G, H)
    sets = Vector{Pair{Vector{Int}, Vector{Int}}}()
    # TODO: reserve space?
    for f in edges(G)
        for g in edges(complement(H))
            push!(sets, [src(f), dst(f)] => [src(g), dst(g)])
        end
    end
    return sets
end

function generate_baseline_is_clique_pairs(G, H)
    sets = Vector{Pair{Vector{Int}, Vector{Int}}}()
    # TODO: reserve space?
    for f in edges(complement(G))
        for g in edges(H)
            push!(sets, [src(f), dst(f)] => [src(g), dst(g)])
        end
    end
    return sets
end

function maximum_common_induced_subgraph!(
    model::Model,
    G::SimpleGraph,
    H::SimpleGraph
)
    vars = create_model_vars!(model, G, H)
    add_node_map_constraints!(model, vars, G, H)
    for (C, I) in generate_baseline_clique_is_pairs(G, H)
        add_clique_is_constraints!(model, G, H, C, I, vars)
    end
    for (I, C) in generate_baseline_is_clique_pairs(G, H)
        add_clique_is_constraints!(model, G, H, I, C, vars)
    end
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
)
    model = Model(optimizer)
    set_silent(model)
    maximum_common_induced_subgraph!(model, G, H)
    optimize!(model)
    if termination_status(model) != OPTIMAL
        error("MCIS was not solved optimally.")
    end
    return (; objective_value=objective_value(model), node_matching=value.(model[:x]))
end
