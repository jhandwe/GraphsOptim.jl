Variables = Matrix{VariableRef}

function create_model_vars!(model::Model, G::AbstractGraph, H::AbstractGraph)
    @variable(model, x[1:nv(G), 1:nv(H)], Bin)
    return Variables(model[:x])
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

    @constraint(model, [i in node_set_g, k in node_set_h], sum(vars[i, k]) ≤ 1)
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
