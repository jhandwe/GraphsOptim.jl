Variables = Matrix{VariableRef}

function create_model_vars!(model::Model, G::AbstractGraph, H::AbstractGraph)
    @variable(model, x[1:nv(G), 1:nv(H)], Bin)
    return Variables(model[:x])
end
