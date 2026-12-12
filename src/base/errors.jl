"""
    single_component_check(method,model)

Checks if a model is a single component model, throws an error otherwise.
"""
function single_component_check(method, model)
    l = length(model)
    l == 1 && return nothing
    single_component_error(method, model)
end

function single_component_error(method, model)
    l = length(model)
    msg = string(method, " only supports single component models, ", model, " has ", l, " components.")
    throw(DimensionMismatch(msg))
end

"""
    binary_component_check(method,model)

Checks if a model is a binary component model, throws an error otherwise.
"""
function binary_component_check(method, model)
    l = length(model)
    l == 2 && return nothing
    binary_component_error(method, model)
end

function binary_component_error(method, model)
    l = length(model)
    msg = string(method, " only supports binary component models, ", model, " has ", l, " components.")
    throw(DimensionMismatch(msg))
end

"""
    multiple_component_check(method,model)

Checks if a model is a multiple component model, throws an error otherwise.
"""
function multiple_component_check(method, model)
    l = length(model)
    l > 1 && (return nothing)
    multiple_component_error(method, model)
end

function multiple_component_error(method, model)
    msg = string(method, " only supports multiple component models, ", model, " has only one component.")
    throw(DimensionMismatch(msg))
end

function check_arraysize(model, k::AbstractMatrix)
    n = length(model)
    n2 = LinearAlgebra.checksquare(k)
    if n != n2
        incorrect_squarematrix_error(model, n2)
    end
    return nothing
end

function check_arraysize(model, k::AbstractVector)
    n = length(model)
    n2 = length(k)
    if n != n2
        incorrect_vector_error(model, n2)
    end
    return nothing
end

check_arraysize(model, k::Number) = check_arraysize(model, SVector(k))

function incorrect_squarematrix_error(model, n)
    l = length(model)
    msg = string(model, " has $l components, while input matrix is of size $(n)×$(n)")
    throw(DimensionMismatch(msg))
end

function incorrect_vector_error(model, n)
    l = length(model)
    msg = string(model, " has $l components, while input vector is of size $(n)")
    throw(DimensionMismatch(msg))
end

reference_state_checkempty(model, ::Nothing) = nothing
function reference_state_checkempty(model, ref)
    if !has_reference_state(model)
        throw(ArgumentError("$model does not accept setting custom reference states."))
    end
end

function invalid_property_multiphase_error(f)
    throw(ArgumentError("The input state has at least 2 phases, it cannot be used to evaluate $f"))
end

@noinline function invalid_property_multiphase_error(f, np, p, T)
    throw(ArgumentError("The state at p = $p, T = $T has $np phases, it cannot be used to evaluate $f"))
end

function moles_positivity(x::AbstractVector{T}) where T <: Real
    @assert all(>=(0), x) "Mole vector contains non-positive values! Contains values $x"
end

function moles_positivity(x::T) where T <: Real
    @assert x >= 0 "Moles non-positive values! Contains values $x"
end

function electroneutral_check(Z, x; atol = 1e-6)
    zx = dot(Z, x)
    is_electroneutral = isapprox(zx, zero(zx); atol = 1e-6)
    if !is_electroneutral
        throw(ElectroneutralityError(zx))
    end
    return nothing
end

@noinline function ElectroneutralityError(zx)
    throw(ArgumentError(lazy"x must be electroneutral (ΣZᵢxᵢ ≈ 0); got $(zx)"))
end
