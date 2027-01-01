## Bubble pressure solver
"""
    ChemPotBubblePressure(kwargs...)

Function to compute [`bubble_pressure`](@ref) via chemical potentials.
It directly solves the equality of chemical potentials system of equations.

Inputs:

  - `y0 = nothing`: optional, initial guess for the vapor phase composition
  - `p0 = nothing`: optional, initial guess for the bubble pressure `[Pa]`
  - `vol0 = nothing`: optional, initial guesses for the liquid and vapor phase volumes `[m³]`
  - `atol = 1e-8`: optional, absolute tolerance of the non linear system of equations
  - `rtol = 1e-12`: optional, relative tolerance of the non linear system of equations
  - `max_iters = 1000`: optional, maximum number of iterations
  - `nonvolatiles = nothing`: optional, Vector of strings containing non volatile compounds. Those will be set to zero on the vapour phase.
  - `verbose = false`: optional, if set to `true`, the method will display additional information in the REPL.
"""
struct ChemPotBubblePressure{T} <: BubblePointMethod
    vol0::Union{Nothing, Tuple{T, T}}
    p0::Union{Nothing, T}
    y0::Union{Nothing, Vector{T}}
    nonvolatiles::Union{Nothing, Vector{String}}
    f_limit::Float64
    atol::Float64
    rtol::Float64
    max_iters::Int
    verbose::Bool
end

function Solvers.primalval(method::ChemPotBubblePressure{T}) where T
    if T === nothing
        return Solvers.primalval_struct(method, T)
    else
        return Solvers.primalval_struct(method, Solvers.primal_eltype(T))
    end
end

function ChemPotBubblePressure(; vol0 = nothing,
    p0 = nothing,
    y0 = nothing,
    nonvolatiles = nothing,
    f_limit = 0.0,
    atol = 1e-8,
    rtol = 1e-12,
    max_iters = 10^3,
    ss = false,
    verbose = false)
    if p0 == y0 == vol0 === nothing
        return ChemPotBubblePressure{Float64}(vol0, p0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif (p0 == y0 === nothing) && !isnothing(vol0)
        vl, vv = promote(vol0[1], vol0[2])
        return ChemPotBubblePressure{typeof(vl)}((vl, vv), p0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif (vol0 == y0 === nothing) && !isnothing(p0)
        p0 = float(p0)
        return ChemPotBubblePressure{typeof(p0)}(vol0, p0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif (p0 == vol0 === nothing) && !isnothing(y0)
        T = eltype(y0)
        return ChemPotBubblePressure{T}(vol0, p0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(vol0) && !isnothing(p0) && !isnothing(y0)
        vl, vv, p0, _ = promote(vol0[1], vol0[2], p0, first(y0))
        T = eltype(vl)
        y0 = convert(Vector{T}, y0)
        return ChemPotBubblePressure{T}((vl, vv), p0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(vol0) && !isnothing(y0)
        vl, vv, _ = promote(vol0[1], vol0[2], first(y0))
        T = eltype(vl)
        y0 = convert(Vector{T}, y0)
        return ChemPotBubblePressure{T}((vl, vv), p0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(p0) && !isnothing(y0)
        p0, _ = promote(p0, first(y0))
        T = eltype(p0)
        y0 = convert(Vector{T}, y0)
        return ChemPotBubblePressure{T}(vol0, p0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    else
        throw(error("invalid specification for bubble pressure"))
    end
end

function bubble_pressure_impl(model::EoSModel, T, x, method::ChemPotBubblePressure)
    in_equilibria = comps_in_equilibria(component_list(model), method.nonvolatiles)
    verbose = get_verbosity(method)
    p0, vz0, vw0, w0 = bubble_pressure_init(model, T, x, method.vol0, method.p0, method.y0, in_equilibria, verbose)
    rhovecw = w0 ./ vw0
    is_temp = Val{false}()
    cache = ∂lnϕ_cache(model, p0, T, x, is_temp)
    p, _, vz_res, vw_res, w = bubbledew_rhovec(model, T, x, sum(x)/vz0, rhovecw, p0, cache, in_equilibria, method, is_temp)
    return p, vz_res, vw_res, w
end

function Obj_bubble_pressure(model::EoSModel, model_y, F, T, ηl, ηv, x, y, _view, yy_i)
    v_l = v_from_η(model, ηl, T, x)
    yy = FractionVector(y, yy_i)
    v_v = v_from_η(model_y, ηv, T, yy)
    v = (v_l, v_v)
    w = (x, yy)
    if isnothing(_view) || all(_view)
        return μp_equality2(model, nothing, F, Tspec(T), v, w, _view)
    else
        return μp_equality2(model, model_y, F, Tspec(T), v, w, _view)
    end
end

#used by LLE_pressure
function Obj_bubble_pressure(model::EoSModel, F, T, ηl, ηv, x, y)
    return Obj_bubble_pressure(model, model, F, T, ηl, ηv, x, y, nothing, length(model))
end

"""
    ChemPotBubbleTemperature(kwargs...)

Function to compute [`bubble_temperature`](@ref) via chemical potentials.
It directly solves the equality of chemical potentials system of equations.

Inputs:

  - `y0 = nothing`: optional, initial guess for the vapor phase composition.
  - `T0 = nothing`: optional, initial guess for the bubble temperature `[K]`.
  - `vol0 = nothing`: optional, initial guesses for the liquid and vapor phase volumes `[m³]`
  - `atol = 1e-8`: optional, absolute tolerance of the non linear system of equations
  - `rtol = 1e-12`: optional, relative tolerance of the non linear system of equations
  - `max_iters = 1000`: optional, maximum number of iterations
  - `nonvolatiles = nothing`: optional, Vector of strings containing non volatile compounds. Those will be set to zero on the vapour phase.
  - `verbose = false`: optional, if set to `true`, the method will display additional information in the REPL.
"""
struct ChemPotBubbleTemperature{T} <: BubblePointMethod
    vol0::Union{Nothing, Tuple{T, T}}
    T0::Union{Nothing, T}
    y0::Union{Nothing, Vector{T}}
    nonvolatiles::Union{Nothing, Vector{String}}
    f_limit::Float64
    atol::Float64
    rtol::Float64
    max_iters::Int
    verbose::Bool
end

function Solvers.primalval(method::ChemPotBubbleTemperature{T}) where T
    if T === nothing
        return Solvers.primalval_struct(method, T)
    else
        return Solvers.primalval_struct(method, Solvers.primal_eltype(T))
    end
end

function ChemPotBubbleTemperature(; vol0 = nothing,
    T0 = nothing,
    y0 = nothing,
    nonvolatiles = nothing,
    f_limit = 0.0,
    atol = 1e-8,
    rtol = 1e-12,
    max_iters = 10^3,
    verbose = false)
    if T0 == y0 == vol0 === nothing
        return ChemPotBubbleTemperature{Float64}(vol0, T0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif (T0 == y0 === nothing) && !isnothing(vol0)
        vl, vv = promote(vol0[1], vol0[2])
        return ChemPotBubbleTemperature{typeof(vl)}((vl, vv), T0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif (vol0 == y0 === nothing) && !isnothing(T0)
        T0 = float(T0)
        return ChemPotBubbleTemperature{typeof(T0)}(vol0, T0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif (T0 == vol0 === nothing) && !isnothing(y0)
        T = eltype(y0)
        return ChemPotBubbleTemperature{T}(vol0, T0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(vol0) && !isnothing(T0) && !isnothing(y0)
        vl, vv, T0, _ = promote(vol0[1], vol0[2], T0, first(y0))
        T = eltype(vl)
        y0 = convert(Vector{T}, y0)
        return ChemPotBubbleTemperature{T}((vl, vv), T0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(vol0) && !isnothing(y0)
        vl, vv, _ = promote(vol0[1], vol0[2], first(y0))
        T = eltype(vl)
        y0 = convert(Vector{T}, y0)
        return ChemPotBubbleTemperature{T}((vl, vv), T0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(T0) && !isnothing(y0)
        T0, _ = promote(T0, first(y0))
        T = eltype(T0)
        y0 = convert(Vector{T}, y0)
        return ChemPotBubbleTemperature{T}(vol0, T0, y0, nonvolatiles, f_limit, atol, rtol, max_iters, verbose)
    else
        throw(error("invalid specification for bubble temperature"))
    end
end

function bubble_temperature_impl(model::EoSModel, p, x, method::ChemPotBubbleTemperature)
    in_equilibria = comps_in_equilibria(component_list(model), method.nonvolatiles)
    verbose = get_verbosity(method)
    T0, vz0, vw0, w0 = bubble_temperature_init(model, p, x, method.vol0, method.T0, method.y0, in_equilibria, verbose)
    rhovecw = w0 ./ vw0
    is_temp = Val{true}()
    cache = ∂lnϕ_cache(model, p, T0, x, is_temp)
    _, T, vz_res, vw_res, w = bubbledew_rhovec(model, p, x, sum(x)/vz0, rhovecw, T0, cache, in_equilibria, method, is_temp)
    return T, vz_res, vw_res, w
end

export ChemPotBubblePressure, ChemPotBubbleTemperature
