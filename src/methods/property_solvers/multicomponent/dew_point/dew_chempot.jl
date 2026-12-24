"""
    ChemPotDewPressure(kwargs...)

Function to compute [`dew_pressure`](@ref) via chemical potentials.
It directly solves the equality of chemical potentials system of equations.

Inputs:

  - `x0 = nothing`: optional, initial guess for the liquid phase composition
  - `p0 = nothing`: optional, initial guess for the dew pressure `[Pa]`
  - `vol0 = nothing`: optional, initial guesses for the liquid and vapor phase volumes `[m³]`
  - `atol = 1e-8`: optional, absolute tolerance of the non linear system of equations
  - `rtol = 1e-12`: optional, relative tolerance of the non linear system of equations
  - `max_iters = 1000`: optional, maximum number of iterations
  - `noncondensables = nothing`: optional, Vector of strings containing non condensable compounds. Those will be set to zero on the liquid phase.
  - `verbose = false`: optional, if set to `true`, the method will display additional information in the REPL.
"""
struct ChemPotDewPressure{T} <: DewPointMethod
    vol0::Union{Nothing, Tuple{T, T}}
    p0::Union{Nothing, T}
    x0::Union{Nothing, Vector{T}}
    noncondensables::Union{Nothing, Vector{String}}
    f_limit::Float64
    atol::Float64
    rtol::Float64
    max_iters::Int
    verbose::Bool
end

function Solvers.primalval(method::ChemPotDewPressure{T}) where T
    if T === nothing
        return Solvers.primalval_struct(method, T)
    else
        return Solvers.primalval_struct(method, Solvers.primal_eltype(T))
    end
end

function ChemPotDewPressure(; vol0 = nothing,
    p0 = nothing,
    x0 = nothing,
    noncondensables = nothing,
    f_limit = 0.0,
    atol = 1e-8,
    rtol = 1e-12,
    max_iters = 10^3,
    verbose = false)
    if p0 == x0 == vol0 === nothing
        return ChemPotDewPressure{Float64}(vol0, p0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif (p0 == x0 === nothing) && !isnothing(vol0)
        vl, vv = promote(vol0[1], vol0[2])
        return ChemPotDewPressure{typeof(vl)}((vl, vv), p0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif (vol0 == x0 === nothing) && !isnothing(p0)
        p0 = float(p0)
        return ChemPotDewPressure{typeof(p0)}(vol0, p0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif (p0 == vol0 === nothing) && !isnothing(x0)
        T = eltype(x0)
        return ChemPotDewPressure{T}(vol0, p0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(vol0) && !isnothing(p0) && !isnothing(x0)
        vl, vv, p0, _ = promote(vol0[1], vol0[2], p0, first(x0))
        T = eltype(vl)
        x0 = convert(Vector{T}, x0)
        return ChemPotDewPressure{T}((vl, vv), p0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(vol0) && !isnothing(x0)
        vl, vv, _ = promote(vol0[1], vol0[2], first(x0))
        T = eltype(vl)
        x0 = convert(Vector{T}, x0)
        return ChemPotDewPressure{T}((vl, vv), p0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(p0) && !isnothing(x0)
        p0, _ = promote(p0, first(x0))
        T = eltype(p0)
        x0 = convert(Vector{T}, x0)
        return ChemPotDewPressure{T}(vol0, p0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    else
        throw(error("invalid specification for dew pressure"))
    end
end

function dew_pressure_impl(model::EoSModel, T, y, method::ChemPotDewPressure)
    in_equilibria = comps_in_equilibria(component_list(model), method.noncondensables)
    verbose = get_verbosity(method)
    p0, vw0, vz0, w0 = dew_pressure_init(model, T, y, method.vol0, method.p0, method.x0, in_equilibria, verbose)
    rhovecw = w0 ./ vw0
    is_temp = Val{false}()
    cache = ∂lnϕ_cache(model, p0, T, y, is_temp)
    p, _, vz_res, vw_res, w = bubbledew_rhovec(model, T, y, sum(y)/vz0, rhovecw, p0, cache, in_equilibria, method, is_temp)
    return p, vw_res, vz_res, w
end

"""
    ChemPotDewTemperature(kwargs...)

Function to compute [`dew_temperature`](@ref) via chemical potentials.
It directly solves the equality of chemical potentials system of equations.

Inputs:

  - `x0 = nothing`: optional, initial guess for the liquid phase composition
  - `T0  = nothing`: optional, initial guess for the dew temperature `[K]`
  - `vol0 = nothing`: optional, initial guesses for the liquid and vapor phase volumes `[m³]`
  - `atol = 1e-8`: optional, absolute tolerance of the non linear system of equations
  - `rtol = 1e-12`: optional, relative tolerance of the non linear system of equations
  - `max_iters = 1000`: optional, maximum number of iterations
  - `noncondensables = nothing`: optional, Vector of strings containing non condensable compounds. Those will be set to zero on the liquid phase.
  - `verbose = false`: optional, if set to `true`, the method will display additional information in the REPL.
"""
struct ChemPotDewTemperature{T} <: DewPointMethod
    vol0::Union{Nothing, Tuple{T, T}}
    T0::Union{Nothing, T}
    x0::Union{Nothing, Vector{T}}
    noncondensables::Union{Nothing, Vector{String}}
    f_limit::Float64
    atol::Float64
    rtol::Float64
    max_iters::Int
    verbose::Bool
end

function Solvers.primalval(method::ChemPotDewTemperature{T}) where T
    if T === nothing
        return Solvers.primalval_struct(method, T)
    else
        return Solvers.primalval_struct(method, Solvers.primal_eltype(T))
    end
end

function ChemPotDewTemperature(; vol0 = nothing,
    T0 = nothing,
    x0 = nothing,
    noncondensables = nothing,
    f_limit = 0.0,
    atol = 1e-8,
    rtol = 1e-12,
    max_iters = 10^3,
    verbose = false)
    if T0 == x0 == vol0 === nothing
        return ChemPotDewTemperature{Float64}(vol0, T0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif (T0 == x0 === nothing) && !isnothing(vol0)
        vl, vv = promote(vol0[1], vol0[2])
        return ChemPotDewTemperature{typeof(vl)}((vl, vv), T0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif (vol0 == x0 === nothing) && !isnothing(T0)
        T0 = float(T0)
        return ChemPotDewTemperature{typeof(T0)}(vol0, T0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif (T0 == vol0 === nothing) && !isnothing(x0)
        T = eltype(x0)
        return ChemPotDewTemperature{T}(vol0, T0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(vol0) && !isnothing(T0) && !isnothing(x0)
        vl, vv, T0, _ = promote(vol0[1], vol0[2], T0, first(x0))
        T = eltype(vl)
        x0 = convert(Vector{T}, x0)
        return ChemPotDewTemperature{T}((vl, vv), T0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(vol0) && !isnothing(x0)
        vl, vv, _ = promote(vol0[1], vol0[2], first(x0))
        T = eltype(vl)
        x0 = convert(Vector{T}, x0)
        return ChemPotDewTemperature{T}((vl, vv), T0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    elseif !isnothing(T0) && !isnothing(x0)
        T0, _ = promote(T0, first(x0))
        T = eltype(T0)
        x0 = convert(Vector{T}, x0)
        return ChemPotDewTemperature{T}(vol0, T0, x0, noncondensables, f_limit, atol, rtol, max_iters, verbose)
    else
        throw(error("invalid specification for bubble temperature"))
    end
end

function dew_temperature_impl(model::EoSModel, p, y, method::ChemPotDewTemperature)
    in_equilibria = comps_in_equilibria(component_list(model), method.noncondensables)
    verbose = get_verbosity(method)
    T0, vw0, vz0, w0 = dew_temperature_init(model, p, y, method.vol0, method.T0, method.x0, in_equilibria, verbose)
    rhovecw = w0 ./ vw0
    is_temp = Val{true}()
    cache = ∂lnϕ_cache(model, p, T0, y, is_temp)
    _, T, vz_res, vw_res, w = bubbledew_rhovec(model, p, y, sum(y)/vz0, rhovecw, T0, cache, in_equilibria, method, is_temp)
    return T, vw_res, vz_res, w
end

export ChemPotDewPressure, ChemPotDewTemperature
