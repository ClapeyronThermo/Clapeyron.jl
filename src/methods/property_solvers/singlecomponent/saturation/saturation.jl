
"""
    SaturationMethod <: ThermodynamicMethod

Abstract type for `saturation_temperature` and `saturation_pressure` routines.
Should at least support passing the `crit` keyword, containing the critical point, if available.
"""
abstract type SaturationMethod <: ThermodynamicMethod end

"""
    saturation_pressure(model::EoSModel, T)
    saturation_pressure(model::EoSModel,T,method::SaturationMethod)
    saturation_pressure(model,T,x0::Union{Tuple,Vector})

Performs a single component saturation equilibrium calculation, at the specified temperature `T`, of one mol of pure sustance specified by `model`.
Returns `(p₀, Vₗ, Vᵥ)` where `p₀` is the saturation pressure (in `[Pa]`), `Vₗ` is the liquid saturation volume (in `[m³]`) and `Vᵥ` is the vapour saturation volume (in `[m³]`).

If the calculation fails, returns  `(NaN, NaN, NaN)`

By default, it uses [`ChemPotVSaturation`](@ref)

## Examples:

```julia-repl
julia> pr = PR([\"water\"])
PR{BasicIdeal, PRAlpha, NoTranslation, vdW1fRule} with 1 component:
  "water"
Contains parameters: a, b, Tc, Pc, Mw

julia> p, vl, vv = saturation_pressure(pr, 373.15) #default, uses Clapeyron.ChemPotVSaturation
(96099.38979351855, 2.2674781912892906e-5, 0.03201681565699426)

julia> p, vl, vv = saturation_pressure(pr, 373.15, IsoFugacitySaturation()) #iso fugacity
(96099.38979351871, 2.2674781912892933e-5, 0.03201681565699359)

julia> p, vl, vv = saturation_pressure(pr, 373.15, IsoFugacitySaturation(p0 = 1.0e5)) #iso fugacity, with starting point
(96099.38979351871, 2.2674781912892933e-5, 0.03201681565699547)
```
"""
function saturation_pressure(model::EoSModel, _T, method::SaturationMethod; output = (nothing, nothing, nothing))
    satmodel = saturation_model(model)
    single_component_check(saturation_pressure, satmodel)
    T = ustrip(_T, temperature)*primalval(oneunit(eltype(model)))

    if has_a_res(satmodel)
        λmodel, λT = primalval(satmodel), primalval(T)
        λresult = saturation_pressure_impl(λmodel, λT, method)
        sat = saturation_pressure_ad(model, λresult, (satmodel, T), (λmodel, λT))
    else
        sat = saturation_pressure_impl(satmodel, T, method)
    end
    o1, o2, o3 = output
    UNIT_TYPE = unit_system(T, o1, o2, o3)
    s1, s2, s3 = sat
    return with_output_unit(s1, (UNIT_TYPE, o1), pressure), with_output_unit(s2, (UNIT_TYPE, o2), volume), with_output_unit(s3, (UNIT_TYPE, o3), volume)
end

function saturation_pressure(model::EoSModel, T; output = (nothing, nothing, nothing), kwargs...)
    satmodel = saturation_model(model)
    if keys(kwargs) == (:v0,)
        nt_kwargs = NamedTuple(kwargs)
        v0 = nt_kwargs.v0
        vl = first(v0)
        vv = last(v0)
        _kwargs = (; vl, vv)
        method = init_preferred_method(saturation_pressure, satmodel, _kwargs)
    else
        method = init_preferred_method(saturation_pressure, satmodel, kwargs)
    end
    return saturation_pressure(satmodel, T, method; output)
end

function saturation_pressure(model::EoSModel, T, V0::Union{Tuple, Vector})
    satmodel = saturation_model(model)
    single_component_check(saturation_pressure, satmodel)
    vl = first(V0)
    vv = last(V0)
    kwargs = (; vl, vv)
    method = init_preferred_method(saturation_pressure, satmodel, kwargs)
    return saturation_pressure(satmodel, T, method)
end

function saturation_pressure_ad(__model::M, result::RES, tup::TUP1, tup_primal::TUP2) where {M, RES, TUP1, TUP2}
    if any(has_dual, tup) # do check here to avoid recomputation of pressure if no AD
        ff(x, tups) = begin
            model, T = tups
            vl, vv = x
            return μp_equality1_p(model, model, vl, vv, T, 1.0, 1.0)
        end
        λx = SVector(result[2], result[3])
        ∂v = __gradients_for_root_finders(λx, tup, tup_primal, ff)
        ∂vl, ∂vv = ∂v
        ∂model, ∂T = tup
        p = pressure(∂model, ∂vl, ∂T)
        return p, ∂vl, ∂vv
    end
    return result
end

"""
    saturation_temperature(model::EoSModel, p, kwargs...)
    saturation_temperature(model::EoSModel, p, method::SaturationMethod)
    saturation_temperature(model, p, T0::Number)

Performs a single component saturation temperature equilibrium calculation, at the specified temperature `T`, of one mol of pure sustance specified by `model`.
Returns `(T₀, Vₗ, Vᵥ)` where `T₀` is the saturation Temperature (in `[K]`), `Vₗ` is the liquid saturation volume (in `[m³]`) and `Vᵥ` is the vapour saturation volume (in `[m³]`).

If the calculation fails, returns `(NaN, NaN, NaN)`

## Available methods

  - [`AntoineSaturation`](@ref): (default) direct VT solver (fast and robust).
  - [`ClapeyronSaturation`](@ref): Clapeyron-equation descent that repeatedly calls a saturation solver (reliable but slower; supports `T0`/`crit`).
  - [`SuperAncSaturation`](@ref): superancillary correlations for supported EoS (cubic, PC-SAFT via extension); requires enabling superancillaries and is only available on supported models.

## Examples

julia-repl

```
julia> pr = PR(["water"])
PR{BasicIdeal, PRAlpha, NoTranslation, vdW1fRule} with 1 component:
  "water"
Contains parameters: a, b, Tc, Pc, Mw

julia> Ts,vl,vv = saturation_temperature(pr,1e5) # AntoineSaturation by default
(374.24014010712983, 2.269760164801948e-5, 0.030849387955737825)

julia> saturation_pressure(pr,Ts)
(100000.00004314569, 2.269760164804427e-5, 0.03084938795785433)
```
"""
function saturation_temperature(model, p; output = (nothing, nothing, nothing), kwargs...)
    satmodel = saturation_model(model)
    method = init_preferred_method(saturation_temperature, satmodel, kwargs)
    return saturation_temperature(satmodel, p, method; output)
end

function saturation_temperature(model, _p, method::SaturationMethod; output = (nothing, nothing, nothing))
    satmodel = saturation_model(model)
    single_component_check(crit_pure, satmodel)
    p = ustrip(_p, pressure)*primalval(oneunit(eltype(model)))
    if has_a_res(satmodel)
        λmodel, λp = primalval(satmodel), primalval(p)
        λresult = saturation_temperature_impl(λmodel, λp, method)
        sat = saturation_temperature_ad(model, λresult, (satmodel, p), (λmodel, λp))
    else
        sat = saturation_temperature_impl(satmodel, p, method)
    end

    o1, o2, o3 = output
    UNIT_TYPE = unit_system(p, o1, o2, o3)
    s1, s2, s3 = sat
    return with_output_unit(s1, (UNIT_TYPE, o1), temperature), with_output_unit(s2, (UNIT_TYPE, o2), volume), with_output_unit(s3, (UNIT_TYPE, o3), volume)
end

#if a number is provided as initial point, it will instead proceed to solve directly
function saturation_temperature(model::EoSModel, p, T0::Number)
    satmodel = saturation_model(model)
    kwargs = (; T0)
    method = init_preferred_method(saturation_temperature, satmodel, kwargs)
    saturation_temperature(satmodel, p, method)
end

function saturation_temperature_ad(__model, result, tup, tup_primal)
    f(x, tups) = begin
        model, p = tups
        T, vl, vv = x
        return μp_equality1_T(model, model, vl, vv, p, T, 1.0, 1.0, SA[1.0])
    end
    λx = SVector(result)
    ∂T, ∂vl, ∂vv = __gradients_for_root_finders(λx, tup, tup_primal, f)
    return ∂T, ∂vl, ∂vv
end

include("ChemPotV.jl")
include("IsoFugacity.jl")
include("ChemPotDensity.jl")
include("SuperAnc.jl")
include("CritExtrapolation.jl")
include("ClapeyronSat.jl")
include("AntoineSat.jl")

"""
    enthalpy_vap(model::EoSModel, T, satmethod = Clapeyron.init_preferred_method(saturation_pressure,model,(;))))

Calculates `ΔH`, the difference between saturated vapour and liquid enthalpies at temperature `T` `[K]`, in `[J]`
The saturation calculation is done with the provided `satmethod`.
"""
function enthalpy_vap(model::EoSModel, T, satmethod = init_preferred_method(saturation_pressure, model, (;)); output = nothing)
    T̄ = ustrip(T, temperature)
    single_component_check(enthalpy_vap, model)
    (_, V_l, V_v) = saturation_pressure(model, T̄, satmethod)
    if has_a_res(model)
        H_v = VT_enthalpy_res(model, V_v, T̄)
        H_l = VT_enthalpy_res(model, V_l, T̄)
        #H_v(res) - H_l(res) = H_l - H_v
        H_vap = H_v - H_l
    else
        #Clapeyron equation
        satmodel = saturation_model(model)
        H_vap = T̄*(V_v - V_l)*dpdT_saturation(satmodel, V_l, V_v, T̄)
    end
    UNIT_TYPE = unit_system(unit_system(T), unit_system(output))
    return with_output_unit(H_vap, (UNIT_TYPE, output), enthalpy)
end

"""
    acentric_factor(model::EoSModel;crit = crit_pure(model),satmethod = Clapeyron.init_preferred_method(saturation_pressure,model,(;)))

Calculates the acentric factor using its definition:

```
ω = -log10(psatᵣ) -1, at Tᵣ = 0.7
```

To do so, it calculates the critical temperature (using `crit_pure`) and performs a saturation calculation (with `saturation_pressure(model,0.7Tc,satmethod)`)
"""
function acentric_factor(model::EoSModel; crit = crit_pure(model), satmethod = init_preferred_method(saturation_pressure, model, (;)))
    return acentric_factor(model, crit, satmethod)
end

function acentric_factor(model::EoSModel, crit, satmethod)
    single_component_check(acentric_factor, model)
    T_c, p_c, _ = crit
    p = first(saturation_pressure(model, 0.7*T_c, satmethod))
    p_r = p/p_c
    return -log10(p_r) - 1.0
end

"""
    saturation_liquid_density(model::EoSModel, T, satmethod = init_preferred_method(saturation_pressure,model);output = nothing)

Returns the saturated liquid molar density `[mol·m⁻³]` of a single-component `model` at temperature `T` `[K]`.
The saturation calculation is done via [`saturation_pressure`](@ref) with the provided `satmethod`.
"""
function saturation_liquid_density(model::EoSModel, T, satmethod = init_preferred_method(saturation_pressure, saturation_model(model)); output = nothing)
    single_component_check(saturation_liquid_density, model)
    T̄ = ustrip(T, temperature)
    _, vl, _ = saturation_pressure(model, T̄, satmethod)
    UNIT_TYPE = unit_system(T, T, T, output)
    return with_output_unit(1/vl, (UNIT_TYPE, output), VT_molar_density)
end

#default initializers for saturation pressure and saturation temperature

function init_preferred_method(method::typeof(saturation_pressure), model::EoSModel, kwargs)
    ChemPotVSaturation(; kwargs...)
end

function init_preferred_method(method::typeof(saturation_temperature), model::EoSModel, kwargs)
    return AntoineSaturation(; kwargs...)
end

@public SaturationMethod
@public saturation_pressure_impl, saturation_temperature_impl
