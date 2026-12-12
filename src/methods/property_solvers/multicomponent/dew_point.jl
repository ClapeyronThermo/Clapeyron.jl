
"""
    DewPointMethod <: ThermodynamicMethod

Abstract type for `dew_pressure` and `dew_temperature` routines.

Should at least support passing the `x0` keyword, containing an initial vapour phase, if available.
"""
abstract type DewPointMethod <: ThermodynamicMethod end

function index_reduction(method::DewPointMethod, idx_r)
    if hasfield(typeof(method), :x0)
        if !isnothing(method.x0)
            method_r = deepcopy(method)
            x0_new = method.x0[idx_r]
            resize!(method_r.x0, length(x0_new))
            method_r.x0 .= x0_new
            return method_r
        end
    end
    return method
end

function __x0_dew_pressure(model::EoSModel, T, y, x0 = nothing, condensables = FillArrays.Fill(true, length(model)), pure = split_pure_model(model, condensables), crit = nothing; verbose = false)
    sat = extended_saturation_pressure.(pure, T, crit) #saturation, or approximation via critical point.
    p0inv_r = 1.0 ./ first.(sat)
    p0inv = index_expansion(p0inv_r, condensables)
    yipi = y .* p0inv ./ sum(y)
    p0 = 1/sum(yipi)
    if isnothing(x0)
        xx = yipi
        xx .*= p0
    else
        xx = x0
    end
    high_conditions = __is_high_pressure_state(pure, sat, T)
    p, _, x, _, vl0, vv0 = improve_bubbledew_suggestion(model, p0, T, xx, y, FugEnum.DEW_PRESSURE, condensables, high_conditions)
    return p, vl0, vv0, x
end

function x0_dew_pressure(model::EoSModel, T, y)
    P, V0_l, V0_v, x = __x0_dew_pressure(model, T, y)
    prepend!(x, log10.([V0_l, V0_v]))
    return x
end

function dew_pressure_init(model, T, y, vol0, p0, x0, condensables = FillArrays.Fill(true, length(model)), verbose = false)
    if !isnothing(x0)
        if !isnothing(p0)
            if !isnothing(vol0)
                verbose && @info "dew_pressure: pressure,volumes and compositions already provided."
                vl, vv = vol0
            else
                verbose && @info "dew_pressure: calculating volumes from provided pressure and compositions."
                vl = volume(model, p0, T, x0, phase = :l)
                vv = volume(model, p0, T, y, phase = :v)
            end
        else
            if !isnothing(vol0)
                verbose && @info "dew_pressure: calculating pressure from provided vapour volume and composition."
                vl, vv = vol0
                p0 = pressure(model, vv, T, y)
            else
                verbose && @info "dew_pressure: calculating volumes and pressures from provided vapour composition."
                p0, vl0, vv0, _ = __x0_dew_pressure(model, T, y, x0, condensables; verbose = verbose)
                vl = min(vl0, volume(model, p0, T, x0, phase = :l))
                vv = max(vv0, volume(model, p0, T, y, phase = :v))
            end
        end
    else
        p00, vl0, vv0, x0 = __x0_dew_pressure(model, T, y, nothing, condensables; verbose = verbose)
        if !isnothing(p0)
            verbose && @info "dew_pressure: calculating volumes and compositions from provided pressure"
            vl = min(vl0, volume(model, p0, T, x0, phase = :l))
            vv = max(vv0, volume(model, p0, T, y, phase = :v))
        else
            verbose && @info "dew_pressure: temperatures, volumes and compositions calculated from Clapeyron.__x0_dew_pressure"
            vl = vl0
            vv = vv0
            p0 = p00
        end
    end
    verbose && @info "dew_pressure initial points:
p0: $p0
vl: $vl
vv: $vv
x0: $x0"
    return p0, vl, vv, x0
end

"""
    dew_pressure(model::EoSModel, T, y; kwargs...)
    dew_pressure(model::EoSModel, T, y, method = ChemPotDewPressure())

Calculates the dew pressure and properties at a given temperature `T`.
The default method uses equality of chemical potentials. See [`ChemPotDewPressure`](@ref)

Inputs:

  - T, Temperature `[K]`
  - y, overall composition (vapour-side)

Keywords:

  - Packed-state path:
      + `v0`: packed initial state vector `[T0, log10(vL0), log10(vV0), x0...]`  
        `v0` can be constructed via `Clapeyron.x0_dew_temperature(model, T, y, T0)`.  
        **Note:** to trigger this path, `v0` must be the only keyword.
  - Keyword-forwarding path:
      + `p0`: initial pressure guess `[Pa]`
      + Additional keywords are forwarded to the selected dew-point method.
        See [`ChemPotDewTemperature`](@ref) for supported keywords.

Returns a Tuple, containing:

  - Dew Pressure `[Pa]`
  - Liquid molar volume at Dew Point `[m³·mol⁻¹]`
  - Vapour molar volume at Dew Point `[m³·mol⁻¹]`
  - Liquid molar composition at Dew Point
"""
function dew_pressure(model::EoSModel, T, x; kwargs...)
    if keys(kwargs) == (:v0,)
        nt_kwargs = NamedTuple(kwargs)
        v0 = nt_kwargs.v0
        vl = exp10(v0[1])
        vv = exp10(v0[2])
        vol0 = (vl, vv)
        x0 = v0[3:end]
        _kwargs = (; vol0, x0)
        method = init_preferred_method(dew_pressure, model, _kwargs)
    else
        method = init_preferred_method(dew_pressure, model, kwargs)
    end
    return dew_pressure(model, T, x, method)
end

dew_pressure(model::EoSModel, T, y::Number, method::ThermodynamicMethod) = dew_pressure(model, T, [y], method)

function dew_pressure(model::EoSModel, _T, _y::AbstractVector, method::ThermodynamicMethod)
    output = nothing
    UNIT_TYPE = unit_system(_T, _y, output, output)
    T = ustrip(_T, temperature)
    y = uzstrip(model, _y)
    moles_positivity(y)
    y = y/sum(y)
    T = float(T)
    verbose = get_verbosity(method)
    _model_r, idx_r = index_reduction(model, y)
    if length(_model_r) == 1 && !is_pseudo_pure(model)
        (P_sat, v_l, v_v) = saturation_pressure(_model_r, T)
        return with_output_unit(P_sat, (UNIT_TYPE, output), pressure), with_output_unit(v_l, (UNIT_TYPE, output), volume), with_output_unit(v_v, (UNIT_TYPE, output), volume), Vector{eltype(y)}(y)
    end
    y_r = y[idx_r]
    model_r = __tpflash_cache_model(_model_r, NaN, T, y, :vle)
    method_r = index_reduction(method, idx_r)
    λmodel, λT, λy = primalval(model_r), primalval(T), primalval(y_r)
    λresult = dew_pressure_impl(λmodel, λT, λy, primalval(method_r))
    tup = (model_r, T, y_r)
    if any(has_dual, tup)
        λtup = (λmodel, λT, λy)
        result = dew_pressure_ad(λresult, tup, λtup)
    else
        result = λresult
    end

    (P_sat, v_l, v_v, x_r) = result
    x = index_expansion(x_r, idx_r)
    converged = bubbledew_check(model, P_sat, T, v_l, v_v, x, y; verbose)
    verbose && !converged && @info "dew_pressure: convergence checks failed."

    if converged
        verbose && @info "dew_pressure results:
p  = $(primalval(P_sat))
vl = $(primalval(v_l))
vv = $(primalval(v_v))
x  = $(primalval(x))"
        return with_output_unit(P_sat, (UNIT_TYPE, output), pressure), with_output_unit(v_l, (UNIT_TYPE, output), volume), with_output_unit(v_v, (UNIT_TYPE, output), volume), x
    else
        nan = zero(v_l)/zero(v_l)
        x = x*nan
        return with_output_unit(nan, (UNIT_TYPE, output), pressure), with_output_unit(nan, (UNIT_TYPE, output), volume), with_output_unit(nan, (UNIT_TYPE, output), volume), x
    end
end

function __x0_dew_temperature(model::EoSModel, p, y, Tx0 = nothing, condensables = FillArrays.Fill(true, length(model)), pure = split_pure_model(model, condensables), crit = nothing; verbose = false)
    y_r = @view y[condensables]

    if Tx0 !== nothing
        T0 = Tx0
        sat = extended_saturation_pressure.(pure, T0, crit)
        p0inv_r = 1.0 ./ first.(sat)
        high_conditions = __is_high_pressure_state(pure, sat, T0)
    else
        dPdTsat = extended_dpdT_temperature.(pure, p, crit)
        T0 = antoine_dew_solve(dPdTsat, p, y_r)
        p0inv_r = 1.0 ./ antoine_pressure.(dPdTsat, T0)
        high_conditions = __is_high_temperature_state(pure, dPdTsat, T0)
    end
    yipi_r = x_r = y_r .* p0inv_r ./ sum(y_r)
    p_r = 1/sum(yipi_r)
    x_r .*= p_r
    x0 = index_expansion(x_r, condensables)
    _, T, x, _, vl0, vv0 = improve_bubbledew_suggestion(model, p, T0, x0, y, FugEnum.DEW_TEMPERATURE, condensables, high_conditions)
    return T, vl0, vv0, x
end

function antoine_dew_solve(dpdt, p_dew, y)
    if length(dpdt) == 1
        #sum(y)/pinv - p_dew
        #y = 1.0, pinv  = 1/p(T)
        #p(T) = p_dew
        dlnpdTinv, logp0, T0inv = dpdt[1]
        Tinv = (log(p_dew) - logp0)/dlnpdTinv + T0inv
        return 1/Tinv
    end

    function antoine_f0(T)
        pinv = zero(T+first(y)+first(dpdt)[1])
        for i in 1:length(dpdt)
            pᵢ = antoine_pressure(dpdt[i], T)
            pᵢyᵢ = y[i]/pᵢ
            pinv += pᵢyᵢ
        end
        return sum(y)/pinv - p_dew
    end
    Tmin, Tmax = extrema(x -> 1/last(x), dpdt)
    if antoine_f0(Tmin)*antoine_f0(Tmax) < 0
        prob = Roots.ZeroProblem(antoine_f0, (Tmin, Tmax))
        return Roots.solve(prob)
    else
        prob = Roots.ZeroProblem(antoine_f0, 0.5*(Tmin+Tmax))
        return Roots.solve(prob)
    end
end

function x0_dew_temperature(model::EoSModel, p, y, T0 = nothing)
    T0, V0_l, V0_v, x = __x0_dew_temperature(model, p, y, T0)
    v0 = similar(x)
    v0 .= x
    return vcat(T0, log10(V0_l), log10(V0_v), v0)
end

function dew_temperature_init(model, p, y, vol0, T0, x0, condensables = FillArrays.Fill(true, length(model)), verbose = false)
    if !isnothing(x0)
        if !isnothing(T0)
            update_temperature!(model, T0)
            if !isnothing(vol0)
                verbose && @info "dew_temperature: temperature,volumes and compositions already provided."
                vl, vv = vol0
            else
                verbose && @info "dew_temperature: calculating volumes from provided temperatures and compositions."
                vl = volume(model, p, T0, x0, phase = :l)
                vv = volume(model, p, T0, y, phase = :v)
            end
        else
            T0, vl0, vv0, _ = __x0_dew_temperature(model, p, y, T0, condensables; verbose = verbose)
            if !isnothing(vol0)
                verbose && @info "dew_temperature: calculating temperatures from provided vapour composition."
                vl, vv = vol0
            else
                verbose && @info "dew_temperature: calculating temperatures and volumes from provided vapour composition."
                vl = min(vl0, volume(model, p, T0, x0, phase = :l))
                vv = max(vv0, volume(model, p, T0, y, phase = :v))
            end
        end
    else
        T00, vl0, vv0, x0 = __x0_dew_temperature(model, p, y, T0, condensables; verbose = verbose)
        if !isnothing(T0)
            update_temperature!(model, T0)
            verbose && @info "dew_temperature: calculating volumes and compositions from provided temperature"
            vl = min(vl0, volume(model, p, T0, x0, phase = :l))
            vv = max(vv0, volume(model, p, T0, y, phase = :v))
        else
            verbose && @info "dew_temperature: temperatures, volumes and compositions calculated from Clapeyron.__x0_dew_temperature"
            vl = vl0
            vv = vv0
            T0 = T00
        end
    end
    verbose && @info "dew_temperature initial points:
T0: $T0
vl: $vl
vv: $vv
x0: $x0"
    return T0, vl, vv, x0
end

"""
    dew_temperature(model::EoSModel, p, y; kwargs...)
    dew_temperature(model::EoSModel, p, y, method = ChemPotDewTemperature())
    dew_temperature(model::EoSModel, p, y, T0::Number)

Calculates the dew-point temperature and properties at a given pressure `p`.
The default method uses equality of chemical potentials. See [`ChemPotDewTemperature`](@ref)

Inputs:

  - p, Pressure `[Pa]`
  - y, overall composition (vapour-side)

Keywords:

  - Packed-state path:
      + `v0`: packed initial state vector `[T0, log10(vL0), log10(vV0), x0...]`  
        `v0` can be constructed via `Clapeyron.x0_dew_temperature(model, T, y, T0)`.  
        **Note:** to trigger this path, `v0` must be the only keyword.
  - Keyword-forwarding path:
      + `T0`: initial temperature guess `[K]`
      + Additional keywords are forwarded to the selected dew-point method.
        See [`ChemPotDewTemperature`](@ref) for supported keywords.

Returns a Tuple, containing:

  - Dew Temperature `[K]`
  - Liquid molar volume at Dew Point `[m³·mol⁻¹]`
  - Vapour molar volume at Dew Point `[m³·mol⁻¹]`
  - Liquid molar composition at Dew Point
"""
function dew_temperature(model::EoSModel, p, x; kwargs...)
    if keys(kwargs) == (:v0,)
        nt_kwargs = NamedTuple(kwargs)
        v0 = nt_kwargs.v0
        T0 = v0[1]
        vl = exp10(v0[2])
        vv = exp10(v0[3])
        vol0 = (vl, vv)
        x0 = v0[4:end]
        _kwargs = (; T0, vol0, x0)
        method = init_preferred_method(dew_temperature, model, _kwargs)
    else
        method = init_preferred_method(dew_temperature, model, kwargs)
    end
    return dew_temperature(model, p, x, method)
end

function dew_temperature(model::EoSModel, p, x, T0::Number)
    kwargs = (; T0 = ustrip(T0, temperature))
    method = init_preferred_method(dew_temperature, model, kwargs)
    return dew_temperature(model, p, x, method)
end

dew_temperature(model::EoSModel, p, y::Number, method::ThermodynamicMethod) = dew_temperature(model, p, [y], method)

function dew_temperature(model::EoSModel, _p, _y::AbstractVector, method::ThermodynamicMethod)
    output = nothing
    UNIT_TYPE = unit_system(_p, _y, output, output)
    p = ustrip(_p, pressure)
    y = uzstrip(model, _y)
    moles_positivity(y)
    y = y/sum(y)
    p = float(p)
    verbose = get_verbosity(method)
    _model_r, idx_r = index_reduction(model, y)
    if length(_model_r) == 1 && !is_pseudo_pure(model)
        (T_sat, v_l, v_v) = saturation_temperature(_model_r, p)
        return with_output_unit(T_sat, (UNIT_TYPE, output), temperature), with_output_unit(v_l, (UNIT_TYPE, output), volume), with_output_unit(v_v, (UNIT_TYPE, output), volume), Vector{eltype(y)}(y)
    end
    y_r = y[idx_r]
    model_r = __tpflash_cache_model(_model_r, p, NaN, y, :vle)

    method_r = index_reduction(method, idx_r)
    λmodel, λp, λy = primalval(model_r), primalval(p), primalval(y_r)
    λresult = dew_temperature_impl(λmodel, λp, λy, primalval(method_r))
    tup = (model_r, p, y_r)
    if any(has_dual, tup)
        λtup = (λmodel, λp, λy)
        result = dew_temperature_ad(λresult, tup, λtup)
    else
        result = λresult
    end

    (T_sat, v_l, v_v, x_r) = result
    x = index_expansion(x_r, idx_r)
    converged = bubbledew_check(model, p, T_sat, v_l, v_v, x, y; verbose)
    verbose && !converged && @info "dew_temperature: convergence checks failed."

    if converged
        verbose && @info "dew_temperature results:
T  = $(primalval(T_sat))
vl = $(primalval(v_l))
vv = $(primalval(v_v))
x  = $(primalval(x))"
        return with_output_unit(T_sat, (UNIT_TYPE, output), temperature), with_output_unit(v_l, (UNIT_TYPE, output), volume), with_output_unit(v_v, (UNIT_TYPE, output), volume), x
    else
        nan = zero(v_l)/zero(v_l)
        x = x*nan
        return with_output_unit(nan, (UNIT_TYPE, output), temperature), with_output_unit(nan, (UNIT_TYPE, output), volume), with_output_unit(nan, (UNIT_TYPE, output), volume), x
    end
end

include("dew_point/dew_chempot.jl")
include("dew_point/dew_fugacity.jl")
include("dew_point/dew_activity.jl")

function init_preferred_method(method::typeof(dew_pressure), model::EoSModel, kwargs)
    return ChemPotDewPressure(; kwargs...)
end

function init_preferred_method(method::typeof(dew_temperature), model::EoSModel, kwargs)
    return ChemPotDewTemperature(; kwargs...)
end

@public DewPointMethod
