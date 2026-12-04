
"""
    BubblePointMethod <: ThermodynamicMethod

Abstract type for `bubble_pressure` and `bubble_temperature` routines.

Should at least support passing the `y0` keyword, containing an initial guess value for vapour phase, if available.
"""
abstract type BubblePointMethod <: ThermodynamicMethod end

function index_reduction(method::BubblePointMethod, idx_r)
    if hasfield(typeof(method), :y0)
        if !isnothing(method.y0)
            method_r = deepcopy(method)
            y0_new = method.y0[idx_r]
            resize!(method_r.y0, length(y0_new))
            method_r.y0 .= y0_new
            return method_r
        end
    end
    return method
end

function extended_saturation_pressure(pure, T, _crit = nothing; crit_retry = true)
    sat, crit, status = _extended_saturation_pressure(pure, T, _crit; crit_retry)
    if status == :supercritical
        Tc, Pc, Vc = crit
        #create initial point from critical values
        #we use a pseudo-saturation pressure extension,based on the slope at the critical point.
        dlnpdTinv, logp0, Tcinv = __dlnPdTinvsat(pure, sat, crit, T, false, :supercritical)
        lnp = logp0 + dlnpdTinv*(1/T - Tcinv)
        p0 = exp(lnp)
        vl0 = x0_volume(pure, p0, T, phase = :l)
        vv0 = max(1.2*Vc, 3*Rgas(pure)*T/Pc)
        return (p0, vl0, vv0)
    else
        return sat
    end
end

function _extended_saturation_pressure(pure, T, _crit = nothing; crit_retry = true)
    _extended_saturation_pressure(pure, T, _crit, crit_retry)
end

function _extended_saturation_pressure(pure, T, _crit, crit_retry)
    #try without critical point information
    _0 = zero(Base.promote_eltype(pure, T))
    nan = _0/_0
    fail3 = (nan, nan, nan)
    X = typeof(nan)
    #no crit point available, try calculating sat_p without it
    if _crit === nothing
        sat = saturation_pressure(pure, T, crit_retry = false)
        if isnan(first(sat))
            if !crit_retry
                return sat, fail3, :failure
            end
        else
            return sat, fail3, :success
        end
    end
    #calculate critical point, try again
    if _crit !== nothing && !isnan(first(_crit))
        crit = X.(_crit)
    elseif crit_retry
        crit = X.(crit_pure(pure))
    else
        crit = fail3
    end
    Tc, Pc, Vc = crit
    if T < Tc
        sat2 = saturation_pressure(pure, T, crit = crit) #calculate sat_p with crit info
        !isnan(first(sat2)) && (return sat2, crit, :success)
    else
        nan = _0/_0
        sat = (nan, nan, nan)
        return sat, crit, :supercritical
    end
    return fail3, crit, :supercritical
end

function extended_saturation_temperature(pure, p, _crit = nothing; crit_retry = true)
    sat, crit, status = _extended_saturation_temperature(pure, p, _crit; crit_retry)
    if status == :supercritical
        #create initial point from critical values
        #we use a pseudo-saturation pressure extension,based on the slope at the critical point.
        Tc, Pc, Vc = crit
        dlnpdTinv, logp0, Tcinv = __dlnPdTinvsat(pure, sat, crit, p, true, :supercritical)
        #lnp = logp0 + dlnpdTinv*(1/T - Tcinv)
        Tinv = (log(p) - logp0)/dlnpdTinv + Tcinv
        T0 = 1/Tinv
        vl0 = x0_volume(pure, p, T0, phase = :l)
        vv0 = max(1.2*Vc, 3*Rgas(pure)*T0/Pc)
        return (T0, vl0, vv0)
    else
        return sat
    end
end

#this function does not do the crit calculation.

function _extended_saturation_temperature(pure, p, _crit = nothing; crit_retry = true)
    _extended_saturation_temperature(pure, p, _crit, crit_retry)
end

function _extended_saturation_temperature(pure, p, _crit, crit_retry)
    _0 = zero(Base.promote_eltype(pure, p))
    nan = _0/_0
    fail3 = (nan, nan, nan)
    X = typeof(nan)
    if _crit === nothing #no crit point available, try calculating sat_p without it
        sat::NTuple{3, X} = saturation_temperature(pure, p, crit_retry = false)
        if isnan(first(sat))
            if !crit_retry
                return sat, fail3, :failure #failed
            end
        else
            return sat, fail3, :success #sucess
        end
    end
    #calculate critical point, try again
    if _crit !== nothing
        crit::NTuple{3, X} = X.(_crit)
    elseif crit_retry
        crit = X.(crit_pure(pure))
    else
        crit = fail3
    end

    Tc, Pc, Vc = crit

    if p < Pc
        sat2::NTuple{3, X} = saturation_temperature(pure, p, crit = crit) #calculate sat_p with crit info
        if !isnan(first(sat2))
            return X.(sat2), crit, :success
        else
            fail3, crit, :failure
        end
        return fail3, crit, :supercritical
    end

    return fail3, crit, :supercritical
end

function __is_high_pressure_state(pure, sat, T)
    p, vl, vv = sat
    B = second_virial_coefficient(pure, T)
    -2B > vv || p > -0.25*Rgas(pure)*T/B
end

function __is_high_pressure_state(pure::AbstractVector, sat, T)
    for i in 1:length(pure)
        __is_high_pressure_state(pure[i], sat[i], T) && return true
    end
    return false
end

function __is_high_temperature_state(pure, dpdT, T)
    p = antoine_pressure(dpdT, T)
    vv = volume(pure, p, T, phase = :v)
    B = second_virial_coefficient(pure, T)
    -2B > vv || p > -0.25*Rgas(pure)*T/B
end

function __is_high_temperature_state(pure::AbstractVector, dpdT, T)
    for i in 1:length(pure)
        __is_high_temperature_state(pure[i], dpdT[i], T) && return true
    end
    return false
end

function __crit_pure(sat0, pure)
    if isnan(first(sat0))
        return crit_pure(pure)
    else
        p, vl, vv = sat0
        nan = zero(p)/zero(p)
        return nan, nan, nan
    end
end

function __dlnPdTinvsat(pure, sat, crit, xx, is_sat_temperature, status)
    yy, vl, vv = sat
    if is_sat_temperature
        p, T = xx, yy
    else
        p, T = yy, xx
    end

    if status == :success
        dpdT = dpdT_saturation(pure, vl, vv, T)
        return -dpdT*T*T/p, log(p), 1/T
    elseif status === :supercritical
        Tc, Pc, Vc = crit
        if has_a_res(pure)
            dpdT = ∂p∂T(pure, Vc, Tc, SA[1.0])
        else
            dpdT = dpdT_saturation(pure, NaN, NaN, T)
        end
        return -dpdT*Tc*Tc/Pc, log(Pc), 1/Tc
    elseif status == :failure
        return sat
    else
        throw(error("dPdTsat: invalid status: $status"))
    end
end

function extended_dpdT_pressure(pure, T, crit = nothing)
    sat, _crit, status = _extended_saturation_pressure(pure, T, crit)
    return __dlnPdTinvsat(pure, sat, _crit, T, false, status)
end

function extended_dpdT_temperature(pure, p, crit = nothing)
    sat, _crit, status = _extended_saturation_temperature(pure, p, crit)
    return __dlnPdTinvsat(pure, sat, _crit, p, true, status)
end

function K_from_dpdT(dpdT, T)
    dlnpdTinv, logp0, T0inv = dpdT
    #dTinvdlnp = -p/(dpdT[i]*T*T)
    ΔTinv = 1/T - T0inv
    return exp(ΔTinv*dlnpdTinv)
end

function T_from_dpdT(dpdT, p)
    dlnpdTinv, logp0, T0inv = dpdT
    Tinv = T0inv + (logp0 - log(p))/dlnpdTinv
    return 1/Tinv
end

function refine_bubbledew_vol(model, p0, T0, w, method, phase, vol0 = nothing, high_conditions = false)
    p, T = 1.0*p0, 1.0*T0
    if vol0 === nothing
        v = volume(model, p, T, w, phase = phase)
    else
        v = vol0
    end

    liquid = is_liquid(phase)

    if isnan(v)
        τ = 1/T
        τstep = 0.015τ

        for i in 1:10
            if FugEnum.is_temperature(method)
                #T  liquid ? = 0.99*T : 1.01T
                τ = liquid ? (τ + τstep) : (τ - τstep)
                T = 1/τ
            else
                p = liquid ? 1.1*p : 0.909p
            end
            v = volume(model, p, T, w, phase = phase)
            !isnan(v) && break
        end
    end

    if !high_conditions
        return T, p, v
    end

    stable = VT_diffusive_stability(model, v, T, w)
    if !stable
        τ = 1/T
        τstep = 0.015τ
        for i in 1:10
            if FugEnum.is_temperature(method)
                #T  liquid ? = 0.99*T : 1.01T
                τ = liquid ? (τ + τstep) : (τ - τstep)
                T = 1/τ
            else
                p = liquid ? 1.1*p : 0.909p
            end
            v = volume(model, p, T, w, phase = phase)
            stable = VT_diffusive_stability(model, v, T, w)
            stable && break
        end
    end

    return T, p, v
end

function improve_bubbledew_suggestion(model, p0, T0, x, y, method, in_media, high_conditions)

    #liquid initial point: track back on T/p until we have a valid volume point
    Tl, pl, vlx = refine_bubbledew_vol(model, p0, T0, x, method, :liquid, nothing, high_conditions)
    lnϕl, _ = lnϕ(model, pl, Tl, x, phase = :l, vol = vlx)
    ϕl = K = lnϕl
    ϕl .= exp.(lnϕl)

    if high_conditions
        #vapour high-conditions initial point: track back on T/p until we have a valid volume point
        Tv, pv, vvx = refine_bubbledew_vol(model, p0, T0, y, method, :vapour, nothing, high_conditions)
        lnϕv, _ = lnϕ(model, pv, Tv, y, phase = :v, vol = vvx)
        ϕv = lnϕv
        ϕv .= exp.(lnϕv)
    else
        Tv, pv = T0, p0
        ϕv = virial_phi(model, pv, Tv, y)
    end
    #virial fugacity coefficient, skips volume calculation
    if all(!isnan, @view(ϕv[in_media]))
        K .= ϕl ./ ϕv
    end
    K_r = @view K[in_media]
    #if all(>(1),K_r) || all(<(1),K_r) #no separation,use defaults
    #    K .= y ./ x
    #end

    if FugEnum.is_bubble(method)
        x_r = @view x[in_media]
        y_r = RachfordRice.vapour_compositions(K_r, x_r, zero(eltype(K)))
        yy = index_expansion(y_r, in_media)
        yy ./= sum(yy)
        Tv2, pv2, vv = refine_bubbledew_vol(model, pv, Tv, yy, method, :vapour)
        Tx = 2/(1/Tv2 + 1/Tl)
        px = sqrt(pv2*pl)
        return px, Tx, x, yy, vlx/sum(x), vv
    else
        y_r = @view y[in_media]
        x_r = RachfordRice.liquid_compositions(K_r, y_r, one(eltype(K)))
        xx = index_expansion(x_r, in_media)
        xx ./= sum(xx)
        Tv2, pv2, vv = refine_bubbledew_vol(model, pv, Tv, y, method, :vapour)
        Tl2, pl2, vl = refine_bubbledew_vol(model, pl, Tl, xx, method, :liquid)
        Tx = 2/(1/Tv2 + 1/Tl2)
        px = sqrt(pv2*pl2)
        return px, Tx, xx, y, vl, vv/sum(y)
    end
end

_virial(model, V, T, z) = second_virial_coefficient(model, T, z)

function virial_phi(model, p, T, z)
    pRT = p/(Rgas(model)*T)
    dB = VT_molar_gradient(model, zero(p), T, z, _virial)
    if ismutable(dB)
        dB .= exp.(dB .* pRT)
        return dB
    else
        return exp.(dB .* pRT)
    end
end

function __x0_bubble_pressure(model::EoSModel, T, x, y0 = nothing, volatiles = FillArrays.Fill(true, length(model)), pure = split_pure_model(model, volatiles), crit = nothing; verbose = false)
    #check each T with T_scale, if treshold is over, replace Pi with inf
    sat = extended_saturation_pressure.(pure, T, crit) #saturation, or approximation via critical point.
    p0r = first.(sat)
    p0 = index_expansion(p0r, volatiles)
    xipi = p0 .* x ./ sum(x)
    p0 = sum(xipi)
    if isnothing(y0)
        yx = xipi
        yx ./= p0
    else
        yx = y0
    end

    high_conditions = __is_high_pressure_state(pure, sat, T)
    p, _, _, y, vl0, vv0 = improve_bubbledew_suggestion(model, p0, T, x, yx, FugEnum.BUBBLE_PRESSURE, volatiles, high_conditions)
    return p, vl0, vv0, y
end

function x0_bubble_pressure(model, T, x)
    p, V0_l, V0_v, y = __x0_bubble_pressure(model, T, x)
    prepend!(y, log10.([V0_l, V0_v]))
    return y
end

function bubble_pressure_init(model, T, x, vol0, p0, y0, volatiles = FillArrays.Fill(true, length(model)), verbose = false)
    if !isnothing(y0)
        if !isnothing(p0)
            if !isnothing(vol0)
                vl, vv = vol0
                verbose && @info "bubble_pressure: pressure,volumes and compositions already provided."
            else
                verbose && @info "bubble_pressure: calculating volumes from provided pressure and compositions."
                vl = volume(model, p0, T, x, phase = :l)
                vv = volume(model, p0, T, y0, phase = :v)
            end
        else
            if !isnothing(vol0)
                vl, vv = vol0
                verbose && @info "bubble_pressure: calculating pressure from provided vapour volume and composition."
                p0 = pressure(model, vv, T, y0)
            else
                verbose && @info "bubble_pressure: calculating volumes and pressures from provided vapour composition."
                p0, _, _, _ = __x0_bubble_pressure(model, T, x, y0, volatiles; verbose = verbose)
                vl = volume(model, p0, T, x, phase = :l)
                vv = volume(model, p0, T, y0, phase = :v)
            end
        end
    else
        p00, vl0, vv0, y0 = __x0_bubble_pressure(model, T, x, nothing, volatiles; verbose = verbose)
        if !isnothing(p0)
            verbose && @info "bubble_pressure: calculating volumes and compositions from provided pressure"
            vl = volume(model, p0, T, x, phase = :l)
            vv = volume(model, p0, T, y0, phase = :v)
        else
            verbose && @info "bubble_pressure: temperatures, volumes and compositions calculated from Clapeyron.__x0_bubble_pressure"
            vl = vl0
            vv = vv0
            p0 = p00
        end
    end
    verbose && @info "bubble_pressure initial points:
p0: $p0
vl: $vl
vv: $vv
y0: $y0"
    return p0, vl, vv, y0
end

"""
    bubble_pressure(model::EoSModel, T, x, method = ChemPotBubblePressure())

Calculates the bubble pressure and properties at a given temperature `T`.
Returns a tuple, containing:

  - Bubble Pressure `[Pa]`
  - Liquid molar volume at Bubble Point `[m³·mol⁻¹]`
  - Vapour molar volume at Bubble Point `[m³·mol⁻¹]`
  - Vapour composition at Bubble Point

By default, uses equality of chemical potentials, via [`ChemPotBubblePressure`](@ref)
"""
function bubble_pressure(model::EoSModel, T, x; kwargs...)
    if keys(kwargs) == (:v0,)
        nt_kwargs = NamedTuple(kwargs)
        v0 = nt_kwargs.v0
        vl = exp10(v0[1])
        vv = exp10(v0[2])
        vol0 = (vl, vv)
        y0 = v0[3:end]
        _kwargs = (; vol0, y0)
        method = init_preferred_method(bubble_pressure, model, _kwargs)
    else
        method = init_preferred_method(bubble_pressure, model, kwargs)
    end
    return bubble_pressure(model, T, x, method)
end

bubble_pressure(model::EoSModel, T, x::Number, method::ThermodynamicMethod) = bubble_pressure(model, T, [x], method)

function bubble_pressure(model::EoSModel, _T, _x::AbstractVector, method::ThermodynamicMethod)
    output = nothing
    UNIT_TYPE = unit_system(_T, _x, output, output)
    T = ustrip(_T, temperature)
    x = uzstrip(model, _x)
    moles_positivity(x)
    x = x/sum(x)
    T = float(T)
    verbose = get_verbosity(method)
    _model_r, idx_r = index_reduction(model, x)
    if length(_model_r)==1 && !is_pseudo_pure(model)
        (P_sat, v_l, v_v) = saturation_pressure(_model_r, T)
        return with_output_unit(P_sat, (UNIT_TYPE, output), pressure), with_output_unit(v_l, (UNIT_TYPE, output), volume), with_output_unit(v_v, (UNIT_TYPE, output), volume), Vector{eltype(x)}(x)
    end
    x_r = x[idx_r]
    model_r = __tpflash_cache_model(_model_r, NaN, T, x, :vle)
    method_r = index_reduction(method, idx_r)

    λmodel, λT, λx = primalval(model_r), primalval(T), primalval(x_r)
    λresult = bubble_pressure_impl(λmodel, λT, λx, primalval(method_r))
    tup = (model_r, T, x_r)
    if any(has_dual, tup)
        λtup = (λmodel, λT, λx)
        result = bubble_pressure_ad(λresult, tup, λtup)
    else
        result = λresult
    end

    (P_sat, v_l, v_v, y_r) = result
    y = index_expansion(y_r, idx_r)
    converged = bubbledew_check(model, P_sat, T, v_v, v_l, y, x; verbose)
    verbose && !converged && @info "bubble_pressure: convergence checks failed."

    if converged
        verbose && @info "bubble_pressure results:
p  = $(primalval(P_sat))
vl = $(primalval(v_l))
vv = $(primalval(v_v))
y  = $(primalval(y))"
        return with_output_unit(P_sat, (UNIT_TYPE, output), pressure), with_output_unit(v_l, (UNIT_TYPE, output), volume), with_output_unit(v_v, (UNIT_TYPE, output), volume), y
    else
        nan = zero(v_l)/zero(v_l)
        y = y*nan
        return with_output_unit(nan, (UNIT_TYPE, output), pressure), with_output_unit(nan, (UNIT_TYPE, output), volume), with_output_unit(nan, (UNIT_TYPE, output), volume), y
    end
end

###Bubble Temperature

function __x0_bubble_temperature(model::EoSModel, p, x, Tx0 = nothing, volatiles = FillArrays.Fill(true, length(model)), pure = split_pure_model(model, volatiles), crit = nothing; verbose = false)
    x_r = @view x[volatiles]

    if Tx0 !== nothing
        T0 = Tx0
        sat = extended_saturation_pressure.(pure, T0, crit)
        p_i_r = first.(sat)
        high_conditions = __is_high_pressure_state(pure, sat, T0)
    else
        dPdTsat = extended_dpdT_temperature.(pure, p, crit)
        T0 = antoine_bubble_solve(dPdTsat, p, x_r)
        p_i_r = antoine_pressure.(dPdTsat, T0)
        high_conditions = __is_high_temperature_state(pure, dPdTsat, T0)
    end
    xipi_r = y_r = p_i_r .* x_r ./ sum(x_r)
    p = sum(xipi_r)
    y_r ./= p
    y0 = index_expansion(y_r, volatiles)
    _, T, _, y, vl0, vv0 = improve_bubbledew_suggestion(model, p, T0, x, y0, FugEnum.BUBBLE_TEMPERATURE, volatiles, high_conditions)
    return T, vl0, vv0, y
end

function antoine_pressure(dpdT, T)
    dlnpdTinv, logp0, T0inv = dpdT
    return exp(logp0 + dlnpdTinv*(1/T - T0inv))
end

function antoine_bubble_solve(dpdt, p_bubble, x, T0 = nothing)
    if length(dpdt) == 1
        #p(T) = p_bubble = exp(logp0 + dlnpdTinv*(1/T - T0inv))
        dlnpdTinv, logp0, T0inv = dpdt[1]
        Tinv = (log(p_bubble) - logp0)/dlnpdTinv + T0inv
        return 1/Tinv
    end

    function antoine_f0(T)
        p = zero(T+first(x)+first(dpdt)[1])
        for i in 1:length(dpdt)
            pᵢ = antoine_pressure(dpdt[i], T)
            pᵢxᵢ = x[i]*pᵢ
            p += pᵢxᵢ
        end
        return p/sum(x) - p_bubble
    end

    if T0 === nothing
        Tmin, Tmax = extrema(x -> 1/last(x), dpdt)
        if antoine_f0(Tmin)*antoine_f0(Tmax) < 0.0
            prob = Roots.ZeroProblem(antoine_f0, (Tmin, Tmax))
            return Roots.solve(prob)
        else
            T0 = 0.5*(Tmin+Tmax) #in supercritical cases this could happen
            prob = Roots.ZeroProblem(antoine_f0, T0)
            return Roots.solve(prob)
        end
    else
        prob = Roots.ZeroProblem(antoine_f0, T0)
        return Roots.solve(prob)
    end
end

function x0_bubble_temperature(model::EoSModel, p, x)
    T0, V0_l, V0_v, y = __x0_bubble_temperature(model, p, x)
    v0 = similar(x)
    v0 .= y
    return vcat(T0, log10(V0_l), log10(V0_v), v0)
end

function bubble_temperature_init(model, p, x, vol0, T0, y0, volatiles = FillArrays.Fill(true, length(model)), verbose = false)
    if !isnothing(y0)
        if !isnothing(T0)
            update_temperature!(model, T0)
            if !isnothing(vol0)
                verbose && @info "bubble_temperature: temperature,volumes and compositions already provided."
                vl, vv = vol0
            else
                verbose && @info "bubble_temperature: calculating volumes from provided temperatures and compositions."
                vl = volume(model, p, T0, x, phase = :l)
                vv = volume(model, p, T0, y0, phase = :v)
            end
        else
            T0, vl0, vv0, _ = __x0_bubble_temperature(model, p, x, T0, volatiles; verbose = verbose)
            if !isnothing(vol0)
                verbose && @info "bubble_temperature: calculating temperatures from provided vapour composition."
                vl, vv = vol0
            else
                verbose && @info "bubble_temperature: calculating temperatures and volumes from provided vapour composition."
                vl = min(volume(model, p, T0, x, phase = :l), vl0)
                vv = max(volume(model, p, T0, y0, phase = :v), vv0)
            end
        end
    else
        T00, vl0, vv0, y0 = __x0_bubble_temperature(model, p, x, T0, volatiles; verbose = verbose)
        if !isnothing(T0)
            update_temperature!(model, T0)
            verbose && @info "bubble_temperature: calculating volumes and compositions from provided temperature"
            vl = min(vl0, volume(model, p, T0, x, phase = :l))
            vv = max(vv0, volume(model, p, T0, y0, phase = :v))
        else
            verbose && @info "bubble_temperature: temperatures, volumes and compositions calculated from Clapeyron.__x0_bubble_temperature"
            vl = vl0
            vv = vv0
            T0 = T00
        end
    end
    verbose && @info "bubble_temperature initial points:
T0: $T0
vl: $vl
vv: $vv
y0: $y0"
    return T0, vl, vv, y0
end

"""
    bubble_temperature(model::EoSModel, p, x,method::ThermodynamicMethod = ChemPotBubbleTemperature())

Calculates the bubble temperature and properties at a given pressure `p`.
Returns a tuple, containing:

  - Bubble Temperature `[K]`
  - Liquid volume at Bubble Point `[m³]`
  - Vapour volume at Bubble Point `[m³]`
  - Vapour composition at Bubble Point

By default, uses equality of chemical potentials, via [`ChemPotBubbleTemperature`](@ref)
"""
function bubble_temperature(model::EoSModel, p, x; kwargs...)
    if keys(kwargs) == (:v0,)
        nt_kwargs = NamedTuple(kwargs)
        v0 = nt_kwargs.v0
        T0 = v0[1]
        vl = exp10(v0[2])
        vv = exp10(v0[3])
        vol0 = (vl, vv)
        y0 = v0[4:end]
        _kwargs = (; T0, vol0, y0)
        method = init_preferred_method(bubble_temperature, model, _kwargs)
    else
        method = init_preferred_method(bubble_temperature, model, kwargs)
    end
    return bubble_temperature(model, p, x, method)
end

function bubble_temperature(model::EoSModel, p, x, T0::Number)
    kwargs = (; T0 = ustrip(T0, temperature))
    method = init_preferred_method(bubble_temperature, model, kwargs)
    return bubble_temperature(model, p, x, method)
end

bubble_temperature(model::EoSModel, p, x::Number, method::ThermodynamicMethod) = bubble_temperature(model, p, [x], method)

function bubble_temperature(model::EoSModel, _p, _x::AbstractVector, method::ThermodynamicMethod)
    output = nothing
    UNIT_TYPE = unit_system(_p, _x, output, output)
    p = ustrip(_p, pressure)
    x = uzstrip(model, _x)
    moles_positivity(x)
    x = x/sum(x)
    p = float(p)
    verbose = get_verbosity(method)
    _model_r, idx_r = index_reduction(model, x)
    if length(_model_r) == 1 && !is_pseudo_pure(model)
        (T_sat, v_l, v_v) = saturation_temperature(_model_r, p)
        return with_output_unit(T_sat, (UNIT_TYPE, output), temperature), with_output_unit(v_l, (UNIT_TYPE, output), volume), with_output_unit(v_v, (UNIT_TYPE, output), volume), Vector{eltype(x)}(x)
    end
    x_r = x[idx_r]
    model_r = __tpflash_cache_model(_model_r, p, NaN, x, :vle)

    method_r = index_reduction(method, idx_r)
    λmodel, λp, λx = primalval(model_r), primalval(p), primalval(x_r)
    λresult = bubble_temperature_impl(λmodel, λp, λx, primalval(method_r))
    tup = (model_r, p, x_r)
    if any(has_dual, tup)
        λtup = (λmodel, λp, λx)
        result = bubble_temperature_ad(λresult, tup, λtup)
    else
        result = λresult
    end

    (T_sat, v_l, v_v, y_r) = result
    y = index_expansion(y_r, idx_r)
    converged = bubbledew_check(model, p, T_sat, v_v, v_l, y, x; verbose)
    verbose && !converged && @info "bubble_temperature: convergence checks failed."

    if converged
        verbose && @info "bubble_temperature results:
T  = $(primalval(T_sat))
vl = $(primalval(v_l))
vv = $(primalval(v_v))
y  = $(primalval(y))"
        return with_output_unit(T_sat, (UNIT_TYPE, output), temperature), with_output_unit(v_l, (UNIT_TYPE, output), volume), with_output_unit(v_v, (UNIT_TYPE, output), volume), y
    else
        nan = zero(v_l)/zero(v_l)
        y = y*nan
        return with_output_unit(nan, (UNIT_TYPE, output), temperature), with_output_unit(nan, (UNIT_TYPE, output), volume), with_output_unit(nan, (UNIT_TYPE, output), volume), y
    end
end

include("bubble_point/bubble_activity.jl")
include("bubble_point/bubble_chempot.jl")
include("bubble_point/bubble_fugacity.jl")
include("bubble_point/bubble_donnan.jl")

#default initializers

function init_preferred_method(method::typeof(bubble_pressure), model::EoSModel, kwargs)
    return ChemPotBubblePressure(; kwargs...)
end

function init_preferred_method(method::typeof(bubble_temperature), model::EoSModel, kwargs)
    return ChemPotBubbleTemperature(; kwargs...)
end

@public BubblePointMethod
