#for use in models that have activity coefficient defined.
function recombine_impl!(model::ActivityModel)
    recombine!(model.puremodel)
    return model
end

function lnγ_impl! end

has_lnγ_impl(model::T) where T = hasmethod(lnγ_impl!, Tuple{Any, T, Any, Any, Any})

function excess_gibbs_free_energy(model::ActivityModel, p, T, z)
    p̄, T̄, z̄ = ustrip(p, pressure), ustrip(T, temperature), uzstrip(model, z)
    RT = Rgas(model)*T̄
    if has_lnγ_impl(model)
        lnγx = lnγ(model, p̄, T̄, z̄)
        return RT*dot(z̄, lnγx)
    else
        γ = activity_coefficient(model, p̄, T̄, z̄)
        return RT*sum(z̄[i]*log(γ[i]) for i ∈ @comps)
    end
end

function volume_impl(model::ActivityModel, p, T, z, phase, threaded, vol0)
    if hasfield(typeof(model), :puremodel)
        return volume(model.puremodel.model, p, T, z, phase = phase, threaded = threaded, vol0 = vol0)
    else
        return volume(BasicIdeal(), p, T, z, phase = phase, threaded = threaded, vol0 = vol0)
    end
end

#for use in models that have Gibbs energy defined.
function activity_coefficient(model::ActivityModel, p, T, z)
    p̄, T̄, z̄ = ustrip(p, pressure), ustrip(T, temperature), uzstrip(model, z)
    lnγx = lnγ(model, p̄, T̄, z̄)
    if ismutable(lnγx)
        lnγx .= exp.(lnγx)
        return lnγx
    else
        return exp.(lnγx)
    end
end

__γ_unwrap(model) = model

@newmodelsingleton IdealLiquidSolution ActivityModel
excess_gibbs_free_energy(::IdealLiquidSolution, p, T, z) = zero(Base.promote_eltype(T, z))
function lnγ_impl!(res, ::IdealLiquidSolution, p, T, z)
    res .= 0
    return res
end

K0_lle_init(::IdealLiquidSolution, p, T, z, cache = nothing; reduced = true) = throw(error("IdealLiquidSolution() does not support LLE equilibria."))

function ng_E_reduced(model, p, T, z)
    nc = length(model)
    excess_gibbs_free_energy(model, p, T, @view(z[1:nc]))/(Rgas(model)*T)
end

function lnγ(model::ActivityModel, _p, _T, _z, cache::TT = nothing) where TT
    p, T, z = ustrip(_p, pressure), ustrip(_T, temperature), uzstrip(model, _z)
    # Pressure can carry a Dual even for pressure-independent activity models.
    X = gradient_type(model, promote_type(typeof(p), typeof(T)), z)
    nc = length(z)
    if has_lnγ_impl(model)
        if cache isa ∂lnϕCache
            _, _, lnγ, _, _, _, _, _ = cache
            lnγ_impl!(lnγ, model, p, T, z)
            return lnγ
        elseif cache isa AbstractVector
            lnγ_impl!(cache, model, p, T, z)
            return cache
        else
            out = similar(X, nc)
            lnγ_impl!(out, model, p, T, z)
            return out
        end
    else
        V = zero(primalval(T))
        fun = @deferred_Z(ng_E_reduced, ∂₁f)
        if cache isa ∂lnϕCache
            result, aux, lnγ, _, _, _, _, hconfig = cache
            aux .= 0
            aux[1:nc] = z
            gconfig = Solvers._GradientConfig(hconfig)
            _result = ForwardDiff.gradient!(result, fun, aux, gconfig, Val{false}())
            dresult = DiffResults.gradient(_result)
            lnγx = @view dresult[1:nc]
            lnγ .= lnγx
            return lnγ
        elseif cache isa AbstractVector
            ForwardDiff.gradient!(cache, fun, z)
            return cache
        else
            return Solvers.gradient(fun, z)
        end
    end
end

reference_chemical_potential_type(model::ActivityModel) = :zero

@inline saturation_model(model::ActivityModel) = saturation_model(__act_to_gammaphi(model, saturation_model))

function idealmodel(model::T) where T <: ActivityModel
    if hasfield(T, :puremodel)
        puremodel = model.puremodel.model
        return idealmodel(puremodel)
    else
        return BasicIdeal()
    end
end

#=
this is technically wrong on the strict sense of helmholtz residual energy,
but allows us to evaluate the excess terms of an activity model with ease.

The main problem is that activity models are defined in a P-T basis, while the Helmholtz energy framework used by Clapeyron requires a V-T basis.
we circunvent this by using the dispatches on PT_property.
Activity models are transformed into a GammaPhi wrapper that evaluates the pure and excess parts in a correct way.

function eos_impl(model::ActivityModel,V,T,z)
    return excess_gibbs_free_energy(model,V,T,z) + reference_state_eval(model,V,T,z)
end
=#

function mixing(model::ActivityModel, p, T, z, ::typeof(enthalpy))
    f(x) = excess_gibbs_free_energy(model, p, x, z)/x
    dfT = Solvers.derivative(f, T)
    return -dfT*T^2
end

function mixing(model::ActivityModel, p, T, z, ::typeof(gibbs_energy))
    x = z ./ sum(z)
    return excess_gibbs_free_energy(model, p, T, z)+dot(z, log.(x))*R̄*T
end

function mixing(model::ActivityModel, p, T, z, ::typeof(entropy))
    f(x) = excess_gibbs_free_energy(model, p, x, z)/x
    g, dg = Solvers.f∂f(f, T)
    return -dg*T-g
end

# excess properties for activity models, obtained from derivatives of the excess gibbs energy
function excess(model::ActivityModel, p, T, z, property::ℜ; phase = :unknown, threaded = true, vol0 = nothing, output = nothing) where {ℜ}
    return __excess_activity(model, p, T, z, property)
end

for f in (:entropy, :gibbs_energy, :helmholtz_energy)
    @eval function excess(model::ActivityModel, p, T, z, property::typeof($f); phase = :unknown, threaded = true, vol0 = nothing, output = nothing)
        return __excess_activity(model, p, T, z, property)
    end
end

__excess_activity(model, p, T, z, ::typeof(gibbs_energy)) = excess_gibbs_free_energy(model, p, T, z)

function __excess_activity(model, p, T, z, ::typeof(entropy))
    f(x) = excess_gibbs_free_energy(model, p, x, z)
    return -Solvers.derivative(f, T)
end

function __excess_activity(model, p, T, z, ::typeof(enthalpy))
    f(x) = excess_gibbs_free_energy(model, p, x, z)/x
    return -Solvers.derivative(f, T)*T*T
end

function __excess_activity(model, p, T, z, ::typeof(volume))
    f(x) = excess_gibbs_free_energy(model, x, T, z)
    return Solvers.derivative(f, p)
end

function __excess_activity(model, p, T, z, ::typeof(helmholtz_energy))
    gE = excess_gibbs_free_energy(model, p, T, z)
    return gE - p*__excess_activity(model, p, T, z, volume)
end

function __excess_activity(model, p, T, z, ::typeof(internal_energy))
    hE = __excess_activity(model, p, T, z, enthalpy)
    return hE - p*__excess_activity(model, p, T, z, volume)
end

function __excess_activity(model, p, T, z, ::typeof(isobaric_heat_capacity))
    f(x) = excess_gibbs_free_energy(model, p, x, z)
    _, _, d2f = Solvers.f∂f∂2f(f, T)
    return -T*d2f
end

function __excess_activity(model, p, T, z, property)
    throw(ArgumentError("excess $property is not available for activity models."))
end

function gibbs_solvation(model::ActivityModel, T)
    binary_component_check(gibbs_solvation, model)
    return gibbs_solvation(__act_to_gammaphi(model, gibbs_solvation), T)
end

function ∂lnγ∂n(model, p, T, z, cache = nothing)
    nc = length(z)
    RT = Rgas(model)*T
    fun_g(w) = excess_gibbs_free_energy(model, p, T, @view(w[1:nc]))/RT
    function fun_lnγ(out, w)
        Clapeyron.lnγ(model, p, T, @view(w[1:nc]), @view(out[1:nc]))
        return out
    end
    if cache === nothing
        if has_lnγ_impl(model)
            lnγ = zeros(Base.promote_eltype(model, p, T, z), nc)
            ∂lnγ∂ni = ForwardDiff.jacobian(fun_lnγ, lnγ, z)
            g_E = dot(z, lnγ)*RT
            return g_E, lnγ, ∂lnγ∂ni
        else
            hresult = DiffResults.HessianResult(z)
            result = ForwardDiff.hessian!(hresult, fun_g, z)
            g_E = DiffResults.value(result)*RT
            lnγ = DiffResults.gradient(result)
            ∂lnγ∂ni = DiffResults.hessian(result)
            return g_E, lnγ, ∂lnγ∂ni
        end
    else
        result, aux, lnγ, ∂lnγ∂ni, _, _, _, hconfig, jcache = cache
        aux .= 0
        aux[1:nc] .= z
        if has_lnγ_impl(model)
            jconfig = Solvers._JacobianConfig(hconfig)
            jresult = ForwardDiff.DiffResults.MutableDiffResult(result.derivs[1], (result.derivs[2],))
            _result = ForwardDiff.jacobian!(jresult, fun_lnγ, jcache, aux, jconfig, Val{false}())
            ∂lnγ = DiffResults.jacobian(_result)
            ∂lnγ∂ni .= @view ∂lnγ[1:nc, 1:nc]
            ∂g_E = DiffResults.value(_result)
            lnγ .= @view ∂g_E[1:nc]
            g_E = dot(z, lnγ)*RT
            return g_E, lnγ, ∂lnγ∂ni
        else
            _result = ForwardDiff.hessian!(result, fun_g, aux, hconfig, Val{false}())
            g_E = DiffResults.value(_result)*RT
            ∂g_E = DiffResults.gradient(_result)
            lnγ .= @view ∂g_E[1:nc]
            ∂lnγ = DiffResults.hessian(_result)
            ∂lnγ∂ni .= @view ∂lnγ[1:nc, 1:nc]
            return g_E, lnγ, ∂lnγ∂ni
        end
    end
end

@noinline ∂lnγ∂T_mismatch_error() = throw(DimensionMismatch(lazy"lnγ: derivative cache was built for a model with has_lnγ_impl(model) == false, but used on a model with has_lnγ_impl(model) == true; rebuild the cache with the correct model"))

function ∂lnγ∂n∂T(model, p, T, z, cache = nothing)
    nc = length(z)
    RT = Rgas(model)*T

    if cache isa ∂lnϕCache && nc == length(cache.aux)
        #cannot obtain this in one function call, so use two function calls instead
        ∂lnγ∂Ti = ∂lnγ∂T(model, p, T, z, cache)
        g_E, lnγ, ∂lnγ∂ni = ∂lnγ∂n(model, p, T, z, cache)
        return g_E, lnγ, ∂lnγ∂ni, ∂lnγ∂Ti
    end

    fun_g(w) = excess_gibbs_free_energy(model, p, w[nc + 1], @view(w[1:nc]))/(Rgas(model)*w[nc + 1])

    function fun_lnγ(out, w)
        Clapeyron.lnγ(model, p, w[nc + 1], @view(w[1:nc]), @view(out[1:nc]))
        return out
    end

    if cache === nothing
        if has_lnγ_impl(model)
            lnγ = zeros(Base.promote_eltype(model, p, T, z), nc)
            aux = similar(lnγ, nc+1)
            aux[1:nc] = z
            aux[nc + 1] = T
            ∂g_E = ForwardDiff.jacobian(fun_lnγ, lnγ, aux)
            ∂lnγ∂ni = ∂g_E[1:nc, 1:nc]
            ∂lnγ∂T_out = ∂g_E[1:nc, nc + 1]
            g_E = dot(z, lnγ)*RT
            return g_E, lnγ, ∂lnγ∂ni, ∂lnγ∂T_out
        else
            aux = vcat(z, T)
            hresult = DiffResults.HessianResult(aux)
            result = ForwardDiff.hessian!(hresult, fun_g, aux)

            g_E = DiffResults.value(result)*RT
            lnγ_and_T = DiffResults.gradient(result)
            lnγ = resize!(lnγ_and_T, nc)

            ∂lnγ∂ni∂T = DiffResults.hessian(result)
            ∂lnγ∂ni = ∂lnγ∂ni∂T[1:nc, 1:nc]
            ∂lnγ∂T_out = ∂lnγ∂ni∂T[1:nc, nc + 1]
            return g_E, lnγ, ∂lnγ∂ni, ∂lnγ∂T_out
        end
    else
        #result,aux,lnγ,∂lnγ∂ni,∂lnϕ∂P,scratch,∂lnϕ∂T,hconfig,jcache,dlnγdT_cache

        # NOTE: intentionally bind ∂lnγ∂T to the scratch slot (unused by GE models), not ∂lnϕ∂T,
        # since ∂lnϕ∂T aliases lnγ when the cache was built with Val(false).
        result, aux, lnγ, ∂lnγ∂ni, _, ∂lnγ∂T_out, _, hconfig, jcache = cache
        aux .= 0
        aux[1:nc] .= z
        aux[nc + 1] = T
        if has_lnγ_impl(model)
            jcache === aux && ∂lnγ∂T_mismatch_error()
            jconfig = Solvers._JacobianConfig(hconfig)
            jresult = ForwardDiff.DiffResults.MutableDiffResult(result.derivs[1], (result.derivs[2],))
            _result = ForwardDiff.jacobian!(jresult, fun_lnγ, jcache, aux, jconfig, Val{false}())
            ∂lnγ = DiffResults.jacobian(_result)
            ∂lnγ∂ni .= @view ∂lnγ[1:nc, 1:nc]
            ∂lnγ∂T_out .= @view ∂lnγ[1:nc, nc + 1]
            ∂g_E = DiffResults.value(_result)
            lnγ .= @view ∂g_E[1:nc]
            g_E = dot(z, lnγ)*RT
            return g_E, lnγ, ∂lnγ∂ni, ∂lnγ∂T_out
        else
            _result = ForwardDiff.hessian!(result, fun_g, aux, hconfig, Val{false}())
            g_E = DiffResults.value(_result)*RT
            ∂g_E = DiffResults.gradient(_result)
            lnγ .= @view ∂g_E[1:nc]
            ∂lnγ = DiffResults.hessian(_result)
            ∂lnγ∂ni .= @view ∂lnγ[1:nc, 1:nc]
            ∂lnγ∂T_out .= @view ∂lnγ[1:nc, nc + 1]
            return g_E, lnγ, ∂lnγ∂ni, ∂lnγ∂T_out
        end
    end
end

function dG_EdT(model::ActivityModel, p, T, z)
    f(_T) = excess_gibbs_free_energy(model, p, _T, z)/(Rgas(model)*_T)
    return Solvers.derivative(f, T)
end

function ∂lnγ∂T(model, p, T, z, cache = nothing)
    nc = length(z)
    dgEdt(w) = dG_EdT(model, p, T, @view(w[1:nc]))
    _ft_lnγ_impl!(_lnγ, _T) = lnγ_impl!(_lnγ, model, p, _T, z)
    if cache === nothing
        if has_lnγ_impl(model)
            ∂lnγ∂T = zeros(Base.promote_eltype(model, p, T, z), nc)
            lnγ = similar(∂lnγ∂T)
            ForwardDiff.derivative!(∂lnγ∂T, _ft_lnγ_impl!, lnγ, T)
            return ∂lnγ∂T
        else
            ∂lnγ∂T = ForwardDiff.gradient(dgEdt, z)
            return ∂lnγ∂T
        end
    else
        # scratch is unused by GE models and never aliases lnγ
        ∂lnγ∂T = cache.scratch
        lnγ = cache.lnϕ
        dlnγdT_cache = cache.dlnγdT_cache
        aux = cache.aux

        if has_lnγ_impl(model)
            isempty(dlnγdT_cache) && ∂lnγ∂T_mismatch_error()
            Dconfig = Solvers._DerivativeConfig(dlnγdT_cache)
            ForwardDiff.derivative!(∂lnγ∂T, _ft_lnγ_impl!, lnγ, T, Dconfig, Val{false}())
            return ∂lnγ∂T
        else
            aux .= 0
            aux[1:nc] = z
            gconfig = Solvers._GradientConfig(cache.hconfig)
            _result = ForwardDiff.gradient!(cache.result, dgEdt, aux, gconfig, Val{false}())
            dresult = DiffResults.gradient(_result)
            ∂lnγ∂T .= @view dresult[1:nc]
            return ∂lnγ∂T
        end
    end
end

__act_to_gammaphi(model::ActivityModel) = __act_to_gammaphi(model, nothing, true)
GammaPhi(model::ActivityModel) = __act_to_gammaphi(model)

#convert ActivityModel into a RestrictedEquilibriaModel
function __act_to_gammaphi(model::ActivityModel, method, ignore = false)
    components = component_list(model)
    if hasfield(typeof(model), :puremodel) && !ignore && is_idealmodel(model.puremodel.model)
        ActivitySaturationError(model, method)
    end

    if hasfield(typeof(model), :puremodel)
        pure = model.puremodel
        if pure.model isa CompositeModel
            pure = EoSVectorParam(pure.model.fluid, components)
        end
    else
        if ignore
            pure = EoSVectorParam(BasicIdeal(), components)
        else
            ActivitySaturationError(model, method)
        end
    end
    γϕmodel = GammaPhi(components, model, pure)
    return γϕmodel
end

for f in (:bubble_pressure, :bubble_temperature, :dew_pressure, :dew_temperature)
    @eval begin
        function $f(model::ActivityModel, T, x::AbstractVector, method::ThermodynamicMethod)
            compmodel = __act_to_gammaphi(model, method)
            return $f(compmodel, T, x, method)
        end
    end
end

function init_preferred_method(method::typeof(bubble_pressure), model::ActivityModel, kwargs)
    return ActivityBubblePressure(; kwargs...)
end

function init_preferred_method(method::typeof(bubble_temperature), model::ActivityModel, kwargs)
    return FugBubbleTemperature(; kwargs...)
end

function init_preferred_method(method::typeof(dew_pressure), model::ActivityModel, kwargs)
    return ActivityDewPressure(; kwargs...)
end

function init_preferred_method(method::typeof(dew_temperature), model::ActivityModel, kwargs)
    return FugDewTemperature(; kwargs...)
end

function init_preferred_method(method::typeof(tp_flash), model::ActivityModel, kwargs)
    return MichelsenTPFlash(; kwargs...)
end

function gas_model(model::T) where T <: ActivityModel
    return gas_model(__act_to_gammaphi(model, tp_flash, true))
end

function PTFlashWrapper(model::ActivityModel, p, T, z, equilibrium)
    ignore = is_lle(equilibrium)
    compmodel = __act_to_gammaphi(model, tp_flash, ignore)
    return PTFlashWrapper(compmodel, p, T, z, equilibrium)
end

function __tpflash_cache_model(model::ActivityModel, p, T, z, equilibrium)
    PTFlashWrapper(model, p, T, z, equilibrium)
end

function fluid_model(model::T) where T <: ActivityModel
    return fluid_model(__act_to_gammaphi(model, tp_flash, false))
end

#LLE point. It does not require an input concentration, because it assumes that activities are pressure-independent.
"""
    LLE(model::ActivityModel, T; v0=nothing)

Calculates the Liquid-Liquid equilibrium compositions at a given temperature `T` in `[K]`.

Returns a tuple, containing:

  - Liquid composition `x₁`
  - Liquid composition `x₂`

`v0` is a vector containing `vcat(x1[1:nc-1],x2[1:nc-1])`.
"""
function LLE(model::ActivityModel, T; v0 = nothing)
    nc = length(model)
    vv0 = zeros(Base.promote_eltype(model, T), 2*nc-2)
    if v0 === nothing
        if nc == 2
            vv0 .= [0.25, 0.75]
        else
            throw(error("unable to provide an initial point for LLE pressure"))
        end
    else
        if 2*length(model) == length(v0)
            vv0[1:(nc - 1)] .= v0[1:(nc - 1)]
            vv0[nc:end] .= v0[(nc + 1):(2 * nc - 1)]
        else
            vv0 .= v0
        end
    end

    f!(F, z) = Obj_LLE(model, F, T, @view(z[1:(nc - 1)]), @view(z[nc:end]))
    r = Solvers.nlsolve(f!, vv0, LineSearch(Newton(), Backtracking()))
    sol = Solvers.x_sol(r)
    x = FractionVector(sol[1:(nc - 1)]) |> collect
    xx = FractionVector(sol[nc:end]) |> collect
    return x, xx
end

function Obj_LLE(model::ActivityModel, F, T, x, xx)
    x = Fractions.FractionVector(x)
    xx = Fractions.FractionVector(xx)
    γₐ = activity_coefficient(model, 1e-3, T, x)
    γᵦ = activity_coefficient(model, 1e-3, T, xx)
    F .= γᵦ .* xx .- γₐ .* x
    return F
end

function PT_property(model::ActivityModel, p, T, z, phase, threaded, vol0, f::F, vol::V) where {F, V}
    γϕ = __act_to_gammaphi(model)
    PT_property(γϕ, p, T, z, phase, threaded, vol0, f, vol)
end

function set_reference_state!(model::ActivityModel, reference_state::ReferenceState; verbose = verbose)
    γϕ = __act_to_gammaphi(model)
    set_reference_state!(γϕ, reference_state; verbose)
end

reference_state(model::ActivityModel) = reference_state(model.puremodel)

# Thermodynamic factor
function γ_thermodynamic_factor(model::ActivityModel, p, T, z)
    N = length(model)
    x = z ./ sum(z)
    xN1 = @view x[1:(N - 1)]

    _, _, J = ∂lnγ∂n(model, p, T, x)
    ∂lnγᵢ∂xⱼ = J[1:(N - 1), 1:(N - 1)] .- J[1:(N - 1), N]

    Γ = LinearAlgebra.I(N-1) .+ xN1 .* ∂lnγᵢ∂xⱼ
    return Γ
end

#edge pressure/edge temperature

function _edge_pressure(model::ActivityModel, T, z, v0, crit_retry::Bool)
    wrapper = PTFlashWrapper(model, NaN, T, z, :vle)
    return _edge_pressure(wrapper, T, z, v0, crit_retry)
end

function _edge_temperature(model::ActivityModel, p, z, v0)
    wrapper = PTFlashWrapper(model, p, NaN, z, :vle)
    return _edge_temperature(wrapper, p, z, v0)
end

for xy in [:ph, :ps, :ts, :vt]
    xyz = Symbol(xy, :_flash)
    @eval begin
        function init_preferred_method(method::typeof($xyz), model::ActivityModel, kwargs)
            return RRXYFlash(; kwargs...)
        end
    end
end

for xy in [:qt, :qp]
    xyz = Symbol(xy, :_flash)
    @eval begin
        function init_preferred_method(method::typeof($xyz), model::ActivityModel, kwargs)
            return RRQXFlash(; kwargs...)
        end
    end
end

function gE_rt_UNIQUAC(z, r, q, coord = 5)
    invn = 1/sum(z)
    Φm = dot(r, z)*invn
    θm = dot(q, z)*invn
    G_comb = zero(Base.promote_eltype(z, r, q, coord))
    for i ∈ eachindex(z)
        zi = z[i]
        Φi = r[i]/Φm
        θi = q[i]/θm
        G_comb += zi*log(Φi) + coord*q[i]*zi*log(θi/Φi)
    end
    return G_comb
end

function gE_rt_dormund(z, qp, r, q, coord = 5)
    invn = 1/sum(z)
    Φm = dot(r, z)*invn
    θm = dot(q, z)*invn
    Φpm = dot(qp, z)*invn
    G_comb = zero(Base.promote_eltype(z, qp, r, q, coord))
    @inbounds for i in eachindex(z)
        qi, zi = q[i], z[i]
        Φi = r[i]/Φm    #technically xi[i]r[i]/Φm, but it gets cancelled out (log(θi/Φi))
        θi = qi/θm      #technically xi[i]q[i]/θm, but it gets cancelled out (log(θi/Φi))
        Φpi = qp[i]/Φpm #technically xi[i]q_p[i]/θpm, but it gets cancelled out (log(Φpi/xi))
        G_comb += zi*log(Φpi) + coord*qi*zi*log(θi/Φi)
    end
    return G_comb
end

function gE_rt_SG(z, r, q, coord = 5)
    invn = 1/sum(z)
    Φm = dot(r, z)*invn
    θm = dot(q, z)*invn
    G_comb = zero(Base.promote_eltype(z, r, q, coord))
    @inbounds for i in eachindex(z)
        qi, zi = q[i], z[i]
        Φi = r[i]/Φm    #technically xi[i]r[i]/Φm, but it gets cancelled out (log(θi/Φi))
        θi = qi/θm      #technically xi[i]q[i]/θm, but it gets cancelled out (log(θi/Φi))
        G_comb += coord*qi*zi*log(θi/Φi)
    end
    return G_comb
end

#Flory-Huggins (FH)
function gE_rt_FH(z, qp)
    Φpm = dot(qp, z)/sum(z)
    return @sum(z[i]*log(qp[i]/Φpm))
end

export LLE
@public excess_gibbs_free_energy, lnγ_impl!
