"""
    TPFlashMethod <: ThermodynamicMethod

Abstract type for `tp_flash` routines.
"""
abstract type TPFlashMethod <: FlashMethod end

"""
    tp_flash(model, p, T, n, method::TPFlashMethod = DETPFlash())

Routine to solve non-reactive multicomponent flash problem.
The default method tries to find all phases. See [`MultiPhaseTPFlash`](@ref)

## Inputs:
 - T, Temperature `[K]`
 - p, Pressure `[Pa]`
 - n, vector of number of moles of each species `[mol]`

## Outputs - Tuple containing:
 - xᵢⱼ, Array of mole fractions of species j in phase i
 - nᵢⱼ, Array of mole numbers of species j in phase i, `[mol]`
 - G, Gibbs energy of Equilibrium Mixture `[J]`
"""
function tp_flash(model::EoSModel, p, T, n = SA[1.0]; kwargs...)
    method = init_preferred_method(tp_flash,model,kwargs)
    return tp_flash(model, p, T, n, method)
end

function tp_flash(model::EoSModel, p, T, n, method::FlashMethod)
    result = tp_flash2(model, p, T, n,method)
    return tp_flash2_to_tpflash(model,p,T,n,result)
end

#default
include("../tp_flash/DifferentialEvolutiontp_flash.jl")
include("../tp_flash/michelsen_base.jl")
include("../tp_flash/gibbs_newton.jl")
include("../tp_flash/Michelsentp_flash.jl")
include("../tp_flash/RachfordRicetp_flash.jl")
include("../tp_flash/MCFlashJL.jl")
include("../tp_flash/multiphase_split.jl")
include("../tp_flash/multiphase.jl")
include("../tp_flash/MichelsenMultiphase_tp_flash.jl")
include("../tp_flash/multiphase_solids.jl")
include("../tp_flash/electrolyte_flash.jl")

function init_preferred_method(method::typeof(tp_flash),model::EoSModel,kwargs) 
    if length(kwargs) == 0
        return MichelsenTPFlash()
    elseif any(x->haskey(kwargs,x),(:v0,:noncondensables,:nonvolatiles,:x0,:y0,:K0,:equilibrium,:verbose))
        return MichelsenTPFlash(;kwargs...)
    elseif any(x->haskey(kwargs,x),(:numphases,:max_steps,:population_size,:time_limit,:verbose,:logspace))
        return DETPFlash(;kwargs...)
    elseif any(x->haskey(kwargs,x),(:n0,:full_tpd,:max_phases,:phase_iters))
        return MultiPhaseTPFlash(;kwargs...)
    else
        MultiPhaseTPFlash(;kwargs...)
    end
end

"""
    result = tp_flash2(model, p, s, n, method::FlashMethod = GeneralizedXYFlash())
    result = tp_flash2(model, p, s, n; kwargs...)

Routine to solve non-reactive two-phase multicomponent flash problem. With P-T specifications.
The default method tries to find all phases. See [`MultiPhaseTPFlash`](@ref)

## Inputs:
 - `p`, pressure `[Pa]`
 - `T`, temperature `[K]`
 - `n`, vector of number of moles of each species `[mol]`

## Outputs:
 - `result`, a [`FlashResult`](@ref) struct containing molar fractions, vapour fractions, molar volumes and the equilibrium temperature and pressure.
"""
function tp_flash2(model::EoSModel, p, T, n; kwargs...)
    method = init_preferred_method(tp_flash,model,kwargs)
    return tp_flash2(model,p,T,n,method)
end

function tp_flash2(model::EoSModel, _p, _T, _n, method::FlashMethod)
    p,n = ustrip(_p,pressure),uzstrip(model,_n)
    T = ustrip(_T,temperature)
    check_arraysize(model,n)

    if n isa SingleComp || length(model) == 1
        #a method with a restricted scope or state check answers before the short-circuit (`nothing`: no override)
        override = tp_flash_check_scope(model,p,T,n,method)
        override === nothing || return override
        return FlashResult(model,p,T,SVector(n[1]))
    end
    
    if supports_reduction(method)
        model_r,idx_r = index_reduction(model,n)
        n_r = n[idx_r]
        method_r = index_reduction(method,idx_r)
    else
        model_r,idx_r = model,trues(length(model))
        method_r,n_r = method,n
    end
    
    if length(model_r) == 1 || numphases(method) == 1
        result_1 = tp_flash_pure(model_r,p,T,n_r,method)
        return index_expansion(result_1,idx_r)
    end

    ∑n = sum(n_r)
    z_r = n_r ./ ∑n
    if has_a_res(model)
        λmodel,λp,λT,λz = primalval(model_r),primalval(p),primalval(T),primalval(z_r)
        λresult = tp_flash_impl(λmodel,λp,λT,λz,method_r)
        tup = (model_r,p,T,z_r)
        λtup = (λmodel,λp,λT,λz)
        result = xy_flash_ad(λresult,tup,λtup,pressure,temperature)
    else
        result = tp_flash_impl(model_r,p,T,z_r,method_r)
    end
    
    if !issorted(result.volumes)
        #this is in case we catch a bad result.
        result = FlashResult(result)
    end

    ∑β = sum(result.fractions)
    result.fractions ./= ∑β
    result.fractions .*= ∑n
    return index_expansion(result,idx_r)
end

tp_flash_pure(model,p,T,z,method) = FlashResult(model,p,T,z)

#hook of tp_flash2 for the single-component short-circuit: a method with a restricted scope throws an ArgumentError for
#a model outside it, and can return its result for an invalid state (MichelsenMultiPhaseTPFlash); `nothing` for the
#other methods (the short-circuit result)
tp_flash_check_scope(model,p,T,n,method) = nothing

function tp_flash2_to_tpflash(model,p,T,z,result)
    comps, β, volumes, data = result
    nc = length(z)
    np = length(comps)
    g = data.g
    x = similar(comps[1],(np,nc))
    n = similar(x)
    for i in 1:np
        xi = comps[i]
        βi = β[i]
        for j in 1:nc
            x[i,j] = xi[j]
            n[i,j] = xi[j]*βi
        end
    end
    return x,n,g
end

function tp_flash_impl(model,p,T,z,method::GeneralizedXYFlash)
    check_generalized_xy_flash(model)
    flash0 = pt_flash_x0(model,p,T,z,method)
    isone(numphases(flash0)) && return flash0
    spec = FlashSpecifications(pressure,p,temperature,T)
    return xy_flash(model,spec,z,flash0,method)
end

function tp_flash_impl(model,p,T,z,method::RRXYFlash)
    modelx = __tpflash_cache_model(model,p,T,z,:vle)
    flash0 = pt_flash_x0(modelx,p,T,z,method)
    isone(numphases(flash0)) && return flash0
    spec = FlashSpecifications(pressure,p,temperature,T)
    return xy_flash(modelx,spec,z,flash0,method)
end

export tp_flash
@public tp_flash2
@public TPFlashMethod
@public tp_flash_impl