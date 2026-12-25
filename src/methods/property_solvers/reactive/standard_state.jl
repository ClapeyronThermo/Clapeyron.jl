#=
the activities are calculated as ln(aᵢ) = ln(ϕᵢxᵢ) - rᵢ.
rᵢ does not depend on the composition, so it is only evaluated once for each (p,T).
=#

#model used to evaluate ln(ϕᵢ). activity models are wrapped, in the same way as in tp_flash.
function reactive_phase_model(model::ReactiveEoSModel,p,T)
    eosmodel = model.eosmodel
    return __tpflash_cache_model(eosmodel,p,T,fill(1/length(eosmodel),length(eosmodel)),:vle)
end

default_reactive_phase(model::ReactiveEoSModel,phasemodel) = :unknown
default_reactive_phase(model::ReactiveEoSModel,phasemodel::PTFlashWrapper) = :liquid

#pure ideal gas at 1 bar: aᵢ = ϕᵢxᵢp/p0
function reactive_reference(model::ReactiveModel,phasemodel,p,T)
    return fill(-log(p/1e5),length(model))
end

#the wrapper returns ln(ϕ) relative to the pure liquid: aᵢ = γᵢxᵢf(pure)/p0
function reactive_reference(model::ReactiveModel,phasemodel::PTFlashWrapper,p,T)
    r = zeros(length(model))
    tpd_delta_d_vapour!(r,phasemodel,p,T) # = -ln(f(pure)/p)
    r .-= log(p/1e5)
    return r
end

#water: pure liquid. solutes: infinite dilution, with the molality as the concentration scale
function reactive_reference(model::ReactiveAqModel,phasemodel,p,T)
    phasemodel isa PTFlashWrapper && throw(ArgumentError("ReactiveAqModel requires an equation of state, activity models are not supported."))
    iw = find_water_indx(model)
    n = fill(1e-30,length(model))
    n[iw] = 1.0
    r = collect(first(lnϕ(phasemodel,p,T,n;phase = :liquid)))
    for i in eachindex(r)
        #at infinite dilution, x = m*Mw
        i != iw && (r[i] += log(0.01801528))
    end
    all(isfinite,r) || throw(DomainError((p,T),"cannot calculate the aqueous reference state."))
    return r
end
