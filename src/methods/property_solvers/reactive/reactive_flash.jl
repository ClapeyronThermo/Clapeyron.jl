#=
Reactive flash, for a phase split method that does not consider reactions. Two steps are repeated until the phases do not change:
1. a (non-reactive) flash of the current amounts, to find which phases are stable.
2. a Newton solver for the reaction and phase equilibrium of those phases, at the same time.

At constant p and T, the Gibbs energy after a flash is a convex function of the amounts. So, if the phases are stable and the reactions are in equilibrium, the result is the global minimum.
=#

function init_preferred_method(method::typeof(tp_flash),model::ReactiveEoSModel,kwargs)
    eosmodel = model.eosmodel
    if length(kwargs) == 0
        (is_electrolyte(eosmodel) || has_a_res(eosmodel)) && return MultiPhaseTPFlash()
    end
    return init_preferred_method(tp_flash,eosmodel,kwargs)
end

#phase label used to evaluate the fugacity coefficients. Equations of state use the volume of the phase instead.
reactive_flash_phase(phasemodel,result,i) = :unknown

function reactive_flash_phase(phasemodel::PTFlashWrapper,result,i)
    iv = result.data.vapour_idx
    if iv > 0
        return i == iv ? :vapour : :liquid
    end
    #the liquid of an activity model is stored without volume or with the volume of the fluid model.
    v_ideal = Rgas(phasemodel)*result.data.T/result.data.p
    return result.volumes[i] > 0.5*v_ideal ? :vapour : :liquid
end

#active phases of a flash and their indices, sorted by volume: the reactions are evaluated in the first one.
function reactive_flash_phases(prob::ReactiveProblem,result)
    idx = sort!(collect(each_active_phase_index(result)),by = i -> result.volumes[i])
    phases = [ReactivePhase(prob.model,prob.p,prob.T,max.(result.compositions[i] .* result.fractions[i],1e-300),
                            reactive_flash_phase(prob.model,result,i),result.volumes[i]) for i in idx]
    isempty(phases) && return phases,idx
    foreach(ph -> update_phase!(prob,ph),phases)
    #trace species missing in a phase are initialized with equal fugacities.
    ph1 = argmax(ph -> minimum(@view ph.n[prob.active]),phases)
    for ph in phases, i in prob.active
        if ph.n[i] <= 1e-290 && ph !== ph1
            ph.y[i] = ph1.lnf[i] - ph.lnϕ[i] + log(sum(ph.n))
        end
    end
    return phases,idx
end

#the flash has a tolerance over the K-values, that is not enough for trace species. use the amounts of the reactive solver.
function reactive_flash_result(prob,result,phases,idx)
    x,β = map(copy,result.compositions),copy(result.fractions)
    for (ph,i) in zip(phases,idx)
        n = reactive_phase_amounts(prob,ph)
        β[i] = sum(n)
        x[i] .= n ./ β[i]
    end
    return FlashResult(x,β,result.volumes,result.data)
end

reactive_inner_flash(model,p,T,n,method) = tp_flash2(model,p,T,n,method)

#=
The default K-values of the electrolyte flash are not defined for ions.
Without an initial guess, we start from a liquid in equilibrium with an ideal gas: K = ϕ(liquid)
The solver for the Donnan potential is not reliable if the vapour has almost no ions, so the ions are kept in the liquid here.
The reactive solver calculates their amounts in the vapour afterwards.
=#
function reactive_inner_flash(model::ElectrolyteModel,p,T,n,method::MichelsenTPFlash)
    has_guess = !(method.K0 === nothing && method.x0 === nothing && method.y0 === nothing)
    (has_guess || is_lle(method)) && return tp_flash2(model,p,T,n,method)
    lnϕl,_ = lnϕ(model,p,T,max.(n,1e-30*sum(n));phase = :liquid)
    K = exp.(lnϕl)
    #there is no vapour that can be formed from this liquid.
    dot(K,n) <= sum(n) && return FlashResult(model,p,T,n;phase = :liquid)
    ions = component_list(model)[component_charges(model) .!= 0]
    nonvolatiles = method.nonvolatiles === nothing ? ions : union(ions,method.nonvolatiles)
    guess = MichelsenTPFlash(;equilibrium = :vle,K0 = K,
                            K_tol = method.K_tol,ss_iters = method.ss_iters,nacc = method.nacc,
                            second_order = method.second_order,noncondensables = method.noncondensables,
                            nonvolatiles = nonvolatiles,verbose = method.verbose)
    return tp_flash2(model,p,T,n,guess)
end

function tp_flash2(model::ReactiveEoSModel,_p,_T,_n0,method::FlashMethod)
    p,T,n0 = ustrip(_p,pressure),ustrip(_T,temperature),uzstrip(model,_n0)
    prob = ReactiveProblem(model,p,T,n0)
    eosmodel = model.eosmodel
    if !isempty(prob.Z) && abs(dot(prob.Z,n0[prob.active])) > 1e-8*sum(n0)
        throw(ArgumentError("the feed of a reactive flash has to be electrically neutral."))
    end
    phase = default_reactive_phase(model,prob.model)
    if is_electrolyte(eosmodel) && method isa MultiPhaseTPFlash
        return reactive_multiphase_result(prob,eosmodel,reactive_multiphase(prob,phase,method))
    end
    n = reactive_total(prob,(reactive_single_phase(prob,phase),))
    for _ in 1:30
        result = reactive_inner_flash(eosmodel,p,T,n,method)
        phases,idx = reactive_flash_phases(prob,result)
        isempty(phases) && throw(ErrorException("the flash used to find the stable phases failed at p = $p Pa, T = $T K. Try another flash method or provide initial K-values."))
        np = length(phases)
        n_new,phases = reactive_flash_step(prob,phases,n)
        converged = length(phases) == np && isapprox(n_new,n,rtol = 1e-8)
        n = n_new
        converged && return reactive_flash_result(prob,result,phases,idx)
    end
    reactive_convergence_error(p,T)
end

#equilibrium for the phases given by the flash. If a phase disappears, solves the system without that phase.
function reactive_flash_step(prob::ReactiveProblem,phases,n)
    while length(phases) > 1
        status = reactive_newton!(prob,phases)
        status === :converged && return reactive_total(prob,phases),phases
        status === :failed && return reactive_flash_ss(prob,n,phases),empty(phases)
        deleteat!(phases,status)
    end
    ph = only(phases)
    phases = [reactive_single_phase(prob,ph.phase,n,ph.v)]
    return reactive_total(prob,phases),phases
end

#successive substitution over the total amounts, with the fugacities of the flash. used if the newton solver fails.
function reactive_flash_ss(prob::ReactiveProblem,n,phases)
    foreach(ph -> update_phase!(prob,ph),phases)
    ph1 = first(phases)
    total = ReactivePhase(prob.model,prob.p,prob.T,max.(n,1e-300))
    ∑n = sum(n)
    for i in prob.active
        total.lnϕ[i] = ph1.lnf[i] - log(max(n[i],1e-300)/∑n)
    end
    reactive_newton!(prob,[total];frozen = true,maxiter = 300) === :converged || reactive_convergence_error(prob.p,prob.T)
    return 0.5 .* n .+ 0.5 .* reactive_total(prob,(total,))
end
