#=
Reactive flash with an unknown number of phases, for electrolytes.

Starting from a single phase in chemical equilibrium:
1. search for a phase with a negative tangent plane distance. Each trial phase is electrically neutral.
2. add that phase, with some iterations of successive substitution to obtain the initial amounts.
3. solve the reaction and phase equilibrium of all phases, removing those that disappear.
The calculation ends when there are no unstable trial phases.
=#

#potential ψ so that ∑Zᵢexp(lnWᵢ - Zᵢψ) = 0
function neutral_potential(lnW,Z,active)
    all(iszero,Z) && return 0.0
    ψ = 0.0
    side(s) = maximum(lnW[i] - Zi*ψ for (Zi,i) in zip(Z,active) if s*Zi > 0)
    for _ in 1:100
        c,a = side(1),side(-1)
        S₊ = S₋ = D₊ = D₋ = 0.0
        for (Zi,i) in zip(Z,active)
            if Zi > 0
                w = Zi*exp(lnW[i] - Zi*ψ - c)
                S₊ += w
                D₊ += Zi*w
            elseif Zi < 0
                w = -Zi*exp(lnW[i] - Zi*ψ - a)
                S₋ += w
                D₋ -= Zi*w
            end
        end
        Δ = (c + log(S₊) - a - log(S₋))/(D₊/S₊ + D₋/S₋)
        ψ += Δ
        abs(Δ) < 1e-12*(1 + abs(ψ)) && break
    end
    return ψ
end

is_same_phase(x1,v1,x2,v2) = abs(log(v1/v2)) < 0.02 && maximum(abs(a - b) for (a,b) in zip(x1,x2)) < 1e-3

#=
stationary point of the tangent plane distance: lnWᵢ + lnϕᵢ(W) + Zᵢψ = lnfᵢ, with ∑ZᵢWᵢ = 0.
Some iterations of successive substitution, and then Newton: with ions, successive substitution can be very slow or oscillate.
returns ∑W (unstable if ∑W > 1), the composition and the volume. ∑W = 0 if there is no new phase.
=#
function reactive_trial_phase(prob::ReactiveProblem,phases,w0,phase;ss_iters = 15,maxiter = 100)
    active,Z = prob.active,prob.Z
    d = phases[1].lnf
    none = (0.0,w0,NaN)
    trial = ReactivePhase(prob.model,prob.p,prob.T,w0,phase)
    is_present() = any(ph -> is_same_phase(trial.n ./ sum(trial.n),trial.v,ph.n ./ sum(ph.n),ph.v),phases)
    lnW = fill(-Inf,length(w0))
    for _ in 1:ss_iters
        update_phase!(prob,trial)
        (isfinite(trial.v) && trial.v > 0 && all(isfinite,trial.lnϕ)) || return none
        for i in active
            lnW[i] = d[i] - trial.lnϕ[i]
        end
        ψ = neutral_potential(lnW,Z,active)
        for (Zi,i) in zip(Z,active)
            lnW[i] -= Zi*ψ
        end
        for i in active
            trial.y[i] = max(lnW[i],-690.0)
        end
        #do not follow the trial to a phase that is already present
        is_present() && return none
    end

    ns,nψ = length(active),isempty(Z) ? 0 : 1
    F,J = zeros(ns + nψ),zeros(ns + nψ,ns + nψ)
    ψ = 0.0
    for _ in 1:maxiter
        update_phase!(prob,trial)
        (isfinite(trial.v) && trial.v > 0 && all(isfinite,trial.lnϕ) && all(isfinite,trial.∂lnϕ)) || return none
        for (k,i) in enumerate(active)
            F[k] = trial.y[i] + trial.lnϕ[i] - d[i] + (nψ == 0 ? 0.0 : Z[k]*ψ)
            for (l,j) in enumerate(active)
                J[k,l] = (k == l) + trial.∂lnϕ[i,j]*trial.n[j]
            end
        end
        if nψ == 1
            cations = sum(max(Zi,0.0)*trial.n[i] for (Zi,i) in zip(Z,active))
            anions = sum(max(-Zi,0.0)*trial.n[i] for (Zi,i) in zip(Z,active))
            F[end] = log(cations) - log(anions)
            for (k,i) in enumerate(active)
                J[k,end] = Z[k]
                J[end,k] = Z[k]*trial.n[i]/(Z[k] > 0 ? cations : anions)
            end
        end
        if norm(F,Inf) < 1e-9
            is_present() && return none
            ∑W = sum(trial.n[i] for i in active)
            return (∑W,trial.n ./ sum(trial.n),trial.v)
        end
        lu_J = lu(J;check = false)
        issuccess(lu_J) || return none
        Δ = -(lu_J\F)
        all(isfinite,Δ) || return none
        λ = min(1.0,reactive_step_length(prob,(trial,),Δ))
        for (k,i) in enumerate(active)
            trial.y[i] += λ*Δ[k]
        end
        nψ == 1 && (ψ += λ*Δ[end])
    end
    return none
end

#the most unstable trial phase, or nothing if all phases are stable.
function reactive_unstable_phase(prob::ReactiveProblem,phases)
    active = prob.active
    isneutral = isempty(prob.Z) ? trues(length(active)) : iszero.(prob.Z)
    neutral = active[isneutral]
    nc = length(prob.n0)
    x1 = phases[1].n ./ sum(phases[1].n)
    function initial(f)
        w = fill(1e-30,nc)
        w[active] .= 1e-10
        for i in neutral
            w[i] = max(f(i),1e-10)
        end
        return w ./ sum(w)
    end
    #vapour: ideal gas in equilibrium with the current phases. liquids: rich in each one of the neutral species.
    lnf = phases[1].lnf
    lnf_max = maximum(lnf[i] for i in neutral)
    trials = [(initial(i -> exp(lnf[i] - lnf_max)),:vapour)]
    for j in neutral
        push!(trials,(initial(i -> i == j ? 0.95 : 0.05*x1[i]),:liquid))
        push!(trials,(initial(i -> i == j ? 0.5 : 0.5*x1[i]),:liquid))
    end
    if !isempty(prob.Z)
        #liquid with a high concentration of the ions of the most concentrated phase. it is neutral, because that phase is neutral.
        ionic(ph) = sum(ph.n[i] for i in setdiff(active,neutral);init = 0.0)/sum(ph.n)
        ph = argmax(ionic,phases)
        x_ion = ionic(ph)
        if x_ion > 1e-4
            for w_ion in (min(2*x_ion,0.6),0.6)
                w = ph.n ./ sum(ph.n)
                for i in active
                    w[i] *= i in neutral ? (1 - w_ion)/(1 - x_ion) : w_ion/x_ion
                end
                push!(trials,(w,:liquid))
            end
        end
    end
    best = (1.0 + 1e-7,x1,NaN,:unknown)
    for (w0,phase) in trials
        ∑W,w,v = reactive_trial_phase(prob,phases,w0,phase)
        #the volume solver returns the gas if there is no liquid.
        is_gas = v > 0.5*Rgas(prob.model)*prob.T/prob.p
        ∑W > best[1] && (best = (∑W,w,v,is_gas ? :vapour : phase))
    end
    return isfinite(best[3]) ? best : nothing
end

#=
amounts of each phase for constant K-values: minimum of ∑β - ∑nᵢln(∑ₖβₖKᵢₖ), with β ≥ 0 (Michelsen, 1994).
the function is convex, a Newton method with an active set is enough.
=#
function multiphase_split!(β,n,K)
    np = length(β)
    Q(β) = sum(β) - sum(n[i]*log(sum(β[k]*K[i,k] for k in 1:np)) for i in eachindex(n))
    q = Q(β)
    for _ in 1:100
        E = K*β
        g = [1 - sum(n[i]*K[i,k]/E[i] for i in eachindex(n)) for k in 1:np]
        free = [k for k in 1:np if β[k] > 0 || g[k] < 0]
        maximum(abs(g[k]) for k in free;init = 0.0) < 1e-10 && break
        H = [sum(n[i]*K[i,k]*K[i,l]/E[i]^2 for i in eachindex(n)) for k in free, l in free]
        for k in axes(H,1)
            H[k,k] *= 1 + 1e-10
        end
        Δ = zeros(np)
        Δ[free] .= -(H\g[free])
        all(isfinite,Δ) || return false
        dot(g,Δ) < 0 || (Δ .= 0; Δ[free] .= -g[free] .* sum(n))
        λ,accepted = 1.0,false
        while λ > 1e-10
            βnew = max.(β .+ λ .* Δ,0.0)
            qnew = sum(βnew) > 0 ? Q(βnew) : Inf
            if qnew <= q
                accepted = qnew < q
                β .= βnew
                q = qnew
                break
            end
            λ /= 2
        end
        accepted || break
    end
    return true
end

#successive substitution at constant total amounts. returns the phases with a positive amount.
function reactive_split_ss!(prob::ReactiveProblem,phases,n,iters)
    active,Z = prob.active,prob.Z
    np = length(phases)
    na = n[active]
    lnW = zeros(length(n))
    K = ones(length(active),np)
    β = [sum(ph.n[i] for i in active) for ph in phases]
    for _ in 1:iters
        foreach(ph -> update_phase!(prob,ph),phases)
        all(ph -> all(isfinite,@view ph.lnf[active]),phases) || return nothing
        ph1 = phases[1]
        for k in 2:np
            ph = phases[k]
            for i in active
                lnW[i] = ph1.lnf[i] - ph.lnϕ[i]
            end
            ψ = neutral_potential(lnW,Z,active)
            for (l,i) in enumerate(active)
                Zψ = isempty(Z) ? 0.0 : Z[l]*ψ
                K[l,k] = exp(ph1.lnϕ[i] - ph.lnϕ[i] - Zψ)
            end
        end
        multiphase_split!(β,na,K) || return nothing
        E = K*β
        for k in 1:np
            iszero(β[k]) && continue
            for (l,i) in enumerate(active)
                phases[k].y[i] = log(max(na[l]*K[l,k]*β[k]/E[l],1e-300))
            end
        end
        if any(iszero,β)
            keep = findall(!iszero,β)
            1 in keep || return phases[keep]
            phases,β,K,np = phases[keep],β[keep],K[:,keep],length(keep)
        end
        np == 1 && break
    end
    return phases
end

copy_phase(prob,ph) = ReactivePhase(prob.model,prob.p,prob.T,copy(ph.n),ph.phase,ph.v)

#equilibrium after adding a trial phase.
function reactive_add_phase(prob::ReactiveProblem,phases,trial)
    _,w,v,phase = trial
    n = reactive_total(prob,phases)
    fallback = nothing
    #the successive substitution does not consider reactions. if the new phase needs species that are only formed in that phase,
    #it is better to start with a small amount of the phase and let the newton solver increase it (iters = 0).
    for (iters,β0) in ((5,0.1),(0,1e-4),(0,1e-2),(30,0.1),(200,0.1))
        new_phases = [copy_phase(prob,ph) for ph in phases]
        pushfirst!(new_phases,ReactivePhase(prob.model,prob.p,prob.T,w .* (β0*sum(n)),phase,v))
        sort!(new_phases,by = ph -> ph.v)
        if iters > 0
            new_phases = reactive_split_ss!(prob,new_phases,n,iters)
        end
        (new_phases === nothing || length(new_phases) == 1) && continue
        status = reactive_newton!(prob,new_phases)
        status === :converged && !has_repeated_phases(new_phases) && return new_phases
        if status isa Int && fallback === nothing
            fallback = deleteat!(new_phases,status)
        end
    end
    #near a critical point, the trial phase is very similar to one that is already present.
    #that phase is divided in two halves, with compositions displaced in opposite directions.
    new_phases = reactive_divide_phase(prob,phases,trial)
    new_phases === nothing || return new_phases
    #one of the phases disappears.
    while fallback !== nothing && length(fallback) > 1
        status = reactive_newton!(prob,fallback)
        status === :converged && return fallback
        status isa Int || break
        deleteat!(fallback,status)
    end
    fallback === nothing && return nothing
    length(fallback) == 1 || return nothing
    ph = only(fallback)
    return [reactive_single_phase(prob,ph.phase,n,ph.v)]
end

function reactive_divide_phase(prob::ReactiveProblem,phases,trial)
    _,w,v,phase = trial
    active = prob.active
    distance(ph) = maximum(abs(w[i] - ph.n[i]/sum(ph.n)) for i in active) + abs(log(v/ph.v))
    k = argmin([distance(ph) for ph in phases])
    ph = phases[k]
    x = ph.n ./ sum(ph.n)
    distance(ph) < 0.3 || return nothing
    δ = [log(w[i]/x[i]) for i in active]
    δmax = maximum(abs(δi) for (δi,i) in zip(δ,active) if x[i] > 1e-4;init = 0.0)
    iszero(δmax) && return nothing
    for scale in (0.05,0.1,0.2,0.4,0.8)
        new_phases = [copy_phase(prob,phj) for phj in phases]
        ph2 = copy_phase(prob,ph)
        for (δi,i) in zip(δ,active)
            Δ = clamp(scale*δi/δmax,-1.0,1.0)
            new_phases[k].y[i] = ph.y[i] + Δ - log(2)
            ph2.y[i] = ph.y[i] - Δ - log(2)
        end
        push!(new_phases,ph2)
        reactive_newton!(prob,new_phases) === :converged || continue
        has_repeated_phases(new_phases) && continue
        return sort!(new_phases,by = ph -> ph.v)
    end
    return nothing
end

function has_repeated_phases(phases)
    x = [ph.n ./ sum(ph.n) for ph in phases]
    return any(is_same_phase(x[i],phases[i].v,x[j],phases[j].v) for i in eachindex(x) for j in 1:(i-1))
end

function reactive_multiphase(prob::ReactiveProblem,phase,method::MultiPhaseTPFlash)
    phases = [reactive_single_phase(prob,phase)]
    for _ in 1:method.phase_iters
        length(phases) >= method.max_phases && return phases
        trial = reactive_unstable_phase(prob,phases)
        trial === nothing && return phases
        new_phases = reactive_add_phase(prob,phases,trial)
        new_phases === nothing && break
        phases = new_phases
    end
    throw(ErrorException("the reactive flash did not converge at p = $(prob.p) Pa, T = $(prob.T) K."))
end

function reactive_multiphase_result(prob::ReactiveProblem,eosmodel,phases)
    sort!(phases,by = ph -> ph.v)
    n = [reactive_phase_amounts(prob,ph) for ph in phases]
    β = sum.(n)
    #the last phase is a vapour if it was found as such, or if it is a stable phase close to an ideal gas.
    ph = last(phases)
    is_gas = ph.phase === :vapour || ph.v > 0.5*Rgas(eosmodel)*prob.T/prob.p
    vapour_phase_index = is_gas ? length(phases) : -1
    return FlashResult(eosmodel,prob.p,prob.T,n ./ β,β,[ph.v for ph in phases];sort = false,vapour_phase_index)
end
