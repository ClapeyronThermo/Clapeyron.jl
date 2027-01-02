#=
Chemical and phase equilibrium at constant p and T, for a fixed number of phases.

The variables are the logarithms of the amounts of each species in each phase, y = ln(n), so the amounts are always positive and trace species are well scaled.
The equations are:
- reaction equilibrium in the first phase: νᵀln(a) = ln(K)
- conservation: Nᵀ∑n = Nᵀn0, where the columns of N span the null space of νᵀ
- equality of fugacities between the first phase and each other phase (electrochemical potentials, if there are ions)
- electroneutrality of each phase, except the first one (given by the conservation equations)
=#

mutable struct ReactivePhase{C}
    y::Vector{Float64}
    n::Vector{Float64}
    lnf::Vector{Float64} #ln(ϕx)
    lnϕ::Vector{Float64}
    ∂lnϕ::Matrix{Float64}
    v::Float64
    phase::Symbol
    cache::C
end

function ReactivePhase(model,p,T,n,phase = :unknown,v = NaN)
    nc = length(n)
    cache = ∂lnϕ_cache(model,p,T,n,Val{false}())
    return ReactivePhase(log.(n),collect(Float64,n),zeros(nc),zeros(nc),zeros(nc,nc),Float64(v),phase,cache)
end

struct ReactiveProblem{M}
    model::M
    p::Float64
    T::Float64
    ν::Matrix{Float64} #only species that can be formed, only reactions that can proceed
    N::Matrix{Float64}
    c::Vector{Float64}
    lnK::Vector{Float64}
    r::Vector{Float64}
    Z::Vector{Float64} #empty if there are no ions
    active::Vector{Int}
    n0::Vector{Float64}
end

#species that can be present at equilibrium, and reactions that can proceed from the feed.
function reactive_active_set(ν,n0)
    present = n0 .> 0
    enabled = falses(size(ν,2))
    changed = true
    while changed
        changed = false
        for k in axes(ν,2)
            enabled[k] && continue
            νk = @view ν[:,k]
            if all(i -> present[i] || νk[i] >= 0,eachindex(νk)) || all(i -> present[i] || νk[i] <= 0,eachindex(νk))
                enabled[k] = changed = true
                present .|= .!iszero.(νk)
            end
        end
    end
    return findall(present),findall(enabled)
end

#=
null space of νᵀ, by row reduction. The species in the smallest amounts are the first pivots.
In that way, the balances between trace species do not include the solvent, and they are not lost to rounding.
=#
function conservation_matrix(ν,n0)
    ns,nr = size(ν)
    A = collect(ν')
    order = sortperm(n0)
    pivots = Int[]
    for k in 1:nr
        for j in order
            j in pivots && continue
            m = k - 1 + argmax(abs.(@view A[k:nr,j]))
            abs(A[m,j]) < 1e-10 && continue
            A[[k,m],:] = A[[m,k],:]
            A[k,:] ./= A[k,j]
            for l in 1:nr
                l != k && (A[l,:] .-= A[l,j] .* A[k,:])
            end
            push!(pivots,j)
            break
        end
    end
    free = setdiff(1:ns,pivots)
    N = zeros(ns,ns - nr)
    for (l,f) in enumerate(free)
        N[f,l] = 1
        for (k,j) in enumerate(pivots)
            N[j,l] = -A[k,f]
        end
    end
    return N
end

function ReactiveProblem(model::ReactiveEoSModel,p,T,n0)
    check_arraysize(model,n0)
    all(x -> isfinite(x) && x >= 0,n0) && sum(n0) > 0 || throw(ArgumentError("the amounts of the feed have to be non-negative, got $n0"))
    ν = stoichiometric_coefficient(model)
    phasemodel = reactive_phase_model(model,p,T)
    active,enabled = reactive_active_set(ν,n0)
    νa = ν[active,enabled]
    n0a = n0[active]
    N = conservation_matrix(νa,n0a)
    r = reactive_reference(model,phasemodel,p,T)[active]
    Z = is_electrolyte(model.eosmodel) ? Float64.(component_charges(model.eosmodel)[active]) : Float64[]
    all(iszero,Z) && empty!(Z)
    return ReactiveProblem(phasemodel,Float64(p),Float64(T),νa,N,N'*n0a,reaction_lnK(model,T)[enabled],r,Z,active,collect(Float64,n0))
end

function update_phase!(prob::ReactiveProblem,ph::ReactivePhase,frozen = false)
    active = prob.active
    ∑n = 0.0
    for i in active
        ph.n[i] = exp(ph.y[i])
        ∑n += ph.n[i]
    end
    if !frozen
        for i in eachindex(ph.n)
            i in active || (ph.n[i] = 1e-30*∑n)
        end
        vol0 = isfinite(ph.v) && ph.v > 0 ? ph.v*∑n : nothing
        lnϕ,∂lnϕ,_,v = ∂lnϕ∂n∂P(prob.model,prob.p,prob.T,ph.n,ph.cache;phase = ph.phase,vol0 = vol0)
        if !isfinite(v) && vol0 !== nothing
            #the composition can change a lot in one step, and then the previous volume is a bad initial point.
            is_dense = ph.v < 0.5*Rgas(prob.model)*prob.T/prob.p
            phase = ph.phase === :unknown && is_dense ? :liquid : ph.phase
            lnϕ,∂lnϕ,_,v = ∂lnϕ∂n∂P(prob.model,prob.p,prob.T,ph.n,ph.cache;phase = phase)
        end
        ph.lnϕ .= lnϕ
        ph.∂lnϕ .= ∂lnϕ
        ph.v = v/∑n
    end
    for i in active
        ph.lnf[i] = ph.lnϕ[i] + ph.y[i] - log(∑n)
    end
    return ph
end

function reactive_residual!(F,J,prob::ReactiveProblem,phases,ψ,frozen)
    active,ν,N,Z = prob.active,prob.ν,prob.N,prob.Z
    ns,nr = size(ν)
    np = length(phases)
    ions = !isempty(Z)
    F .= 0
    J .= 0
    col(k) = (k-1)*ns
    ∂lnf(ph,i,j,∑n) = (i == j) - ph.n[active[j]]/∑n + (frozen ? 0.0 : ph.∂lnϕ[active[i],active[j]]*ph.n[active[j]])
    ph1 = phases[1]
    ∑n1 = sum(ph1.n[i] for i in active)

    for k in 1:nr
        F[k] = -prob.lnK[k]
        for i in 1:ns
            iszero(ν[i,k]) && continue
            F[k] += ν[i,k]*(ph1.lnf[active[i]] - prob.r[i])
            for j in 1:ns
                J[k,j] += ν[i,k]*∂lnf(ph1,i,j,∑n1)
            end
        end
    end

    for l in 1:(ns - nr)
        row = nr + l
        scale = abs(prob.c[l])
        F[row] = -prob.c[l]
        for (k,ph) in enumerate(phases), i in 1:ns
            Nn = N[i,l]*ph.n[active[i]]
            F[row] += Nn
            J[row,col(k) + i] = Nn
            scale += abs(Nn)
        end
        F[row] /= scale
        J[row,:] ./= scale
    end

    row = ns
    for k in 2:np
        ph = phases[k]
        ∑n = sum(ph.n[i] for i in active)
        for i in 1:ns
            row += 1
            F[row] = ph.lnf[active[i]] - ph1.lnf[active[i]]
            for j in 1:ns
                J[row,col(k) + j] += ∂lnf(ph,i,j,∑n)
                J[row,j] -= ∂lnf(ph1,i,j,∑n1)
            end
            if ions
                F[row] += Z[i]*ψ[k-1]
                J[row,np*ns + k - 1] = Z[i]
            end
        end
        if ions
            #in logarithmic form, because the amounts of ions in a vapour can be wrong by many orders of magnitude.
            row += 1
            cations = sum(max(Z[i],0.0)*ph.n[active[i]] for i in 1:ns)
            anions = sum(max(-Z[i],0.0)*ph.n[active[i]] for i in 1:ns)
            F[row] = log(cations) - log(anions)
            for i in 1:ns
                J[row,col(k) + i] = Z[i]*ph.n[active[i]]/(Z[i] > 0 ? cations : anions)
            end
        end
    end
    return F,J
end

#limits the step in the same way as CEA (NASA RP-1311): the major species change slowly, and trace species cannot become major ones in one step.
function reactive_step_length(prob,phases,Δ)
    λ = 1.0
    ns = length(prob.active)
    for (k,ph) in enumerate(phases)
        ln∑n = log(sum(ph.n[i] for i in prob.active))
        for (j,i) in enumerate(prob.active)
            Δi = Δ[(k-1)*ns + j]
            lnx = ph.y[i] - ln∑n
            if lnx > -18.42
                λ = min(λ,1.5/abs(Δi))
            elseif Δi > 0 && lnx + Δi > -9.21
                λ = min(λ,(-9.21 - lnx)/Δi)
            end
        end
    end
    return λ
end

"""
    reactive_newton!(prob,phases;frozen = false,maxiter = 100)

Solves the reaction and phase equilibrium in place. If `frozen` is true, the fugacity coefficients are not updated.
Returns `:converged`, `:failed` or, if one phase disappears, its index.
"""
function reactive_newton!(prob::ReactiveProblem,phases;frozen = false,maxiter = 100,tol = 1e-9)
    ns = length(prob.active)
    np = length(phases)
    nψ = isempty(prob.Z) ? 0 : np - 1
    nx = np*ns + nψ
    F,J,ψ = zeros(nx),zeros(nx,nx),zeros(nψ)
    for ph in phases
        update_phase!(prob,ph,frozen)
    end
    if nψ > 0
        #initial value of the potential from the ions, weighted by their charge.
        ph1 = phases[1]
        for k in 2:np
            ψ[k-1] = -sum(prob.Z[j]*(phases[k].lnf[i] - ph1.lnf[i]) for (j,i) in enumerate(prob.active))/sum(abs2,prob.Z)
        end
    end
    for _ in 1:maxiter
        reactive_residual!(F,J,prob,phases,ψ,frozen)
        (all(isfinite,F) && all(isfinite,J)) || return :failed
        norm(F,Inf) < tol && return :converged
        lu_J = lu(J;check = false)
        issuccess(lu_J) || return :failed
        Δ = -(lu_J\F)
        all(isfinite,Δ) || return :failed
        λ = reactive_step_length(prob,phases,Δ)
        for (k,ph) in enumerate(phases)
            for (j,i) in enumerate(prob.active)
                ph.y[i] += λ*Δ[(k-1)*ns + j]
            end
            update_phase!(prob,ph,frozen)
        end
        for k in 1:nψ
            ψ[k] += λ*Δ[np*ns + k]
        end
        if np > 1
            ∑n = [sum(ph.n[i] for i in prob.active) for ph in phases]
            β,k = findmin(∑n)
            β < 1e-9*sum(∑n) && return k
        end
    end
    return :failed
end

function reactive_total(prob::ReactiveProblem,phases)
    n = zeros(length(prob.n0))
    for ph in phases, i in prob.active
        n[i] += ph.n[i]
    end
    return n
end

#species that cannot be formed are evaluated with a placeholder amount, see update_phase!
reactive_phase_amounts(prob::ReactiveProblem,ph) = reactive_total(prob,(ph,))

@noinline function reactive_convergence_error(p,T)
    throw(ErrorException("reactive equilibrium did not converge at p = $p Pa, T = $T K. Try a different initial guess, `z0`."))
end

function reactive_single_phase(prob::ReactiveProblem,phase = :unknown,n = prob.n0,v = NaN)
    ∑n = sum(prob.n0)
    ph = ReactivePhase(prob.model,prob.p,prob.T,max.(n,1e-10*∑n),phase,v)
    phases = [ph]
    isempty(prob.lnK) && (ph.y .= log.(max.(n,1e-300)); update_phase!(prob,ph); return ph)
    y0 = copy(ph.y)
    for ss_iters in (2,10,50)
        #successive substitution: equilibrium of an ideal solution with constant fugacity coefficients
        ph.y .= y0
        ok = true
        for _ in 1:ss_iters
            update_phase!(prob,ph)
            ok = all(isfinite,ph.lnf[prob.active]) && reactive_newton!(prob,phases;frozen = true,maxiter = 300) === :converged
            ok || break
        end
        ok && reactive_newton!(prob,phases) === :converged && return ph
        ph.v = v
    end
    reactive_convergence_error(prob.p,prob.T)
end
