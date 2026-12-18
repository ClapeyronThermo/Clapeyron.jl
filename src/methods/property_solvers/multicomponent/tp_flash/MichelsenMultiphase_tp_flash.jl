"""
    MichelsenMultiPhaseTPFlash(;kwargs...)

Method to solve the non-reactive multiphase, multicomponent flash at fixed temperature and pressure for
equation-of-state models, after Michelsen: a two-phase flash, then a stability test of the converged state, which
decides whether the state is the equilibrium or a phase is missing.

In this version the method solves at most two phases:
1. Two-phase start: [`MichelsenTPFlash`](@ref) with the same `K_tol`, `ss_iters`, `nacc`, `second_order` and `verbose`
   (its stability-based procedure, with its verification and restarts), in the components with zᵢ > 0. A single-phase
   result is returned as it is, and so is a failed (NaN-filled) one (with `strict = true`, an error is thrown instead).
2. Stability test of the converged two-phase state (`Clapeyron.multiphase_split_tpd`): [`Clapeyron.tpd`](@ref) from
   the liquid with the larger phase fraction (else the larger phase), with dᵢ = ln fᵢ of that phase at its volume, in
   every component present in it, and the other phase as a trivial solution of the test. Stable (no trial phase with
   tm < -1e-8): `MichelsenTPFlash`'s result is returned as it is. Unstable: the two-phase state goes through the output
   gate (see Failed results) and is returned as an unstable result (see Unstable results).

## Keyword Arguments:
- `K_tol = sqrt(eps(Float64))`: tolerance on the change of the K-values that stops the successive substitution, as for
  `MichelsenTPFlash`. A `K_tol` above its default also loosens the output gate to max |Δln f| ≤ `K_tol`.
- `ss_iters = nothing`: number of successive substitution iterations before the second-order stage (`nothing`: 15).
- `nacc = 5`: accelerate successive substitution every `nacc` iterations (dominant eigenvalue method). Set to 0 for no
  acceleration, otherwise at least 4.
- `second_order = nothing`: `true` (the default for `nothing`) for Newton's method with a modified Cholesky
  factorization of the Gibbs energy hessian, `false` for BFGS.
- `max_phases = nothing`: the largest number of phases, at least 2. By default, and at most, the number of components
  with zᵢ > 0 (the Gibbs phase rule at fixed temperature and pressure); a larger value is reduced to it.
- `strict = false`: if `true`, an error is thrown instead of returning a NaN-filled result (see Failed results), and
  for an unstable result (see Unstable results).
- `verbose = false`: if `true`, prints information about the calculation, failures and unstable results.

There are no initial points, no `equilibrium` keyword (the phases are found by the stability test, as with
`equilibrium = :unknown`) and no `noncondensables` or `nonvolatiles`.

## Scope
Equation-of-state models: models with a residual Helmholtz energy (`Clapeyron.has_a_res`), except
`ESElectrolyteModel`s. Other models (activity models, `CompositeModel`s, electrolyte models) throw an `ArgumentError`;
use [`MultiPhaseTPFlash`](@ref) for them.

## Result values
A single phase and a stable two-phase result are `MichelsenTPFlash`'s result, with two entries (a single phase has an
incipient phase with a phase fraction of zero; see "Result values" of `MichelsenTPFlash`). Any other result has one
entry per phase with a phase fraction above zero; its volumes are solved at the returned compositions, its Gibbs
energy is that of the returned state, and `vapour_idx` is the phase identified as vapour at its own volume (the one
with the largest volume if several are), -1 if none is.

**Consistency with `MichelsenTPFlash`.** Where the stability test of step 2 finds the two-phase result stable, and for
a single phase, the result is `MichelsenTPFlash`'s: bit-identical phase fractions, compositions and volumes.

### Failed results
A result that is not `MichelsenTPFlash`'s is checked before it is returned (output gate): all phase fractions and
compositions are finite and the phase fractions are not negative; the material balance closes; the phase volumes,
solved again at the returned compositions on the root identified at the phase's volume, are finite; every component of
the feed is present in every phase; and max |ln fᵢ(k) - ln fᵢ(1)| ≤ 1e-8 over the phases k ≥ 2 and the components
present in phases 1 and k, at those volumes (`K_tol` instead of 1e-8 when it is set above its default). A result that
fails is NaN-filled: NaN phase fractions, compositions, volumes and Gibbs energy, with the phase count of the failed
result. So is a failed two-phase start (step 1). With `strict = true`, an error is thrown instead.

### Unstable results
A result that passes the output gate, but whose stability test still finds a trial phase with tm < -1e-8, is returned
and not NaN-filled: its instability is a missing phase, not a failed solve. This happens at `max_phases` phases, and
in this version for every unstable two-phase result. With `verbose = true` a message gives the tm and the reason; with
`strict = true` an error is thrown instead.
"""
struct MichelsenMultiPhaseTPFlash <: TPFlashMethod
    K_tol::Float64
    ss_iters::Union{Int,Nothing} #nothing: 15 (michelsen_itss)
    nacc::Int
    second_order::Union{Bool,Nothing} #nothing: true (michelsen_second_order)
    max_phases::Union{Int,Nothing} #nothing: nc of the reduced model (michelsen_multiphase_max_phases)
    strict::Bool
    verbose::Bool
end

function MichelsenMultiPhaseTPFlash(;K_tol = MICHELSEN_K_TOL,
                                    ss_iters = nothing,
                                    nacc = 5,
                                    second_order = nothing,
                                    max_phases = nothing,
                                    strict = false,
                                    verbose = false)
    (nacc in (1,2,3) || nacc < 0) && throw(ArgumentError("incorrect specification for nacc: $nacc (0 for no acceleration, or at least 4)"))
    ss_iters !== nothing && ss_iters < 0 && throw(ArgumentError("incorrect specification for ss_iters: $ss_iters (at least 0, or nothing)"))
    max_phases !== nothing && max_phases < 2 && throw(ArgumentError("incorrect specification for max_phases: $max_phases (at least 2, or nothing)"))
    return MichelsenMultiPhaseTPFlash(K_tol,ss_iters,nacc,second_order,max_phases,strict,verbose)
end

is_vle(::MichelsenMultiPhaseTPFlash) = false
is_lle(::MichelsenMultiPhaseTPFlash) = false
is_unknown(::MichelsenMultiPhaseTPFlash) = true

index_reduction(m::MichelsenMultiPhaseTPFlash,idx::AbstractVector) = m

#run-time defaults of an equation-of-state model, as for MichelsenTPFlash
michelsen_itss(m::MichelsenMultiPhaseTPFlash,model) = something(m.ss_iters,michelsen_default_itss(model))
michelsen_second_order(m::MichelsenMultiPhaseTPFlash,model) = something(m.second_order,true)

#scope of the method: equation-of-state models, except ESElectrolyteModels (an ArgumentError otherwise)
function michelsen_multiphase_check_scope(model)
    if !(michelsen_eos(model) && !(model isa ESElectrolyteModel))
        throw(ArgumentError("MichelsenMultiPhaseTPFlash supports equation-of-state models only; use MultiPhaseTPFlash for $(typeof(model))"))
    end
    return nothing
end

#a single component (also a feed reduced to one): MichelsenTPFlash's two-entry result
function tp_flash_pure(model,p,T,z,method::MichelsenMultiPhaseTPFlash)
    michelsen_multiphase_check_scope(model)
    return tp_flash_pure_michelsen(model,p,T,z)
end

export MichelsenMultiPhaseTPFlash

function tp_flash_impl(model::EoSModel,p,T,z,method::MichelsenMultiPhaseTPFlash)
    michelsen_multiphase_check_scope(model)
    return michelsen_multiphase(model,p,T,z,method)
end

#the two-phase method of the start (step 1): strict and check_stability off, its other defaults kept
michelsen_multiphase_two_phase(method::MichelsenMultiPhaseTPFlash) = MichelsenTPFlash(;K_tol = method.K_tol,ss_iters = method.ss_iters,
                                                                                    nacc = method.nacc,second_order = method.second_order,
                                                                                    verbose = method.verbose)

#largest number of phases: max_phases, at most nc (the number of components of the reduced model)
michelsen_multiphase_max_phases(method::MichelsenMultiPhaseTPFlash,nc) = min(something(method.max_phases,nc),nc)

"""
    michelsen_multiphase_state(model, T, r::FlashResult) -> (comps, β, vols, phases)

The F-phase state of the flash result `r`, as a `NamedTuple` of vectors: the phases with a phase fraction above zero,
their compositions, fractions and volumes (copies: nothing aliases `r`), and their volume roots, identified at their own
volumes (`michelsen_root_phase`; where that fails, `:vapour` for the vapour phase of `r` and `:liquid` otherwise).
"""
function michelsen_multiphase_state(model,T,r::FlashResult)
    act = [k for k in eachindex(r.fractions) if r.fractions[k] > 0]
    TT = float(promote_type(eltype(r.fractions),eltype(r.volumes),mapreduce(eltype,promote_type,r.compositions)))
    comps = [Vector{TT}(r.compositions[k]) for k in act]
    β = TT[r.fractions[k] for k in act]
    vols = TT[r.volumes[k] for k in act]
    ivap = r.data.vapour_idx
    phases = [multiphase_label(model,T,comps[j],vols[j],act[j] == ivap ? :vapour : :liquid) for j in eachindex(act)]
    return (comps = comps,β = β,vols = vols,phases = phases)
end

"""
    michelsen_multiphase_result(model, p, T, z, state, method::MichelsenMultiPhaseTPFlash; unstable = nothing)::FlashResult

The result of `MichelsenMultiPhaseTPFlash` from the F-phase `state` (`comps`, `β`, `vols`, `phases`, see
`michelsen_multiphase_state`; `β` on the scale Σβ = 1), with the output gate and the failure contract (see "Failed
results" in the method's docstring). The compositions are normalised to mole fractions on a copy, with the phase
fractions scaled so that the amounts in each phase are unchanged (`multiphase_normalize!`), and checked with
`multiphase_convergence` at `michelsen_lnf_tol(method)`. A passing state is returned with the volumes solved at its
compositions, its Gibbs energy (`modified_gibbs`, per phase at the returned volumes) and the vapour index of
`multiphase_vapour_index`. A failing one is NaN-filled (`multiphase_nan_result`), or an error is thrown with
`method.strict`. `unstable = (tm, reason)` marks a passing state whose stability test found a trial phase with this
tm: with `method.verbose` a message, with `method.strict` an error.
"""
function michelsen_multiphase_result(model,p,T,z,state,method::MichelsenMultiPhaseTPFlash;unstable = nothing)
    F = length(state.β)
    TT = float(promote_type(eltype(state.β),eltype(state.vols),mapreduce(eltype,promote_type,state.comps)))
    comps = [Vector{TT}(c) for c in state.comps]
    β = Vector{TT}(state.β)
    vols,phases = Vector{TT}(state.vols),state.phases
    multiphase_normalize!(comps,β)
    failure,_,vols_new = multiphase_convergence(model,p,T,z,comps,β,vols,phases;lnf_tol = michelsen_lnf_tol(method))
    if failure !== nothing
        method.strict && error("MichelsenMultiPhaseTPFlash did not converge: $failure")
        method.verbose && @info "MichelsenMultiPhaseTPFlash did not converge: $failure. Returning a NaN-filled result."
        ivap = something(findfirst(is_vapour,phases),-1)
        return multiphase_nan_result(FlashResult(comps,β,vols,FlashData(p,T,zero(TT),ivap)))
    end
    if unstable !== nothing
        tm,reason = unstable
        msg = "MichelsenMultiPhaseTPFlash: $F-phase result is unstable (tm = $tm): $reason"
        method.strict && error(msg)
        method.verbose && @info msg
    end
    ivap = multiphase_vapour_index(model,T,comps,vols_new)
    gated = FlashResult(comps,β,vols_new,FlashData(p,T,zero(eltype(vols_new)),ivap))
    g,_ = modified_gibbs(model,gated)
    return FlashResult(comps,β,vols_new,FlashData(p,T,g,ivap))
end

"""
    michelsen_multiphase_add_phase!(state, model, p, T, st; ε = 1e-3) -> state

Adds the trial phase `st` of the stability test of the F-phase `state` (`multiphase_split_tpd`: its composition `st.w`,
molar volume `st.v` and volume root `st.phase`) to `state` as phase F+1 (appended to `comps`, `β`, `vols` and
`phases`, `st.w` copied and normalised), with a small phase fraction: β ← ((1 − ε)β₁, …, (1 − ε)β_F, ε), for `β` on the
scale Σβ = 1 (`michelsen_multiphase_state`). The Gibbs energy decreases when a small amount of a phase with a negative
tangent plane distance is introduced [2, p. 292], and the stationary point of the stability test is the initial
estimate of the new phase for the F+1-phase split [1, p. 28] (`michelsen_multiphase_solve!`). A positive ε lets the
multiphase Rachford-Rice start the new phase active.

## References
1. Michelsen, M.L. (1982b). The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilibria, 9, 21-40. [doi:10.1016/0378-3812(82)85002-4](https://doi.org/10.1016/0378-3812(82)85002-4). P. 28, "Direct substitution for multiphase systems".
2. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4. Chapter 11, p. 292.
"""
function michelsen_multiphase_add_phase!(state,model,p,T,st;ε = 1e-3)
    TT = eltype(state.β)
    w = Vector{TT}(st.w)
    w ./= sum(w)
    state.β .*= (1 - ε)
    push!(state.β,ε)
    push!(state.comps,w)
    push!(state.vols,st.v)
    push!(state.phases,st.phase)
    return state
end

#collapse bound of the F-phase Newton in michelsen_multiphase_solve! (multiphase_newton!, collapse_tol): a phase whose
#amount falls below it leaves the solve with β = 0
const MICHELSEN_MULTIPHASE_COLLAPSE_TOL = 1e-30

"""
    michelsen_multiphase_solve!(state, model, p, T, z, method::MichelsenMultiPhaseTPFlash)::Bool

Solves the F-phase split of `state` (`comps`, `β`, `vols`, `phases`; see `michelsen_multiphase_state`) in place, at
fixed temperature and pressure, for the feed `z` (every zᵢ > 0; normalised here, and `β` to Σβ = 1). The start is the
state after `michelsen_multiphase_add_phase!`: the phases of a converged split and the stationary point of its stability
test, with a small phase fraction. Steps:
1. Successive substitution (SS) [1, p. 28], [2, pp. 283-285], at most `ss_iters` iterations (15 by default): the
   fugacity coefficients ln φₖ of every phase at its composition (`modified_lnϕ`, from the phase's last volume on its
   root `phases[k]`), then the phase fractions of all F phases from Michelsen's multiphase Rachford-Rice (the minimum
   of the Q-function with βₖ ≥ 0, `multiphase_rachford_rice!`, from the current `β`), then the compositions
   yᵢₖ = zᵢ/(Eᵢ φᵢₖ) (`multiphase_rr_compositions!`). A phase whose fraction the Rachford-Rice sets to zero is
   inactive (β = 0, its composition the incipient one) and can return in a later iteration. SS has converged when the
   1-norm of the change of ln φᵢₖ over the phases with βₖ > 0 is below `K_tol`. The first Rachford-Rice runs with
   `maxiter = 1000` (from a stationary point the K-values can be as large as e³⁰⁰, which needs more than the
   default 100 Newton steps), the later ones from the previous fractions with 100. If a Rachford-Rice does not
   converge, SS stops at the last iterate. With `ss_iters = 0`, one iteration is done all the same: as for
   `MichelsenTPFlash`, the first composition step from the stationary point is part of the initial point (the start
   itself is no split: its phases do not satisfy the material balance).
2. Acceleration every `nacc` iterations (none with `nacc = 0`) by the dominant eigenvalue method [3] (`dem!`) on the
   stacked ln φ of all phases, as in `MichelsenTPFlash`. The extrapolated point is kept only if its Rachford-Rice
   converges with finite, non-negative fractions and the reduced Gibbs energy Σₖ βₖ Σᵢ xᵢₖ(ln xᵢₖ + ln φᵢₖ) at its
   compositions is lower than at the current ones: the check for a decrease of the Gibbs energy after each
   extrapolation is mandatory in the multiphase case [2, p. 289].
3. If SS stopped with a state that is not valid (non-finite values, a negative fraction, or a material balance that
   does not close: a Rachford-Rice failure in the first iteration), the solve has failed. If SS converged and the
   phases with β > 0 pass the output gate (`multiphase_convergence` at `michelsen_lnf_tol(method)`), the solve is
   done. If SS converged and the gate fails on anything but the fugacities (`lnf_only`), the solve has failed.
4. Otherwise, Gibbs energy minimisation by Newton's method [1, pp. 29-30], [2, pp. 289-290] (`multiphase_newton!`,
   modified Cholesky with `second_order = true`, BFGS with a budget of 300 steps with `second_order = false`), on the
   phases with β > 0, after components absent from a phase (xᵢₖ = 0) are given the equal-fugacity value
   (`multiphase_fill_absent!`). Phases are removed during the minimisation: a phase that coincides with another one or
   whose combination with another one lowers the Gibbs energy is combined with it (`merge = true`) [1, p. 30], and a
   phase whose amount falls below 1e-30·Σz leaves (`collapse_tol`; if the other phases are not converged then, the
   Newton runs again on them). With `second_order = false`, a component far below 1e-15 in a phase can keep the BFGS
   stage from converging (see `multiphase_newton!`); the solve then fails the gate.
5. The phases with β > 0 go through the output gate; their volumes are set to those solved by the gate.
6. If they fail it only on the fugacities, one more round from that state: SS (at least 15 iterations, also with a
   smaller `ss_iters`), then steps 3-5, as the extra round of `MichelsenTPFlash`. Liquid-liquid splits near a critical
   point converge slowly in SS, and the second-order stage can stop above the tolerance from an early start (BFGS on
   the three-phase split of the Stateva and Tsvetkov CH4/CO2/H2S mixture at 211.4 K: max|Δln f| 1.8e-6 after 15 SS
   iterations, converged after the extra round).

Returns `true` if the phases with β > 0 pass the output gate, `false` otherwise (`state` then holds the last iterate).
The state keeps all its phases: a phase that the Rachford-Rice made inactive, that the Newton combined with another one
(its composition and volume are then those before the Newton) or that collapsed has β = 0. So whether the phase added
last (the last entry) survived the solve is `state.β[end] > 0`. With `method.verbose`, the iterations, accelerations,
Rachford-Rice failures, Newton steps and removed phases are reported.

## References
1. Michelsen, M.L. (1982b). The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilibria, 9, 21-40. [doi:10.1016/0378-3812(82)85002-4](https://doi.org/10.1016/0378-3812(82)85002-4). Pp. 28-30, "Direct substitution for multiphase systems", "Second order methods", "Removal of phases".
2. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4. Chapter 11, pp. 283-285 and 289-290.
3. Crowe, A.M., & Nishio, M. (1975). Convergence promotion in the simulation of chemical processes - the general dominant eigenvalue method. AIChE Journal, 21(3), 528-533. [doi:10.1002/aic.690210314](https://doi.org/10.1002/aic.690210314)
"""
function michelsen_multiphase_solve!(state,model,p,T,z,method::MichelsenMultiPhaseTPFlash)
    zn = z ./ sum(z)
    state.β ./= sum(state.β)
    cache = ∂lnϕ_cache(model,p,T,zn,Val{false}())
    itss = max(michelsen_itss(method,model),1) #ss_iters = 0: the first composition step is part of the initial point
    for round in 1:2
        status = michelsen_multiphase_round!(state,model,p,T,zn,method,itss,cache)
        status === :lnf || return status === :converged
        round == 1 && method.verbose && @info "michelsen_multiphase_solve!: one more round from the last iterate (SS, then the Newton)"
        itss = max(itss,michelsen_default_itss(model))
    end
    return false
end

#one round of michelsen_multiphase_solve! (steps 1-5) with at most itss SS iterations, in place on state. Returns
#:converged, :lnf (the output gate fails after the Newton, only on the fugacities) or :failed
function michelsen_multiphase_round!(state,model,p,T,zn,method,itss,cache)
    comps,β,vols,phases = state.comps,state.β,state.vols,state.phases
    verbose = method.verbose
    lnf_tol = michelsen_lnf_tol(method)
    #1-2. successive substitution
    ss_conv = michelsen_multiphase_ss!(state,model,p,T,zn,method,itss,cache)
    #3. a valid state, and the output gate after a converged SS
    act = findall(>(0),β)
    valid = all(isfinite,β) && all(>=(0),β) && all(c -> all(isfinite,c),comps) && !isempty(act) &&
            material_balance_rr_converged(comps[act],zn,β[act])
    if !valid
        verbose && @info "michelsen_multiphase_solve!: no valid state after SS (non-finite values, a negative fraction or an open material balance)"
        return :failed
    end
    if ss_conv
        failure,lnf_only,vols_new = multiphase_convergence(model,p,T,zn,comps[act],β[act],vols[act],phases[act];lnf_tol)
        if failure === nothing
            vols[act] .= vols_new
            verbose && @info "michelsen_multiphase_solve!: converged by SS, $(length(act)) phases with β > 0"
            return :converged
        end
        if !lnf_only
            verbose && @info "michelsen_multiphase_solve!: SS converged to a state that fails the output gate: $failure"
            return :failed
        end
    end
    #4. Gibbs energy minimisation
    michelsen_multiphase_newton_stage!(state,model,p,T,zn,method)
    #5. output gate
    act = findall(>(0),β)
    failure,lnf_only,vols_new = multiphase_convergence(model,p,T,zn,comps[act],β[act],vols[act],phases[act];lnf_tol)
    if failure !== nothing
        verbose && @info "michelsen_multiphase_solve!: the $(length(act))-phase solve did not converge: $failure"
        return lnf_only ? :lnf : :failed
    end
    vols[act] .= vols_new
    return :converged
end

#successive substitution of michelsen_multiphase_solve! (steps 1-2), at most itss iterations, in place on state;
#returns whether it converged
function michelsen_multiphase_ss!(state,model,p,T,zn,method,itss,cache)
    comps,β,vols,phases = state.comps,state.β,state.vols,state.phases
    F,nc = length(β),length(zn)
    verbose = method.verbose
    TT = eltype(β)
    K_tol,nacc = method.K_tol,method.nacc
    lnϕ,lnϕ_old = zeros(TT,nc,F),zeros(TT,nc,F)
    lnϕv = [view(lnϕ,:,k) for k in 1:F]
    βt = similar(β)
    if nacc != 0
        lnϕ3,lnϕ4,lnϕ5,lnϕ_dem,lnϕ_d = similar(lnϕ),similar(lnϕ),similar(lnϕ),similar(lnϕ),similar(lnϕ)
        lnϕ_demv = [view(lnϕ_dem,:,k) for k in 1:F]
        comps_dem,β_dem,vols_dem = [similar(c) for c in comps],similar(β),similar(vols)
    end
    err = TT(Inf)
    it,itacc,ndem,nkept,ndem_rr = 0,0,0,0,0 #ndem_rr: accelerations whose Rachford-Rice did not converge
    ss_conv = false
    while it < itss
        it += 1
        itacc += 1
        michelsen_multiphase_lnϕ!(lnϕ,vols,model,p,T,comps,phases,cache)
        if !all(isfinite,lnϕ)
            verbose && @info "michelsen_multiphase_solve!: non-finite fugacity coefficients in SS iteration $it"
            break
        end
        if nacc != 0
            if itacc == nacc - 2
                lnϕ3 .= lnϕ
            elseif itacc == nacc - 1
                lnϕ4 .= lnϕ
            elseif itacc == nacc
                itacc = 0
                lnϕ5 .= lnϕ
                ndem += 1
                dem!(vec(lnϕ_dem),vec(lnϕ5),vec(lnϕ4),vec(lnϕ3))
                β_dem .= β
                rr_dem = all(isfinite,lnϕ_dem) && multiphase_rachford_rice!(β_dem,lnϕ_demv,zn)[3]
                rr_dem || (ndem_rr += 1)
                if rr_dem && all(b -> isfinite(b) && b >= 0,β_dem)
                    multiphase_rr_compositions!(comps_dem,β_dem,lnϕ_demv,zn)
                    vols_dem .= vols
                    michelsen_multiphase_lnϕ!(lnϕ_d,vols_dem,model,p,T,comps_dem,phases,cache)
                    #the Gibbs energy must decrease (the extrapolated point is rejected if it is not finite)
                    if michelsen_multiphase_gibbs(comps_dem,β_dem,lnϕ_d) < michelsen_multiphase_gibbs(comps,β,lnϕ)
                        lnϕ .= lnϕ_d
                        vols .= vols_dem
                        β .= β_dem
                        nkept += 1
                    end
                end
            end
        end
        if it > 1
            err = zero(TT)
            for k in 1:F
                β[k] > 0 || continue
                for i in 1:nc
                    err += abs(lnϕ[i,k] - lnϕ_old[i,k])
                end
            end
        end
        βt .= β
        if !multiphase_rachford_rice!(βt,lnϕv,zn;maxiter = it == 1 ? 1000 : 100)[3]
            verbose && @info "michelsen_multiphase_solve!: the Rachford-Rice of SS iteration $it did not converge; SS stops at the last iterate"
            break
        end
        β .= βt
        multiphase_rr_compositions!(comps,β,lnϕv,zn)
        lnϕ_old .= lnϕ
        if err < K_tol
            ss_conv = true
            break
        end
    end
    verbose && @info "michelsen_multiphase_solve!: $F phases, $it SS iterations, $(ss_conv ? "converged" : "not converged"), " *
                     "1-norm of the change of ln φ = $err, $nkept of $ndem accelerations kept ($ndem_rr without a converged " *
                     "Rachford-Rice), β = $β"
    return ss_conv
end

#Gibbs energy minimisation of michelsen_multiphase_solve! (step 4) on the phases with β > 0, in place on state
function michelsen_multiphase_newton_stage!(state,model,p,T,zn,method)
    comps,β,vols,phases = state.comps,state.β,state.vols,state.phases
    second_order = michelsen_second_order(method,model)
    maxiter = second_order ? 100 : 300
    for _ in eachindex(β)
        act = findall(>(0),β)
        comps_a,β_a,vols_a,phases_a = comps[act],β[act],vols[act],phases[act] #comps_a: the vectors of comps, not copies
        multiphase_fill_absent!(comps_a,model,p,T,zn,β_a,vols_a,phases_a)
        out = multiphase_newton!(model,p,T,zn,comps_a,β_a,vols_a,phases_a;second_order,maxiter,merge = true,
                                 collapse_tol = MICHELSEN_MULTIPHASE_COLLAPSE_TOL,verbose = method.verbose)
        #back into the state: multiphase_newton! writes the compositions in place and deletes a combined phase from its
        #vectors, so phase k of the state is found by its composition vector
        collapsed = false
        for k in act
            j = findfirst(c -> c === comps[k],comps_a)
            if j === nothing
                β[k] = 0 #combined with another phase
            else
                β[k],vols[k] = β_a[j],vols_a[j]
                iszero(β[k]) && (collapsed = true)
            end
        end
        method.verbose && @info "michelsen_multiphase_solve!: Newton on $(length(act)) phases: $(out.converged ? "converged" : "not converged") " *
                                "in $(out.iters) steps, max|Δln f| = $(out.lnf_err), $(count(>(0),β)) phases left"
        (out.converged || !collapsed) && break
    end
    return state
end

#ln φ of every phase at its composition into the columns of lnϕ, the volumes into vols (from vols, on the root phases[k])
function michelsen_multiphase_lnϕ!(lnϕ,vols,model,p,T,comps,phases,cache)
    for k in eachindex(comps)
        lnϕk,vk = modified_lnϕ(model,p,T,comps[k],cache;phase = phases[k],vol0 = vols[k])
        view(lnϕ,:,k) .= lnϕk
        vols[k] = vk
    end
    return lnϕ
end

#reduced Gibbs energy Σₖ βₖ Σᵢ xᵢₖ(ln xᵢₖ + ln φᵢₖ) of the phases with β > 0 (ln p dropped: the material balance is fixed)
function michelsen_multiphase_gibbs(comps,β,lnϕ)
    G = zero(eltype(lnϕ))
    for k in eachindex(comps)
        β[k] > 0 || continue
        x = comps[k]
        for i in eachindex(x)
            x[i] > 0 && (G += β[k]*x[i]*(log(x[i]) + lnϕ[i,k]))
        end
    end
    return G
end

"""
    michelsen_multiphase(model, p, T, z, method::MichelsenMultiPhaseTPFlash)::FlashResult

`MichelsenMultiPhaseTPFlash` on an equation-of-state model (see its docstring). Works in the components with zᵢ > 0
(the model is index-reduced to them) and expands the result to all components at the end.
"""
function michelsen_multiphase(model,p,T,z,method::MichelsenMultiPhaseTPFlash)
    idx = z .> 0
    all(idx) && return michelsen_multiphase_reduced(model,p,T,z,method)
    model_r,_ = index_reduction(model,idx)
    return index_expansion(michelsen_multiphase_reduced(model_r,p,T,z[idx],method),idx)
end

#michelsen_multiphase in the components with zᵢ > 0 (every zᵢ > 0)
function michelsen_multiphase_reduced(model,p,T,z,method)
    #step 1: two-phase start
    result = tp_flash_impl_michelsen(model,p,T,z,michelsen_multiphase_two_phase(method))
    if any(isnan,result.fractions)
        method.strict && error("MichelsenMultiPhaseTPFlash did not converge: the two-phase start failed")
        method.verbose && @info "MichelsenMultiPhaseTPFlash did not converge: the two-phase start failed. Returning a NaN-filled result."
        return result
    end
    any(iszero,result.fractions) && return result #single phase, decided by the stability test of the two-phase start
    #step 2: stability test of the two-phase state
    state = michelsen_multiphase_state(model,T,result)
    st = multiphase_split_tpd(model,p,T,state.comps,state.vols,state.phases;β = state.β)
    st === nothing && return result #stable: MichelsenTPFlash's result, unchanged
    max_phases = michelsen_multiphase_max_phases(method,length(model))
    reason = max_phases == 2 ? "max_phases = 2 reached" : "adding a phase is not implemented in this version"
    method.verbose && @info "MichelsenMultiPhaseTPFlash: stability test of the two-phase result: tm = $(st.tm), trial phase $(st.phase) at w = $(st.w)"
    return michelsen_multiphase_result(model,p,T,z,state,method;unstable = (st.tm,reason))
end
