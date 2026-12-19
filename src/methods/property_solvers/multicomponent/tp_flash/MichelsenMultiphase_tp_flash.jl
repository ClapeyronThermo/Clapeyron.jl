"""
    MichelsenMultiPhaseTPFlash(;kwargs...)

Method to solve the non-reactive multiphase, multicomponent flash at fixed temperature and pressure for
equation-of-state models, after Michelsen [1, 2] and Michelsen & Mollerup [3, ch. 11]: stability analysis and phase-split
calculations alternate [2, p. 28]. A stability test of the converged state decides whether it is the equilibrium or a
phase is missing; a missing phase is added and the phases are solved again, and phases that vanish are removed.

## Procedure
1. **Two-phase start.** [`MichelsenTPFlash`](@ref) with the same `ss_iters`, `nacc`, `second_order` and `verbose`, and
   the same `K_tol` (but at least 1e-13, see the keyword) (its stability-based procedure, with its verification and
   restarts), in the components with zᵢ > 0. A failed (NaN-filled) result is returned as it is (with `strict = true`,
   an error is thrown instead). Every other result, a single phase too, goes through step 2.
2. **Stability test of the converged state** (`Clapeyron.multiphase_split_tpd`) [1, pp. 3-4], [3, pp. 290-293]:
   [`Clapeyron.tpd`](@ref) from the liquid with the largest phase fraction (else the largest phase), with dᵢ = ln fᵢ of
   that phase at its volume, in every component present in it, and the other phases as trivial solutions of the test.
   The trials of `tpd` (ideal gas, Wilson K-values K and 1/K, pure components) are followed by more
   (`Clapeyron.multiphase_extra_trials`): from a vapour reference K and 1/K at the vapour root (`tpd` runs them at
   the liquid root only), the cube roots K^(1/3) and K^(-1/3) of the Wilson K-values on the composition of the reference phase, and K, 1/K,
   K^(1/3) and K^(-1/3) on the composition of each other phase, each at both roots. Each phase of the state, a single
   phase too, is also checked on its other volume root at its own composition, as in the verification of
   [`MichelsenTPFlash`](@ref) (`Clapeyron.multiphase_root_trial`): if its Gibbs energy is lower there, by more than 1e-8
   per mole, the phase on its other root is a trial phase with that tm (`tpd` does not report it: it has the composition
   of a phase of the state, a trivial solution of the test). The trial phase with the lowest tm over all of them is
   used. The cube-root starts and the starts from the other phases are an addition of this implementation, not taken
   from [1-3].
   A component of the feed that a phase of the two-phase start holds as exactly 0 first gets the composition of equal
   fugacity (`Clapeyron.multiphase_fill_absent!`), so that it stays in the test. A single phase of the start is the
   feed on its volume root. At an equilibrium all phases share the tangent plane [3, eq. (33), p. 291], so one test is
   enough [1, p. 3]. With no trial phase at tm < -1e-8, the state is stable: step 6 (for the two-phase start,
   `MichelsenTPFlash`'s result is returned as it is, a single phase too, bit-identical and in its shape). A single
   phase that is unstable starts the loop of step 3 as the lone feed phase.
3. **Add a phase** (`Clapeyron.michelsen_multiphase_add_phase!`): the trial phase with the lowest tm becomes phase F+1,
   with a phase fraction of 1e-3 (the others scaled by 1 - 1e-3). The stationary point of the stability test is the
   initial estimate of the F+1-phase split [2, p. 28]: a small amount of a phase with a negative tangent plane distance
   lowers the Gibbs energy [3, p. 292].
4. **Solve the F+1 phases** (`Clapeyron.michelsen_multiphase_solve!`):
   - successive substitution with Michelsen's multiphase Rachford-Rice [3, eqs. (10)-(17), pp. 283-285], [4, §2.5.2,
     eqs. (32)-(35), p. 6]: the fractions of all phases minimise the convex Q-function with βₖ ≥ 0, and a phase whose
     fraction reaches 0 is inactive and can return. Accelerated every `nacc` iterations by the dominant eigenvalue
     method [5]; an extrapolation is kept only if it lowers the Gibbs energy [3, p. 289];
   - if successive substitution has not converged after `ss_iters` iterations, or its result fails the output gate on
     max |Δln f|: Gibbs energy minimisation in the mole numbers [2, pp. 29-30], [3, eqs. (27)-(32), pp. 289-290], each
     component's dependent amount in the phase that holds most of it [2, eq. (15)], [3, eq. (31)], [4, §2.5,
     eq. (31), p. 5], by Newton's method with a modified Cholesky factorization of the hessian [7] and a backtracking
     line search [6], so that each step lowers the Gibbs energy [2, p. 29] (BFGS with `second_order = false`). A phase
     that coincides with another one, or whose combination with another one lowers the Gibbs energy, is combined with
     it [2, p. 30], [4, §2.5.1, p. 6];
   - if the solve fails (the output gate of step 6), or the new phase vanishes (β = 0, or combined with another phase)
     or coincides with another phase, the F-phase state of step 2 is returned (see Unstable results).
5. **Remove phases and repeat** (`Clapeyron.michelsen_multiphase_remove!`): phases with β = 0 are deleted, and phases
   that coincide (compositions within 1e-6, volumes within a relative 1e-6) are merged; if that changed the state, it is
   solved again (step 4). Adding a phase can make another one vanish: in the liquid-liquid region near a three-phase
   boundary, a vapour found first gives way to a second liquid [2, pp. 30-31]. A state left with one phase is the feed.
   Then step 2 again.
   - **At `max_phases` phases**, with a trial phase at tm < -1e-8: the trial phase takes the place of each phase k in
     turn (with phase k's fraction as its start), and each start is solved (step 4). The converged result with
     `max_phases` phases (none vanished, none coinciding) with the lowest Gibbs energy replaces the state if its Gibbs
     energy is lower, and gets a new stability test (step 2): stable, step 6; still unstable, or if no swap lowered the
     Gibbs energy, the state with the lowest Gibbs energy found is returned (see Unstable results). For a binary at two
     phases, this is the only remedy.
   - Additions and swaps are bounded by 2·nc (nc: the number of components with zᵢ > 0), against cycling; at the bound,
     the state with the lowest Gibbs energy found is returned (see Unstable results).

   The Gibbs energy compared is Σₖ βₖ Σᵢ xᵢₖ ln(xᵢₖ φᵢₖ), at the phase volumes. A state replaces the current or the best
   one only if its Gibbs energy is lower by more than 1e-9·(1 + |G|), the tie margin of the two-phase flash. The state
   that is returned is compared with the best one in the same way: where the loop would return a state (the solve with
   one more phase failed, or a stable verdict), a converged state with a lower Gibbs energy found earlier is returned
   instead, as an unstable result (see Unstable results).
6. **Output gate** of every result that is not `MichelsenTPFlash`'s (see Failed results).

## Keyword Arguments:
- `K_tol = sqrt(eps(Float64))`: tolerance on the change of the K-values that stops the successive substitution, as for
  `MichelsenTPFlash`. A `K_tol` above its default also loosens the output gate to max |Δln f| ≤ `K_tol`. It must be
  finite and positive (an `ArgumentError` otherwise). `MichelsenTPFlash` accepts any value, and its flow cannot reach a
  `K_tol` below about 1e-13 (it returns a failed result); here such a value is valid, and the two-phase start of step 1
  runs with at least 1e-13. The multiphase solve and the output gate use `K_tol` as it is.
- `ss_iters = nothing`: number of successive substitution iterations before the second-order stage (`nothing`: 15).
  With `ss_iters = 0`, the solve of step 4 still does one iteration: as for `MichelsenTPFlash`, the first composition
  step from the stationary point is part of the initial point (the start itself is no split: its phases do not satisfy
  the material balance).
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
Equation-of-state models: models with a residual Helmholtz energy (`Clapeyron.has_a_res`), except `ESElectrolyteModel`s.
Other models (activity models, `CompositeModel`s, electrolyte models) throw an `ArgumentError`, also with one component
(`tp_flash2` consults the method before it returns the one-component result); use [`MultiPhaseTPFlash`](@ref) for them,
and [`MichelsenTPFlash`](@ref) or [`RRTPFlash`](@ref) for electrolyte models.
A state with a temperature or pressure that is not finite and positive has no result: it is NaN-filled (two entries, no
phase), and an error is thrown with `strict = true`.

## Result values
A stable single phase or two-phase result of the two-phase start (step 1) is `MichelsenTPFlash`'s result, with two
entries: a single phase has an incipient phase with a phase fraction of zero (see "Result values" of `MichelsenTPFlash`).
Any other result has one entry per phase with a phase fraction above zero. So a single phase has two entries where it is
a stable single phase of the start, and one entry where the loop of step 5 reduced a state to the feed, or where an
unstable single phase of the start could not be resolved (see Unstable results); `Clapeyron.numphases(result, true)`, the
number of active phases, is 1 for both. The two-entry shape is that of `MichelsenTPFlash` and is kept for its result, not padded for the others. For a result with one
entry per phase, the volumes are solved at the returned compositions, the Gibbs energy is that of the returned state, and
`vapour_idx` is the phase identified as vapour at its own volume (the one with the largest volume if several are), -1 if
none is.

**Consistency with `MichelsenTPFlash`.** Where the stability test of step 2 finds the result of the start stable, a single phase
too, the result is `MichelsenTPFlash`'s: bit-identical phase fractions, compositions and volumes (for `K_tol` below
1e-13: those of `MichelsenTPFlash(K_tol = 1e-13)`).

### Failed results
A result that is not `MichelsenTPFlash`'s is checked before it is returned (output gate): all phase fractions and
compositions are finite and the phase fractions are not negative; the material balance closes; the phase volumes,
solved again at the returned compositions on the root identified at the phase's volume, are finite; every component of
the feed is present in every phase; and max |ln fᵢ(k) - ln fᵢ(1)| ≤ 1e-8 over the phases k ≥ 2 and the components
present in phases 1 and k, at those volumes (`K_tol` instead of 1e-8 when it is set above its default); and no two
phases with a positive fraction coincide (max |xᵢₐ - xᵢᵦ| ≤ 1e-6 and |vₐ/vᵦ - 1| ≤ 1e-6, at the solved volumes: two identical phases satisfy
every other check, and are not merged but fail). A result that
fails is NaN-filled: NaN phase fractions, compositions, volumes and Gibbs energy, with the phase count of the failed
result. So is a failed two-phase start (step 1). With `strict = true`, an error is thrown instead.

### Unstable results
A result that passes the output gate, but whose stability test still finds a trial phase with tm < -1e-8, is returned
and not NaN-filled: its instability is a missing phase, not a failed solve. This happens at `max_phases` phases when no
swap removes the instability, when the solve with one more phase fails (step 4), at the bound of step 5, and when a
state with a lower Gibbs energy was found earlier than the one that failed or tested stable. The tm is that of the
stability test of the returned state. With `verbose = true` a message gives the tm and the reason; with
`strict = true` an error is thrown instead.

## References
1. Michelsen, M.L. (1982a). The isothermal flash problem. Part I. Stability. Fluid Phase Equilibria, 9, 1-19. [doi:10.1016/0378-3812(82)85001-2](https://doi.org/10.1016/0378-3812(82)85001-2)
2. Michelsen, M.L. (1982b). The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilibria, 9, 21-40. [doi:10.1016/0378-3812(82)85002-4](https://doi.org/10.1016/0378-3812(82)85002-4)
3. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4.
4. Hammer, M. (2025, January 03). Thermodynamic equilibrium algorithms - Reimplemented in a new framework. Thermotools memo, Trondheim. <https://github.com/thermotools/thermopack/blob/main/docs/memo/flash/flash.pdf>
5. Crowe, A.M., & Nishio, M. (1975). Convergence promotion in the simulation of chemical processes - the general dominant eigenvalue method. AIChE Journal, 21(3), 528-533. [doi:10.1002/aic.690210314](https://doi.org/10.1002/aic.690210314)
6. Nocedal, J., & Wright, S.J. (2006). Numerical Optimization, 2nd ed. Springer, New York. [doi:10.1007/978-0-387-40065-5](https://doi.org/10.1007/978-0-387-40065-5)
7. Holy, T. PositiveFactorizations.jl: positive definite factorization of a symmetric matrix by modifying the diagonal of its LDLᵀ factorization (modified Cholesky). <https://github.com/timholy/PositiveFactorizations.jl>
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
    (isfinite(K_tol) && K_tol > 0) || throw(ArgumentError("incorrect specification for K_tol: $K_tol (finite and positive)"))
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
    if model isa ESElectrolyteModel
        throw(ArgumentError("MichelsenMultiPhaseTPFlash supports equation-of-state models only; use MichelsenTPFlash or RRTPFlash for $(typeof(model))"))
    elseif !michelsen_eos(model)
        throw(ArgumentError("MichelsenMultiPhaseTPFlash supports equation-of-state models only; use MultiPhaseTPFlash for $(typeof(model))"))
    end
    return nothing
end

#tp_flash2 returns a one-component model's result before consulting the method: the scope and the state are checked first
#(the NaN-filled result, or an error with strict, for T or p not finite and positive; nothing for a valid state)
function tp_flash_override(model,p,T,n,method::MichelsenMultiPhaseTPFlash)
    michelsen_multiphase_check_scope(model)
    return michelsen_multiphase_invalid_state(model,p,T,n,method)
end

#a single component (also a feed reduced to one): MichelsenTPFlash's two-entry result
function tp_flash_pure(model,p,T,z,method::MichelsenMultiPhaseTPFlash)
    michelsen_multiphase_check_scope(model)
    invalid = michelsen_multiphase_invalid_state(model,p,T,z,method)
    invalid === nothing || return invalid
    return tp_flash_pure_michelsen(model,p,T,z)
end

export MichelsenMultiPhaseTPFlash

function tp_flash_impl(model::EoSModel,p,T,z,method::MichelsenMultiPhaseTPFlash)
    michelsen_multiphase_check_scope(model)
    invalid = michelsen_multiphase_invalid_state(model,p,T,z,method)
    invalid === nothing || return invalid
    return michelsen_multiphase(model,p,T,z,method)
end

#a state with T or p that is not finite and positive has no result: `nothing` for a valid state. Otherwise the NaN-filled
#result of a failed flash (two entries, as the failed two-phase start), or an error with `strict` (MichelsenTPFlash
#returns a single phase for T = 0 and p < 0, which is no answer, and fails for p = 0, as here)
function michelsen_multiphase_invalid_state(model,p,T,z,method)
    (isfinite(p) && isfinite(T) && p > 0 && T > 0) && return nothing
    msg = "MichelsenMultiPhaseTPFlash: the state is not physical (T = $T, p = $p)"
    method.strict && error(msg)
    method.verbose && @info "$msg. Returning a NaN-filled result."
    TT = float(promote_type(typeof(p),typeof(T),eltype(z)))
    nan = TT(NaN)
    nc = length(z)
    return FlashResult([fill(nan,nc),fill(nan,nc)],[nan,nan],[nan,nan],FlashData(p,T,nan,-1))
end

#lowest K_tol of the two-phase start (step 1): MichelsenTPFlash fails (NaN-filled result) below about 3e-14, where its
#Rachford-Rice cannot reach the tolerance (PR CH4/CO2/nC4/H2O, 300 K, 20 bar: NaN at 3e-14, a result at 1e-13). It accepts
#every K_tol without a check, and so does this method (K_tol > 0): the start runs with at least this value
const MICHELSEN_MULTIPHASE_START_K_TOL = 1e-13

#the two-phase method of the start (step 1): strict and check_stability off, its other defaults kept
michelsen_multiphase_two_phase(method::MichelsenMultiPhaseTPFlash) = MichelsenTPFlash(;K_tol = max(method.K_tol,MICHELSEN_MULTIPHASE_START_K_TOL),ss_iters = method.ss_iters,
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
`multiphase_convergence` at `michelsen_lnf_tol(method)` with `distinct = true` (two coinciding phases fail). A passing state is returned with the volumes solved at its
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
    failure,_,vols_new = multiphase_convergence(model,p,T,z,comps,β,vols,phases;lnf_tol = michelsen_lnf_tol(method),distinct = true)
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
   Newton runs again on them). With `second_order = false`, a component below about 1e-15 in a phase can keep the BFGS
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
            material_balance_rr_converged(comps[act],zn,β[act],sum(zn),MULTIPHASE_BALANCE_TOL)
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
                        #the whole extrapolated point (in place: the vectors of comps keep their identity), so that a
                        #Rachford-Rice failure below leaves a consistent state
                        lnϕ .= lnϕ_d
                        vols .= vols_dem
                        β .= β_dem
                        for k in 1:F
                            comps[k] .= comps_dem[k]
                        end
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
    michelsen_multiphase_remove!(state, model, p, T; xtol = 1e-6, vtol = 1e-6)::Bool

Removes phases from the F-phase `state` (`comps`, `β`, `vols`, `phases`; see `michelsen_multiphase_state`), in place,
after a converged `michelsen_multiphase_solve!` (step 5 of `MichelsenMultiPhaseTPFlash`):
1. the phases with β = 0 are deleted: phases that the multiphase Rachford-Rice made inactive, that the Newton combined
   with another phase, or that collapsed;
2. phases that coincide (`multiphase_coincide`: max |xₐ − x_b| ≤ `xtol` and |vₐ/v_b − 1| ≤ `vtol`, the duplicate test
   of `multiphase_newton!`) are merged, one pair at a time, into the one with the lower index: the phase fractions are
   added, the composition is the amount-weighted mean (βₐxₐ + β_b x_b)/(βₐ + β_b), so that the material balance is
   unchanged, and the volume is solved at that composition, from the volume and on the root of the phase with the
   larger fraction. The merged phase is solved again by the next `michelsen_multiphase_solve!`.

Returns `true` if it changed the state (it then has fewer phases).
"""
function michelsen_multiphase_remove!(state,model,p,T;xtol = 1e-6,vtol = 1e-6)
    comps,β,vols,phases = state.comps,state.β,state.vols,state.phases
    changed = false
    for k in reverse(eachindex(β))
        if iszero(β[k])
            deleteat!(comps,k); deleteat!(β,k); deleteat!(vols,k); deleteat!(phases,k)
            changed = true
        end
    end
    while (pair = michelsen_multiphase_coinciding_pair(state;xtol,vtol)) !== nothing
        a,b = pair
        big = β[a] >= β[b] ? a : b
        βab = β[a] + β[b]
        comps[a] .= (β[a] .* comps[a] .+ β[b] .* comps[b]) ./ βab
        v = volume(model,p,T,comps[a];phase = phases[big],vol0 = vols[big])
        vols[a] = isfinite(v) ? v : vols[big]
        phases[a] = phases[big]
        β[a] = βab
        deleteat!(comps,b); deleteat!(β,b); deleteat!(vols,b); deleteat!(phases,b)
        changed = true
    end
    return changed
end

#the first pair (a, b), a < b, of phases with β > 0 of a state that coincide (multiphase_coincide), or nothing
function michelsen_multiphase_coinciding_pair(state;xtol = 1e-6,vtol = 1e-6)
    comps,β,vols = state.comps,state.β,state.vols
    for a in eachindex(β), b in (a + 1):lastindex(β)
        (β[a] > 0 && β[b] > 0) || continue
        multiphase_coincide(comps[a],comps[b],vols[a],vols[b];xtol,vtol) && return (a,b)
    end
    return nothing
end

#whether phase k of a state coincides with another phase with β > 0 (multiphase_coincide)
function michelsen_multiphase_coincides(state,k;xtol = 1e-6,vtol = 1e-6)
    comps,β,vols = state.comps,state.β,state.vols
    for j in eachindex(β)
        (j != k && β[j] > 0) || continue
        multiphase_coincide(comps[k],comps[j],vols[k],vols[j];xtol,vtol) && return true
    end
    return false
end

#step 5 after a converged solve: michelsen_multiphase_remove!, then michelsen_multiphase_solve! again while that changes
#the state (each change removes a phase). A state left with one phase is not solved (michelsen_multiphase_loop makes it
#the feed). Returns false if a solve fails
function michelsen_multiphase_settle!(state,model,p,T,z,method)
    while michelsen_multiphase_remove!(state,model,p,T)
        length(state.β) == 1 && return true
        method.verbose && @info "MichelsenMultiPhaseTPFlash: phases removed, solving the $(length(state.β)) phases left again"
        michelsen_multiphase_solve!(state,model,p,T,z,method) || return false
    end
    return true
end

#reduced Gibbs energy Σₖ βₖ Σᵢ xᵢₖ(ln xᵢₖ + ln φᵢₖ) of the phases with β > 0 of a state, at their volumes (on the roots
#identified there): the Gibbs energy (per mole of feed, ln p dropped) that michelsen_multiphase_loop compares
function michelsen_multiphase_state_gibbs(model,p,T,state)
    G = zero(eltype(state.β))
    for k in eachindex(state.β)
        βk,x,vk = state.β[k],state.comps[k],state.vols[k]
        βk > 0 || continue
        lnϕk,_ = modified_lnϕ(model,p,T,x,nothing;phase = multiphase_label(model,T,x,vk,state.phases[k]),vol0 = vk)
        for i in eachindex(x)
            x[i] > 0 && (G += βk*x[i]*(log(x[i]) + lnϕk[i]))
        end
    end
    return G
end

#whether the Gibbs energy G is lower than Gref by more than the tie margin 1e-9·(1 + |Gref|) of the two-phase flash
#(MichelsenTPFlash): a candidate replaces the current state, or the best one, only if it is lower by more
michelsen_multiphase_lower(G,Gref) = G < Gref - 1e-9*(1 + abs(Gref))

#a state reduced to one phase: the feed zn, on its volume root of lowest Gibbs energy (as MultiPhaseTPFlash)
function michelsen_multiphase_lone_phase(model,p,T,zn,state)
    TT = eltype(state.β)
    v = volume(model,p,T,zn)
    phase = is_vapour(identify_phase(model,p,T,zn;vol = v)) ? :vapour : :liquid
    return (comps = [Vector{TT}(zn)],β = TT[1],vols = TT[v],phases = [phase])
end

#swap at the phase cap (step 5): for each phase k in turn (at most nsolves), the trial phase st of the stability test
#takes phase k's place in a copy of the state (phase k's β as its start β), and michelsen_multiphase_solve! solves it.
#Returns the converged candidate (all F phases with β > 0, none coinciding) with the lowest Gibbs energy, or nothing; its
#Gibbs energy; and the number of solves
function michelsen_multiphase_swap(model,p,T,z,state,st,method,nsolves)
    F = length(state.β)
    TT = eltype(state.β)
    w = Vector{TT}(st.w)
    w ./= sum(w)
    best,Gbest,n = nothing,zero(TT),0
    for k in 1:F
        n < nsolves || break
        n += 1
        trial = deepcopy(state)
        trial.comps[k] = copy(w)
        trial.vols[k] = st.v
        trial.phases[k] = st.phase
        ok = michelsen_multiphase_solve!(trial,model,p,T,z,method) && all(>(0),trial.β) &&
             michelsen_multiphase_coinciding_pair(trial) === nothing
        G = ok ? michelsen_multiphase_state_gibbs(model,p,T,trial) : zero(TT)/zero(TT)
        method.verbose && @info "MichelsenMultiPhaseTPFlash: swap: the trial phase in place of phase $k: " *
                                (ok ? "converged with $F phases, G = $G" : "not converged with $F phases")
        if ok && (best === nothing || michelsen_multiphase_lower(G,Gbest))
            best,Gbest = trial,G
        end
    end
    return best,Gbest,n
end

#the return of the loop from `state`, whose Gibbs energy is G, with `unstable` as michelsen_multiphase_result takes it
#(nothing for a stable verdict). If the best converged state so far has a lower Gibbs energy (michelsen_multiphase_lower),
#that one is returned instead, flagged unstable with its own tm: a state that is worse than one already found is not an answer
function michelsen_multiphase_return(model,p,T,z,state,G,best,method,unstable)
    if michelsen_multiphase_lower(best.G,G)
        method.verbose && @info "MichelsenMultiPhaseTPFlash: a converged state with lower Gibbs energy was found earlier (G = $(best.G) against $G): returning it"
        return michelsen_multiphase_result(model,p,T,z,best.state,method;unstable = (best.tm,"a converged state with lower Gibbs energy was found earlier"))
    end
    return michelsen_multiphase_result(model,p,T,z,state,method;unstable)
end

#steps 3-5 of MichelsenMultiPhaseTPFlash from the converged state of the two-phase start, whose stability test gave the
#trial phase st (tm < MICHELSEN_TM_UNSTABLE); in the components with zᵢ > 0. `maxcycles`, the bound on additions and swaps
#(2nc), is a keyword for the tests only (no public keyword). Every state the loop keeps is converged (it
#passes the output gate), has no phase with β = 0 and no two coinciding phases, and is copied before it is changed
function michelsen_multiphase_loop(model,p,T,z,state,st,method;maxcycles = 2length(z))
    nc = length(z)
    mp = michelsen_multiphase_max_phases(method,nc)
    verbose = method.verbose
    zn = z ./ sum(z)
    state.β ./= sum(state.β)
    #the converged state with the lowest Gibbs energy so far, with the tm of its own stability test
    best = (state = deepcopy(state),G = michelsen_multiphase_state_gibbs(model,p,T,state),tm = st.tm)
    cycles = 0
    while true
        F = length(state.β)
        if F < mp
            if cycles >= maxcycles
                verbose && @info "MichelsenMultiPhaseTPFlash: $cycles additions and swaps (the bound): returning the state with the lowest Gibbs energy"
                return michelsen_multiphase_result(model,p,T,z,best.state,method;unstable = (best.tm,"the add/remove cycle bound was reached"))
            end
            cycles += 1
            #step 3: add the trial phase; step 4: solve; step 5: remove phases
            verbose && @info "MichelsenMultiPhaseTPFlash: adding the trial phase (tm = $(st.tm), $(st.phase)) as phase $(F + 1)"
            trial = michelsen_multiphase_add_phase!(deepcopy(state),model,p,T,st)
            ok = michelsen_multiphase_solve!(trial,model,p,T,z,method)
            ok = ok && trial.β[end] > 0 && !michelsen_multiphase_coincides(trial,lastindex(trial.β))
            ok = ok && michelsen_multiphase_settle!(trial,model,p,T,z,method)
            if !ok
                verbose && @info "MichelsenMultiPhaseTPFlash: the solve with $(F + 1) phases did not converge, or its new phase vanished: returning the $F-phase state"
                return michelsen_multiphase_return(model,p,T,z,state,michelsen_multiphase_state_gibbs(model,p,T,state),best,method,
                                                   (st.tm,"the solve with one more phase did not converge or its new phase vanished"))
            end
            state = trial
            length(state.β) == 1 && (state = michelsen_multiphase_lone_phase(model,p,T,zn,state))
        else
            #at the phase cap: the trial phase in place of each phase in turn; the converged candidate with the lowest
            #Gibbs energy replaces the state if its Gibbs energy is lower, and is tested again
            cand,Gc,n = michelsen_multiphase_swap(model,p,T,z,state,st,method,maxcycles - cycles)
            cycles += n
            if cand !== nothing && michelsen_multiphase_lower(Gc,michelsen_multiphase_state_gibbs(model,p,T,state))
                state = cand
                st = multiphase_split_tpd(model,p,T,state.comps,state.vols,state.phases;β = state.β)
                st === nothing && return michelsen_multiphase_return(model,p,T,z,state,Gc,best,method,nothing)
                verbose && @info "MichelsenMultiPhaseTPFlash: stability test after the swap: tm = $(st.tm), trial phase $(st.phase) at w = $(st.w)"
                michelsen_multiphase_lower(Gc,best.G) && (best = (state = deepcopy(state),G = Gc,tm = st.tm))
            end
            reason = n < F ? "the add/remove cycle bound was reached" : "max_phases = $mp reached"
            return michelsen_multiphase_result(model,p,T,z,best.state,method;unstable = (best.tm,reason))
        end
        #step 2 on the new state
        st = multiphase_split_tpd(model,p,T,state.comps,state.vols,state.phases;β = state.β)
        G = michelsen_multiphase_state_gibbs(model,p,T,state)
        st === nothing && return michelsen_multiphase_return(model,p,T,z,state,G,best,method,nothing)
        verbose && @info "MichelsenMultiPhaseTPFlash: stability test of the $(length(state.β))-phase state: tm = $(st.tm), trial phase $(st.phase) at w = $(st.w)"
        michelsen_multiphase_lower(G,best.G) && (best = (state = deepcopy(state),G = G,tm = st.tm))
    end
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
    length(z) == 1 && return result
    return michelsen_multiphase_from_start(model,p,T,z,result,method)
end

#steps 2-6 of michelsen_multiphase_reduced from the converged result of the two-phase start (every zᵢ > 0)
function michelsen_multiphase_from_start(model,p,T,z,result,method)
    #step 2: stability test of the converged state
    if any(iszero,result.fractions)
        #a single phase of the start: tested as the feed on its own root, and the loop from it if it is unstable
        state = michelsen_multiphase_single_state(model,T,z,result)
        st = multiphase_split_tpd(model,p,T,state.comps,state.vols,state.phases;β = state.β)
        st === nothing && return result #stable: MichelsenTPFlash's result, unchanged
        method.verbose && @info "MichelsenMultiPhaseTPFlash: stability test of the single phase of the two-phase start: tm = $(st.tm), trial phase $(st.phase) at w = $(st.w)"
    else
        state = michelsen_multiphase_state(model,T,result)
        #a component with zᵢ > 0 that is exactly 0 in a phase gets the value of equal fugacity (as the Newton stage)
        multiphase_fill_absent!(state.comps,model,p,T,z ./ sum(z),state.β,state.vols,state.phases)
        st = multiphase_split_tpd(model,p,T,state.comps,state.vols,state.phases;β = state.β)
        st === nothing && return result #stable: MichelsenTPFlash's result, unchanged
        method.verbose && @info "MichelsenMultiPhaseTPFlash: stability test of the two-phase result: tm = $(st.tm), trial phase $(st.phase) at w = $(st.w)"
    end
    #steps 3-5: add, solve, remove, repeat
    return michelsen_multiphase_loop(model,p,T,z,state,st,method)
end

#the state of a single phase of the two-phase start (result with a phase fraction of zero): the feed as the one phase,
#at the volume of the phase with a fraction above zero and on its root, identified at that volume
function michelsen_multiphase_single_state(model,T,z,result)
    k = findfirst(>(0),result.fractions)
    zn = z ./ sum(z)
    TT = float(promote_type(eltype(zn),eltype(result.volumes)))
    v = TT(result.volumes[k])
    label = multiphase_label(model,T,zn,v,k == result.data.vapour_idx ? :vapour : :liquid)
    return (comps = [Vector{TT}(zn)],β = TT[1],vols = TT[v],phases = [label])
end
