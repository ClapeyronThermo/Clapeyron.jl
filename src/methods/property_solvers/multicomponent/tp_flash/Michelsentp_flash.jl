"""
    MichelsenTPFlash{T}(;kwargs...)

Method to solve non-reactive multicomponent flash problem by Michelsen's method.

Only two phases are supported. If `K0` is `nothing`, it will be calculated via the Wilson correlation.

## Procedure

For equation-of-state models (models with a residual Helmholtz energy, except `ESElectrolyteModel`s, which have their
own flash), after Michelsen [1, 2] and Michelsen & Mollerup [3, ch. 9-10]. `MeanIonicApproach` models have a residual
Helmholtz energy and take this flow too:

1. Wilson K-values ([3, ch. 10]) and three successive substitution (SS) steps with the Rachford-Rice equation [4]. If the split lowers
   the Gibbs energy of the feed, the feed is unstable and the split continues from these K-values (skipped for `equilibrium = :lle`).
2. Otherwise, a stability test of the feed (see [`Clapeyron.tpd`](@ref)). Stable feed: the result is single phase,
   except with `noncondensables` or `nonvolatiles`, which the stability test does not take into account, and with
   `equilibrium = :lle` for a feed without a liquid-like root, for which the liquid-liquid stability test has no trial
   phase: these continue with the Rachford-Rice-based initialisation described below, as with `stability = false`.
   Unstable feed: the split starts from the stationary point with the lowest tm, as a vapour-liquid or a liquid-liquid
   split depending on the phase of that point.
3. SS, accelerated every `nacc` iterations with the dominant eigenvalue method [5] (an acceleration is kept only if it
   lowers the Gibbs energy).
4. If SS has not converged after `ss_iters` iterations: Newton's method on the Gibbs energy in the mole numbers of
   both phases [2, pp. 29-30, eqs. (14)-(18)], [3, ch. 11, eqs. (27)-(32), pp. 289-290]. The amount of each component
   in the phase that holds most of it follows from the material balance [2, eqs. (15), (18)], [3, eq. (31)],
   [8, eq. (31)], so the amount of a component in the phase where it is a trace (a hydrocarbon at 1e-30 in water) is a
   variable itself, not the difference of two nearly equal amounts. The Newton step uses a modified Cholesky
   factorization of the hessian [7] (made positive definite where it is not, so that the step is a descent direction),
   stays inside the bounds nᵢₖ ≥ 0, and a backtracking (Armijo) line search [6] accepts it only if it lowers the Gibbs
   energy. The Newton system is scaled before the factorization with sqrt(zᵢ) on the mole numbers (feed amounts), and
   the scaled ideal-solution diagonal is capped at 1e8: without the scale, the rows of a trace component of the feed
   fall below the pivot tolerance of the factorization; without the cap, a trace in a phase raises that tolerance
   above the pivots of the major components. The Gibbs energy is evaluated to a noise of about 1e-12(1 + |G|) (near a
   critical point, or for PC-SAFT). A full step whose predicted decrease is below that noise cannot be judged by G: it
   is taken if it lowers max |Δln f| and raises G by at most the noise, with no limit on their number. If the line
   search fails with G flat to that noise, up to three more such steps are taken. With `noncondensables` or `nonvolatiles` (a component kept out of a phase), the Newton stage
   works in the vapour mole numbers instead, with the same safeguards and the scale sqrt(zᵢ) without a cap. With
   `second_order = false`, the stage is a BFGS minimisation [6] in the vapour mole numbers.
5. A split that collapses to one phase in steps 3-4 (also when SS stops unconverged on a phase boundary, β = 0 or 1,
   and step 4 is then not run; for a split from a stationary point, also when it breaks down with β = NaN) is
   restarted once from the stability test if it started from the Wilson K-values. If it started from a stationary
   point of the stability test with tm ≥ -1e-8 (the threshold of step 7), the feed is stable to that tolerance and is
   returned as one phase, as a stable feed (step 2), with that stationary point as its incipient phase. With
   tm < -1e-8 the feed is unstable: new splits start from the next stationary points of the same stability test (in
   increasing tm, each with tm < -1e-8), then once from the Rachford-Rice-based initialisation described below
   (Wilson K-values; not when the stability test followed a collapsed split from the Wilson K-values). Each start is
   tried once, and the first split that converges (two phases, step 6) is kept. If none does, the flash has failed.
6. Convergence check of a two-phase result (an internal check of the method): max |ln fᵢ(x) - ln fᵢ(y)| ≤ 1e-8 (or
   `K_tol`, if it is set above its default) over the components present in both phases, at the volumes of the returned
   compositions (the returned volumes); the material balance closes; 0 ≤ β ≤ 1; both volumes are finite. Where the
   flash would otherwise fail (also after the comparison with `:vle` described under `equilibrium`), a two-phase result
   of step 4 that fails the check only on max |Δln f| gets one extra round: SS from its K-values (at least 15
   iterations, also with a smaller `ss_iters`), then step 4 again; the new result is kept if it is a two-phase split
   that passes the check.
7. Verification of a converged two-phase split that started from a stationary point of the stability test (step 2,
   also after the restart of step 5), after [3, ch. 10]: a stability test of the split (phase
   x, with dᵢ = ln fᵢ(x); phase y is a trivial solution of the test), in every component present in x, also one far
   below the amount at which [`Clapeyron.tpd`](@ref) otherwise leaves a component out (`index_reduction`, 4·eps): such a
   trace can be all there is of a component in x (an alkane in a water-rich liquid, xᵢ ~ 1e-20), and the trial phase
   rich in it is then the one that shows the instability. Each phase is also checked on its other volume root at its
   own composition (the vapour root of a liquid, the liquid root of a vapour; one volume solve per phase), a trial
   phase that the stability test does not report, as it filters its trial phases by composition: if the Gibbs energy
   there is lower than at the returned root, by Δg/RT < -1e-8 per mole, the phase on its other root is a trial phase
   with tm = Δg. A trial phase w with tm < -1e-8 shows that the
   split is not the minimum of the Gibbs energy: two new splits start from w paired with each phase of the split
   (x and w, y and w; the phase of each composition is identified at its volume root, a liquid-liquid pair is skipped
   with `equilibrium = :vle`, a vapour-vapour pair always). The converged two-phase split with the lowest Gibbs energy
   is kept; a new split that fails the convergence check of step 6 never replaces a converged one. This costs one more
   stability test, only on splits that already needed the stability test of the feed; splits decided by the Wilson
   K-values of step 1 are verified only with `check_stability = true`. With `equilibrium = :unknown`, the flash is also
   run as `:vle` when the first result is a liquid-liquid split (a vapour-liquid result is kept if its Gibbs energy is
   lower; between two two-phase splits, lower by more than 1e-9·(1 + |g|): the same split reached by both flashes
   keeps its liquid-liquid label, whatever the last bits of g); the verification is by default also done on a
   vapour-liquid result kept this way, if the split of either flash came from the stability test. When the first
   flash found no split in step 1 and started its split from the stability test of step 2, the `:vle` flash takes
   both from the first flash instead of repeating them: it would find the same (no split from the Wilson K-values,
   the same stationary points).
8. With `check_stability = true`, step 7 applies to every converged two-phase result (also from the Wilson K-values,
   with `stability = false`, or from an initial point). If the kept split is still unstable, a state with a lower Gibbs
   energy exists: a third phase, when the trial phase is a new composition; when it is a phase of the split on its other
   volume root, possibly another two-phase split. The two-phase result is returned (with a message if `verbose`, which
   names the kind), or an error is thrown with `strict = true`. With
   `equilibrium = :vle` or `:lle` the restarts pair only the allowed phase kinds, so the kept split can also stay
   unstable because a split of the excluded kind has a lower Gibbs energy; the message then names both possibilities.
   A single-phase result is verified as well, by a stability test of its active phase, the feed (the stability test of
   step 2 is reused when it decided the single phase; with `equilibrium = :lle`, liquid trial phases only). When that
   test is not reused (`stability = false`, an initial point), the volume root of the single phase is checked first,
   as in step 7 (not with `:lle`): on a root whose Gibbs energy is higher than its other root's, by more than 1e-8 per
   mole, the phase is moved to its other root (as `x` on a liquid root, `y` on a vapour root; the incipient phase is the
   feed on its previous root), and the stability test runs there. The
   stationary point with the lowest tm < -1e-8 that `equilibrium` allows starts a new split, as in step 2, which
   replaces the single phase if it converges (step 6) to a Gibbs energy that is not higher (to within
   1e-9·(1 + |g|): near the end of a tie line the split has a tiny amount of one phase), and is then verified as a
   two-phase result. If successive substitution of the new split converges with β on the phase boundary, at the same
   single phase, the single phase is kept (the split is below the resolution of the flash, as in step 5). A single
   phase that is still unstable is returned (with a message if `verbose`), or an error is thrown with `strict = true`.

With an initial point (`K0`, `x0` and `y0`, or `flash_result`), or with `stability = false`, steps 1, 2 and 5 are
replaced by the Rachford-Rice-based initialisation described below; steps 3, 4, 6 and 8 apply.

Activity-coefficient models, `GammaPhi` and correlation-based `CompositeModel`s, and `ESElectrolyteModel`s keep the
Rachford-Rice-based procedure: Wilson K-values (or, with `equilibrium = :lle` or when the Wilson K-values suggest a
single liquid, K-values from a liquid-liquid stability test), a start at the bubble or dew point when Rachford-Rice has
no root in (0,1), 21 SS iterations, then BFGS (`Newton2` with `second_order = true`), and no convergence check. The
stability-based procedure for activity models is planned as a later extension.

## Keyword Arguments:
- `equilibrium`: `:vle` for liquid vapor equilibria, `:lle` for liquid liquid equilibria, `:unknown` if not specified.
  `:vle` and `:lle` restrict the split to that kind. With `:unknown`, the stability test decides (equation-of-state
  models), and a liquid-liquid result is compared with a `:vle` flash: the `:vle` result is kept if its Gibbs energy is
  lower (for equation-of-state models and two two-phase results, by more than 1e-9·(1 + |g|), so that the same split
  reached by both flashes keeps its liquid-liquid label), and a converged two-phase `:vle` result is preferred over a
  liquid-liquid one that failed the convergence check.
- `K0`: initial guess for the K-values.
- `x0`: initial guess for the composition of phase x.
- `y0`: initial guess for the composition of phase y.
- `vol0`: initial guesses for phase x and phase y volumes.
- `K_tol`: tolerance on the change of the K-values that stops the successive substitution (default `sqrt(eps(Float64))`).
  A `K_tol` above its default also loosens the convergence check (step 6) to max |Δln f| ≤ `K_tol`.
- `ss_iters`: number of Successive Substitution iterations to perform. By default 15 for equation-of-state models and 21 otherwise.
  With `ss_iters = 0`, the second-order stage of equation-of-state models starts from the Rachford-Rice split of the
  initial K-values; for a split from a stationary point of the stability test (step 2), the initial point includes the
  first SS step from that point (Kᵢ = φᵢ(x)/φᵢ(y)), so `ss_iters = 0` and `1` give the same result.
- `nacc`: accelerate successive substitution method every nacc steps. Should be an integer bigger than 3. Set to 0 for no acceleration.
- `second_order`: `true` to minimize the Gibbs energy with the analytical hessian, `false` for BFGS. By default
  (`nothing`, resolved for the model) `true` for equation-of-state models (Newton's method of step 4) and `false`
  otherwise; with `true`, the other models use `Newton2`, without the modified Cholesky factorization.
- `noncondensables`: arrays with names (strings) of components non allowed on the liquid phase. In the case of LLE equilibria, corresponds to the `x` phase.
- `nonvolatiles`: arrays with names (strings) of components non allowed on the vapour phase. In the case of LLE equilibria, corresponds to the `y` phase.
- `flash_result::FlashResult`: can be provided instead of `x0`,`y0` and `vol0` for initial guesses.
- `verbose` : if set to `true`, the method will display additional information in the REPL.
- `stability`: equation-of-state models only. If `true` (default) and no initial point is given, steps 1, 2 and 5: the
  split starts from the Wilson K-values or from the stability test, and a single phase is only returned when the
  stability test confirms it. `false` keeps the Rachford-Rice-based initialisation.
- `strict`: equation-of-state models only. If `true`, an error is thrown instead of returning a NaN-filled result (see
  Failed results below), and when `check_stability` finds the kept result still unstable (step 8). `false` by default.
- `check_stability`: equation-of-state models only. If `true`, every converged two-phase result is verified and, if
  unstable, restarted as in step 7 (step 8). Both phases share the tangent plane, so one stability test is enough:
  phase x, with dᵢ = ln fᵢ(x) in every component present in x (step 7), the other phase being a trivial solution of
  the test; the volume root of each phase is checked as well (step 7). If the kept split still has a
  trial phase with tm < -1e-8, a state with a lower Gibbs energy exists (a third phase for a trial phase of a new
  composition; with `equilibrium = :vle` or `:lle`, also a split of the excluded kind): the two-phase result is
  returned (with a message if `verbose`), or an error is thrown with `strict = true`. A single-phase result gets a
  check of its volume root (unless the stability test of step 2 decided it) and a stability test of its active phase
  (reused from step 2 when that test decided it), a new split from a stationary point with tm < -1e-8, and the same
  report if it stays unstable (step 8). `false` by default: then only the splits that started from the stability
  test are verified (step 7), and nothing is reported. Steps 7 and 8 are skipped when `noncondensables` or
  `nonvolatiles` keep a component out of a phase, as the tangent plane is then not an equilibrium condition for that
  component. The stability test uses a finite set of trial phases, so it can miss a phase: a result that passes it is
  not proven to be the global minimum of the Gibbs energy.

## Result values

This flash method will always return two phases, independently of the amount of actual phases in equilibria.
The phase in the first index is considered the `x` phase (always liquid), whereas the phase on the second index is considered the `y` phase (vapour phase in VLE, liquid phase in LLE).
In this way, one can recover the converged K value by dividing the compositions in the following way:

```julia
x,y = result.compositions
K = y ./ x
```

On two-phase equilibria, there are two different phases, with non-zero phase fractions and compositions, whereas on one-phase equilibria, one phase will have a zero phase fraction and one phase will have a phase fraction equal to `sum(z_bulk)`.
We will name the phase with non-zero phase fraction "active phase"; the phase with null phase fraction will be named "incipient" phase.
A two-phase equilibria result will have two active phases and zero incipient phases, a one-phase equilibria result will have one active phase and one incipient phase.
We can get the amount of active phases using [`Clapeyron.numphases(result,true)`](@ref Clapeyron.numphases), and check whatever phase is active via [`Clapeyron.is_active_phase`](@ref).

### Failed results

For equation-of-state models, a two-phase result that fails the convergence check (step 6), including a split that
collapsed to one phase although the feed is unstable when no retry converged (step 5), is NaN-filled: NaN phase
fractions, compositions, volumes and Gibbs energy. So is a single-phase result whose active phase has a non-finite
volume or composition (for example, no root of that phase at the feed composition). With `strict = true`, an error is
thrown instead. For the other models, a failure of the Rachford-Rice material balance gives NaN phase fractions and volumes, with the feed as both compositions.

### Incipient phase of single-phase results (equation-of-state models)

When the stability test finds the feed stable (step 2), the active phase is the feed, as `x` (β = 0) on a liquid root
or as `y` (β = 1) on a vapour root. The incipient phase is the non-trivial stationary point with the lowest tm found
by the stability test (tm ≥ 0: the composition of the phase nearest to forming), or the feed itself if every trial
converged to the feed (then `all(isone,K) == true`). After the collapse of a split from a stationary point with
-1e-8 ≤ tm < 0 (step 5), the incipient phase is that stationary point.

### K-values on results with incipient phases (Rachford-Rice-based procedure)

With the Rachford-Rice-based procedure (other models, an initial point, or `stability = false`), the K value calculated
via `K = y ./ x` on a one-phase equilibria result is not a valid equilibrium K with respect to the bulk composition.
This value is still useful, but some care is needed while handling this result. we can identify three cases:

1.  "hard" liquid and "hard" vapour: In those cases, the converged K value has all Kᵢ > 1 (vapour result), or all Kᵢ < 1 (liquid result).
    Because compositions in a `FlashResult` are normalized, the K obtained via `y ./ x` will have at least one value equal to `1`.
1.  "soft" liquid and "soft" vapour: In those cases, while K converged, no vapour fraction `β` in the range (0,1) can satisfy `β = Clapeyron.rachfordrice(K,z)`.
    In this case, `minimum(K) < 1` and `maximum(K) > 1`.
1.  "trivial" result: No separation could be done, and the flash procedure converged to the trivial result `K .= 1`.
    The phase is still identified (so the active phase can still be identified as liquid or vapour), no incipient phase could be found.
    In this case, `all(isone,K) == true`.

## References
1. Michelsen, M.L. (1982a). The isothermal flash problem. Part I. Stability. Fluid Phase Equilibria, 9, 1-19. [doi:10.1016/0378-3812(82)85001-2](https://doi.org/10.1016/0378-3812(82)85001-2)
2. Michelsen, M.L. (1982b). The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilibria, 9, 21-40. [doi:10.1016/0378-3812(82)85002-4](https://doi.org/10.1016/0378-3812(82)85002-4)
3. Michelsen, M.L., & Mollerup, J.M. (2007). Thermodynamic Models: Fundamentals & Computational Aspects, 2nd ed. Tie-Line Publications, Holte, Denmark. ISBN 87-989961-3-4.
4. Rachford, H.H., & Rice, J.D. (1952). Procedure for use of electronic digital computers in calculating flash vaporization hydrocarbon equilibrium. Journal of Petroleum Technology, 4(10), 19-3. [doi:10.2118/952327-G](https://doi.org/10.2118/952327-G)
5. Crowe, A.M., & Nishio, M. (1975). Convergence promotion in the simulation of chemical processes - the general dominant eigenvalue method. AIChE Journal, 21(3), 528-533. [doi:10.1002/aic.690210314](https://doi.org/10.1002/aic.690210314)
6. Nocedal, J., & Wright, S.J. (2006). Numerical Optimization, 2nd ed. Springer, New York. [doi:10.1007/978-0-387-40065-5](https://doi.org/10.1007/978-0-387-40065-5)
7. Holy, T. PositiveFactorizations.jl: positive definite factorization of a symmetric matrix by modifying the diagonal of its LDLᵀ factorization (modified Cholesky). <https://github.com/timholy/PositiveFactorizations.jl>
8. Hammer, M. (2025, January 03). Thermodynamic equilibrium algorithms - Reimplemented in a new framework. Thermotools memo, Trondheim. <https://github.com/thermotools/thermopack/blob/main/docs/memo/flash/flash.pdf>. Section 2.5, eq. (31), p. 5.
"""
struct MichelsenTPFlash{T} <: TPFlashMethod
    equilibrium::Symbol
    K0::Union{Vector{T},Nothing}
    x0::Union{Vector{T},Nothing}
    y0::Union{Vector{T},Nothing}
    v0::Union{Tuple{T,T},Nothing}
    K_tol::Float64
    ss_iters::Union{Int,Nothing} #nothing: resolved for the model at run time (michelsen_itss)
    nacc::Int
    second_order::Union{Bool,Nothing} #nothing: resolved for the model at run time (michelsen_second_order)
    noncondensables::Union{Nothing,Vector{String}}
    nonvolatiles::Union{Nothing,Vector{String}}
    verbose::Bool
    stability::Bool
    strict::Bool
    check_stability::Bool
end

michelsen_use_opt_solver(::MichelsenTPFlash) = true

"""
    michelsen_stability(method,model)::Bool

`true` if `tp_flash_michelsen` initialises the split from the stability test and confirms a single phase with it
(Michelsen 1982b; Michelsen & Mollerup 2007, ch. 10): `MichelsenTPFlash(stability = true)` with an equation-of-state
model (`michelsen_eos`). Activity models, `GammaPhi` and correlation-based `CompositeModel`s reach the flash as a
`PTFlashWrapper`, which has no `a_res`: they keep the Rachford-Rice-based flow. `ESElectrolyteModel`s have their own
`tp_flash_michelsen` (`electrolyte_flash.jl`), which does not use this trait.
"""
michelsen_stability(method::MichelsenTPFlash,model) = method.stability && michelsen_eos(model)

"""
    michelsen_eos(model)::Bool

`true` if `MichelsenTPFlash` treats `model` as an equation-of-state model: a model with a residual Helmholtz energy
(`has_a_res`). In the second-order stage, an unset `ss_iters` (`nothing`) is then 15 successive substitution
iterations, three accelerations with `nacc = 5`, an unset `second_order` is `true`, and the second-order stage is
Newton's method with a modified Cholesky step. Otherwise: 21 iterations, `false` (BFGS), and `Newton2` with
`second_order = true`. This does not depend on `method.stability`; `michelsen_stability` and `michelsen_checked` build
on it. `false` for `nothing` (no model known, as in `CEMFlash`'s conversion to `MultiPhaseTPFlash`) and for
`ESElectrolyteModel` (`electrolyte_flash.jl`).
"""
michelsen_eos(model) = has_a_res(model)
michelsen_eos(::Nothing) = false

"""
    michelsen_checked(method,model)::Bool

`true` if `MichelsenTPFlash` checks the convergence of a two-phase result (`michelsen_converged`; a failed result is
NaN-filled, or an error is thrown with `strict = true`) and verifies converged results (`michelsen_verify`: splits from
the stability test; with `check_stability = true`, every two-phase split and single phase): `MichelsenTPFlash` with an
equation-of-state model (`michelsen_eos`), whatever `method.stability`. `RRTPFlash` and the other models keep their
previous behaviour.
"""
michelsen_checked(method::MichelsenTPFlash,model) = michelsen_eos(model)
michelsen_checked(method,model) = false

#default K_tol of MichelsenTPFlash
const MICHELSEN_K_TOL = sqrt(eps(Float64))
#tolerance of the convergence check of a two-phase result: max |ln fᵢ(x) - ln fᵢ(y)| (Michelsen & Mollerup 2007, ch. 10)
const MICHELSEN_LNF_TOL = 1e-8
#verification of a two-phase split (michelsen_verify): a trial phase with a reduced tpd below this shows that the split
#is unstable (restart; with check_stability, a state with a lower Gibbs energy exists if the kept split is still unstable)
const MICHELSEN_TM_UNSTABLE = -1e-8

#=
tolerance of the convergence check used by the flash: MICHELSEN_LNF_TOL at the default K_tol (or a tighter one), and
K_tol when the user sets it above its default. A loosened K_tol stops the successive substitution before the
second-order stage (which only runs if the K-values changed by more than K_tol), so a fixed 1e-8 would turn every such
result into a failure. Not max(1e-8, K_tol): the default K_tol (1.49e-8) would loosen the check at default settings.
=#
michelsen_lnf_tol(method) = method.K_tol <= MICHELSEN_K_TOL ? MICHELSEN_LNF_TOL : method.K_tol

michelsen_itss(method::MichelsenTPFlash,model) = something(method.ss_iters,michelsen_default_itss(model))
michelsen_default_itss(model) = michelsen_eos(model) ? 15 : 21
michelsen_itss(method,model) = michelsen_itss(method)
michelsen_second_order(method::MichelsenTPFlash,model) = something(method.second_order,michelsen_eos(model))
michelsen_second_order(method,model) = false

Base.eltype(method::MichelsenTPFlash{T}) where T = T

function index_reduction(m::MichelsenTPFlash{T},idx::AbstractVector) where T
    K0,x0,y0 = index_reduction(m.K0,idx),index_reduction(m.x0,idx),index_reduction(m.y0,idx)
    return MichelsenTPFlash{T}(m.equilibrium,K0,x0,y0,m.v0,m.K_tol,m.ss_iters,m.nacc,m.second_order,m.noncondensables,m.nonvolatiles,m.verbose,
                                m.stability,m.strict,m.check_stability)
end

function Solvers.primalval(method::MichelsenTPFlash{T}) where {T}
    if T === nothing
        return Solvers.primalval_struct(method,T)
    else
        return Solvers.primalval_struct(method,Solvers.primal_eltype(T))
    end
end

function tp_flash_pure_michelsen(model,p,T,z)
    ps,_,_ = extended_saturation_pressure(model,T)
    _1 = one(Base.promote_eltype(model,p,T,z))
    _0 = zero(_1)
    n = sum(z)
    if ps > p
        βi = [_0,_1*n]
        vv = volume(model,p,T,z,phase = :v)
        vl = vv
    else
        βi = [_1*n,_0]
        vl = volume(model,p,T,z,phase = :l)
        vv = vl
    end
    vapour_idx = 2
    volumes = [vl,vv]
    comps = [[1.0],[1.0]]
    flash0 = FlashResult(comps,βi,volumes,FlashData(p,T,_0,vapour_idx))
    g = first(modified_gibbs(model,flash0))
    return FlashResult(comps,βi,volumes,FlashData(p,T,g,vapour_idx))
end

tp_flash_pure(model,p,T,z,method::MichelsenTPFlash) = tp_flash_pure_michelsen(model,p,T,z)

numphases(::MichelsenTPFlash) = 2

function MichelsenTPFlash(;equilibrium = :unknown,
                        K0 = nothing,
                        x0 = nothing,
                        y0 = nothing,
                        v0 = nothing,
                        K_tol = MICHELSEN_K_TOL,
                        ss_iters = nothing,
                        nacc = 5,
                        second_order = nothing,
                        noncondensables = nothing,
                        nonvolatiles = nothing,
                        flash_result = nothing,
                        verbose = false,
                        stability = true,
                        strict = false,
                        check_stability = false)
    !(is_vle(equilibrium) | is_lle(equilibrium) | is_unknown(equilibrium))  && throw(error("invalid equilibrium specification for MichelsenTPFlash"))

    if flash_result isa FlashResult
        comps,β,volumes = flash_result.compositions,flash_result.fractions,flash_result.volumes
        np = numphases(flash_result)
        np != 2 && incorrect_np_flash_error(MichelsenTPFlash,flash_result)
        w1,w2 = comps[1],comps[2]
        v = (volumes[1],volumes[2])
        return MichelsenTPFlash(;equilibrium,x0 = w1,y0 = w2,v0 = v,K_tol,ss_iters,nacc,second_order,noncondensables,nonvolatiles,verbose,
                                stability,strict,check_stability)
    end

    if K0 == x0 == y0 === nothing #nothing specified
        #is_lle(equilibrium)
        T = Nothing
    else
        if !isnothing(K0) & isnothing(x0) & isnothing(y0) #K0 specified
            T = eltype(K0)
        elseif isnothing(K0) & !isnothing(x0) & !isnothing(y0)  #x0, y0 specified
            T = eltype(x0)
        else
            throw(error("invalid specification of initial points"))
        end
    end
    #check for non-volatiles / non-condensables here
    #if is_lle(equilibrium)
    #    if !isnothing(nonvolatiles) && length(nonvolatiles) > 0
    #        throw(error("LLE equilibria does not support setting nonvolatiles"))
    #    end
    #
    #    if !isnothing(noncondensables) && length(noncondensables) > 0
    #        throw(error("LLE equilibria does not support setting noncondensables"))
    #    end
    #end
    nonvolatiles isa String && (nonvolatiles = [nonvolatiles])
    noncondensables isa String && (noncondensables = [noncondensables])
    #check for nacc
    if nacc in (1,2,3) || nacc < 0
        throw(error("incorrect specification for nacc"))
    end

    if T === Nothing && v0 !== nothing
        TT = Base.promote_eltype(v0[1],v0[2])
        _v0 = (v0[1],v0[2])
    elseif T !== Nothing && v0 !== nothing
        TT = Base.promote_eltype(one(T),v0[1],v0[2])
        _v0 = (v0[1],v0[2])
    else
        TT = T
        _v0 = v0
    end

    return MichelsenTPFlash{TT}(equilibrium,K0,x0,y0,_v0,K_tol,ss_iters,nacc,second_order,noncondensables,nonvolatiles,verbose,
                                stability,strict,check_stability)
end

#hook to precalculate things with the activity model.
__tpflash_cache_model(model::EoSModel,p,T,z,equilibrium) = model

tp_flash_impl(model::EoSModel,p,T,z,method::MichelsenTPFlash) = tp_flash_impl_michelsen(model,p,T,z,method)

function tp_flash_impl_michelsen(model,p,T,z,method)
    model_cached = __tpflash_cache_model(model,p,T,z,method.equilibrium)
    extra = Ref{Any}(nothing)
    feed_test = Ref{Any}(nothing) #the stability test that decided a single-phase result (reused by michelsen_verify)
    #the stability test of the feed that started the split after a negative Wilson quick decision (michelsen_initial_split!):
    #the :vle flash below reuses both instead of repeating them
    stationary_start = Ref{Any}(nothing)
    result,failure,from_test = tp_flash_michelsen_result(model_cached,p,T,z,method;extra_round = extra,feed_test,stationary_start)
    vle = nothing
    # LLE initial point was chosen automatically -> check for more stable vapour phase
    if is_unknown(method.equilibrium) && result.data.vapour_idx == -1
        extra_vle,feed_test_vle = Ref{Any}(nothing),Ref{Any}(nothing)
        result_vle,failure_vle,from_test_vle = tp_flash_michelsen_result(model_cached,p,T,z,method,:vle;extra_round = extra_vle,
                                                                         feed_test = feed_test_vle,stationary_start)
        from_test |= from_test_vle
        vle = (result_vle,failure_vle,extra_vle)
        if michelsen_keep_vle(result,failure,result_vle,failure_vle,michelsen_checked(method,model_cached))
            result,failure,feed_test = result_vle,failure_vle,feed_test_vle
        end
    end
    if michelsen_checked(method,model_cached)
        if failure !== nothing
            #the flash would fail (the kept result is the first one: a failed :vle result is never kept). One extra
            #round for each result that stopped above the tolerance after the second-order stage, then the choice again
            result,failure = michelsen_extra_round(model_cached,p,T,z,method,method.equilibrium,result,failure,extra)
            if vle !== nothing
                result_vle,failure_vle = michelsen_extra_round(model_cached,p,T,z,method,:vle,vle...)
                if michelsen_keep_vle(result,failure,result_vle,failure_vle,true)
                    result,failure = result_vle,failure_vle
                end
            end
        end
        if failure !== nothing
            method.strict && error("MichelsenTPFlash did not converge: $failure")
        elseif from_test || method.check_stability
            result = michelsen_verify(model_cached,p,T,z,result,method,feed_test[])
        end
    end
    return result
end

#=
LLE→VLE retry of tp_flash_impl_michelsen: keep the :vle result if it converged and has a lower Gibbs energy, or if
it is a converged two-phase split and the liquid-liquid result failed. With `margin` (equation-of-state models,
michelsen_checked) and two two-phase results, lower means lower by more than 1e-9·(1 + |g|), the margin of
michelsen_replaces: when both flashes reach the same split (a phase that is liquid-like by the Π criterion in one is
the vapour of the other), the two g differ by rounding only (|Δg| of a few 1e-15 in the cases seen), and the first,
liquid-liquid, result is kept instead of letting the last bits of g pick the label. A single phase against a split
keeps the plain comparison: the margin must not make a single liquid win over a lower split (michelsen_replaces_single
favours the split). A single-phase :vle result does not replace a failed liquid-liquid split: the :vle flash ignores
the liquid-liquid instability that started that split, so its one phase is not an answer (PR hexane/water at
353.15 K, 5.03 bar, with ss_iters = 3 would return a single liquid). `failure` (from tp_flash_michelsen_result) is
`nothing` for a converged result, and always for the models without the convergence check, which keep the plain
comparison of g (`margin = false`).
=#
function michelsen_keep_vle(result,failure,result_vle,failure_vle,margin = true)
    failure_vle === nothing || return false
    two_phase_vle = !any(iszero,result_vle.fractions)
    g = result.data.g
    tol = margin && two_phase_vle && !any(iszero,result.fractions) ? 1e-9*(1 + abs(g)) : zero(g)
    return result_vle.data.g < g - tol || (failure !== nothing && two_phase_vle)
end

#=
One extra round (procedure step 6), only where the flash would otherwise fail (tp_flash_impl_michelsen): `extra[]`
holds (K, phases) of a two-phase split from the second-order stage that failed the convergence check only on
max |Δln f| (set by tp_flash_michelsen_result), or `nothing`. A new split from these K-values (successive substitution
with at least the default number of iterations, also with a smaller ss_iters, then the second-order stage) replaces
the failed result if it is a two-phase split that passes the check (a collapse to one phase is not the convergence
of that split); otherwise the failed result is kept as it is. Returns (result, failure).
=#
function michelsen_extra_round(model,p,T,z,method,equilibrium,result,failure,extra)
    (failure === nothing || extra[] === nothing) && return result,failure
    method.verbose && @info "MichelsenTPFlash: $failure after the second-order stage, one extra round from that split."
    min_ss_iters = michelsen_default_itss(model)
    new_result,new_failure,_ = tp_flash_michelsen_result(model,p,T,z,method,equilibrium;start = extra[],min_ss_iters)
    new_failure === nothing && !any(iszero,new_result.fractions) && return new_result,new_failure
    return result,failure
end

#=
Returns the FlashResult, `failure` and `from_test`. `failure`: `nothing`, or the criterion of the convergence check
that failed (with michelsen_checked). A checked two-phase result returns the volumes of its compositions
(michelsen_convergence); a failed one is NaN-filled (fractions, compositions, volumes and g). A single-phase result
(β = 0 or 1 by construction) fails, and is NaN-filled, if the volume or the composition of its active phase is not
finite (e.g. no root of that phase at the feed composition). Its incipient phase is not checked: a valid single-phase
result can carry a NaN volume there (no root of that phase at the incipient composition). `from_test`: the split
started from a stationary point of the stability test of the feed (michelsen_stationary_split!, stability-based flow).
`start`, `min_ss_iters`, `feed_test`, `ss_boundary`, `stationary_start`: see tp_flash_michelsen. `extra_round`:
`nothing`, or a Ref that receives the start (K, phases) of the extra round (michelsen_extra_round) when a two-phase split
from the second-order stage fails the check only on max |Δln f|.
=#
function tp_flash_michelsen_result(model,p,T,z,method,equilibrium = method.equilibrium;start = nothing,extra_round = nothing,min_ss_iters = 0,
                                   feed_test = nothing,ss_boundary = nothing,stationary_start = nothing)
    from_test = Ref(false)
    from_stage2 = Ref(false)
    if michelsen_checked(method,model)
        x,y,β,v,lle = tp_flash_michelsen(model,p,T,z,method,true,equilibrium;start,from_test,from_stage2,min_ss_iters,feed_test,
                                         ss_boundary,stationary_start)
    else
        #other models, including the electrolyte method of tp_flash_michelsen, which takes no keywords: a call with
        #keywords would dispatch to the equation-of-state method
        x,y,β,v,lle = tp_flash_michelsen(model,p,T,z,method,true,equilibrium)
    end
    #function barrier: the volumes and `lle` of tp_flash_michelsen are not inferred (they pass through its recursive
    #calls), so the result is built in a function compiled for their run-time types
    result,failure = michelsen_flash_result(model,p,T,z,method,x,y,β,v,lle,from_stage2[],extra_round)
    return result,failure,from_test[]
end

#FlashResult and `failure` of tp_flash_michelsen_result from the output (x, y, β, v, lle) of tp_flash_michelsen
function michelsen_flash_result(model,p,T,z,method,x,y,β,v,lle,from_stage2,extra_round)
    failure = nothing
    if michelsen_checked(method,model) && !(iszero(β) || isone(β))
        failure,vx,vy = michelsen_convergence(model,p,T,z,x,y,β,v,(:liquid,lle ? :liquid : :vapour),michelsen_lnf_tol(method))
        failure === nothing && (v = (vx,vy))
        #michelsen_convergence returns finite volumes with a failure only for max |Δln f| (after 0 ≤ β ≤ 1, the
        #material balance and the volumes passed). The extra round starts from the K-values of the split, in the
        #components with zᵢ > 0 (those of tp_flash_michelsen)
        if extra_round !== nothing && from_stage2 && failure !== nothing && isfinite(vx) && isfinite(vy)
            idx = any(iszero,z) ? index_reduction(model,z)[2] : trues(length(z))
            extra_round[] = (K = y[idx] ./ x[idx],phases = (:liquid,lle ? :liquid : :vapour))
        end
    elseif michelsen_checked(method,model)
        #single phase: the active phase is x for β = 0 and y for β = 1
        w_active,v_active = iszero(β) ? (x,v[1]) : (y,v[2])
        if !isfinite(v_active) || !all(isfinite,w_active)
            failure = "single phase with a non-finite volume or composition (v = $v_active)"
        end
    end
    if failure !== nothing
        method.verbose && @info "MichelsenTPFlash did not converge: $failure. Returning a NaN-filled result."
        β = zero(β)/zero(β)
        x,y,v = fill(β,length(x)),fill(β,length(y)),(β,β)
    end
    vapour_idx = lle ? -1 : 2
    volumes = [v[1],v[2]]
    comps = [x,y]
    βi = [1-β ,β]
    flash0 = FlashResult(comps,βi,volumes,FlashData(p,T,zero(β),vapour_idx))
    g = isnan(β) ? β : first(modified_gibbs(model,flash0))
    return FlashResult(comps,βi,volumes,FlashData(p,T,g,vapour_idx)),failure
end

"""
    michelsen_converged(model,p,T,z,x,y,β,vols::NTuple{2},phases;lnf_tol = 1e-8)::Bool

Convergence check of a two-phase split of `MichelsenTPFlash` (Michelsen & Mollerup 2007, ch. 10). `x`, `y` are the
phase compositions, `β` the phase fraction of `y`, `vols` estimates of the phase volumes and `phases` the volume roots
of the phases (`(:liquid,:vapour)`, or `(:liquid,:liquid)` for a liquid-liquid split). `true` if
- `0 ≤ β ≤ 1`;
- the material balance closes (`material_balance_rr_converged`);
- both phases have finite volumes, solved at their compositions starting from `vols` (from the `phases` roots if not
  finite);
- max |ln fᵢ(x) - ln fᵢ(y)| ≤ `lnf_tol` over the components present in both phases (xᵢ > 0 and yᵢ > 0), at those
  volumes.
"""
function michelsen_converged(model,p,T,z,x,y,β,vols,phases;lnf_tol = MICHELSEN_LNF_TOL)
    failure,_,_ = michelsen_convergence(model,p,T,z,x,y,β,vols,phases,lnf_tol)
    return failure === nothing
end

#=
michelsen_converged, returning (failure, vx, vy): `failure` is `nothing` if the split converged, otherwise the failed
criterion as a message; vx, vy are the volumes of x and y solved at their compositions (NaN if the check stopped
before). The volumes of tp_flash_michelsen belong to its last fugacity evaluation, before the final update of the
compositions (about 1e-9 relative, up to 1e-6 in max |Δln f|): they are only the starting points here, and the
fugacities are compared at volumes consistent with the compositions. modified_lnϕ: the fugacity coefficients of the
flash itself (overloaded by wrappers such as MeanIonicApproach).
=#
function michelsen_convergence(model,p,T,z,x,y,β,vols,phases,lnf_tol)
    nan = zero(β)/zero(β)
    isnan(β) && return "no phase split (β = NaN)",nan,nan
    0 <= β <= 1 || return "β = $β outside [0, 1]",nan,nan
    material_balance_rr_converged((x,y),z,β) || return "material balance not closed",nan,nan
    lnϕx,vx = modified_lnϕ(model,p,T,x,nothing;phase = phases[1],vol0 = vols[1])
    lnϕy,vy = modified_lnϕ(model,p,T,y,nothing;phase = phases[2],vol0 = vols[2])
    isfinite(vx) && isfinite(vy) || return "volume not finite (v = ($vx, $vy))",vx,vy
    lnf_err = zero(Base.promote_eltype(lnϕx,lnϕy))
    for i in eachindex(x)
        if x[i] > 0 && y[i] > 0
            lnf_err = max(lnf_err,abs(log(x[i]) + lnϕx[i] - log(y[i]) - lnϕy[i]))
        end
    end
    lnf_err <= lnf_tol || return "max |Δln f| = $lnf_err",vx,vy
    return nothing,vx,vy
end

#=
Verification of a converged two-phase result (procedure steps 7-8; Michelsen & Mollerup 2007, ch. 10), called for a
split that started from the stability test of the feed, and for every converged two-phase result with
check_stability. The stability test of the split and the root check of its phases (michelsen_split_tpd): if the
lowest-tm trial phase w has tm < MICHELSEN_TM_UNSTABLE, two new splits start from w paired with x and with y
(michelsen_pair_start), one round,
and a converged two-phase split with a lower Gibbs energy replaces the result (michelsen_replaces); a trial phase equal
to the phase it would be paired with (a root-check trial: that phase on its other root, K = 1) is not paired with it.
With check_stability, a kept split that is still unstable means that a state with a lower Gibbs energy exists: a third
phase for a trial phase of a new composition, a phase on a non-lowest root (possibly another split) for a root-check
trial (with :vle or :lle, also a split of the excluded kind): an error with `strict`, otherwise a message with
`verbose`. The
stability test is not repeated when no new split replaced the result. A single-phase result is verified only with
check_stability (michelsen_verify_single_phase, `feed_test` the stability test that decided it, or `nothing`); a new
split that replaces it is then verified as a two-phase result. Skipped when noncondensables or nonvolatiles keep a
component out of a phase: the tangent plane is then not an equilibrium condition for that component.
=#
function michelsen_verify(model,p,T,z,result,method,feed_test = nothing)
    single_phase = any(iszero,result.fractions)
    single_phase && !method.check_stability && return result
    non_inx,non_iny = michelsen_non_inw(model,method)
    if any(non_inx) || any(non_iny)
        method.verbose && method.check_stability && @info "check_stability: skipped, noncondensables or nonvolatiles constrain the split."
        return result
    end
    #the splits of tp_flash_michelsen run without absent components (zᵢ = 0): the restarts are built in that space
    model_r,idx = any(iszero,z) ? index_reduction(model,z) : (model,trues(length(z)))
    if single_phase
        result,replaced = michelsen_verify_single_phase(model,p,T,z,result,method,model_r,idx,feed_test)
        replaced || return result
    end
    unstable = michelsen_split_tpd(model_r,p,T,result,idx)
    unstable === nothing && return result
    tm,w,phase_w = unstable
    x,y = result.compositions[1][idx],result.compositions[2][idx]
    phase_x = michelsen_root_phase(model_r,T,x,result.volumes[1],:liquid)
    phase_y = michelsen_root_phase(model_r,T,y,result.volumes[2],result.data.vapour_idx == -1 ? :liquid : :vapour)
    method.verbose && @info "MichelsenTPFlash: two-phase split unstable (tm = $tm, trial phase $phase_w), new splits from the trial phase."
    replaced = false
    for (wk,phase_k) in ((x,phase_x),(y,phase_y))
        #a trial phase of the root check is a phase of the split on its other root: paired with that phase itself it
        #is no split (K = 1)
        w == wk && continue
        start = michelsen_pair_start(wk,phase_k,w,phase_w,method.equilibrium)
        start === nothing && continue
        new_result,new_failure,_ = tp_flash_michelsen_result(model,p,T,z,method;start)
        if michelsen_replaces(result,new_result,new_failure)
            result,replaced = new_result,true
        end
    end
    method.check_stability || return result
    if replaced
        unstable = michelsen_split_tpd(model_r,p,T,result,idx)
        unstable === nothing && return result
        tm,w,phase_w = unstable
    end
    #the trial phase is a new composition (a third phase), or a phase of the kept split on its other volume root (the
    #state with the lower Gibbs energy can then also be another two-phase split)
    root_trial = w == result.compositions[1][idx] || w == result.compositions[2][idx]
    if root_trial
        msg = "MichelsenTPFlash: two-phase result is unstable (tm = $tm): a phase is on a volume root that is not its " *
              "lowest-Gibbs root; a state with a lower Gibbs energy exists"
        is_unknown(method.equilibrium) || (msg *= ", possibly one excluded by equilibrium = :$(method.equilibrium)")
    elseif is_unknown(method.equilibrium)
        msg = "MichelsenTPFlash: two-phase result is unstable (tm = $tm); a third phase exists"
    else
        #:vle and :lle restart only the allowed pairs: the lower Gibbs energy can belong to a split of the excluded kind
        msg = "MichelsenTPFlash: two-phase result is not globally stable (tm = $tm): a third phase, or a split with a " *
              "lower Gibbs energy excluded by equilibrium = :$(method.equilibrium), exists"
    end
    method.strict && error(msg)
    method.verbose && @info "$msg (trial phase: $phase_w)."
    return result
end

#=
check_stability on a single-phase result (procedure step 8). Its active phase (x for β = 0, y for β = 1) is the feed:
the stability test of the feed decides. `feed_test`, the test that decided the single phase in the stability-based flow
(tp_flash_michelsen), is reused; otherwise tpd2 runs at the volume of the active phase, dᵢ = ln zᵢ + ln φᵢ(z), with
liquid trial phases only for :lle, as in the stability test of the flow. Before that test (not reused), the root check
of the active phase (michelsen_root_check; not with :lle): if its other volume root has a lower Gibbs energy, by more
than 1e-8 per mole, the phase is moved to that root (michelsen_single_phase_moved), which repairs the result (no
report, as a replacing split), and the stability test runs there. The first stationary point in increasing tm
with tm < MICHELSEN_TM_UNSTABLE that `equilibrium` allows starts one new split, built as a split from a stationary
point of the stability test of the feed (michelsen_stationary_K!; a liquid-liquid one is skipped with :vle); it
replaces the result if it is a converged two-phase split whose Gibbs energy is not higher (michelsen_replaces_single).
If successive substitution of the new split converges (K tolerance met) with β on the phase boundary, at the same
single phase, the split is below the resolution of the flash and the single phase is kept, as step 5 keeps such a
result. Otherwise, a stationary point with tm < MICHELSEN_TM_UNSTABLE means that the single phase is unstable: an
error with `strict`, otherwise a message with `verbose`. `model_r`, `idx`: the model and the components without
zᵢ = 0. Returns (result, replaced).
=#
function michelsen_verify_single_phase(model,p,T,z,result,method,model_r,idx,feed_test)
    equilibrium = method.equilibrium
    i = iszero(result.fractions[2]) ? 1 : 2 #active phase
    zi,vi = result.compositions[i][idx],result.volumes[i]
    if feed_test === nothing
        #the root the flash solved for the active phase: x on the liquid root, y on the vapour root. On a root that is not
        #its lowest-Gibbs root (not with :lle, liquid phases only), the phase is moved to its other root
        root_i = i == 1 ? :liquid : :vapour
        root = is_lle(equilibrium) ? nothing : michelsen_root_check(model_r,p,T,zi,vi,root_i)
        if root !== nothing && first(root) < MICHELSEN_TM_UNSTABLE
            method.verbose && @info "MichelsenTPFlash: single-phase result on a volume root that is not its lowest-Gibbs " *
                                    "root (Δg = $(first(root))): the phase is moved to its other root."
            root_i = is_liquid(root_i) ? :vapour : :liquid
            result = michelsen_single_phase_moved(model,p,T,result,i,volume(model_r,p,T,zi,phase = root_i))
            i = 3 - i
            vi = result.volumes[i]
        end
        test = michelsen_phase_tpd(model_r,p,T,zi,vi,root_i;lle = is_lle(equilibrium))
        phase_z = michelsen_root_phase(model_r,T,zi,vi,i == 2 && result.data.vapour_idx != -1 ? :vapour : :liquid)
    else
        test,phase_z = feed_test,feed_test.data.phase
    end
    (isempty(test.tpd) || minimum(test.tpd) >= MICHELSEN_TM_UNSTABLE) && return result,false
    K = similar(zi,Base.promote_eltype(model_r,p,T,zi))
    for j in sortperm(test.tpd)
        test.tpd[j] < MICHELSEN_TM_UNSTABLE || break
        w,phase_w = michelsen_test_point(model_r,T,zi,test,j)
        phases = michelsen_stationary_K!(K,zi,w,phase_z,phase_w,equilibrium)
        phases === nothing && continue
        method.verbose && @info "MichelsenTPFlash: single-phase result unstable (tm = $(test.tpd[j]), trial phase $phase_w), " *
                                "new split from the trial phase."
        ss_boundary = Ref(false)
        new_result,new_failure,_ = tp_flash_michelsen_result(model,p,T,z,method;start = (K = K,phases = phases,stationary = true),
                                                             ss_boundary)
        michelsen_replaces_single(result,new_result,new_failure) && return new_result,true
        if ss_boundary[] && michelsen_same_single_phase(result,new_result)
            method.verbose && @info "MichelsenTPFlash: the new split converged onto the phase boundary, at the same single " *
                                    "phase: the single phase is kept."
            return result,false
        end
        break
    end
    tm,j = findmin(test.tpd)
    if is_vle(equilibrium)
        #the stability test has trial phases of every kind, the new split only a vapour-liquid one
        msg = "MichelsenTPFlash: single-phase result is not globally stable (tm = $tm): a phase split with a lower Gibbs " *
              "energy, possibly one excluded by equilibrium = :vle, exists"
    else
        msg = "MichelsenTPFlash: single-phase result is unstable (tm = $tm); a phase split with a lower Gibbs energy exists"
    end
    method.strict && error(msg)
    method.verbose && @info "$msg (trial phase: $(last(michelsen_test_point(model_r,T,zi,test,j))))."
    return result,false
end

#=
A converged two-phase split from a stationary point of an unstable single phase replaces it if its Gibbs energy is not
higher than the single phase's by more than 1e-9·(1 + |g|), the margin of michelsen_replaces. Near the end of a tie
line the split has a tiny amount of one phase (β ~ 1e-9), and the two Gibbs energies are equal to their evaluation
noise: the single phase is the unstable one, the split is kept.
=#
michelsen_replaces_single(result,new_result,new_failure) = new_failure === nothing && !any(iszero,new_result.fractions) &&
                                                           new_result.data.g <= result.data.g + 1e-9*(1 + abs(result.data.g))

#new_result is the single phase of `result`: the same active phase (x or y), at the same volume root
function michelsen_same_single_phase(result,new_result)
    any(iszero,new_result.fractions) || return false
    i = iszero(result.fractions[2]) ? 1 : 2
    iszero(new_result.fractions[3 - i]) || return false
    return isapprox(new_result.volumes[i],result.volumes[i],rtol = 1e-6)
end

#=
The single-phase result `result` with its active phase i moved to its other volume root, at volume v
(michelsen_verify_single_phase, after a failed root check): the feed becomes the active phase as x (β = 0) on a liquid
root or as y (β = 1) on a vapour root, as a stable feed of the stability-based flow; the incipient phase is the feed on
its previous root. The Gibbs energy is recomputed.
=#
function michelsen_single_phase_moved(model,p,T,result,i,v)
    j = 3 - i
    w = result.compositions[i]
    comps = [copy(w),copy(w)]
    βi = zero(result.fractions)
    βi[j] = sum(result.fractions)
    volumes = copy(result.volumes)
    volumes[j] = v
    vapour_idx = result.data.vapour_idx
    flash0 = FlashResult(comps,βi,volumes,FlashData(p,T,zero(eltype(βi)),vapour_idx))
    g = first(modified_gibbs(model,flash0))
    return FlashResult(comps,βi,volumes,FlashData(p,T,g,vapour_idx))
end

#=
Stability test of a two-phase result (in the components `idx`, model `model` reduced to them): phase x, with
dᵢ = ln xᵢ + ln φᵢ(x) at its volume, in every component present in x (michelsen_phase_tpd), and phase y as a trivial
solution, so that the other existing phase is not reported as a new one (both phases share the tangent plane); and the
root check of both phases (michelsen_root_check: x on the liquid root, y on the vapour root of a vapour-liquid split or
the liquid root of a liquid-liquid one, as the flash solved them), whose trial phases (a phase on its other root) the
stability test filters out as trivial. Returns `nothing`, or (tm, w, phase of w) of the lowest-tm trial phase if
tm < MICHELSEN_TM_UNSTABLE (michelsen_test_point).
=#
function michelsen_split_tpd(model,p,T,result,idx)
    x,y = result.compositions[1][idx],result.compositions[2][idx]
    vx,vy = result.volumes[1],result.volumes[2]
    unstable = nothing
    test = michelsen_phase_tpd(model,p,T,x,vx,:liquid;trivial = [y])
    if !isempty(test.tpd)
        tm,i = findmin(test.tpd)
        tm < MICHELSEN_TM_UNSTABLE && (unstable = (tm,michelsen_test_point(model,T,x,test,i)...))
    end
    phase_y = result.data.vapour_idx == -1 ? :liquid : :vapour
    for (w,vw,phase) in ((x,vx,:liquid),(y,vy,phase_y))
        root = michelsen_root_check(model,p,T,w,vw,phase)
        root === nothing && continue
        tm = first(root)
        if tm < MICHELSEN_TM_UNSTABLE && (unstable === nothing || tm < first(unstable))
            unstable = root
        end
    end
    return unstable
end

#=
Root check of a phase w of a two-phase result, at its volume vw on the `phase` root (:liquid or :vapour) of the flash:
the other volume root at the composition of w (one volume solve), and the difference of the Gibbs energies there and
at vw, tm = g(w, other root) - g(w, vw) (reduced, per mole; modified_gibbs, as the Gibbs energy of the result). At the
tangent plane of the split, Σwᵢdᵢ = g(w, vw), so this is the tm of the trial phase "w on its other root"; a negative
one shows that w is not on its lowest-Gibbs root, and the split is unstable. Returns (tm, w, phase of w at the other
root), or `nothing` if there is no other root (not finite, or the same volume to rtol 1e-6).
=#
function michelsen_root_check(model,p,T,w,vw,phase)
    other = is_liquid(phase) ? :vapour : :liquid
    g_other,v_other = modified_gibbs(model,p,T,w,other)
    (isfinite(g_other) && isfinite(v_other) && !isapprox(v_other,vw,rtol = 1e-6)) || return nothing
    g,_ = modified_gibbs(model,p,T,w,phase,vw)
    return g_other - g,w,michelsen_root_phase(model,T,w,v_other,other)
end

#=
Stability test (tpd2) of a phase x of a result at its volume vx: dᵢ = ln xᵢ + ln φᵢ(x) at the volume root of x as the
flash returned it (`phase`, :liquid or :vapour, the root the flash solved for x, and vol0 = vx; with phase = :unknown,
a cubic would take its lowest-Gibbs root, another root than vx if x is on a metastable root). `trivial`, `lle`: see
tpd2. Every component present in x (xᵢ > 0) stays in the test (`reduced = true`), also one far below the amount at
which tpd2 otherwise leaves a component out (index_reduction, 4·eps·Σx): a phase of a split can hold all of a component
as such a trace (an alkane in a water-rich liquid, 7e-21), and without it the test has neither its dᵢ nor the trial
phase rich in it, which is the one that shows the instability. A component absent from x (xᵢ = 0, no ln xᵢ) is left out
of the test, and its trial phases come back without it (michelsen_test_point).
=#
function michelsen_phase_tpd(model,p,T,x,vx,phase;trivial = nothing,lle = false)
    lnϕx,_ = modified_lnϕ(model,p,T,x,nothing;phase,vol0 = vx)
    di = log.(x) .+ lnϕx
    all(>(0),x) && return tpd2(model,p,T,x;di,trivial,lle,reduced = true)
    idx = x .> 0
    model_x,_ = index_reduction(model,idx)
    trivial_x = trivial === nothing ? nothing : [t[idx] for t in trivial]
    return tpd2(model_x,p,T,x[idx];di = di[idx],trivial = trivial_x,lle,reduced = true)
end

#=
Stationary point i of a stability test (tpd2) of the composition x: (w, phase of w at its root). The test of a phase
with an absent component (xᵢ = 0, michelsen_phase_tpd) returns w without it: w is expanded, and the absent components
are floored so that K-values from w are finite.
=#
function michelsen_test_point(model,T,x,test,i)
    w,vw = test.compositions[i],test.volumes[i]
    if length(w) != length(x)
        w = max.(index_expansion(w,x .> 0),1e-300)
    end
    return w,michelsen_root_phase(model,T,w,vw,test.phases[i])
end

#=
Start of a new split from an existing phase wk of a two-phase result and the trial phase w of its stability test, with
the phases identified at their roots as in michelsen_stationary_split!: two liquids (all pairs with :lle) give a
liquid-liquid split (x = wk, y = w), skipped with :vle; a vapour and a liquid give a vapour-liquid split with the
liquid as x; two vapours are skipped. Returns (K = y ./ x, phases) or `nothing`.
=#
function michelsen_pair_start(wk,phase_k,w,phase_w,equilibrium)
    if is_lle(equilibrium) || (is_liquid(phase_k) && is_liquid(phase_w))
        is_vle(equilibrium) && return nothing
        return (K = w ./ wk, phases = (:liquid,:liquid))
    elseif is_vapour(phase_k) && is_vapour(phase_w)
        return nothing
    elseif is_vapour(phase_w)
        return (K = w ./ wk, phases = (:liquid,:vapour))
    else
        return (K = wk ./ w, phases = (:liquid,:vapour))
    end
end

#=
A new split replaces a converged two-phase result if it is a converged two-phase split (no failure, 0 < β < 1) with a
lower Gibbs energy, by more than 1e-9·(1 + |g|): the same split reached from another start is not a replacement.
=#
michelsen_replaces(result,new_result,new_failure) = new_failure === nothing && !any(iszero,new_result.fractions) &&
                                                    new_result.data.g < result.data.g - 1e-9*(1 + abs(result.data.g))

#=
wilson = false (internal) skips the Wilson quick decision of the stability-based flow: the split starts from the
stability test. It is used to restart a split from the Wilson K-values that collapsed to one phase.
start (internal): `nothing`, or (K, phases) of a new split that replaces the initialisation (K-values in the
components with zᵢ > 0): from a trial phase of the stability test of a converged split (michelsen_verify), or, with
`stationary = true`, from a further stationary point of the stability test of the feed after a collapse
(michelsen_collapse_retry). A collapse of that split to one phase is a failure in the stability-based flow (no retry).
from_test (internal): `nothing`, or a Ref{Bool} set to true if the split started from a stationary point of the
stability test of the feed (michelsen_stationary_split!, also after the restart of a collapsed Wilson split).
rr_init (internal): true runs the Rachford-Rice-based initialisation instead of the stability-based flow, as
`stability = false`. Used when the stability-based flow would return the feed as one phase although noncondensables or
nonvolatiles constrain the split (the stability test does not take them into account), or with :lle for a feed
without a liquid-like root (tpd2 with lle = true has no trial phase for it).
from_stage2 (internal): `nothing`, or a Ref{Bool} set to whether the returned split comes from the second-order stage
(also through the restarts and retries of this call).
min_ss_iters (internal): lower bound of the number of SS iterations (the extra round, michelsen_extra_round).
feed_test (internal): `nothing`, or a Ref that receives the stability test of the feed (the tpd2 result, in the
components with zᵢ > 0) when the returned single phase was decided by it: a stable feed (step 2), or the collapse of a
split from a stationary point with tm ≥ -1e-8 (step 5). With check_stability, michelsen_verify reuses that test.
ss_boundary (internal): `nothing`, or a Ref{Bool} set to true if the returned single phase comes from successive
substitution that converged (K tolerance met) with β on a phase boundary (michelsen_verify_single_phase).
stationary_start (internal): `nothing`, or a Ref that receives the record of the stationary point the split of this call
starts from (michelsen_initial_split!; not of the restarts and retries, which keep their own). If it holds a record on
entry, from a flash of the same feed whose Wilson quick decision found no split (the :vle retry of
tp_flash_impl_michelsen), the Wilson quick decision and the stability test of the feed are not repeated.
=#
function tp_flash_michelsen(model_full::EoSModel, p, T, z_full, method = MichelsenTPFlash(), reduced = false, equilibrium = method.equilibrium;
                            wilson = true, start = nothing, from_test = nothing, rr_init = false, from_stage2 = nothing, min_ss_iters = 0,
                            feed_test = nothing, ss_boundary = nothing, stationary_start = nothing)

    K0 = method.K0
    x0 = method.x0
    y0 = method.y0
    vol0 = start === nothing ? method.v0 : nothing #the volume guesses of an initial point belong to its phases
    K_tol = method.K_tol
    itss = max(michelsen_itss(method,model_full),min_ss_iters)
    nacc = method.nacc
    second_order = michelsen_second_order(method,model_full)
    use_opt_solver = michelsen_use_opt_solver(method)
    verbose = method.verbose

    #stability-based flow: equation-of-state models without a user-supplied initial point
    stability_flow = !rr_init && michelsen_stability(method,model_full) && isnothing(K0) && (isnothing(x0) || isnothing(y0))
    #the stability test cannot handle absent components (zᵢ = wᵢ = 0): they are removed here even when reduced = true
    expand = !reduced || ((stability_flow || start !== nothing) && any(iszero,z_full))
    if expand
        model,z_nonzero = index_reduction(model_full,z_full)
    else
        model,z_nonzero = model_full,fill(true,length(model_full))
    end
    z = z_full[z_nonzero]

    if is_vle(equilibrium) || is_unknown(equilibrium)
        phasex,phasey = :liquid,:vapour
    elseif is_lle(equilibrium)
        phasex,phasey = :liquid,:liquid
    end

    # non-in-x (noncondensables) and non-in-y (nonvolatiles) lists
    non_inx,non_iny = michelsen_non_inw(model,method)

    non_inw = (non_inx,non_iny)
    phases = (phasex,phasey)

    # components that are allowed to be in two phases
    in_equilibria = @. !non_inx & !non_iny

    if reduced && any(iszero,z)
        for i in 1:length(z)
            if iszero(z[i])
                in_equilibria[i] = false
            end
        end
    end

    # Computing the initial guess for the K vector
    TT = Base.promote_eltype(model,p,T,z)
    x = similar(z,TT)
    y = similar(z,TT)
    x .= z
    y .= z
    K,lnK = similar(x),similar(x)
    dlnϕ_cache = ∂lnϕ_cache(model, p, T, x, Val{false}())
    _0,_1 = zero(TT),one(TT)
    # Setting the initial guesses for volumes: NaN for no guess (no v0, or a `nothing` entry of v0), which the volume
    # solvers treat as `nothing`, so that volx and voly keep one type through the iterations; a partial guess is kept
    nan = _0/_0
    volx = vol0 === nothing || vol0[1] === nothing ? nan : vol0[1]
    voly = vol0 === nothing || vol0[2] === nothing ? nan : vol0[2]
    RR = RachfordRice.RachfordRiceResidual(K,z,non_inx,non_iny)
    wilson_split = false #stability flow: the split starts from the Wilson quick decision, not from the stability test
    #stability flow: the stationary point the split starts from (michelsen_initial_split!)
    st_start = stationary_start === nothing ? Ref{Any}(nothing) : stationary_start
    if start !== nothing
        #new split from a trial phase of the stability test of a converged split (michelsen_verify), or from a further
        #stationary point of the stability test of the feed after a collapse (michelsen_collapse_retry, `stationary`:
        #with ss_iters = 0 its first composition step is part of the initial point, as for the first such split below)
        K .= start.K
        lnK .= log.(K)
        phases = start.phases
        phasex,phasey = phases
        get(start,:stationary,false) && itss == 0 && (itss = 1)
        verbose && @info "new split from a trial phase of a stability test, phases $phases"
    elseif !isnothing(K0)
        #K0 should be the same size as the input model
        check_arraysize(model_full,K0)
        K .=  @view K0[z_nonzero]
        lnK .= log.(K)
        verbose && @info "K0 already provided"
    elseif !isnothing(x0) && !isnothing(y0)
        check_arraysize(model_full,x0)
        check_arraysize(model_full,y0)
        x .= @view(x0[z_nonzero])
        y .= @view(y0[z_nonzero])
        x ./= sum(x)
        y ./= sum(y)
        lnK .= log.(y ./ x)
        lnK,volx,voly,_ = update_K!(lnK,model,p,T,x,y,z,nothing,(volx,voly),phases,non_inw,dlnϕ_cache)
        K .= exp.(lnK)
        verbose && @info "x0,y0 provided, calculating K0 via Clapeyron.update_K!"
    elseif stability_flow
        stable_test = Ref{Any}(nothing)
        single_phase,phases,w,v_init = michelsen_initial_split!(K,lnK,model,p,T,z,phases,equilibrium,dlnϕ_cache,method;wilson,
                                                                stationary_start = st_start,stable_test)
        if single_phase && (any(non_inx) || any(non_iny) || (is_lle(equilibrium) && is_vapour(phases[1])))
            #the stability test is unconstrained: with noncondensables/nonvolatiles a stable feed is not the answer.
            #With :lle, tpd2 has no liquid trial phase for a feed without a liquid-like root, which does not prove the
            #feed stable. Both continue with the Rachford-Rice-based initialisation, as with stability = false.
            verbose && @info "feed stable by the stability test, but noncondensables/nonvolatiles constrain the split or :lle has no liquid feed root: Rachford-Rice-based initialisation."
            x,y,β,vols,lle = tp_flash_michelsen(model,p,T,z,method,true,equilibrium;rr_init = true,from_stage2)
            return michelsen_output(x,y,β,vols,lle,z_nonzero,expand)
        elseif single_phase
            #stable feed: it is the active phase, in x (β = 0) on a liquid root and in y (β = 1) on a
            #vapour root; the incipient phase w (lowest-tm stationary point of the stability test, or z) takes the other
            β,vols = michelsen_feed_phase!(x,y,z,w,phases[1],v_init)
            feed_test === nothing || (feed_test[] = stable_test[])
            return michelsen_output(x,y,β,vols,is_liquid(phasex) && is_liquid(phasey),z_nonzero,expand)
        end
        phasex,phasey = phases
        wilson_split = w === nothing
        from_test === nothing || (from_test[] = !wilson_split)
        #a split from a stationary point is built around its first composition step (Kᵢ = φᵢ(x)/φᵢ(y) at the
        #stationary point; the Rachford-Rice root of the initial K-values is the incipient phase itself, β = 0 or 1):
        #with ss_iters = 0 that step is part of the initial point, as the first SS iteration
        if !wilson_split && itss == 0
            verbose && @info "ss_iters = 0: the composition step from the stationary point is part of the initial point."
            itss = 1
        end
    elseif is_vle(equilibrium) || is_unknown(equilibrium)
        # VLE correlation for K
        verbose && @info "K0 calculated via pure VLE correlation"
        tp_flash_K0!(K,model,p,T,z,dlnϕ_cache)
        phasex = :liquid
        phasey = :vapour
        phases = (:liquid,:vapour)
        #if we can't predict K, we use lle
        if is_unknown(equilibrium)
            Kmin,Kmax = extrema(RR)
            if Kmax < 1 #only try LLE if the VLE K0 suggests only liquid phase
                verbose && @info "VLE correlation failed, trying LLE initial point."
                tpd_cache0 = similar(K),similar(K),similar(K),similar(K),Ref(_0),dlnϕ_cache
                K_lle = K0_lle_init(model,p,T,z,tpd_cache0;reduced)
                if any(!isone,K_lle) #only use LLE result if actually exists
                    K .= K_lle
                    phasey = :liquid
                    phases = (:liquid,:liquid)
                end
                lnK .= log.(K)
            end
        end
        lnK .= log.(K)
       # volx,voly = NaN*_1,NaN*_1
    else
        verbose && @info "K0 calculated via LLE initial point (tpd)"
        tpd_cache1 = similar(K),similar(K),similar(K),similar(K),Ref(_0),dlnϕ_cache
        K .= K0_lle_init(model,p,T,z,tpd_cache1;reduced)
        lnK .= log.(K)
        phasey = :liquid
        phases = (:liquid,:liquid)
    end
    verbose && @info "K0 = $K"
    # Initial guess for phase split
    status = RachfordRice.rr_status(RR,K_tol = K_tol)
    status0 = status
    #=
    TREND bubble/dew initialization
    Maybe initial K values overshoot the actual phase split.
    if the initial K values generate a single phase result, but we can split the K into two compositions (Kmin < 1 or Kmax > 1)
    then we start at the bubble (or dew conditions)
    =#

    if status == RRLiquid || status == RRVapour
        bubble = status == RRLiquid
        if !rr_feasible(RR)
            β = rr_feasibility_projection!(RR,z,bubble;verbose = verbose)
            x,y = update_rr!(K,β,z,x,y,non_inx,non_iny)
        else
            β = bubble ? _0 : _1
        end
        status = RREq
        βsgn = ifelse(bubble,1,-1)
        β += βsgn*eps(eltype(β))
        β_result = RachfordRiceResult(β)
    elseif status == RREq
        β_result = rachfordrice(RR; K_tol, verbose)
        β = β_result.V
    else
        β = _0/_0
        β_result = RachfordRiceResult(β)
    end

    verbose && @info "initial vapour fraction = $β"

    if status != RREq
        verbose && @info "initial point is single-phase (does not satisfy Rachford-Rice constraints). Exiting early"
        exit_early = true
    else
        exit_early = false
    end
        # Stage 1: Successive Substitution
    error_lnK = _1
    it = 0
    itacc = 0

    if nacc != 0
        lnK3,lnK4,lnK5,K_dem,lnK_dem = similar(lnK),similar(lnK),similar(lnK),similar(lnK),similar(lnK)
        x_dem,y_dem = similar(x),similar(y)
    else
        lnK3,lnK4,lnK5,K_dem,lnK_dem = lnK,lnK,lnK,lnK,lnK
        x_dem,y_dem = x,y
    end

    lnK_old = similar(lnK)
    eq_idx = findall(in_equilibria) #the same views as indexing with in_equilibria, without a new index vector per iteration
    β_old = typemax(TT)
    gibbs = one(_1)
    gibbs_dem = one(_1)
    vcache = Ref((_1, _1))
    verbose && @info "_____________________________________________________________________________________
      iter  status     β                error_lnK        K"
    while !exit_early && (error_lnK > K_tol || abs(β_old-β) > 1e-9) && it < itss && status in (RREq,RRLiquid,RRVapour)
        it += 1
        itacc += 1
        lnK_old .= lnK
        β_old = β

        x,y = update_rr!(x,y,RR,β_result)

        # Updating K's
        lnK,volx,voly,gibbs = update_K!(lnK,model,p,T,x,y,z,β,(volx,voly),phases,non_inw,dlnϕ_cache)
        vcache[] = (volx,voly)
        # acceleration step
        if itacc == (nacc - 2)
            lnK3 .= lnK
        elseif itacc == (nacc - 1)
            lnK4 .= lnK
        elseif itacc == nacc
            itacc = 0
            lnK5 .= lnK
            # acceleration using DEM (1 eigenvalues)
            lnK_dem = dem!(lnK_dem, lnK5, lnK4, lnK3)
            K_dem .= exp.(lnK_dem)

            RR_dem = RachfordRiceResidual(K_dem,z,non_inx,non_iny)
            β_dem_result = rachfordrice(RR_dem, β; K_tol, verbose)
            β_dem = β_dem_result.V
            x_dem,y_dem = update_rr!(x_dem,y_dem,RR_dem,β_dem_result)
            lnK_dem,volx_dem,voly_dem,gibbs_dem = update_K!(lnK_dem,model,p,T,x_dem,y_dem,z,β_dem,(volx,voly),phases,non_inw,dlnϕ_cache)
            # only accelerate if the Gibbs energy is reduced
            if gibbs_dem < gibbs
                lnK .= lnK_dem
                volx = _1 * volx_dem
                voly = _1 * voly_dem
                vcache[] = (volx,voly)
                β = _1 * β_dem
            end
        end
        K .= exp.(lnK)
        β_result = rachfordrice(RR, β; K_tol, verbose)
        β = β_result.V
        status = β_result.status
        verbose && @info "$(__pad_val(it,4))  $(__pad_val(status,10)) $(__pad_val(β,16)) $(__pad_val(error_lnK,16)) $(repr(K,context = :compact => true))"
        if isnan(β) && status != RRTrivial
            #try to save K? basically damping
            K .= 0.5 * K .+ 0.5 * y ./ x
            β_result = rachfordrice(RR, β; K_tol, verbose)
            β = β_result.V
            status = β_result.status
        end

        # Computing error
        # error_lnK = sum((lnK .- lnK_old).^2)
        error_lnK = dnorm(@view(lnK[eq_idx]),@view(lnK_old[eq_idx]),1)
    end

    verbose && it > 0 && @info "$it SS iterations done, error(lnK) = $error_lnK"

    if it > 0 && !isnan(β)
        # single composition update with the (possibly projected) β
        x, y = update_rr!(x,y,RR,β_result)
    end

    #stability flow: Rachford-Rice projects a root next to a phase boundary onto β = 0 or 1 exactly and keeps the status
    #RREq. If SS stops there unconverged, the second-order stage would start from no vapour (or no liquid) amounts: the
    #split has collapsed to one phase (see below). An SS converged on the boundary keeps its single-phase result.
    stage2 = error_lnK > K_tol && it == itss && status == RREq && use_opt_solver
    ss_collapsed = stability_flow && stage2 && (iszero(β) || isone(β))
    from_stage2 === nothing || (from_stage2[] = stage2 && !ss_collapsed)
    verbose && ss_collapsed && @info "successive substitution ended on the phase boundary (β = $β): the split collapsed to one phase."

    # Stage 2: Minimization of Gibbs energy
    if stage2 && !ss_collapsed
        verbose && @info "$error(lnK) > $K_tol, solving via non-linear system"
        if it == 0 && michelsen_eos(model)
            #ss_iters = 0: no SS step has built x and y from the K-values. Start from the Rachford-Rice split of the
            #initial K-values, not from x = y = z (the trivial solution, where the gradient vanishes)
            x,y = update_rr!(x,y,RR,β_result)
        end

        if second_order && michelsen_eos(model) && all(in_equilibria)
            #=
            equation-of-state models, every component in both phases: Newton's method on the Gibbs energy in the mole
            numbers of both phases, with the dependent phase of each component in the phase holding most of it
            (michelsen_newton_stage!). It overwrites x and y; the volumes of its last iterate go to vcache. The
            convergence check of the result is michelsen_converged (tp_flash_michelsen_result).
            =#
            vcache[] = michelsen_newton_stage!(model,p,T,z,x,y,β,(volx,voly),phases,verbose)
        else
            nx = similar(K)
            ny = similar(K)
            ny_var0 = y[in_equilibria] * β
            update_nxy!(nx,ny,ny_var0,z,non_inx,non_iny)
            in_eq = (in_equilibria,non_inx,non_iny)
            caches = (nx,ny,vcache,dlnϕ_cache,in_eq,phases)
            flash_obj = michelsen_optimization_obj(model,p,T,z,caches)
            ub = similar(ny_var0)
            ub .= @view z[in_equilibria]
            lb = similar(ny_var0)
            lb .= 0
            if second_order && michelsen_eos(model)
                #=
                equation-of-state models with a component kept out of a phase (noncondensables, nonvolatiles) or absent
                from the feed (zᵢ = 0 in a flash without index reduction), which michelsen_newton_stage! does not take:
                Newton's method in the vapour mole numbers with a modified Cholesky step
                (PositiveFactorizations: a hessian that is not positive definite is made so, so the step is a descent
                direction), within the bounds 0 < nᵥ < z (BoundedLineSearch shortens the step to 0.99 of the distance to a
                bound) and with Armijo backtracking, so every accepted step lowers G. If the line search fails, the
                optimizer stops at the last accepted point. The gradient is ln fᵢ(y) - ln fᵢ(x) at the volumes of that
                point: convergence on max|Δln f| <= g_abstol. A stop above g_abstol is the noise floor of G: the line
                search cannot see a decrease of about |g|²/(2λ) below the evaluation noise of G, which is about 1e-15 for
                cubics (|g| ~ 1e-9 to 1e-8 near a critical point) but about 1e-12 for PC-SAFT, where G from the value
                evaluations of the line search and from the hessian evaluation differ at that level (the Newton stage
                stops at 5.6e-6 on a PC-SAFT vapour-liquid split). michelsen_newton_polish! continues on the
                gradient below 1e-4: above the PC-SAFT floor with a margin of about 20. What bounds a polish started that
                far out is its G guard (no step may raise G by more than 1e-12·(1 + |G|), the noise level), not the gate.
                lnf_err and polish_steps are diagnostics of this branch only; the convergence check of the result is
                michelsen_converged (tp_flash_michelsen_result).
                Each Newton system is scaled before its factorization (michelsen_scaled_linsolve!), with a scale fixed by
                the feed (michelsen_newton_scaling).
                =#
                opt_options = OptimizationOptions(g_abstol = 1e-10,f_abstol = 0.0,f_reltol = 0.0,maxiter = 100)
                s = michelsen_newton_scaling(ub)
                linsolve = (d,H,b) -> michelsen_scaled_linsolve!(d,H,b,s)
                sol = Solvers.optimize(flash_obj, ny_var0, LineSearch(Newton(;linsolve),Solvers.BoundedLineSearch(lb,ub)),opt_options)
                ny_var = Solvers.x_sol(sol)
                lnf_err = norm(sol.info.∇fz,Inf) #max|Δln f| at ny_var
                polish_steps = 0
                if opt_options.g_abstol < lnf_err < 1e-4
                    ny_var,lnf_err,polish_steps = michelsen_newton_polish!(flash_obj,copy(ny_var),lb,ub,opt_options.g_abstol,linsolve)
                end
                verbose && @info "second-order stage: $(sol.info.iter) Newton iterations, $polish_steps polish steps, max|Δln f| = $lnf_err"
            else
                opt_options = OptimizationOptions(f_abstol = 0.0,f_reltol = 0.0,g_reltol = K_tol,g_abstol = 1e-8,maxiter = 100)
                if second_order
                    sol = Solvers.optimize(flash_obj, ny_var0, LineSearch(Newton2(ny_var0),Solvers.BoundedLineSearch(lb,ub)),opt_options)
                else
                    sol = Solvers.optimize(flash_obj, ny_var0, LineSearch(Solvers.BFGS(),Solvers.BoundedLineSearch(lb,ub,0.75,Static(1.0))),opt_options)
                end
                ny_var = Solvers.x_sol(sol)
            end
            #= TODO: do something with the values of the optimization procedure
            if abs(sol.info.fx) <= 4*eps(eltype(K))

            elseif sol.info.fx > sol.info.f0 + 4*eps(eltype(K))

            end =#
            update_nxy!(nx,ny,ny_var,z,non_inx,non_iny)
            x .= nx ./ sum(nx)
            y .= ny ./ sum(ny)
        end
        K .= y ./ x
        β_result = rachfordrice(RR; verbose, K_tol)
        β = β_result.V
    end

    #stability flow (Michelsen & Mollerup 2007, p. 267): a split that collapsed to one phase during SS (also onto a
    #phase boundary, ss_collapsed) or the second-order stage is not reported as single phase unless a stability test
    #says the feed is stable (to the tolerance of the verification, tm ≥ -1e-8, for a split from a stationary point).
    #A split from a stationary point that breaks down instead (β = NaN, e.g. NaN K-values after its first SS step from
    #a β projected onto 0) is treated as collapsed.
    split_failed = stability_flow && !wilson_split && isnan(β)
    verbose && split_failed && @info "the split broke down (β = NaN): treated as a collapse to one phase."
    if stability_flow && (ss_collapsed || split_failed || status == RRTrivial || β_result.status in (RRTrivial,RRLiquid,RRVapour))
        if wilson_split
            #the Wilson split had ΔG < 0: test the feed, restart once from its stationary point (or return its single phase)
            verbose && @info "split from the Wilson K-values collapsed to one phase, restarting from the stability test."
            x,y,β,vols,lle = tp_flash_michelsen(model,p,T,z,method,true,equilibrium;wilson = false,from_test,from_stage2,feed_test)
            return michelsen_output(x,y,β,vols,lle,z_nonzero,expand)
        else
            st = st_start[]
            if st !== nothing && st.tm >= MICHELSEN_TM_UNSTABLE
                #the stationary point is less than the verification threshold (michelsen_verify) below the tangent plane
                #of the feed: the feed is stable to that tolerance. It is returned as one phase, as a stable feed (with
                #the phase labels of `equilibrium`), with the stationary point as its incipient phase. With
                #noncondensables/nonvolatiles, as for a stable feed: the constrained Rachford-Rice-based initialisation.
                verbose && @info "split from a stationary point with tm = $(st.tm) ≥ $MICHELSEN_TM_UNSTABLE collapsed to one phase: the feed is one phase."
                if any(non_inx) || any(non_iny)
                    x,y,β,vols,lle = tp_flash_michelsen(model,p,T,z,method,true,equilibrium;rr_init = true,from_stage2)
                    return michelsen_output(x,y,β,vols,lle,z_nonzero,expand)
                end
                β,vols = michelsen_feed_phase!(x,y,z,w,st.phase,(volume(model,p,T,z,phase = st.phase),v_init))
                feed_test === nothing || (feed_test[] = st.test)
                return michelsen_output(x,y,β,vols,is_lle(equilibrium),z_nonzero,expand)
            end
            #the split started at a stationary point with tm < -1e-8: the feed is unstable, so one phase is not an answer.
            #New splits from the next stationary points of the same stability test, then from the Rachford-Rice-based
            #initialisation (michelsen_collapse_retry). A split from `start` (st === nothing) is not retried.
            if st !== nothing
                retry = michelsen_collapse_retry(model,p,T,z,method,equilibrium,st,wilson,from_stage2)
                retry === nothing || return michelsen_output(retry...,z_nonzero,expand)
            end
            verbose && @info "split from the stationary point of the stability test collapsed to one phase: no converged result."
            nan = _0/_0
            x .= z ./ sum(z)
            y .= x
            return michelsen_output(x,y,nan,(nan,nan),is_liquid(phasex) && is_liquid(phasey),z_nonzero,expand)
        end
    end
verbose &&
@info "_____________________________________________________________________________________
      Final K values:        $K
      Final vapour fraction: $β

"

    #convergence checks. Equation-of-state models (michelsen_checked): the full check of a two-phase result is
    #michelsen_converged, in tp_flash_michelsen_result (which also reports a failed material balance). Other models:
    #the material balance only (TODO, the full check seems to fail with activity models).
    checked = michelsen_checked(method,model_full)
    status = β_result.status
    final_status = status
    verbose && status != RREq && @info "result is single-phase (does not satisfy Rachford-Rice constraints)."
    vx,vy = vcache[]
    #@show vx,vy
    #maybe azeotrope, do nothing in this case
    if abs(vx - vy) > sqrt(max(abs(vx),abs(vy))) && status != RREq
        verbose && @info "trivial result but different volumes (maybe azeotrope?)"
        final_status = RREq
    elseif status == RRTrivial
        verbose && @info "procedure converged to trivial K-values, checking initial conditions to see if resulting phase is liquid or vapour."
        status0 == RRLiquid && (final_status = RRLiquid)
        status0 == RRVapour && (final_status = RRVapour)
        x .= z
        y .= z
    elseif status == RREq && β <= eps(eltype(β))
        final_status = RRLiquid
    elseif status == RREq && β >= one(β) - eps(eltype(β))
        final_status = RRVapour
    elseif !checked && !material_balance_rr_converged((x,y),z,β) #material balance failed
        verbose && @info "material balance failed."
        final_status = RRFailure
    end
    #successive substitution converged with β on a phase boundary (no second-order stage: error_lnK ≤ K_tol)
    ss_boundary === nothing || (ss_boundary[] = error_lnK <= K_tol && status == RREq && final_status in (RRLiquid,RRVapour))

    verbose && final_status == RRLiquid && @info "procedure converged to a single liquid phase."
    verbose && final_status == RRVapour && @info "procedure converged to a single vapour phase."

    if final_status != RREq
        _0 = zero(eltype(x))
        _1 = one(eltype(x))
        if final_status == RRLiquid
            β = _0
            x .= z
            vx = volume(model,p,T,z,phase = :liquid, vol0 = vx)
            if status == RRTrivial
                y .= z
                vy = vx
            end
        elseif final_status == RRVapour
            β = _1
            y .= z
            vy = volume(model,p,T,z,phase = :vapour, vol0 = vy)
            if status == RRTrivial
                x .= z
                vx = vy
            end
        elseif final_status == RRFailure
            #TODO: how do we decide a phase here? couldn't find a combination of EoS + conditions that reach this.
            #if !_is_positive(@view(K[in_equilibria]))
            β = _0/_0
            vz = _0/_0
            x .= z
            y .= z
            vx,vy = vz,vz
        end
    end

    #the incipient phase of a single-phase result is not normalized by the RR update
    x ./= sum(x)
    y ./= sum(y)

    #activity models don't need volume calculations for the flash calculation.
    #but we return volumes, so we calculate those at the end.

    iszero(vx) && model isa PTFlashWrapper && is_liquid(phasex) && (vx = oftype(vx,volume(model,p,T,x,phase = phasex)))
    iszero(vy) && model isa PTFlashWrapper && is_liquid(phasey) && (vy = oftype(vy,volume(model,p,T,y,phase = phasey)))

    tp_flash_lle = is_liquid(phasex) && is_liquid(phasey)
    return michelsen_output(x,y,β,(vx,vy),tp_flash_lle,z_nonzero,expand)
end

#output tuple of tp_flash_michelsen, with the compositions expanded to the full model if it was index-reduced
function michelsen_output(x,y,β,vols,lle,z_nonzero,expand)
    if expand
        x = index_expansion(x,z_nonzero)
        y = index_expansion(y,z_nonzero)
    end
    return x,y,β,vols,lle
end

#=
Single phase of the stability-based flow: the feed z is the active phase, in x (β = 0) on a liquid root and in y
(β = 1) on a vapour root (`phase_z`, the phase of the feed root); the incipient phase w takes the other.
v = (volume of z, volume of w). Overwrites x and y; returns (β, (volume of x, volume of y)).
=#
function michelsen_feed_phase!(x,y,z,w,phase_z,v)
    vz,vw = v
    if is_vapour(phase_z)
        x .= w ./ sum(w)
        y .= z ./ sum(z)
        return one(eltype(x)),(vw,vz)
    else
        x .= z ./ sum(z)
        y .= w ./ sum(w)
        return zero(eltype(x)),(vz,vw)
    end
end

#=
Retry after the collapse to one phase of a split from a stationary point of the stability test of the feed with
tm < -1e-8 (procedure step 5; the feed is unstable). `st`: see michelsen_stationary_split! (the stability test `test`,
the index `i` of the stationary point the split started from, the phase of the feed root). New splits, each started
once: from the next stationary points of the same test in increasing tm, each with tm < -1e-8 (by the rules of
michelsen_stationary_split!, a liquid-liquid one skipped with :vle), as `start` splits, whose own collapse is a failure
(no further retry); then from the Rachford-Rice-based initialisation (rr_init, as with stability = false: Wilson
K-values), except when this stability test is the restart after a collapsed split from the Wilson K-values
(wilson = false). Returns the output of tp_flash_michelsen for the first new split that converges (two phases and the
convergence check, michelsen_convergence), or `nothing`. That split came from the stability test, so it is verified
afterwards (michelsen_verify, step 7). `from_stage2`: passed to the new splits (see tp_flash_michelsen).
=#
function michelsen_collapse_retry(model,p,T,z,method,equilibrium,st,wilson,from_stage2)
    test,verbose = st.test,method.verbose
    lnf_tol = michelsen_lnf_tol(method)
    K = similar(z,Base.promote_eltype(model,p,T,z))
    for j in (st.i + 1):length(test.tpd)
        test.tpd[j] < MICHELSEN_TM_UNSTABLE || break #tpd2 sorts the stationary points by tm
        w,vw = test.compositions[j],test.volumes[j]
        phases = michelsen_stationary_K!(K,z,w,st.phase,michelsen_root_phase(model,T,w,vw,test.phases[j]),equilibrium)
        phases === nothing && continue
        verbose && @info "retry from the stationary point with tm = $(test.tpd[j]) at w = $w, phases $phases"
        split = tp_flash_michelsen(model,p,T,z,method,true,equilibrium;start = (K = K,phases = phases,stationary = true),from_stage2)
        michelsen_split_converged(model,p,T,z,split,lnf_tol) && return split
    end
    wilson || return nothing
    verbose && @info "retry from the Rachford-Rice-based initialisation (Wilson K-values)"
    split = tp_flash_michelsen(model,p,T,z,method,true,equilibrium;rr_init = true,from_stage2)
    michelsen_split_converged(model,p,T,z,split,lnf_tol) && return split
    return nothing
end

#`split`, the output (x, y, β, volumes, lle) of tp_flash_michelsen, is a two-phase split that passes the convergence check
function michelsen_split_converged(model,p,T,z,split,lnf_tol)
    x,y,β,vols,lle = split
    0 < β < 1 || return false
    failure,_,_ = michelsen_convergence(model,p,T,z,x,y,β,vols,(:liquid,lle ? :liquid : :vapour),lnf_tol)
    return failure === nothing
end

#=
Second-order stage of tp_flash_michelsen for equation-of-state models when every component is in both phases (no
noncondensables or nonvolatiles, every zᵢ > 0): Newton's method on the Gibbs energy in the mole numbers of the two
phases, with the dependent phase of each component in the phase holding most of it (multiphase_newton! with x and y,
merge = false; Michelsen 1982b, pp. 29-30, eqs. (14)-(18); Michelsen & Mollerup 2007, ch. 11, eqs. (27)-(32),
pp. 289-290; Hammer 2025, eq. (31)). The amount of a component in the phase where it is a trace is then a variable
itself. In the vapour mole numbers (the stage of a split with noncondensables or nonvolatiles), a liquid trace is zᵢ
minus its vapour amount, lost to rounding below about 1e-15, and the ideal curvature of a trace with the fixed scale
sqrt(zᵢ) sets the pivot tolerance of the modified Cholesky factorization above the pivots of the major components
(the scale of multiphase_newton_scaling! is capped).
Start: the amounts (1 - β)·Σz·xᵢ and β·Σz·yᵢ (the dependent amounts from the material balance), the volumes `vols` of
x and y (NaN: none), and the phase labels `phases` of the flash, the roots on which successive substitution solved
the volumes and on which the convergence check solves them again (for a cubic whose volume is solved from the cached
T-data of the ∂lnϕ_cache, the label selects the root). Tolerance max|Δln f| ≤ 1e-10 and at most 100 iterations. x and y are overwritten with the compositions of the last accepted iterate (unchanged after an invalid
start); returns its volumes. The caller takes K = y/x and β from Rachford-Rice; the convergence check of the result
decides (michelsen_converged).
=#
function michelsen_newton_stage!(model,p,T,z,x,y,β,vols,phases,verbose)
    S = sum(z)
    comps = [x,y] #written in place by multiphase_newton!
    βk = [(1 - β)*S,β*S]
    vk = promote_type(typeof(vols[1]),typeof(vols[2]),eltype(x))[vols[1],vols[2]]
    labels = [phases[1],phases[2]]
    out = multiphase_newton!(model,p,T,z,comps,βk,vk,labels;g_abstol = 1e-10,maxiter = 100,second_order = true,merge = false)
    verbose && @info "second-order stage: $(out.iters) Newton iterations, $(out.converged ? "converged" : "not converged"), max|Δln f| = $(out.lnf_err)"
    return vk[1],vk[2]
end

#=
Gradient-merit polish of the safeguarded Newton stage of tp_flash_michelsen in the vapour mole numbers (equation-of-state
models with noncondensables or nonvolatiles; multiphase_newton! has the same polish). Near the
solution G is flat to its evaluation noise: the decrease of a Newton step, about |g|²/(2λ) (λ a hessian eigenvalue),
falls below the noise of G once max|Δln f| ≈ sqrt(noise·λ): 1e-9 to 1e-8 close to a critical point for cubics (noise
~1e-15, small λ), about 5e-6 for PC-SAFT (noise ~1e-12). The Armijo test then rejects every step on noise. G cannot
rank the steps there, the gradient (the fugacity differences) still can. So: up to `maxsteps` full Newton steps with
the same modified Cholesky hessian (`linsolve`, the scaled solve of the Newton stage), kept inside the bounds as
BoundedLineSearch does (0.99 of the distance to a bound), each accepted only if it lowers max|Δln f| and does not
raise G by more than 1e-12·(1 + |G|), the noise level; stop at g_abstol or at the first step that is not accepted.
The G guard keeps the polish from carrying the split uphill (towards a saddle or the trivial solution).
`obj` is the in-place objective of michelsen_optimization_obj, `x` (overwritten) the vapour mole numbers.
Returns (x, max|Δln f| at x, accepted steps). The objective's volume cache is left at x.
=#
function michelsen_newton_polish!(obj,x,lb,ub,g_abstol,linsolve = NLSolvers.positive_linsolve,maxsteps = 3)
    n = length(x)
    g,H = similar(x),similar(x,(n,n))
    d,x_new,g_new = similar(x),similar(x),similar(x)
    fx,_,_ = obj.fgh(g,H,x)
    err = norm(g,Inf)
    steps = 0
    while steps < maxsteps && err > g_abstol
        linsolve(d,H,-g) #factorizes H in place
        α = Solvers.find_alpha_bounds(x,d,lb,ub)
        x_new .= x .+ α .* d
        fx_new,_,_ = obj.fgh(g_new,H,x_new)
        err_new = norm(g_new,Inf)
        if !(err_new < err) || fx_new > fx + 1e-12*(1 + abs(fx))
            obj.f(x) #back to the volumes of x
            break
        end
        x .= x_new
        g .= g_new
        fx = fx_new
        err = err_new
        steps += 1
    end
    return x,err,steps
end

#=
Scaling of the Newton systems of the second-order stage in the vapour mole numbers (equation-of-state models with
noncondensables or nonvolatiles; the base of the capped scale of multiphase_newton_scaling!): sᵢ = sqrt(zᵢ), `z` the feed
amounts of the components in equilibrium (sᵢ = 1 where sqrt(zᵢ) is not a positive finite number). The ideal-mixture
part of the hessian of G in the vapour amounts v is zᵢ/(lᵢvᵢ)δᵢⱼ - 1/L - 1/V (lᵢ = zᵢ - vᵢ), built on the ideal term
of the approximate Jacobian of Michelsen & Mollerup (2007) [3, ch. 10, eqs. (14) and (38)]. Scaled, its diagonal is
zᵢ²/(lᵢvᵢ) = zᵢ²/(xᵢyᵢβ(1-β)) (Σz = 1): of order 1/(β(1-β)) for a component whose mole fractions in both phases are
of the order of its feed fraction, a trace component included. Unscaled, a trace (zᵢ = 1e-15: zᵢ/(lᵢvᵢ) ~ 1e15) sets the largest
element, to which the modified Cholesky factorization relates its pivot tolerance (10·n·eps·max|H|), and the pivots
of the other components were replaced. The scale does not depend on the iterate: a scale from the phase amounts,
sqrt(lᵢvᵢ/zᵢ), shrinks at a start on a phase boundary (β ≈ 0 or 1) and with it the curvature along the amount of the
incipient phase, below that tolerance, so that Newton cannot leave the boundary.
=#
function michelsen_newton_scaling(z)
    s = similar(z)
    for i in eachindex(z)
        si = sqrt(max(z[i],zero(z[i])))
        s[i] = isfinite(si) && si > 0 ? si : one(si)
    end
    return s
end

#=
Newton step d from H d = b, solved as (S H S)(S⁻¹d) = S b with S = diag(s) (michelsen_newton_scaling) and the modified
Cholesky factorization of S H S (NLSolvers.positive_linsolve). With an unmodified factorization this is the Newton step
of H itself; the scaling only changes which pivots the factorization modifies. Overwrites H; returns d.
=#
function michelsen_scaled_linsolve!(d,H,b,s)
    H .= s .* H .* transpose(s)
    d .= s .* b
    NLSolvers.positive_linsolve(d,H,d)
    d .= s .* d
    return d
end

#Bool vectors over the components of model: not allowed in x (noncondensables), not allowed in y (nonvolatiles)
function michelsen_non_inw(model,method)
    model_components = component_list(model)
    non_inx = comps_in_equilibria(model_components,method.noncondensables)
    non_inx .= (!).(non_inx)
    non_iny = comps_in_equilibria(model_components,method.nonvolatiles)
    non_iny .= (!).(non_iny)
    return non_inx,non_iny
end

"""
    michelsen_initial_split!(K,lnK,model,p,T,z,phases,equilibrium,dlnϕ_cache,method;wilson = true,stationary_start = nothing,stable_test = nothing)

Stability-based initialisation of the two-phase flash for equation-of-state models (Michelsen 1982b;
Michelsen & Mollerup 2007, ch. 10, pp. 265-267). `z` must not contain absent components.

1. Quick decision (skipped for `equilibrium = :lle` or `wilson = false`): Wilson K-values, then three successive
   substitution steps with Rachford-Rice. If the Gibbs energy of the split is below that of the feed, there are two
   phases and the split continues from these K-values.
2. Otherwise, a stability test of the feed (`tpd2`, with `lle = true` for `:lle`). Stable: single phase, with the
   lowest-tm non-trivial stationary point as its incipient phase. Unstable: the K-values come from the stationary
   point `w` with the lowest tm, as an incipient phase of the feed (see `michelsen_stationary_split!`).

`phases` are the phases (x, y) of the flash for `equilibrium`, `(:liquid,:vapour)` unless `:lle`.
Returns `(single_phase, phases, w_incipient, v_incipient)`:
- two phases: `K`, `lnK` hold the initial K-values and `phases` the phases of x and y. `w_incipient`, `v_incipient`
  are the stationary point and its molar volume, or `nothing, nothing` when the quick decision found the split.
- single phase: `phases = (phase, phase)` with the phase of the feed root; `w_incipient` is the incipient phase (the
  feed itself if the stability test found no non-trivial stationary point) and `v_incipient = (v_feed, v_w)`.

`stationary_start`: `nothing`, or a `Ref` that receives `(tm = tm, phase = phase_z, test = test, i = i,
stationary = st)` when the split starts from a stationary point of the stability test: its tm, the phase of the feed
root, the result of the stability test (`tpd2`), the index of that stationary point in it (for the retry after a
collapse, `michelsen_collapse_retry`) and the lowest-tm stationary point of the test (`tpd2`'s `stationary`). If it
holds such a record on entry, from a flash of the same feed (`z`, `p`, `T`, model) whose quick decision found no split
(the `:vle` retry of `tp_flash_impl_michelsen`), and `equilibrium` is not `:lle`, the quick decision would find no
split again (the same Wilson K-values, steps and phases `(:liquid,:vapour)`): it is skipped, and the stability test of
the record is used instead of a new one (`michelsen_stationary_split!`).
`stable_test`: `nothing`, or a `Ref` that receives the result of the stability test (`tpd2`) when it finds the feed
stable (single phase).
"""
function michelsen_initial_split!(K,lnK,model,p,T,z,phases,equilibrium,dlnϕ_cache,method;wilson = true,stationary_start = nothing,
                                  stable_test = nothing)
    previous_test = stationary_start !== nothing && stationary_start[] !== nothing && !is_lle(equilibrium)
    previous_test && method.verbose && @info "Wilson quick decision and stability test of the feed: from the previous flash of this feed."
    if wilson && !is_lle(equilibrium) && !previous_test
        if michelsen_wilson_split!(K,lnK,model,p,T,z,phases,michelsen_non_inw(model,method),dlnϕ_cache,method.K_tol,method.verbose)
            return false,phases,nothing,nothing
        end
    end
    return michelsen_stationary_split!(K,lnK,model,p,T,z,equilibrium,dlnϕ_cache,method.verbose;stationary_start,stable_test)
end

#=
Quick decision (Michelsen & Mollerup 2007, p. 266): Wilson K-values and three SS steps with Rachford-Rice.
Returns true if the third split has a reduced Gibbs energy below the feed's by more than the noise floor
TPD_TM_FLOOR: that split proves the feed unstable, and K, lnK hold the K-values after the third step. Returns false
when a step has no Rachford-Rice root in (0,1) or the split does not lower the Gibbs energy.
=#
function michelsen_wilson_split!(K,lnK,model,p,T,z,phases,non_inw,dlnϕ_cache,K_tol,verbose)
    tp_flash_K0!(K,model,p,T,z,dlnϕ_cache)
    lnK .= log.(K)
    non_inx,non_iny = non_inw
    RR = RachfordRiceResidual(K,z,non_inx,non_iny)
    x,y = similar(K),similar(K)
    nan = zero(eltype(K))/zero(eltype(K))
    vols = (nan,nan) #no volume guess (as `nothing` for the volume solvers), of the type of the volumes that follow
    g = zero(eltype(K))
    for _ in 1:3
        β_result = rachfordrice(RR; K_tol)
        β_result.status == RREq || return false
        update_rr!(x,y,RR,β_result)
        _,volx,voly,g = update_K!(lnK,model,p,T,x,y,z,β_result.V,vols,phases,non_inw,dlnϕ_cache)
        vols = (volx,voly)
        K .= exp.(lnK)
    end
    lnϕz,_ = modified_lnϕ(model,p,T,z,dlnϕ_cache)
    n = sum(z)
    gz = sum(z[i]/n*(log(z[i]/n) + lnϕz[i]) for i in eachindex(z))
    verbose && @info "Wilson K-values and 3 SS steps: ΔG/RT of the split = $(g - gz)"
    return g < gz - TPD_TM_FLOOR
end

"""
    michelsen_stationary_split!(K,lnK,model,p,T,z,equilibrium,dlnϕ_cache,verbose = false;stationary_start = nothing,stable_test = nothing)

Stability test step of `michelsen_initial_split!` (same return values, `stationary_start` and `stable_test`). The
candidates of `tpd2` are taken in order of increasing tm. The phase of a stationary point `w` is identified at its root
(`VT_identify_phase`; the `tpd2` label is the trial phase, which near a critical point can differ from the root it
ends on):
- vapour-like `w`: y = w, x = z, phases `(:liquid,:vapour)`;
- liquid-like `w` on a vapour feed: x = w, y = z, phases `(:liquid,:vapour)`;
- liquid-like `w` on a liquid feed (all candidates with `:lle`): x = z, y = w, phases `(:liquid,:liquid)`.
  With `equilibrium = :vle` these liquid-liquid stationary points are skipped.

K = y/x: the split starts at the incipient phase, so Rachford-Rice starts at β = 0 (y = w) or β = 1 (x = w), and the
first SS step gives Kᵢ = φᵢ(x)/φᵢ(y) at the stationary point.

Stable feed (no candidate left): the incipient phase is the lowest-tm non-trivial stationary point the stability test
converged to (`tpd2`'s `stationary`, tm ≥ 0), skipped like a candidate if it is liquid-liquid with `:vle`; if there is
none, the feed itself. Returns `(true, (phase_z, phase_z), w, (v_z, v_w))`, `phase_z` the phase of the feed root.
A record in `stationary_start` on entry (see `michelsen_initial_split!`) gives the stability test (`tpd2` with
`lle = false`) and its lowest-tm stationary point: they are used, not computed again, unless `equilibrium = :lle`.
"""
function michelsen_stationary_split!(K,lnK,model,p,T,z,equilibrium,dlnϕ_cache,verbose = false;stationary_start = nothing,
                                     stable_test = nothing)
    lle = is_lle(equilibrium)
    previous = stationary_start === nothing ? nothing : stationary_start[]
    if previous === nothing || lle
        TT = eltype(K)
        cache = (similar(K),similar(K),similar(K),similar(K),Ref(zero(TT)),dlnϕ_cache)
        stationary = Ref{Any}(nothing)
        result = tpd2(model,p,T,z,cache;reduced = true,lle,stationary)
        st = stationary[]
    else
        result,st = previous.test,previous.stationary
    end
    phase_z = result.data.phase
    for i in eachindex(result.tpd)
        w,vw = result.compositions[i],result.volumes[i]
        phase_w = michelsen_root_phase(model,T,w,vw,result.phases[i])
        phases = michelsen_stationary_K!(K,z,w,phase_z,phase_w,equilibrium)
        phases === nothing && continue
        lnK .= log.(K)
        verbose && @info "stability test: feed ($phase_z) unstable, tm = $(result.tpd[i]) at w = $w ($phase_w), phases $phases"
        stationary_start === nothing || (stationary_start[] = (tm = result.tpd[i],phase = phase_z,test = result,i = i,stationary = st))
        return false,phases,w,vw
    end
    stable_test === nothing || (stable_test[] = result)
    vz = volume(model,p,T,z,phase = phase_z)
    if st !== nothing && st.tpd >= -TPD_TM_FLOOR
        phase_w = michelsen_root_phase(model,T,st.w,st.volume,st.phase)
        if !(is_vle(equilibrium) && is_liquid(phase_z) && is_liquid(phase_w))
            verbose && @info "stability test: feed ($phase_z) stable, incipient phase w = $(st.w) ($phase_w), tm = $(st.tpd)"
            return true,(phase_z,phase_z),st.w,(vz,st.volume)
        end
    end
    verbose && @info "stability test: feed ($phase_z) stable, single phase, no non-trivial stationary point"
    return true,(phase_z,phase_z),z,(vz,vz)
end

#=
K-values (written to K) and phases of a split that starts at the stationary point w (phase_w, the phase at its root) of
the stability test of the feed z (phase_z), by the rules of michelsen_stationary_split!. Returns the phases, or
`nothing` for a liquid-liquid stationary point with :vle (K is then not written).
=#
function michelsen_stationary_K!(K,z,w,phase_z,phase_w,equilibrium)
    n = sum(z)
    if is_lle(equilibrium) || (is_liquid(phase_z) && is_liquid(phase_w))
        is_vle(equilibrium) && return nothing
        K .= n .* w ./ z
        return (:liquid,:liquid)
    elseif is_vapour(phase_w)
        K .= n .* w ./ z
        return (:liquid,:vapour)
    else
        K .= z ./ (n .* w)
        return (:liquid,:vapour)
    end
end

#phase of a composition w at its root volume vw (Π criterion), or `label` if that fails
function michelsen_root_phase(model,T,w,vw,label)
    phase = VT_identify_phase(model,vw,T,w)
    return is_unknown(phase) ? label : phase
end

export MichelsenTPFlash
