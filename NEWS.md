# v0.6.31

## New Features

- New function `phase_diagram(model, p, T, CEMPhaseDiagram(δ = …))`: complete phase diagram at constant pressure and temperature over the whole composition space, using the convex envelope method (CEM, Göttl et al., 2025). Supports liquid, vapour and pure solid phases (`CompositeModel` with `SolidHfus`).
- New TP-flash method `CEMFlash`: stable multiphase flash based on the convex envelope method, with optional refinement by a local flash method (`polish`, `MichelsenTPFlash()` by default). `CEMFlash(diagram = phase_diagram(...))` reuses a precomputed diagram for fast flashes.
- rachford-rice: two-phase rachford-rice solvers have been moved to a standalone package `RachfordRice.jl` (to be registered).
- rachford-rice: support for negative flashes, stability and speed improvements.
- Superancillaries are now activated by default for cubics and the critical point of non-associating PCSAFT models.
- Speed improvements to bubble/dew/LLE volume-based solvers.
- Cubics: new primitive for alpha functions, `Clapeyron.alpha_function_i`, that returns the value of the alpha function at the index `i`. `Clapeyron.α_function` is now defined in terms of `Clapeyron.alpha_function_i`.
- Cubics: for small (nc <= 4) mixtures, the primal EoS does not allocate anymore.
- New function: `properties`, that evaluate a list of properties in one EoS evaluation.
- `FlashResult`: support for tagging solid phase identification.
- `crit_mix` improved stability near trace compositions.
- improved type stability for all solvers that call `Clapeyron.∂lnϕ_cache`.
- Cubics (`PR`, `RK` families with `NoTranslation` and the `vdW1fRule` mixing rule): closed-form ln φ and ∂ln φ/∂n for Float64 states (the same values as the automatic differentiation path), and the temperature-dependent data (α(T)) is cached in the `∂lnϕ_cache`, so repeated evaluations at the same temperature do not recompute it. `lnϕ` takes volumes from the cache for these models.
- `tpd`, `isstable`, `chemical_stability`: a trial phase near the critical point and trial phases from an elevated pressure (1.2p, 2p, 5p, for a liquid-like root that does not exist at p) are tried in addition to the previous ones, the second-order stage is a trust-region Newton method with the full Hessian that stops on Michelsen's step test, and successive substitution uses dominant eigenvalue acceleration with the screening of trial phases of Michelsen (1982a). `tpd` has a new `trivial` keyword (compositions of trivial solutions to leave out), and the `di` keyword is now honoured.
- `MichelsenTPFlash` for equation-of-state models, after Michelsen (1982a, 1982b) and Michelsen & Mollerup (2007): the flash starts from a stability test of the feed (a stable feed is a single phase), a split from the stability test is verified by a stability test of the split, and the second-order stage is a Newton method on the Gibbs energy in the mole numbers of both phases, with a dependent phase per component (accurate for traces down to 1e-30 in a phase). New keywords: `stability` (`false` keeps the Rachford-Rice-based initialisation), `strict` (throw an error instead of returning a NaN-filled result), `check_stability` (verify every converged result, single-phase results too, and report a result that is still unstable). See the `MichelsenTPFlash` docstring.
- `MichelsenTPFlash`: the fields `ss_iters` and `second_order` can be `nothing` (the default, resolved for the model at run time).
- New TP-flash method `MichelsenMultiPhaseTPFlash`: multiphase flash for equation-of-state models. It starts from the two-phase `MichelsenTPFlash` result, tests its stability, and adds a phase (or, at `max_phases`, swaps one) while the stability test finds a negative tangent plane distance, solving each state with successive substitution and a Gibbs energy minimisation in the mole numbers. Stable one- and two-phase results are those of `MichelsenTPFlash`. A result that is not `MichelsenTPFlash`'s is checked before it is returned, and is NaN-filled if the check fails (an error with `strict = true`).
- `MultiPhaseTPFlash`: for equation-of-state models, every result is now checked before it is returned (finite values, non-negative phase fractions, material balance, equal fugacities of the components present in the phases, no two coinciding phases). A result that does not pass is NaN-filled, with the phase count of the failed result, instead of being returned as if converged. The new keyword `strict = true` throws an error instead; with `max_phases` it also throws when the phase cap leaves an unstable result. Activity models are not checked. Phases are added only when a trial phase of the stability test has a tangent plane distance (tm) below -1e-8.

## Bug fixes

- `gErRule`: fix dispatches for other activity models, fix wrong sign
- `tcPRWilsonRes`: fix scale of coefficients
- `COSMOSAC10`: fix asymmetry in `ΔW`
- text printing on the REPL now correctly respects the terminal limits.
- `SolidHFus`: bug fixes in Cp term
- `COFFEE`: improved stability on the integral evaluation
- `StaticForwardDiffTags`: `HessianConfig` and `JacobianConfig` are qualified with the tag.
- `∂lnϕ_cache`: works with `BigFloat`.
- TP flash methods with a `ForwardDiff` feed composition: the primal composition is indexed with a Bool mask (it used to throw).
- flash methods with automatic differentiation (`ForwardDiff` temperature or pressure): the result keeps its vapour phase index, a zero-fraction phase keeps the composition and volume of the primal result (with zero partials), `xy_flash_ad` promotes pressure and temperature, and a failed (NaN) result has NaN derivatives, also for its Gibbs energy, instead of 0.
- implicit differentiation (`__gradients_for_root_finders`, used by every solver with implicit AD, not only by flashes): a NaN solution has NaN partials, instead of the zero partials of a promotion.
- `MultiPhaseTPFlash`: a single remaining phase is the feed; `full_tpd` and `n0` start with at most as many phases as components (it used to throw a `BoundsError`); a singular phase replacement is skipped instead of throwing; the dominant eigenvalue step is deterministic (initialised buffers, and the accelerated point is kept only if it is valid and has a lower Gibbs energy). The changes in `tpd` below can give it new starting phases, and these fixes handle them.
- `SoaveAlpha`: the docstring had the wrong coefficient of ω in `m` (1.574, not 1.547).

## Behaviour changes

- `tp_flash` with the default `MichelsenTPFlash` and an equation-of-state model (`MeanIonicApproach` included): the flash starts from a stability test, uses Newton's method by default (`second_order` resolves to `true`) and 15 successive substitution iterations (21 for other models), and a two-phase result that fails the convergence check is NaN-filled (it used to be an unconverged split). Code that post-processed unconverged splits must now check for NaN (`strict = true` throws an error instead). Models that are not equations of state (activity models, `GammaPhi`, `PTFlashWrapper`) and `ESElectrolyteModel`s keep the previous procedure.
- `tpd`, `isstable` and `chemical_stability`: a tpd above -1e-10 is treated as rounding noise (not as instability), the stationary points are de-duplicated by composition, and the trial set is larger (see New Features). Results at states close to a phase boundary or to a critical point can differ from earlier versions, and more states are now found unstable.
- `MichelsenTPFlash` fields `ss_iters` and `second_order` can be `nothing`: code that reads them directly must handle it (`Clapeyron.michelsen_itss(method, model)` and `Clapeyron.michelsen_second_order(method, model)` give the resolved values).

## Dependencies

- `Glenn.jl`: support v0.5
