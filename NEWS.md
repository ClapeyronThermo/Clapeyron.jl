# v0.6.32

## New Features

- `tpd`: new method `TPDOptions`, with every option of the stability test: `tpd(model,p,T,z,TPDOptions(...))`. Calls with keywords keep working. New keywords: `second_order`, `tol_equil`, `ss_iters`, the convergence settings of the second-order stage (`tol_step`, `tol_gradient`, `second_order_iters`, which follow `tol_equil` by default) and `trivial` (compositions treated like the feed, for example the other phases of a phase split).
- `tpd`: the successive substitution of the trial phases is accelerated with the dominant eigenvalue method, and stops early on trials that approach the feed (Michelsen's screening). Trials that it does not decide go to a trust-region Newton stage, which only accepts steps that lower the tangent plane distance. A liquid trial without a liquid root at the test pressure takes its first step from an elevated pressure. More states near phase boundaries and critical points are found unstable.
- `tpd`: a tangent plane distance above a rounding floor, which scales with `eps` of the number type, does not count as instability. Trials that end at the same composition are reported once, with the lowest value.
- `Clapeyron.TPDCache`: work arrays of `tpd`, reusable across calls at the same pressure and temperature.

## Bug fixes

- `tpd`: `di` is used as the tangent plane (it was overwritten by the plane of the feed).
- `tpd`: the second-order stage evaluates the objective and its gradient at the current point, and the returned values and volumes are those of the returned compositions.
- `tpd` and `Clapeyron.∂lnϕ_cache` work with `BigFloat` inputs.
- `MultiPhaseTPFlash`: the acceleration step is deterministic (initialised buffers; the accelerated point is kept only if it is valid and lowers the Gibbs energy); a single remaining phase is the feed; at most `nc` initial phases are taken from `full_tpd` or `n0` (it threw a `BoundsError`); a singular phase replacement is skipped instead of throwing.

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
- flash methods with automatic differentiation (`ForwardDiff` temperature or pressure): the result keeps its vapour phase index, and a failed (NaN) result has NaN derivatives instead of 0.

## Bug fixes

- `gErRule`: fix dispatches for other activity models, fix wrong sign
- `tcPRWilsonRes`: fix scale of coefficients
- `COSMOSAC10`: fix asymmetry in `ΔW`
- text printing on the REPL now correctly respects the terminal limits.
- `SolidHFus`: bug fixes in Cp term
- `COFFEE`: improved stability on the integral evaluation

## Dependencies

- `Glenn.jl`: support v0.5
