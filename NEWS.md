# v0.6.32

## New Features

- `MichelsenTPFlash(second_order = true)`: the Gibbs energy minimization uses Newton's method in the mole numbers of both phases, with the amount of each component in the phase that holds most of it given by the material balance (Michelsen, 1982). It converges when a component is present in a phase in trace amounts, and with `ss_iters = 0` it starts from the Rachford-Rice split of the initial K-values. Splits with `noncondensables` or `nonvolatiles` keep the previous method.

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
