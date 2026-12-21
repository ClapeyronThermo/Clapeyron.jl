# v0.6.30

## New Features

- New model: Liquid State Electrolyte model (`LS`)
- Corresponding states models: revised formulation allows doing corresponding states between models with different gas constants. in particular, volume calculations, critical points and saturation pressures are calculated in the reference model first and then scaled. The API of corresponding states models was polished, so other models can subtype `CorrespondingStatesModel`. 
- `ECS`: the model type is just now a generic wrapper over a reference model and a scaling model, instead of a `SPUNG` specific model.
- `SPUNG`: moved over to a scaling type: `SPUNGScaling`, added exact solutions for single-component, soave-type cubics.
- New scaling models `NoECSScaling` (neutral scaling), `LJScaling` (vdW 1-fluid mixing rules) and `ChainLJScaling` (vdW 1-fluid mixing rules with segment). note that the chain scaling rule does not provide any additional contributions apart from considering the segment as a part of the scaling factors.
- New model types: Potential models, simple models for reference fluids. defined in molecular units (`T_scale == 1`, `Rgas = 1`).
- New potential model: `Pohl2023Mie6` for a ν-6 mie fluid (ν between 11 and 13)
- New potential model: `Johnson1993LJ`: LJ reference fluid used in `softSAFT`
- New potential model: `Thol2016LJ`: Before, the code used `TholLJ()`, that function now returns the `SingleFluid` stored inside `Thol2016LJ`
- New potential model: `KolafaNezbedaLJ`: potential model used by `KolafaNezbeda`. `KolafaNezbeda` is now a corresponding states model.
- New potential model: `PeTSLJ`: potential model used by `PeTS`. `PeTS` is now a potential model.
- `LJRef` now allows changing the inner LJ model.
- `softSAFT` now allows changing the inner LJ model. `softSAFT2016` is just an instance of `softSAFT` using `Thol2016LJ`.
- Lee-Kesler-Plöcker: new mixing formulation for `LKPSJT`, where the correlation for Zc interpolates the critical compressibility factors of the single and reference fluid instead of using the original correlation. The new formulation was selected as the default; the old correlation can still be used by passing the `version = 1` argument.
- New potential model: Fe-ANN-Mie and Fe-ANN(s)-Mie machine learning Mie potentials (`FeANNMie`)
- SAFT-VRQ-Mie: improved speed, added support for first order Feynman-Hibbs Perturbation by passing the `fh_order = :fh1` keyword. The inner solvers now use the implicit function theorem to propagate derivatives.
- saturation: improved codes for spinodal saturation and isotherm exploring machinery.
- critical point: new methods: `mechanical_crit_bracket`, that finds a bracket that bounds the critical point. `x0_crit_bisection` is an alternative, opt-in initial point for `x0_crit_pure` and `x0_crit_mix`, for models that cannot be splitted or have critical points that cannot be calculated easily as just functions of their parameters.
- New iterator functions: `comps_iterator(model)`,`groups_iterator(model | group)`,`groups_iterator(model | group ,i)`, `sites_iterator(model | site, i)`, `iions_iterator(model | Z)`, `ineutral(model | Z)`, that are the corresponding function equivalents to `@comps`, `@groups`, `@sites`, `@iions`, `@ineutral` iterator macros.
- New function: `component_charges`, that returns the charges of each component. neutral models do not define this methods, so explicit solvent electrolyte methods can be distinguished just by adding a method to this function
- `has_sites` now checks if the model has a definition of `Clapeyron.getsites` instead of searching by parameters.
- new method: `critical_salt_fraction` for finding the critical salt fraction at which LLE is possible
- `MSAID`: better initial points, solver now uses implicit function theorem to propagate derivatives
- `MSA`: successive substitution replaced by bounded optimization + implicit AD method.
- cubics: spinodal initial point now only requires one evaluation instead of 4
- `enthalpy_vap`: Now supports any model with an available implementation of saturation pressure.
- `acentric_factor`: Now supports any model with an available implementation of saturation pressure.
- New function `phase_diagram(model, p, T, CEMPhaseDiagram(δ = …))`: complete phase diagram at constant pressure and temperature over the whole composition space, using the convex envelope method (CEM, Göttl et al., 2025). Supports liquid, vapour and pure solid phases (`CompositeModel` with `SolidHfus`).
- New TP-flash method `CEMFlash`: stable multiphase flash based on the convex envelope method, with optional refinement by a local flash method (`polish`, `MichelsenTPFlash()` by default). `CEMFlash(diagram = phase_diagram(...))` reuses a precomputed diagram for fast flashes.
- Cubics (`PR`, `RK` families with `NoTranslation` and the `vdW1fRule` mixing rule): closed-form ln φ and ∂ln φ/∂n for Float64 states (the same values as the automatic differentiation path), and the temperature-dependent data (α(T)) is cached in the `∂lnϕ_cache`, so repeated evaluations at the same temperature do not recompute it. `lnϕ` takes volumes from the cache for these models.
- `tpd`, `isstable`, `chemical_stability`: a trial phase near the critical point and trial phases from an elevated pressure (1.2p, 2p, 5p, for a liquid-like root that does not exist at p) are tried in addition to the previous ones, the second-order stage is a trust-region Newton method with the full Hessian that stops on Michelsen's step test, and successive substitution uses dominant eigenvalue acceleration with the screening of trial phases of Michelsen (1982a). `tpd` has a new `trivial` keyword (compositions of trivial solutions to leave out), and the `di` keyword is now honoured.
- `MichelsenTPFlash` for equation-of-state models, after Michelsen (1982a, 1982b) and Michelsen & Mollerup (2007): the flash starts from a stability test of the feed (a stable feed is a single phase), a split from the stability test is verified by a stability test of the split, and the second-order stage is a Newton method on the Gibbs energy in the mole numbers of both phases, with a dependent phase per component (accurate for traces down to 1e-30 in a phase). New keywords: `stability` (`false` keeps the Rachford-Rice-based initialisation), `strict` (throw an error instead of returning a NaN-filled result), `check_stability` (verify every converged result, single-phase results too, and report a result that is still unstable). See the `MichelsenTPFlash` docstring.
- `MichelsenTPFlash`: the fields `ss_iters` and `second_order` can be `nothing` (the default, resolved for the model at run time).

## Bug fixes

- `RackettLiquid`: typo in mixture values
- `AbbottVirial`: typo in constants
- `TsonopoulosVirial`: typo in constants
- `KU`: fixed critical point evaluation
- `MSAID`: fixed evaluation
- `debye_length`: fixed derivative propagation on zero partials
- `SingleFluid`: fixed scaling of `lb_volume` and calls to saturation pressure at low temperatures.
- `x0_volume_gas`: specific model gas constant was not being considered during the virial volume solving.
- `GlennJL`: compatible with `Glenn.jl` 0.5 (`0.4` is still supported), including the new `Glenn.calculate_properties_range` integration. `GlennJL` now accepts a `Glenn.ThermoDB` as database input, and `∂²f∂T²` returns `NaN` instead of throwing when the temperature is outside the fitted ranges.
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
