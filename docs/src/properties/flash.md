```@meta
CurrentModule = Clapeyron
```

## Contents

```@contents
Pages = ["flash.md"]
```

## Index

```@index
Pages = ["flash.md"]
```

## Flash methods

### Quick summary of available flash methods

In the following table:

- P,T represent pressure and temperature.
- X,Y represent any arbitrary specification (enthalpy, volume, internal energy, etc).
- Q represents the (molar) vapour fraction. Q = 1 is the specification of the dew point, Q = 0 corresponds to the bubble point.

| Method Name | Flash Type | maximum phases | Derivative Order | Activity Models | Electrolyte Models | Notes |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `RRTPFlash` | P-T | 2 (VLE,LLE)| First order | No (cubic EoS) | Yes | Rachford-Rice (RR) Flash |
| `MichelsenTPFlash` | P-T | 2 (VLE,LLE) | Second order¹ | Yes  | No | RR + Gibbs optimization |
| `MultiPhaseTPFlash` | P-T | any (automatic phase detection, incl. solids³) | Second order | Yes  | No  | RR + Gibbs optimization + phase search |
| `MichelsenMultiPhaseTPFlash` | P-T | any (automatic phase detection, up to the number of components) | Second order | No | No | Two-phase `MichelsenTPFlash` + stability test + phase addition/swap, with checked output |
| `DETPFlash` | P-T | any (via `numphases`)  | Zeroth Order | Yes  | No | Global Gibbs optimization over fixed phases |
| `CEMFlash` | P-T | any (automatic phase detection, incl. solids³) | Zeroth Order (polished: same as `polish`) | Yes  | No | Convex envelope of the discretized Gibbs energy (+ local refinement) |
| `GeneralizedXYFlash` | X-Y  | 2² (VLE/LLE) | Second Order | No | No | Equilibria conditions as constrained non-linear system |
| `RRQXFlash` | Q-T,Q-P  | 2 | First Order | Yes | No | RR update + Root-finding of Q(p)/Q(T)  |
| `RRXYFlash` | P-Y,T-Y  | 2 (VLE/LLE) | First Order | Yes | No | RR iterations + Root-finding on Y(T)/Y(p) |
| `MCFlashJL` | P-T | 2 (VLE) | Second order | No | No | MultiComponentFlash.jl extension |

**Notes:**

1. `MichelsenTPFlash` solves the Gibbs energy minimisation with Newton's method (`second_order = true`, a modified Cholesky factorization of the hessian and a backtracking line search) or with BFGS (`second_order = false`). By default (`second_order = nothing`, resolved for the model) it uses Newton for equation-of-state models (including `MeanIonicApproach`), and a first order solver for other models and for `ESElectrolyteModel`.

    For equation-of-state models the flash starts from a stability test, a two-phase result that fails its convergence check is NaN-filled (`strict = true` throws an error instead), and a two-phase split that started from the stability test is verified by a stability test of the split. With `check_stability = true` every converged two-phase result, and every single-phase result, is verified this way. A result that is still unstable is returned with a message (`verbose`), or an error is thrown (`strict = true`). The stability test uses a finite set of trial phases and can miss a phase, so a result that passes it is not proven to be the global minimum. See the `MichelsenTPFlash` docstring.

1. `GeneralizedXYFlash` is a wrapper to the `xy_flash` method. While `xy_flash` can solve an arbitrary, multiphase, X-Y flash problem, `Clapeyron.jl is only capable at the moment of generating 2-phase initial points for some combinations of specifications.

1. `MichelsenTPFlash` and `RRTPFlash` will always return a result with two phases, the phase with zero phase fraction carry information about the converged K value.

    For equation-of-state models, the incipient phase of a single-phase `MichelsenTPFlash` result is the non-trivial stationary point of the stability test with the lowest tm, and not a converged K value. Under automatic differentiation, the phases with zero phase fraction have zero partials in their compositions and volumes.

1. Solid phases are considered for a `CompositeModel` with a solid model. They are stored after the fluid phases, `result.data.solid_idx` is the index of the first solid phase and `Clapeyron.is_solid(result,i)` checks a phase. `MultiPhaseTPFlash` requires at least one fluid phase in equilibrium. See [Phase Diagrams with the Convex Envelope Method](@ref cem_tutorial).

The default flash methods are the following:

- Helmholtz models: `MichelsenTPFlash` (P-T), `GeneralizedXYFlash` (X-Y)
- Activity Models/Composite models: `MichelsenTPFlash` (P-T), `RRQXFlash` (Q-T,Q-P), `RRXYFlash` (P-Y,T-Y)
- Electrolyte Models: `RRTPFlash` (P-T)

### Flash API

```@docs
Clapeyron.supports_reduction
Clapeyron.FlashResult
Clapeyron.FlashData
Clapeyron.FlashSpecifications
Clapeyron.numphases
Clapeyron.is_active_phase
Clapeyron.each_active_phase_index
```

## Flash functions

!!! note
    For legacy reasons, the return type of `tp_flash` does not return a `FlashResult`.
    If you want to get a consistent return type for P-T flash, call `Clapeyron.tp_flash2` instead.

```@docs
Clapeyron.tp_flash
Clapeyron.tp_flash2
Clapeyron.ph_flash
Clapeyron.ps_flash
Clapeyron.uv_flash
Clapeyron.qt_flash
Clapeyron.qp_flash
Clapeyron.ts_flash
Clapeyron.vt_flash
Clapeyron.xy_flash
```

## General methods

```@docs
Clapeyron.DETPFlash
Clapeyron.RRTPFlash
Clapeyron.MichelsenTPFlash
Clapeyron.MultiPhaseTPFlash
Clapeyron.MichelsenMultiPhaseTPFlash
Clapeyron.CEMFlash
Clapeyron.MCFlashJL
Clapeyron.GeneralizedXYFlash
Clapeyron.RRQXFlash
Clapeyron.RRXYFlash
```

## Rachford-Rice

The two-phase rachford-rice solver in `Clapeyron.jl` is also available as a standalone package, `RachfordRice.jl`.

```@docs
RachfordRice.rachfordrice
RachfordRice.RachfordRiceResidual
RachfordRice.RachfordRiceStatus
RachfordRice.RachfordRiceResult
RachfordRice.vapour_compositions
RachfordRice.liquid_compositions
RachfordRice.rr_status
RachfordRice.rr_limits
RachfordRice.rr_feasible
RachfordRice.residual
RachfordRice.residual_first_derivative
RachfordRice.residual_first_second_derivative
RachfordRice.residual_first_second_derivative_error
```
