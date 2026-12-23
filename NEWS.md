# v0.6.32

## New Features

- `tpd`: new method `TPDOptions` with every option of the stability test (`tpd(model,p,T,z,TPDOptions(...))`; keyword calls keep working), including the new `second_order`, `tol_equil`, `ss_iters`, `tol_step`, `tol_gradient`, `second_order_iters` and `trivial`.
- `tpd`: accelerated successive substitution with early stopping of trials that approach the feed, and a trust-region Newton stage for undecided trials (Michelsen, 1982); more unstable states are found near phase boundaries and critical points.
- `tpd`: the threshold of instability scales with `eps` of the number type, and trials that end at the same composition are reported once.
- `Clapeyron.TPDCache`: work arrays of `tpd`, reusable across calls at the same pressure and temperature.
- New model: T-dependent RSP polynomial model (`TPolyRSP`)

## Bug fixes

- `VT_fugacity_coefficient`: fix bug introduced in last release.
- `tpd`: `di` is used as the tangent plane (it was overwritten by the plane of the feed).
- `tpd`: the second-order stage evaluates the objective and its gradient at the current point, and returns the values and volumes of the returned compositions.
- `tpd` and `Clapeyron.∂lnϕ_cache` work with `BigFloat` inputs.
- `MultiPhaseTPFlash`: deterministic acceleration step; a single remaining phase is the feed; at most `nc` initial phases from `full_tpd` or `n0` (it threw a `BoundsError`); a singular phase replacement is skipped instead of throwing.
