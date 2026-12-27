# v0.6.33

## New Features

- `MichelsenTPFlash(second_order = true)`: Newton's method in the mole numbers of both phases (Michelsen, 1982), which also converges with a component in trace amounts in a phase, and with `ss_iters = 0` starts from the Rachford-Rice split of the initial K-values. Splits with `noncondensables` or `nonvolatiles` keep the previous method.
- `MichelsenTPFlash`: a stability test of the feed decides the phase split (Michelsen, 1982), for equation-of-state and activity models alike, unless three successive substitution steps from the Wilson K-values already lower the Gibbs energy; a split from the stability test is verified by a stability test of one of its phases. New keywords `stability` (`false`: the previous procedure), `check_stability` (verify every result) and `strict` (throw instead of returning a failed result).
- `MichelsenTPFlash`: every result is checked (0 ≤ β ≤ 1, material balance, volume roots, largest difference of `ln fᵢ` below `K_tol`); a result that fails the check is returned as computed, with a message under `verbose = true`.
- `MichelsenTPFlash`: the incipient phase of a single phase decided by the stability test is the stationary point of the test nearest to forming, or the feed (`K = 1`); a liquid incipient phase of a liquid feed gives `vapour_idx = -1`.
- `tp_flash`: for cubic equations of state, the default `MichelsenTPFlash` uses `ss_iters = 15` and `second_order = true` (not with `noncondensables` or `nonvolatiles`).

## Bug fixes

- `MichelsenTPFlash`: where the Wilson K-values are a poor start (liquid-liquid splits of hydrocarbon/water and acid-gas mixtures, near-critical states), the stability test finds splits that were returned as one phase, as an unstable split or as `NaN`.
- Database: fixed wrong entries in `critical.csv`, `molarmass.csv`, `ReidIdeal.csv`, `PSRK_unlike.csv`, `CPA_like.csv`, `WalkerIdeal.csv`, `tcRK_single.csv`, `tcPR_single.csv` and several SAFT files. `tcRK` no longer uses the placeholder `-123` as volume shift for 121 components. The `tcPR` parameters of 3-nonanone and hexatriacontane were swapped.
