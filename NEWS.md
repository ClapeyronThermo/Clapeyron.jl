# v0.6.33

## New Features

- `MichelsenTPFlash(second_order = true)`: Newton's method in the mole numbers of both phases (Michelsen, 1982), which also converges with a component in trace amounts in a phase, and with `ss_iters = 0` starts from the Rachford-Rice split of the initial K-values. Splits with `noncondensables` or `nonvolatiles` keep the previous method.
- `HELDTPFlash`: global multiphase P-T flash with the HELD algorithm (Pereira et al., 2012), for models with a residual Helmholtz energy. It finds the number of phases without initial guesses, and supports electrolyte models with explicit ions (HELD2.0, Perdomo et al., 2025).
- `MichelsenTPFlash`: one stability test of the feed chooses the start of the phase split (Michelsen, 1982), for equation-of-state and activity models alike, also with `noncondensables` and `nonvolatiles`, unless three successive substitution steps from the start K-values already lower the Gibbs energy. A stable feed is returned as one phase; an unstable feed splits once, from the stationary point of the test whose start (`split_phase_tpd`) has the lowest Gibbs energy. New keywords `stability` (`false`: the previous procedure), `full_tpd` (more starts, and a stability test of the result that reports a split that is not stable) and `strict` (throw instead of returning a failed result).
- `MichelsenTPFlash`: every two-phase result is checked (0 < β < 1, material balance, largest difference of `ln fᵢ` below `K_tol`); a result that fails the check is returned as computed, with a message under `verbose = true`.
- `MichelsenTPFlash`: the incipient phase of a single phase decided by the stability test is the stationary point of the test nearest to forming, or the feed (`K = 1`); a liquid incipient phase of a liquid feed gives `vapour_idx = -1`.
- `tp_flash`: for cubic equations of state, the default `MichelsenTPFlash` uses `ss_iters = 15` and `second_order = true` (not with `noncondensables` or `nonvolatiles`).

## Bug fixes

- `GCMSABorn` (`SAFTgammaEMie`): the MSA and Born terms count all the charged groups of a component. Before, a group present more than once in a component was counted once.
- `LS`: the bead densities are summed over all components (before, only the last component was used), and the charge-induced chain term uses the number of bonds with neutral beads.
- `MichelsenTPFlash`: where the Wilson K-values are a poor start (liquid-liquid splits of hydrocarbon/water and acid-gas mixtures, near-critical states), the stability test finds splits that were returned as one phase, as an unstable split or as `NaN`.
- `MichelsenTPFlash`, `RRTPFlash`: the volume of the incipient phase of a single-phase result is its molar volume at its normalized composition (#722).
- Database: fixed wrong entries in `critical.csv`, `molarmass.csv`, `ReidIdeal.csv`, `PSRK_unlike.csv`, `CPA_like.csv`, `WalkerIdeal.csv`, `tcRK_single.csv`, `tcPR_single.csv` and several SAFT files. `tcRK` no longer uses the placeholder `-123` as volume shift for 121 components. The `tcPR` parameters of 3-nonanone and hexatriacontane were swapped.
