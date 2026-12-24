# v0.6.33

## New Features

- `MichelsenTPFlash(second_order = true)`: Newton's method in the mole numbers of both phases (Michelsen, 1982), which also converges with a component in trace amounts in a phase, and with `ss_iters = 0` starts from the Rachford-Rice split of the initial K-values. Splits with `noncondensables` or `nonvolatiles` keep the previous method.
- `HELDTPFlash`: global multiphase P-T flash with the HELD algorithm (Pereira et al., 2012), for models with a residual Helmholtz energy. It finds the number of phases without initial guesses, and supports electrolyte models with explicit ions (HELD2.0, Perdomo et al., 2025).
