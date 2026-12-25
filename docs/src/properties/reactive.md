```@meta
CurrentModule = Clapeyron
```

## Contents

```@contents
Pages = ["reactive.md"]
```

A reactive model combines an equation of state (or an activity model) with a list of reactions. Chemical equilibrium in one phase is solved with `equilibrate`:

```julia
species = ["ethanol","acetic acid","ethyl acetate","water"]
reactions = [("ethanol"=>-1,"acetic acid"=>-1,"ethyl acetate"=>1,"water"=>1)]
model = ReactiveModel(species, reactions; model = PCSAFT(species))
n = equilibrate(model, 1e5, 298.15, [0.5,0.5,0.0,0.0])
```

`tp_flash` also accepts reactive models, and solves the phase and chemical equilibrium together:

```julia
x, n, g = tp_flash(model, 1e5, 346.0, [0.5,0.5,0.0,0.0])
```

The amounts of each species are not conserved, so the total amount of the phases can be different from the feed.
Any flash method can be used to find the stable phases. The result is only as reliable as that method: use `MultiPhaseTPFlash` if more than two phases are expected.

## Models

```@docs
Clapeyron.ReactiveModel
Clapeyron.ReactiveAqModel
```

## Properties

```@docs
Clapeyron.equilibrate
Clapeyron.pH
Clapeyron.ideal_Keq
Clapeyron.stoichiometric_coefficient
```
