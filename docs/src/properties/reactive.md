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
By default (`MultiPhaseTPFlash`), the number of phases is not specified: it is found with stability tests. For electrolytes, each phase is electrically neutral.
Any other flash method can be used to find the stable phases, for example `MichelsenTPFlash(equilibrium = :lle)` to only consider two liquid phases. In that case, the result is only as reliable as that method.

The formation properties are only required for the species that take part in a reaction. For example, water, hexane and CO₂ can form a vapour and two liquid phases, with the ions almost only in the aqueous phase:

```julia
solvents, ions = ["water","hexane","carbon dioxide"], ["hydronium","hydroxide","bicarbonate","carbonate"]
reactions = [("water"=>-2,"hydronium"=>1,"hydroxide"=>1),
             ("carbon dioxide"=>-1,"water"=>-2,"bicarbonate"=>1,"hydronium"=>1),
             ("bicarbonate"=>-1,"water"=>-1,"carbonate"=>1,"hydronium"=>1)]
model = ReactiveAqModel([solvents; ions], reactions; model = SAFTVREMie(solvents, ions; RSPmodel = ConstRSP))
x, n, g = tp_flash(model, 1e6, 298.15, [0.8,0.2,0.3,0.0,0.0,0.0,0.0])
```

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
