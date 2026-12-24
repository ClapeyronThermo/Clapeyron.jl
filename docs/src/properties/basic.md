```@meta
CurrentModule = Clapeyron
```

## Contents

```@contents
Pages = ["basic.md"]
```

## Index

```@index
Pages = ["basic.md"]
```

## Primitive functions

Almost all models in Clapeyron based on Helmholtz energy have at least one of the following functions defined:

```@docs
Clapeyron.eos
Clapeyron.eos_res
Clapeyron.idealmodel
Clapeyron.a_res
Clapeyron.eosshow
```

## Core types and utilities

```@docs
Clapeyron.EoSModel
Clapeyron.Rgas
Clapeyron.has_groups
Clapeyron.has_sites
```

## Automatic Differentiation functions

All bulk properties in `Clapeyron` are calculated via a combination of these Automatic Differentiation Primitives over [`eos`](@ref) or [`eos_res`](@ref):

```@docs
Clapeyron.∂f∂T
Clapeyron.∂f∂V
Clapeyron.∂f
Clapeyron.p∂p∂V
Clapeyron.∂2f
Clapeyron.∂2p
Clapeyron.f_hess
Clapeyron.p∂p∂2p
```

## Thermodynamic Method Dispatch types

```@docs
Clapeyron.ThermodynamicMethod
Clapeyron.SaturationMethod
Clapeyron.BubblePointMethod
Clapeyron.DewPointMethod
Clapeyron.TPFlashMethod
Clapeyron.init_preferred_method
```

## Reference States

```@docs
Clapeyron.ReferenceState
Clapeyron.reference_state
Clapeyron.has_reference_state
Clapeyron.set_reference_state!
```
