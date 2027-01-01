abstract type RKAlphaModel <: AlphaModel end

@newmodelsingleton RKAlpha RKAlphaModel
export RKAlpha

"""
    RKAlpha <: RKAlphaModel

    RKAlpha(components;
    userlocations = String[],
    verbose::Bool=false)

## Input Parameters

  - none

## Description

Cubic alpha `(α(T))` model. Default for [`RK`](@ref) EoS.

```
αᵢ = 1/√(Trᵢ)
Trᵢ = T/Tcᵢ
```

## Model Construction Examples

```
# Because this model does not have parameters, all those constructors are equivalent:
alpha = RKAlpha()
alpha = RKAlpha("water")
alpha = RKAlpha(["water","carbon dioxide"])
```
"""
RKAlpha

@inline function alpha_function_i(model::CubicModel, V, T, z, alpha_model::RKAlphaModel, i)
    Tc = model.params.Tc.values[i]
    return sqrt(Tc/T)
end
