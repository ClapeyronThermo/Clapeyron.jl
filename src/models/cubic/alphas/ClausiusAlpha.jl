abstract type ClausiusAlphaModel <: AlphaModel end
@newmodelsingleton ClausiusAlpha ClausiusAlphaModel
export ClausiusAlpha

"""
    ClausiusAlpha <: ClausiusAlphaModel

    ClausiusAlpha(components;
    userlocations = String[],
    verbose::Bool=false)

## Input Parameters

  - none

## Description

Clausius cubic alpha `(α(T))` model. Default for [`Clausius`](@ref)  and [`Berthelot`]

```
αᵢ = 1/Trᵢ
Trᵢ = T/Tcᵢ
```

## Model Construction Examples

```
# Because this model does not have parameters, all those constructors are equivalent:
alpha = ClausiusAlpha()
alpha = ClausiusAlpha("water")
alpha = ClausiusAlpha(["water","carbon dioxide"])
```
"""
ClausiusAlpha

@inline function alpha_function_i(model::CubicModel, V, T, z, alpha_model::ClausiusAlphaModel, i)
    Tc = model.params.Tc.values[i]
    return Tc/T
end
