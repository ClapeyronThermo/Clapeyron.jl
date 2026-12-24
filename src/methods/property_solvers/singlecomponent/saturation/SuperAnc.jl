
struct SuperAncSaturation{D, C} <: SaturationMethod
    data::D
    crit::C
end

"""
    SuperAncSaturation <: SaturationMethod
    SuperAncSaturation()

Saturation method for `saturation_pressure`. It uses Chebyshev expansions constructed with extended precision arithmetic to obtain the saturation curves of supported EoS within `Float64` precision. Models supported are:

  - [`vdW`](@ref) models and variants
  - [`RK`](@ref) models and variants
  - [`PR`](@ref) models and variants
  - [`PCSAFT`](@ref) models and some variants (via `EoSSuperancillaries.jl` package extension)

## References

 1. Bell, I. H., & Deiters, U. K. (2021). Superancillary equations for cubic equations of state. Industrial & Engineering Chemistry Research, 60(27), 9983–9991. doi:10.1021/acs.iecr.1c00847
"""
SuperAncSaturation

function SuperAncSaturation(data = nothing; crit = nothing)
    return SuperAncSaturation(data, crit)
end

function init_superanc(model, method::SuperAncSaturation{Nothing})
    data, valid = SuperAncillaries.data(model, saturation_pressure)
    return SuperAncSaturation(data, method.crit), valid
end

function init_superanc(model, method::SuperAncSaturation)
    return method, true
end

#we suppose that, when using this method, valid === true
function init_superanc(model, method::SuperAncSaturation{Nothing}, data)
    return SuperAncSaturation(data, method.crit), true
end

function saturation_pressure_impl(model, T, method::SuperAncSaturation)
    init_method, valid = init_superanc(model, method)
    TT = Base.promote_eltype(model, T, 1.0)
    nan = TT(NaN)
    !valid && (return nan, nan, nan)
    return SuperAncillaries.saturation_pressure(model, T, init_method)
end

function saturation_temperature_impl(model, p, method::SuperAncSaturation)
    init_method, valid = init_superanc(model, method)
    TT = Base.promote_eltype(model, p, 1.0)
    nan = TT(NaN)
    !valid && (return nan, nan, nan)
    return SuperAncillaries.saturation_temperature(model, p, init_method)
end

export SuperAncSaturation
