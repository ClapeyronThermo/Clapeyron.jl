abstract type TPolyRSPModel <: RSPModel end

struct TPolyRSPParam <: EoSParam
    a::SingleParam{Float64}
    b::SingleParam{Float64}
    c::SingleParam{Float64}
    d::SingleParam{Float64}
    e::SingleParam{Float64}
    vol::SingleParam{Float64}
    Tmin::SingleParam{Float64}
    Tmax::SingleParam{Float64}
end

struct TPolyRSP <: TPolyRSPModel
    components::Array{String, 1}
    params::TPolyRSPParam
    references::Array{String, 1}
end

export TPolyRSP

"""
    TPolyRSP(solvents::Array{String,1},
        ions::Array{String,1};
        userlocations::Vector{String}=[],
        verbose::Bool=false)

## Input parameters

  - `a::Float64`: Single Parameter - Polynomial coefficient `[-]`
  - `b::Float64`: Single Parameter - Polynomial coefficient `[K⁻¹]`
  - `c::Float64`: Single Parameter - Polynomial coefficient `[K⁻²]`
  - `d::Float64`: Single Parameter - Polynomial coefficient `[K⁻³]`
  - `e::Float64`: Single Parameter - Polynomial coefficient `[K⁻⁴]`
  - `vol::Float64`: Single Parameter (Optional) - Liquid molar volume `[m³·mol⁻¹]`, default `1.0`
  - `Tmin::Float64`: Single Parameter - Lower temperature limit of the fit `[K]`
  - `Tmax::Float64`: Single Parameter - Upper temperature limit of the fit `[K]`

## Description

Temperature-dependent Relative Static Permittivity model. Each solvent follows a fourth-order polynomial in temperature:

```
ϵᵣᵢ(T) = aᵢ + bᵢT + cᵢT² + dᵢT³ + eᵢT⁴
```

Mixtures use salt-free volume fractions (sums over neutral components only):

```
ϵᵣ = ∑zᵢvolᵢϵᵣᵢ(T) / ∑zᵢvolᵢ
```

`vol` is optional and defaults to `1.0`, which gives salt-free mole fractions. To use volume fractions, give `vol` for all solvents via `userlocations`. `Tmin` and `Tmax` are not enforced; outside that range the polynomials can become unphysical (ϵᵣ < 1).

## References

 1. Mohs, A., Gmehling, J. (2013). A revised LIQUAC and LIFAC model (LIQUAC\\*/LIFAC\\*) for the prediction of properties of electrolyte containing solutions. Fluid Phase Equilibria, 337, 311-322. [doi:10.1016/j.fluid.2012.09.023](https://doi.org/10.1016/j.fluid.2012.09.023)
"""
function TPolyRSP(solvents, ions; userlocations = String[], verbose::Bool = false)
    solvents = format_components(solvents)
    ions = format_components(ions)
    components = vcat(solvents, ions)

    userlocations = normalize_userlocations(userlocations)

    names = ["a", "b", "c", "d", "e", "vol", "Tmin", "Tmax"]
    params = getparams(components, ["Electrolytes/RSP/TPolyRSP.csv"];
        userlocations, verbose, ignore_missing_singleparams = names)

    isolv = 1:length(solvents)
    missing_solvents = solvents[params["a"].ismissingvalues[isolv]]
    isempty(missing_solvents) || throw(ArgumentError("TPolyRSP: no parameters for $missing_solvents"))

    volmissing = params["vol"].ismissingvalues[isolv]
    allequal(volmissing) || throw(ArgumentError("TPolyRSP: vol must be given for all solvents or for none"))
    all(volmissing) && (params["vol"].values .= 1.0)

    packagedparams = TPolyRSPParam((params[k] for k in names)...)

    return TPolyRSP(components, packagedparams, ["10.1016/j.fluid.2012.09.023"])
end

function dielectric_constant(model::TPolyRSPModel, V, T, z, Z)
    p = model.params
    a, b, c, d, e, v = p.a.values, p.b.values, p.c.values, p.d.values, p.e.values, p.vol.values
    ϵᵣ = zero(Base.promote_eltype(model, T, z))
    ∑zv = zero(Base.promote_eltype(model, z))
    for i in @ineutral
        zv = z[i]*v[i]
        ϵᵣ += zv*evalpoly(T, (a[i], b[i], c[i], d[i], e[i]))
        ∑zv += zv
    end
    return ϵᵣ/∑zv
end
