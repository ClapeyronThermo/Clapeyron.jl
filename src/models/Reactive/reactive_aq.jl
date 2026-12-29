struct ReactiveAqParams{T} <: ParametricEoSParam{T}
    ΔGf::SingleParam{T}
    ΔHf::SingleParam{T}
end

struct ReactiveAqModel{T} <: ReactiveEoSModel
    components::Vector{String}
    reactions::Vector
    params::ReactiveAqParams{Float64}
    eosmodel::T
    stoichiometry::Matrix{Float64}
end

reference_chemical_potential_type(model::ReactiveAqModel) = :aqueous

"""
    ReactiveAqModel(components, reactions; model, userlocations = String[], verbose = false)

Reactive system in water, where the equilibrium constants are calculated from aqueous formation properties.

## Input parameters
- `Gf`: Single Parameter (`Float64`) - Aqueous Gibbs energy of formation at 298.15 K, 1 bar `[J·mol⁻¹]`
- `Hf`: Single Parameter (`Float64`) - Aqueous enthalpy of formation at 298.15 K, 1 bar `[J·mol⁻¹]`

The formation properties are only required for species that take part in a reaction.

## Description
Each reaction is a list of `species => coefficient` pairs, with negative coefficients for the reactants.
`model` has to have the same components as the reactive model, in the same order.

The standard state is pure liquid water for the solvent, and an ideal solution with a molality of 1 mol/kg for the solutes. The enthalpy of reaction is assumed to be constant.

## Example
```julia
species = ["water","hydronium","hydroxide"]
reactions = [("water"=>-2,"hydronium"=>1,"hydroxide"=>1)]
model = ReactiveAqModel(species, reactions; model = SAFTVREMie(["water"],["hydronium","hydroxide"]))
Clapeyron.pH(model, 1e5, 298.15, [1.0,0.0,0.0])
```
"""
function ReactiveAqModel(_components, reactions::Vector;
                       model::EoSModel,
                       userlocations=String[],
                       verbose=false)
    components = format_components(_components)
    "water" in components || throw(ArgumentError("ReactiveAqModel requires water as a component."))
    ν = reaction_stoichiometry(components,reactions,model)
    params = getparams(components, ["properties/formation_aqueous.csv"]; userlocations = userlocations, ignore_missing_singleparams = ["Gf","Hf"], verbose = verbose)
    check_formation_params(params,("Gf","Hf"),components,ν)
    packagedparams = ReactiveAqParams{Float64}(params["Gf"],params["Hf"])
    return ReactiveAqModel(components,reactions,packagedparams,model,ν)
end

function reaction_lnK(model::ReactiveAqModel,T)
    T0 = 298.15
    ΔGf = model.params.ΔGf.values
    ΔHf = model.params.ΔHf.values
    #Gibbs-Helmholtz: ΔG(T)/T = ΔG(T0)/T0 + ΔH*(1/T - 1/T0)
    return stoichiometric_coefficient(model)' * (@. -(ΔGf/T0 + ΔHf*(1/T - 1/T0))/R̄)
end

export ReactiveAqModel
