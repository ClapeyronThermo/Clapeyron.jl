abstract type ReactiveEoSModel <: EoSModel end

struct ReactiveParams{T} <: ParametricEoSParam{T}
    ΔHf::SingleParam{T}
    Sf::SingleParam{T}
end

struct ReactiveModel{T} <: ReactiveEoSModel
    components::Vector{String}
    reactions::Vector
    params::ReactiveParams{Float64}
    eosmodel::T
    stoichiometry::Matrix{Float64}
end

"""
    ReactiveModel(components, reactions; model, userlocations = String[], verbose = false)

Reactive system, where the equilibrium constants are calculated from ideal gas formation properties.

## Input parameters
- `Hf`: Single Parameter (`Float64`) - Ideal gas enthalpy of formation at 298.15 K, 1 bar `[J·mol⁻¹]`
- `Sf`: Single Parameter (`Float64`) - Ideal gas absolute entropy at 298.15 K, 1 bar `[J·mol⁻¹·K⁻¹]`

The formation properties are only required for species that take part in a reaction.

## Description
Each reaction is a list of `species => coefficient` pairs, with negative coefficients for the reactants.
`model` has to have the same components as the reactive model, in the same order.

The standard state is the pure ideal gas at 1 bar and the temperature of the system. The enthalpy of reaction is assumed to be constant.

## Example
```julia
species = ["ethanol","acetic acid","ethyl acetate","water"]
reactions = [("ethanol"=>-1,"acetic acid"=>-1,"ethyl acetate"=>1,"water"=>1)]
model = ReactiveModel(species, reactions; model = PCSAFT(species))
equilibrate(model, 1e5, 298.15, [0.5,0.5,0.0,0.0])
```
"""
function ReactiveModel(_components, reactions::Vector;
                       model::EoSModel,
                       userlocations=String[],
                       verbose=false)
    components = format_components(_components)
    ν = reaction_stoichiometry(components,reactions,model)
    params = getparams(components, ["properties/formation.csv"]; userlocations = userlocations, ignore_missing_singleparams = ["Hf","Sf"], verbose = verbose)
    check_formation_params(params,("Hf","Sf"),components,ν)
    packagedparams = ReactiveParams{Float64}(params["Hf"],params["Sf"])
    return ReactiveModel(components,reactions,packagedparams,model,ν)
end

reference_chemical_potential_type(model::ReactiveEoSModel) = :ideal_gas

"""
    ideal_Keq(model::ReactiveEoSModel,T)

Equilibrium constant of each reaction at the temperature `T`, calculated from the formation properties of the species.
"""
ideal_Keq(model::ReactiveEoSModel,T) = exp.(reaction_lnK(model,T))

function reaction_lnK(model::ReactiveModel,T)
    ΔHf = model.params.ΔHf.values
    Sf = model.params.Sf.values
    return stoichiometric_coefficient(model)' * (@. -(ΔHf - T*Sf)/(R̄*T))
end

"""
    stoichiometric_coefficient(model::ReactiveEoSModel)

Matrix of stoichiometric coefficients, with a row for each species and a column for each reaction.
"""
stoichiometric_coefficient(model::ReactiveEoSModel) = model.stoichiometry

function reaction_stoichiometry(components,reactions,eosmodel)
    eos_components = component_list(eosmodel)
    if eos_components != components
        throw(ArgumentError("the components of the reactive model ($components) and of the equation of state ($eos_components) must be the same, in the same order."))
    end
    ν = zeros(length(components),length(reactions))
    for (i,reaction) in enumerate(reactions), (species,coeff) in reaction
        j = findfirst(isequal(species),components)
        j === nothing && throw(ArgumentError("species \"$species\" of reaction $i is not a component of the model."))
        ν[j,i] += coeff
    end
    if is_electrolyte(eosmodel)
        ΔZ = ν' * component_charges(eosmodel)
        i = findfirst(x -> abs(x) > 1e-10,ΔZ)
        i === nothing || throw(ArgumentError("reaction $i does not conserve charge."))
    end
    rank(ν) == length(reactions) || throw(ArgumentError("the reactions are not linearly independent."))
    return ν
end

#the formation properties are only needed for the species that react.
function check_formation_params(params,names,components,ν)
    for name in names, i in eachindex(components)
        all(iszero,@view ν[i,:]) && continue
        if !haskey(params,name) || params[name].ismissingvalues[i]
            throw(ArgumentError("missing formation property \"$name\" for \"$(components[i])\", that takes part in a reaction."))
        end
    end
end

function show_reactions(io::IO,model::ReactiveEoSModel)
    nr = length(model.reactions)
    print(io,"and ",nr,nr == 1 ? " reaction:" : " reactions:")
    for reaction in model.reactions
        side(s) = join((string(abs(c)," ",k) for (k,c) in reaction if s*c > 0)," + ")
        print(io,"\n ",side(-1)," <=> ",side(1))
    end
end

function Base.show(io::IO, mime::MIME"text/plain", model::ReactiveEoSModel)
    nc = length(model)
    println(io,typeof(model)," with ",nc,nc == 1 ? " component:" : " components:")
    show_pairs(io,model.components)
    println(io)
    show_reactions(io,model)
end

export ReactiveModel
