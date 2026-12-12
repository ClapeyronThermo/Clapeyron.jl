#=
struct CompositeModel{𝔽,𝕊} <: EoSModel
    components::Vector{String}
    fluid::𝔽
    solid::𝕊
    mapping::Union{Vector{Pair{Vector{Tuple{String,Int64}},Tuple{String,Int64}}},Nothing}
end
=#

"""
function CompositeModel(components ;
mapping = nothing,
liquid = nothing,
gas = nothing,
fluid = nothing,
solid = nothing,
saturation = nothing,
melting = nothing,
sublimation = nothing,
gas_userlocations = String[],
liquid_userlocations = String[],
fluid_userlocations = String[],
solid_userlocations = String[],
saturation_userlocations = String[],
melting_userlocations = String[],
sublimation_userlocations = String[],
verbose = false,
reference_state = nothing)

Model that holds representations of fluid (and/or solid) that aren't evaluated using the Helmholtz energy-based approach used in the rest of the library.

It contains a fluid model, a solid model (optional), and a mapping between the solid and liquid components (if necessary).

There are three available representations for the fluid model:

  - A Helmholtz-based EoS.
  - Fluid Correlations, consisting in a gas model, a correlation for obtaining the saturation pressure, and a liquid model. Both gas and liquid models can optionally be Helmholtz models too, but correlations for saturated liquid and vapour are also allowed.
  - Activity models, consisting of a liquid activity and a model for the fluid. The fluid model can be a Helmholtz-based model, or another `CompositeModel` containing correlations.
    When the solid field is specified, some properties (like `volume`) start taking in account the solid phase in their calculations. Optionally, there are other models that provide specific correlations for SLE equilibria (like `SolidHfus`).

The solid model is optional and does not impact VLE (and LLE) calculations. There are two available representations for the solid model:

  - a Helmholtz-based EoS, can be used to calculate both melting/sublimation and solubilities.
  - Chemical Potential models, can be used for solubilities.

## Examples:

  - Saturation pressure calculated using Correlations:

```julia-repl
julia> model = CompositeModel([\"water\"], liquid = RackettLiquid, saturation = DIPPR101Sat, gas = BasicIdeal)
Composite Model (Correlation-Based) with 1 component:
 Gas Model: BasicIdeal()
 Liquid Model: RackettLiquid("water")
 Saturation Model: DIPPR101Sat("water")

julia> saturation_pressure(model, 373.15)
(101260.56298096628, 1.8234039042643886e-5, 0.030639190960720403)
```

  - Bubble Pressure, calculated using fluid correlations and a Raoult solver:

```julia-repl
julia> model = CompositeModel([\"octane\", \"heptane\"], liquid = RackettLiquid, saturation = DIPPR101Sat, gas = BasicIdeal)
Composite Model (Correlation-Based) with 2 components:
 Gas Model: BasicIdeal()
 Liquid Model: RackettLiquid("octane", "heptane")
 Saturation Model: DIPPR101Sat("octane", "heptane")

julia> bubble_pressure(model, 300.15, [0.9, 0.1])
(2552.3661540464022, 0.00015684158726046333, 0.9777538974501402, [0.7376170278676232, 0.2623829721323768])
```

  - Bubble Pressure, using an Activity Model along with another model for fluid properties:

```julia-repl
julia> model = CompositeModel([\"octane\", \"heptane\"], liquid = UNIFAC, fluid = PR)
Composite Model (γ-ϕ) with 2 components:
 Activity Model: UNIFAC{PR{BasicIdeal, PRAlpha, NoTranslation, vdW1fRule}}("octane", "heptane")
 Fluid Model: PR{BasicIdeal, PRAlpha, NoTranslation, vdW1fRule}("octane", "heptane")

julia> bubble_pressure(model, 300.15, [0.9, 0.1])
(2694.150594740186, 0.00016898441224336215, 0.9239727973658585, [0.7407077952279438, 0.2592922047720562])

#using a correlation-based fluid

julia> fluidmodel = CompositeModel([\"octane\", \"heptane\"], liquid = RackettLiquid, saturation = DIPPR101Sat, gas = BasicIdeal);
model2 = CompositeModel(["octane","heptane"],liquid = UNIFAC, fluid = fluidmodel)
Composite Model (γ-ϕ) with 2 components:
 Activity Model: UNIFAC{PR{BasicIdeal, PRAlpha, NoTranslation, vdW1fRule}}("octane", "heptane")
 Fluid Model: FluidCorrelation{BasicIdeal, RackettLiquid, DIPPR101Sat}("octane", "heptane")

julia> bubble_pressure(model2, 300.15, [0.9, 0.1])
(2551.6008524130893, 0.00015684158726046333, 0.9780471551726359, [0.7378273929683233, 0.2621726070316766])
```
"""
CompositeModel

"""
    RestrictedEquilibriaModel <: EoSModel

Abstract type of models that implement simplifications over the equality of chemical potentials approach for phase equilibria. Subtypes of `RestrictedEquilibriaModel` are the `GammaPhi` (activity + gas), `FluidCorrelation` (for fluid phase change and volume correlations) and `SolidCorrelation` (for solid phase change and solid volume correlations).
"""
RestrictedEquilibriaModel

include("FluidCorrelation.jl")
include("SolidCorrelation.jl")
include("GammaPhi.jl")
include("GenericAncEvaluator.jl")
include("SolidModel/IAPWS06.jl")
include("SaturationModel/SaturationModel.jl")
include("LiquidVolumeModel/LiquidVolumeModel.jl")
include("SolidModel/SolidModel.jl")
include("PolExpVapour.jl")

function init_model_act(model, components, userlocations, verbose)
    init_model(model, components, userlocations, verbose)
end

function init_model_act(model::Union{Type{<:ActivityModel}, Base.Function}, components, userlocations, verbose)
    if verbose
        @info "Building an instance of $(info_color(string(model))) with components $components, without its inner puremodel"
    end
    try
        model(components; userlocations, verbose, puremodel = BasicIdeal())
    catch e
        if e isa MethodError
            #check for invalid keyword :puremodel. that means that the model does not support puremodel
            #start as usual
            if e.args isa NamedTuple && haskey(e.args, :puremodel) && length(e.args) == 1
                init_model(model, components, userlocations, verbose)
            else
                rethrow(e)
            end
        else
            rethrow(e)
        end
    end
end

##mapping utilities:

_mapping_split(model::CompositeModel) = _mapping_split(model, model.mapping)
_mapping_split(model::CompositeModel, ::Nothing) = [[i] for i in 1:length(model)]
function _mapping_split(model::CompositeModel, mapping)
    comps = component_list(model)
    comps_fluid = map.(first, first.(mapping))
    idxs = Vector{Int64}.(indexin.(comps_fluid, Ref(comps)))
    return idxs
end

_mapping_fractions(model::CompositeModel) = _mapping_fractions(model, model.mapping)
_mapping_fractions(model::CompositeModel, ::Nothing) = [[1.0] for i in 1:length(model)]

function _mapping_fractions(model::CompositeModel, mapping)
    #idx = _mapping_split(model,mapping)
    #comps = component_list(model)
    n_fluids = map.(last, first.(mapping))
    n_solids = map(last, last.(mapping))
    return n_fluids .* inv.(n_solids)
    #idxs = Vector{Int64}.(indexin.(comps_fluid,Ref(comps)))
end

function CompositeModel(components;
    mapping = nothing,
    liquid = nothing,
    gas = nothing,
    fluid = nothing,
    solid = nothing,
    saturation = nothing,
    melting = nothing,
    sublimation = nothing,
    gas_userlocations = String[],
    liquid_userlocations = String[],
    fluid_userlocations = String[],
    solid_userlocations = String[],
    saturation_userlocations = String[],
    melting_userlocations = String[],
    sublimation_userlocations = String[],
    verbose = false,
    reference_state = nothing)
    components = format_gccomponents(components)
    _components = format_components(components)

    #take care of the solid phase first
    if melting == sublimation === nothing
        init_solid = init_model(solid, components, solid_userlocations, verbose)
    else
        init_solid_phase = init_model(solid, components, solid_userlocations, verbose)
        init_melting = init_model(melting, components, melting_userlocations, verbose)
        init_sublimation = init_model(sublimation, components, sublimation_userlocations, verbose)
        init_solid = SolidCorrelation(_components, init_solid_phase, init_melting, init_sublimation)
    end

    _fluid = init_model(fluid, components, fluid_userlocations, verbose)
    if _fluid isa EoSModel && liquid == gas == saturation === nothing
        #case 1: fluid isa EoSModel. no other model is specified
        if !(_fluid isa ActivityModel)
            init_fluid = _fluid
        else
            error("Activity models only represent the liquid phase. Please specify a fluid phase model.")
        end
    elseif fluid === nothing && !isnothing(liquid) && !isnothing(gas) && !isnothing(saturation)
        #case 2: fluid not specified, V,L,sat specified, use FluidCorrelation struct
        init_gas = init_model(gas, components, gas_userlocations, verbose)
        init_liquid = init_model(liquid, components, liquid_userlocations, verbose)
        init_sat = init_model(saturation, components, saturation_userlocations, verbose)
        init_fluid = FluidCorrelation(_components, init_gas, init_liquid, init_sat, nothing)
    elseif !isnothing(_fluid) && !isnothing(liquid) && (gas == saturation === nothing)
        #case 3: liquid activity and a model for the fluid.
        init_liquid = init_model_act(liquid, components, liquid_userlocations, verbose)
        if init_liquid isa ActivityModel
            #case 3.a, the fluid itself is a composite model. unwrap the fluid field.
            if _fluid isa CompositeModel
                _fluid = init_puremodel(_fluid.fluid, components, nothing, verbose)
            else
                _fluid = init_puremodel(_fluid, components, nothing, verbose)
            end
            init_fluid = GammaPhi(_components, init_liquid, _fluid)
        else
            #case 3.b, one alternative is to leave this as an error.
            init_gas = _fluid
            init_sat = _fluid
            init_fluid = FluidCorrelation(_components, init_gas, init_liquid, init_sat, nothing)
        end
    elseif !isnothing(liquid) && (fluid == gas == saturation === nothing)
        #legacy case, maybe we are constructing an activity that has a puremodel
        init_liquid = init_model(liquid, components, liquid_userlocations, verbose)
        if init_liquid isa ActivityModel
            if hasfield(typeof(init_liquid), :puremodel)
                pure = init_liquid.puremodel
            else
                pure = init_puremodel(BasicIdeal(), components, userlocations, verbose)
            end
            init_fluid = GammaPhi(_components, init_liquid, pure)
        else
            throw(ArgumentError("Invalid specification for CompositeModel"))
        end
    else
        throw(ArgumentError("Invalid specification for CompositeModel"))
    end

    if isnothing(init_fluid) || isnothing(init_solid) && isnothing(mapping)
        _mapping = nothing
    elseif isnothing(mapping) && (!hasfield(typeof(init_fluid), :components) || !hasfield(typeof(init_solid), :components))
        _mapping = nothing
    else
        if isnothing(mapping) && init_fluid.components!=init_solid.components
            throw(ArgumentError("Invalid specification for CompositeModel. Please specify mapping between species in solid and liquid phase"))
        elseif isnothing(mapping) && init_fluid.components==init_solid.components
            _mapping = [[(i, 1)]=>(i, 1) for i in _components]
        elseif !isnothing(mapping)
            _mapping = Pair{Vector{Tuple{String, Int}}, Tuple{String, Int}}[]
            for mi in mapping
                k, v = mi
                push!(_mapping, collect(k)=>v)
            end
        end
    end
    model = CompositeModel(_components, init_fluid, init_solid, _mapping, ReferenceState(:solid))
    set_reference_state!(model, reference_state, verbose = verbose)
    set_solid_reference_state!(model, verbose = verbose)
    return model
end

function set_solid_reference_state!(model::CompositeModel; verbose = false)
    solid = solid_model(model)
    isnothing(solid) && return nothing
    ref_solid = gibbsmodel_reference_state_consts(solid)
    if isnothing(ref_solid)
        verbose && @info "$(typeof(solid)) does not have Clapeyron.gibbsmodel_reference_state_consts defined. skipping solid reference initialization"
        return nothing
    end
    fluid = fluid_model(model)
    ref = model.solid_reference_state
    mapped_split = _mapping_split(model)
    mapped_fractions = _mapping_fractions(model)
    xs = SA[1.0]
    initialize_reference_state!(model.solid, ref)
    #TODO: support mapping
    if isone(length(solid)) && isone(length(fluid))
        k1, k2 = calculate_gibbs_reference_state(solid, fluid)
        ref.a0[1] = k1
        ref.a1[1] = k2
    else
        pure_solid = split_pure_model(solid)
        mapped_fluid = split_model(fluid, mapped_split) #inject mapping here
        k = calculate_gibbs_reference_state.(pure_solid, mapped_fluid, Ref(xs), mapped_fractions)
        ref.a0 .= first.(k)
        ref.a1 .= last.(k)
    end
    return nothing
end

reference_state(model::CompositeModel) = reference_state(model.fluid)

function __calculate_reference_state_consts(model::CompositeModel, v, T, p, z, H0, S0, phase)
    #∑z = sum(z)
    S00 = entropy(model, p, T, z, phase = phase)
    a1 = (S00 - S0)#/∑z
    H00 = enthalpy(model, p, T, z, phase = phase)
    a0 = (-H00 + H0)#/∑z
    return a0, a1
end

function Base.show(io::IO, mime::MIME"text/plain", model::CompositeModel)
    fluid = model.fluid
    solid = model.solid

    print(io, "Composite Model")
    if fluid isa GammaPhi && solid === nothing
        print(io, " (γ-ϕ)")
    elseif fluid isa FluidCorrelation && solid === nothing
        print(io, " (Correlation-Based)")
    end
    length(model) == 1 && print(io, " with 1 component:")
    length(model) > 1 && print(io, " with ", length(model), " components:")
    println(io)
    show_pairs(io, model.components)

    if solid !== nothing
        if solid isa SolidCorrelation
            solid.phase !== nothing && print(io, '\n', "Solid Phase Model: ", typeof(model.solid))
            solid.melting !== nothing && print(io, '\n', "Melting Model: ", typeof(model.melting))
            solid.sublimation !== nothing && print(io, '\n', "Sublimation Model: ", typeof(model.saturation))
        else
            print(io, '\n', "Solid Model: ", solid)
        end
    end

    if fluid !== nothing
        if fluid isa GammaPhi
            act = fluid.activity
            if hasfield(typeof(act), :puremodel)
                print(io, '\n', "Activity Model: ", parameterless_type(act))
            else
                print(io, '\n', "Activity Model: ", typeof(act))
            end
            print(io, '\n', "Fluid Model: ", typeof(fluid.fluid.model)) #on gamma-phi, fluid is an EoSVectorParam
        elseif fluid isa FluidCorrelation
            fluid.gas !== nothing && print(io, '\n', "Gas Model: ", typeof(fluid.gas))
            fluid.liquid !== nothing && print(io, '\n', "Liquid Model: ", typeof(fluid.liquid))
            fluid.saturation !== nothing && print(io, '\n', "Saturation Model: ", typeof(fluid.saturation))
        else
            fluid !== nothing && print(io, '\n', "Fluid Model: ", fluid)
        end
    end
    show_reference_state(io, model; space = true)
end

Base.eltype(model::CompositeModel{<:Any, Nothing}) = eltype(model.fluid)
Base.eltype(model::CompositeModel) = Base.promote_eltype(model.fluid, model.solid)
fluid_model(model::CompositeModel) = model.fluid
solid_model(model::CompositeModel) = model.solid
molecular_weight(model::CompositeModel, z) = molecular_weight(model.fluid, z)
idealmodel(model::M) where M <: CompositeModel = idealmodel(model.fluid)

function volume_impl(model::CompositeModel, p, T, z, phase, threaded, vol0)
    if model.solid === nothing
        return volume_impl(model.fluid, p, T, z, phase, threaded, vol0)
    elseif model.fluid === nothing
        return volume_impl(model.solid, p, T, z, phase, threaded, vol0)
    end

    if is_liquid(phase) || is_vapour(phase)
        return volume_impl(model.fluid, p, T, z, phase, threaded, vol0)
    elseif is_solid(phase)
        if !isnothing(model.solid)
            return volume_impl(model.solid, p, T, z, phase, threaded, vol0)
        else
            _0 = zero(p+T+first(z)+one(eltype(model)))
            nan = _0/_0
            return nan
        end
    else #phase = :unknown
        #there is a Helmholtz energy model in fluid and solid phases.
        #this requires checking evaluating all volumes and checking
        #what value is the correct one via Gibbs energies.
        if has_a_res(model.fluid) && has_a_res(model.solid)
            return default_volume_impl(model, p, T, z, phase, threaded, vol0)
        else
            #TODO: implement these when we have an actual sublimation-melting empiric model.
            throw(error("automatic phase detection not implemented for $(typeof(model))"))
        end
    end
end

#dispatcher for bulk properties
function PT_property(model::CompositeModel, p, T, z, phase, threaded, vol0, f::F, vol::V) where {F, V}
    if model.solid === nothing || is_liquid(phase) || is_vapour(phase)
        return PT_property(model.fluid, p, T, z, phase, threaded, vol0, f, vol)
    end

    if model.fluid === nothing || is_solid(phase)
        return PT_property(model.solid, p, T, z, phase, threaded, vol0, f, vol)
    end

    if is_unknown(phase) || phase == :stable
        throw(error("automatic phase detection not implemented for $(typeof(model))"))
    end
    throw(error("invalid phase specifier: $phase"))
end

__γ_unwrap(model::CompositeModel) = __γ_unwrap(model.fluid)

reference_chemical_potential_type(model::CompositeModel) = reference_chemical_potential_type(model.fluid)

@inline saturation_model(model::CompositeModel) = saturation_model(model.fluid)

#defer bubbledew eq to the fluid field

for prop in [:bubble_pressure, :bubble_temperature,
    :dew_pressure, :dew_temperature,
    :tp_flash, :ph_flash, :vt_flash, :ts_flash, :ps_flash,
    :saturation_pressure, :saturation_temperature]
    @eval begin
        function init_preferred_method(method::typeof($prop), model::CompositeModel, kwargs)
            init_preferred_method(method, model.fluid, kwargs)
        end
    end
end

function bubble_pressure(model::CompositeModel, T, x::AbstractVector, method::ThermodynamicMethod)
    return bubble_pressure(model.fluid, T, x, method)
end

function bubble_temperature(model::CompositeModel, T, x::AbstractVector, method::ThermodynamicMethod)
    return bubble_temperature(model.fluid, T, x, method)
end

function dew_pressure(model::CompositeModel, T, x::AbstractVector, method::ThermodynamicMethod)
    return dew_pressure(model.fluid, T, x, method)
end

function dew_temperature(model::CompositeModel, T, x::AbstractVector, method::ThermodynamicMethod)
    return dew_temperature(model.fluid, T, x, method)
end

__tpflash_cache_model(model::CompositeModel{<:Any, Nothing}, p, T, z, equilibrium) = __tpflash_cache_model(model.fluid, p, T, z, equilibrium)

#TODO: for svle equilibria, PTFlashWrapper should also have a solid field.
function PTFlashWrapper(model::CompositeModel{<:GammaPhi, Nothing}, p, T, z, equilibrium)
    return PTFlashWrapper(model.fluid, p, T, z, equilibrium)
end

function gibbs_solvation(model::CompositeModel, T)
    binary_component_check(gibbs_solvation, model)
    return gibbs_solvation(model.fluid, T)
end

function promote_model(::Type{T}, model::CompositeModel) where T <: Number
    components = model.components
    fluid = promote_model(T, model.fluid)
    solid = promote_model(T, model.solid)
    mapping = model.mapping
    reference = model.solid_reference_state
    return CompositeModel(components, fluid, solid, mapping, reference)
end

function split_pure_solid(model::CompositeModel)
    idx = _mapping_split(model)
    fluid = split_model(model.fluid, idx)
    solid = split_model(model.solid)
    mapping = split_model(model.mapping)
    comps = split_model(model.components, idx)
    ref = split_model(model.solid_reference_state)
    return CompositeModel.(comps, fluid, solid, mapping, ref)
end

function calculate_gibbs_reference_state(model::CompositeModel)
    solid = solid_model(model)
    single_component_check(calculate_gibbs_reference_state, solid)
    ref = model.solid_reference_state
    if length(ref.z0) == 0
        fluid = fluid_model(model)
        return calculate_gibbs_reference_state(solid, fluid)
    else
        a0, a1 = ref.a0[1], ref.a1[1]
        return a0, a1
    end
end

function init_preferred_method(method::typeof(bubble_pressure), model::RestrictedEquilibriaModel, kwargs)
    return ActivityBubblePressure(; kwargs...)
end

function init_preferred_method(method::typeof(bubble_temperature), model::RestrictedEquilibriaModel, kwargs)
    return FugBubbleTemperature(; kwargs...)
end

function init_preferred_method(method::typeof(dew_pressure), model::RestrictedEquilibriaModel, kwargs)
    return ActivityDewPressure(; kwargs...)
end

function init_preferred_method(method::typeof(dew_temperature), model::RestrictedEquilibriaModel, kwargs)
    return FugDewTemperature(; kwargs...)
end

function _edge_pressure(model::RestrictedEquilibriaModel, T, z, v0, crit_retry::Bool)
    wrapper = __tpflash_cache_model(model, NaN, T, z, :vle)
    return _edge_pressure(wrapper, T, z, v0, crit_retry)
end

function _edge_temperature(model::RestrictedEquilibriaModel, p, z, v0)
    wrapper = __tpflash_cache_model(model, p, NaN, z, :vle)
    return _edge_temperature(wrapper, p, z, v0)
end

for xy in [:ph, :ps, :ts, :vt]
    xyz = Symbol(xy, :_flash)
    @eval begin
        function init_preferred_method(method::typeof($xyz), model::RestrictedEquilibriaModel, kwargs)
            return RRXYFlash(; kwargs...)
        end
    end
end

for xy in [:qt, :qp]
    xyz = Symbol(xy, :_flash)
    @eval begin
        function init_preferred_method(method::typeof($xyz), model::RestrictedEquilibriaModel, kwargs)
            return RRQXFlash(; kwargs...)
        end
    end
end

export CompositeModel
