"""
    FlashResult(compositions,fractions,volumes,data::FlashData)
    FlashResult(model,p,T,z,compositions,fractions,volumes,g = nothing;sort = true)
    FlashResult(model,p,T,compositions,fractions,volumes,g = nothing;sort = true)
    FlashResult(model,p,T,z;phase = :unknown)
    FlashResult(p,T,z,compositions,fractions,volumes,g = nothing;sort = true)
    FlashResult(p,T,compositions,fractions,volumes,g = nothing;sort = true)
    FlashResult(flash::FlashResult,g = nothing;sort = true)

Structure used to contain the result of a flash.
Contains a list of molar compositions, a list of molar amounts per phase, a list of molar volumes and an auxiliary struct, `FlashData`, containing the pressure, temperature and reduced Gibbs energy.
When an `EoSModel` is used as an input for a `FlashResult`, the reduced molar Gibbs energy (g = g/NRT) is calculated, if not provided.
By default, the phases are sorted by volume, this can be changed by passing the keyword argument `sort = false`
`FlashResult(model,p,T,z;phase)` constructs a single phase `FlashResult`.
If the bulk composition `z` is provided, it will be used to scale the fractions, forcing `sum(fractions) == sum(z)`
"""
struct FlashResult{C, B, V, D}
    compositions::C
    fractions::B
    volumes::V
    data::D
end

"""
    FlashData

Auxiliary struct that contains information about the current `FlashResult` object. It stores the pressure, temperature and reduced Gibbs energy (`g = G/nRT`),
the index of the vapour phase (`vapour_idx`, `0` if not identified, `-1` if there is no vapour phase) and the index of the first solid phase (`solid_idx`, `0` if not identified, `-1` if there is no solid phase). Solid phases are stored after the fluid phases.
"""
struct FlashData{R}
    p::R
    T::R
    g::R
    vapour_idx::Int
    solid_idx::Int
end

Base.show(io::IO, ::MIME"text/plain", options::FlashData) = show_as_namedtuple(io, options)
Base.show(io::IO, options::FlashData) = show_as_namedtuple(io, options)

Solvers.primalval(data::FlashData) = FlashData(primalval(data.p), primalval(data.T), primalval(data.g), data.vapour_idx, data.solid_idx)
Solvers.primalval(result::FlashResult) = FlashResult(primalval.(result.compositions), primalval(result.fractions), primalval(result.volumes), primalval(result.data))

function Solvers.recursive_fd_extract_derivative(X::XX, result::FlashResult) where XX
    comps = Solvers.recursive_fd_extract_derivative.(X, result.compositions)
    β = Solvers.recursive_fd_extract_derivative(X, result.fractions)
    vols = Solvers.recursive_fd_extract_derivative(X, result.volumes)
    T = Solvers.recursive_fd_extract_derivative(X, result.data.T)
    p = Solvers.recursive_fd_extract_derivative(X, result.data.p)
    g = Solvers.recursive_fd_extract_derivative(X, result.data.g)
    data = FlashData(p, T, g, result.data.vapour_idx, result.data.solid_idx)
    return FlashResult(comps, β, vols, data)
end

function Solvers.recursive_fd_value(result::FlashResult)
    comps = Solvers.recursive_fd_value.(result.compositions)
    β = Solvers.recursive_fd_value(result.fractions)
    vols = Solvers.recursive_fd_value(result.volumes)
    T = Solvers.recursive_fd_value(result.data.T)
    p = Solvers.recursive_fd_value(result.data.p)
    g = Solvers.recursive_fd_value(result.data.g)
    data = FlashData(p, T, g, result.data.vapour_idx, result.data.solid_idx)
    return FlashResult(comps, β, vols, data)
end

function Base.copyto!(dest::FlashResult, src::FlashResult)
    @assert numphases(dest) == numphases(src)
    @assert length(dest.compositions[1]) == length(src.compositions[1])
    copyto!(dest.volumes, src.volumes)
    copyto!(dest.fractions, src.fractions)
    dest_comps, src_comps = dest.compositions, src.compositions
    for i in 1:numphases(dest)
        copyto!(dest_comps[i], src_comps[i])
    end
    return dest
end

FlashData(p, T, g) = FlashData(p, T, g, 0)

function FlashData(p, T, g, i, s = 0)
    _p, _T, _g = promote(p, T, something(g, zero(p)))
    return FlashData{typeof(_p)}(_p, _T, _g, i, s)
end

FlashData(; p, T, g = NaN, vapour_idx = -1, solid_idx = 0) = FlashData(p, T, g, vapour_idx, solid_idx)
FlashData(p, T) = FlashData(p, T, 1.0*zero(p), 0)

#mol checker, with gibbs
function FlashResult(model::EoSModel, p, T, z::Union{Number, AbstractVector{<:Number}}, comps, β, volumes, g = nothing; sort = true, vapour_phase_index = 0, solid_phase_index = 0)
    ∑β = sum(β)
    ∑z = sum(z)
    if !isapprox(∑z, ∑β)
        _β = β * (∑z/∑β)
    else
        _β = β * one(∑z/∑β)
    end
    return FlashResult(model, p, T, comps, _β, volumes, g; sort, vapour_phase_index, solid_phase_index)
end

#constructor that fills the Gibbs energy automatically
function FlashResult(model::EoSModel, p, T, comps, β, volumes, g = nothing; sort = true, vapour_phase_index = 0, solid_phase_index = 0)
    if g === nothing
        data = FlashData(p, T, zero(p), vapour_phase_index, solid_phase_index)
        flash = FlashResult(comps, β, volumes, data)
        Gmix = gibbs_energy(model, flash)
        _g = Gmix/(sum(β)*Rgas(model)*T)
    else
        _g = g
    end
    return FlashResult(p, T, comps, β, volumes, _g; sort, vapour_phase_index, solid_phase_index)
end

#mol checker, without gibbs
function FlashResult(p::Number, T::Number, z::Union{Number, AbstractVector{<:Number}}, comps, β, volumes, g = nothing; sort = true, vapour_phase_index = 0, solid_phase_index = 0)
    ∑β = sum(β)
    ∑z = sum(z)
    if !isapprox(∑z, ∑β)
        _β = β * (∑z/∑β)
    else
        _β = β * one(∑z/∑β)
    end
    return FlashResult(p, T, comps, _β, volumes, g; sort, vapour_phase_index, solid_phase_index)
end

#constructor that does not fill the gibbs field
function FlashResult(p::Number, T::Number, comps, β, volumes, g = nothing; sort = true, vapour_phase_index = 0, solid_phase_index = 0)
    data = FlashData(p, T, g, vapour_phase_index, solid_phase_index)
    nf = solid_phase_index > 0 ? solid_phase_index - 1 : length(volumes)
    if !sort || issorted(@view(volumes[1:nf]))
        return FlashResult(comps, β, volumes, data)
    else
        idx = vcat(sortperm(@view(volumes[1:nf])), (nf + 1):length(volumes))
        vap_new = 0
        if vapour_phase_index > 0
            vap_new = findfirst(==(vapour_phase_index), idx)
        elseif vapour_phase_index == -1
            vap_new = -1
        end
        sorted_data = FlashData(data.p, data.T, data.g, vap_new, solid_phase_index)
        return FlashResult(comps[idx], β[idx], volumes[idx], sorted_data)
    end
end

#flash remaker
function FlashResult(x::FlashResult, g = nothing; sort = true, vapour_phase_index = x.data.vapour_idx, solid_phase_index = x.data.solid_idx)
    comps, β, volumes, data = x.compositions, x.fractions, x.volumes, x.data
    if g !== nothing
        _g = g
    else
        _g = data.g
    end
    return FlashResult(data.p, data.T, comps, β, volumes, _g; sort, vapour_phase_index, solid_phase_index)
end

#=
The result in the number type TT: compositions Vector{Vector{TT}}, fractions and volumes Vector{TT}, FlashData{TT}. A
flash whose volumes or Gibbs energy are not inferred gets a concrete return type this way.
=#
function typed_flash_result(::Type{TT}, r::FlashResult) where TT
    d = r.data
    comps = Vector{TT}[xi for xi in r.compositions]
    return FlashResult(comps, collect(TT, r.fractions), collect(TT, r.volumes), FlashData{TT}(d.p, d.T, d.g, d.vapour_idx, d.solid_idx))
end

#constructor for single phase
function FlashResult(model::EoSModel, p::Number, T::Number, z; phase = :unknown)
    ∑z = sum(z)
    comps = [z ./ ∑z]
    volumes = [volume(model, p, T, z; phase = phase)/∑z]
    β = [∑z*one(eltype(volumes))]
    vapour_phase_index = if is_liquid(phase)
        -1
    elseif is_vapour(phase)
        1
    else
        0
    end
    return FlashResult(model, p, T, comps, β, volumes; sort = false, vapour_phase_index = vapour_phase_index)
end

#nan constructor
function FlashResultInvalid(nc::Int, val::Number)
    nan = zero(val)/zero(val)
    β = [nan]
    comps = [fill(nan, nc)]
    volumes = [nan]
    data = FlashData(nan, nan, nan)
    return FlashResult(comps, β, volumes, data)
end

function FlashResultInvalid(nc::SVector{N, T}, val::Number) where {N, T}
    nan = zero(T)/zero(T)
    xx = nc .* nan
    comps = [xx]
    volumes = [nan]
    β = [nan]
    data = FlashData(nan, nan, nan)
    return FlashResult(comps, β, volumes, data)
end

function Base.show(io::IO, mime::MIME"text/plain", obj::FlashResult)
    comps, β, volumes, data = obj
    np = length(comps)
    compact_io = IOContext(io, :compact => true)
    if data.solid_idx > 0
        print(io, data.vapour_idx > 0 ? (data.solid_idx > 2 ? "SVLE " : "SVE ") : "SLE ")
    elseif data.vapour_idx == -1
        print(io, "LLE ")
    elseif data.vapour_idx > 0
        print(io, "VLE ")
    end
    print(io, "Flash result at T = ")
    print(compact_io, data.T)
    print(io, ", p = ")
    print(compact_io, data.p)
    print(io, " with $np phase")
    if np != 1
        print(io, "s")
    end
    if np > 0
        println(io, ":")
        nt = map(comps, β, volumes) do xi, βi, vi
            (x = xi, β = βi, v = vi)
        end
        Base.print_matrix(IOContext(io, :compact => true), nt)
    end
end

Base.getindex(x::FlashResult, i::Int) = getfield(x, i)

Base.iterate(result::FlashResult) = (result.compositions, Val(:β))
Base.iterate(result::FlashResult, ::Val{:β}) = (result.fractions, Val(:v))
Base.iterate(result::FlashResult, ::Val{:v}) = (result.volumes, Val(:data))
Base.iterate(result::FlashResult, ::Val{:data}) = (result.data, Val(:done))
Base.iterate(result::FlashResult, ::Val{:done}) = nothing

Base.eltype(data::FlashData{R}) where R <: Number = R
Base.eltype(data::FlashData{R}) where R = Float64
Base.eltype(result::FlashResult) = Base.promote_eltype(result.compositions[1], result.volumes, result.fractions, result.data)

function index_expansion(x::FlashResult, idr::AbstractVector)
    if length(idr) == length(x.compositions[1])
        return x
    end
    newcomps = map(Base.Fix2(index_expansion, idr), x.compositions)
    return FlashResult(newcomps, x.fractions, x.volumes, x.data)
end

"""
    eachphase(result::FlashResult)

Iterates over the values of (V,T,z,β) for each phase.
"""
function eachphase(x::FlashResult)
    return Iterators.zip(x.volumes, FillArrays.fill(x.data.T, numphases(x)), x.compositions, x.fractions)
end

temperature(state::FlashResult) = state.data.T
pressure(state::FlashResult) = state.data.p
volume(state::FlashResult) = dot(state.fractions, state.volumes)
molar_density(state::FlashResult) = sum(state.fractions)/volume(state)

pressure(model::EoSModel, state::FlashResult) = pressure(state)
temperature(model::EoSModel, state::FlashResult) = temperature(state)
volume(model::EoSModel, state::FlashResult) = volume(state)
molar_density(model::EoSModel, state::FlashResult) = molar_density(state)

function __molecular_weight(model, state::FlashResult)
    comps, β = state.compositions, state.fractions
    ∑mi = zero(eltype(comps[1]))
    for i in eachindex(comps)
        mwi = molecular_weight(model, comps[i])
        ∑mi += β[i]*mwi
    end
    return ∑mi
end

function mass_density(model::EoSModel, state::FlashResult)
    V = volume(model, state)
    molar_weight = molecular_weight(model, state)
    return molar_weight/V
end

function mass_density(model::EoSModel, state::FlashResult, i::Integer)
    vi, xi = state.volumes[i], state.compositions[i]
    molar_weight = molecular_weight(model, xi)
    return molar_weight/vi
end

function volume(model::EoSModel, state::FlashResult, i::Integer)
    vi, βi = state.volumes[i], state.fractions[i]
    return vi*βi
end

function vapour_idx_to_symbol(vapour_phase_index, i)
    #phase == 0: phase not identified
    #phase > 0 : one vapour phase
    #phase > 0: zero vapour phases
    if vapour_phase_index != 0
        phase = vapour_phase_index == i ? :vapour : :liquid
    else
        phase = :unknown
    end
    return phase
end

function eval_flashresult_prop(model, state, f::F) where F
    p = pressure(state)
    T = temperature(state)
    cached_model = __tpflash_cache_model(model, p, T, state.compositions[1], :vle)
    res = zero(Base.promote_eltype(model, state))
    for i in 1:numphases(state)
        βi = state.fractions[i]
        xi = state.compositions[i]
        vi = state.volumes[i]
        phase = fluid_phase(state, i)
        res += βi*PT_property(cached_model, p, T, xi, phase, false, nothing, f, vi)
    end
    return res
end

function eval_flashresult_prop_i(model, state, f::F, i, unweighted) where F
    if i == 0
        return eval_flashresult_prop(model, state, f)
    end
    p = pressure(state)
    T = temperature(state)
    res = zero(Base.promote_eltype(model, state))
    βi = state.fractions[i]
    xi = state.compositions[i]
    vi = state.volumes[i]
    mm = unweighted ? one(βi) : βi
    cached_model = __tpflash_cache_model(model, p, T, state.compositions[1], :vle)
    phase = fluid_phase(state, i)
    res += mm*PT_property(cached_model, p, T, xi, phase, false, nothing, f, vi)
    return res
end

for prop in [:enthalpy, :entropy, :internal_energy, :helmholtz_energy, :gibbs_energy]
    @eval begin
        $prop(model::EoSModel, state::FlashResult) = eval_flashresult_prop(model, state, PT_to_VT($prop))
        $prop(model::EoSModel, state::FlashResult, i::Integer) = eval_flashresult_prop_i(model, state, PT_to_VT($prop), i, false)
    end
end

mass_entropy(model::EoSModel, state::FlashResult) = entropy(model, state)/molecular_weight(model, state)
mass_enthalpy(model::EoSModel, state::FlashResult) = enthalpy(model, state)/molecular_weight(model, state)
mass_internal_energy(model::EoSModel, state::FlashResult) = internal_energy(model, state)/molecular_weight(model, state)
mass_gibbs_energy(model::EoSModel, state::FlashResult) = gibbs_energy(model, state)/molecular_weight(model, state)
mass_helmholtz_energy(model::EoSModel, state::FlashResult) = helmholtz_energy(model, state)/molecular_weight(model, state)

for prop in [:mass_enthalpy, :mass_entropy, :mass_internal_energy, :mass_helmholtz_energy, :mass_gibbs_energy]
    @eval begin
        $prop(model::EoSModel, state::FlashResult, i::Integer) = eval_flashresult_prop_i(model, state, PT_to_VT($prop), i, true)
    end
end

function assert_only_phase_index(state::FlashResult)
    np = numphases(state)
    if isone(np)
        return 1
    elseif np > 1 #on some systems, there could be multiple phases, but only one fraction is nonzero
        βmax, imax = findmax(state.fractions)
        isfinite(βmax) || return imax #non finite value, return NaN, it will fail anyway.
        ∑β = sum(state.fractions)
        if βmax ≈ ∑β && all(>=(0), state.fractions)
            return imax
        else
            return 0
        end
    end
end

@inline identify_phase(state::FlashResult, i::Integer) = identify_phase(state.data, i)
@inline identify_phase(data::FlashData, i::Integer) = 0 < data.solid_idx <= i ? :solid : vapour_idx_to_symbol(data.vapour_idx, i)

is_solid(state::FlashResult, i::Integer) = is_solid(identify_phase(state, i))

function fluid_phase(state::FlashResult, i)
    phase = identify_phase(state, i)
    is_solid(phase) && throw(ArgumentError("phase $i of the FlashResult is a solid phase, its properties cannot be calculated with the fluid model"))
    return phase
end
@inline identify_phase(i0::Integer, i::Integer) = vapour_idx_to_symbol(i0, i)

function identify_phase(model::EoSModel, state::FlashResult, i::Integer)
    phase0 = identify_phase(state, i)
    !is_unknown(phase0) && return phase0
    return identify_phase(model, pressure(state), temperature(state), state.compositions[i], vol = state.volumes[i])
end

for prop in [:isochoric_heat_capacity, :isobaric_heat_capacity, :adiabatic_index,
    :mass_isochoric_heat_capacity, :mass_isobaric_heat_capacity,
    :isothermal_compressibility, :isentropic_compressibility, :speed_of_sound,
    :isobaric_expansivity, :joule_thomson_coefficient, :inversion_temperature,
    #higher :derivative :order :properties
    :fundamental_derivative_of_gas_dynamics,
    #volume :properties
    :chemical_potential, :chemical_potential_res]
    # Mass-specific heat capacities and these two intensive responses do
    # not scale with the number of moles in the selected phase.
    unweighted = prop in (:mass_isochoric_heat_capacity, :mass_isobaric_heat_capacity,
        :isothermal_compressibility, :isobaric_expansivity)
    @eval begin
        function $prop(model::EoSModel, state::FlashResult)
            i = assert_only_phase_index(state)
            iszero(i) && invalid_property_multiphase_error($prop, numphases(state), pressure(state), temperature(state))
            return $prop(model, state, i)
        end

        $prop(model::EoSModel, state::FlashResult, i::Int) = eval_flashresult_prop_i(model, state, PT_to_VT($prop), i, $unweighted)
    end
end

function compressibility_factor(model::EoSModel, state::FlashResult)
    i = assert_only_phase_index(state)
    iszero(i) && invalid_property_multiphase_error(compressibility_factor, numphases(state), pressure(state), temperature(state))
    return compressibility_factor(model, state, i)
end

function compressibility_factor(model::EoSModel, state::FlashResult, i::Integer)
    pV = pressure(state)*state.volumes[i]
    RT = Rgas(model)*temperature(state)
    return pV/RT
end

function modified_gibbs(model::EoSModel, result::FlashResult; vapour_phase_index = result.data.vapour_idx)
    np = numphases(result)
    g = zero(Base.promote_eltype(result.compositions[1], result.fractions, result.volumes, result.data.p, result.data.T, model))
    p, T = result.data.p, result.data.T
    cached_model = __tpflash_cache_model(model, p, T, result.compositions[1], :vle)
    v = result.volumes
    β = result.fractions
    x = result.compositions
    vx = zero(g)
    for i in 1:np
        fluid_phase(result, i)
        phase = identify_phase(vapour_phase_index, i)
        gi, _ = modified_gibbs(cached_model, p, T, x[i], phase, v[i])
        g += β[i]*gi
        vx += β[i]*v[i]
    end
    return g, vx
end

#utilities to add/remove phases from an existing FlashResult

function split_phase!(result::FlashResult, i::Integer, wj, βj, vj)
    β = result.fractions
    comps = result.compositions
    volumes = result.volumes
    wi0, βi0 = comps[i], β[i]
    _wj = copy(wi0)
    nj = sum(wj)
    _wj .= wj ./ nj
    βj = Solvers.positive_linesearch(wi0, _wj, βj, s = -1, decay = 0.95)
    β[i] = βi0 - βi0*βj
    #add new phase

    push!(β, βi0*βj)
    push!(volumes, vj/nj)
    push!(comps, _wj)

    #remove moles from phase i
    wi0 .= wi0 .- βj .* _wj
    wi0 ./= sum(wi0)

    return result
end

#merges phases i and j, leaving i and removing j
function merge_phase!(result::FlashResult, i, j)
    comps, β, volumes = result.compositions, result.fractions, result.volumes
    wi, vi, βi = comps[i], volumes[i], β[i]
    wj, vj, βj = comps[j], volumes[j], β[j]
    βk = βi + βj
    wk = wi
    wk .= (wi .* βi .+ wj .* βj) ./ βk
    vk = (vi * βi + vj * βj) / βk
    β[i] = βk
    volumes[i] = vk

    #delete phase j
    return delete_phase!(result, j)
end

function delete_phase!(result::FlashResult, i)
    comps, β, volumes = result.compositions, result.fractions, result.volumes
    Base.deleteat!(comps, i)
    Base.deleteat!(volumes, i)
    Base.deleteat!(β, i)
    return result
end

function findfirst_duplicate_phases(comps, β, volumes, ignore_zeros = true)
    for i in eachindex(comps)
        xi, vi, βi = comps[i], volumes[i], β[i]
        iszero(βi) && ignore_zeros && continue
        for j in (i + 1):length(comps)
            xj, vj, βj = comps[j], volumes[j], β[j]
            iszero(βj) && ignore_zeros && continue
            #equality criteria used in the HELD algorithm
            if (isnan(vi) && isnan(vj)) || (iszero(vi) && iszero(vj))
                equal_v = true
            else
                equal_v = abs(1/vi - 1/vj) <= 1e-5
            end
            if dnorm(xi, xj, Inf) <= 1e-5 && equal_v
                return minmax(i, j)
            end
        end
    end
    return (0, 0)
end

function findfirst_duplicate_phases(result::FlashResult, ignore_zeros = true)
    comps, β, volumes = result.compositions, result.fractions, result.volumes
    return findfirst_duplicate_phases(comps, β, volumes, ignore_zeros)
end

function merge_duplicate_phases!(result::FlashResult; ignore_zeros = true)
    nc = numphases(result)
    for _ in 1:(nc * nc)
        i, j = findfirst_duplicate_phases(result, ignore_zeros)
        if i == j == 0
            break
        end
        merge_phase!(result, i, j)
    end
    return result
end

"""
    FlashMethod <: ThermodynamicMethod

Abstract type for flash routines.

To add a new method, it is necessary to define the following functions, depending on the type of supported flash:

  - P-T Flash: `tp_flash_impl(model,p,T,n,method)`
  - P-H Flash: `ph_flash_impl(model,p,h,n,method)`
  - P-S Flash: `ps_flash_impl(model,p,s,n,method)`

If the flash method supports more than 2 phases, then it requires defining `numphases(method)`
If the method accepts component-dependent inputs, it should also define `index_reduction(method,nonzero_indices)`
"""
abstract type FlashMethod <: ThermodynamicMethod end

"""
    numphases(method::FlashMethod)

Return the number of phases supported by a flash method. By default it is set to 2.
If the method allows it, you can set the number of phases by doing `method(;numphases = n)`.
"""
function numphases end

numphases(method::FlashMethod) = 2

"""
    is_active_phase(result::FlashResult,i)::Bool

Returns a boolean indicating if the phase stored in `Result` is "active".
An active phase is defined as:

  - A non-negative volume (some Activity models use zero liquid volume),
  - A valid composition (at least one positive phase)
  - A positive fraction.
  - Nonnegative and finite temperatures and pressures.

A single-phase sucessful flash will have one active phase and zero or more inactive phases.
The function [`Clapeyron.each_active_phase_index`](@ref) returns an iterator of all active phase indices.
Inactive phases can still carry relevant information; for example, in a QP flash where Q is 0 (bubble point), the inactive phase stores the gas composition and volume.
"""
is_active_phase(result::FlashResult, i)::Bool = _is_active_phase(result.compositions[i], result.volumes[i], result.fractions[i]) && _check_pt(result.data.p, result.data.T)
_is_active_phase(xi, vi, βi) = all(>=(0), xi) & (vi >= 0) & (βi > 0)
function _check_pt(p::X, T::X) where X
    lo, hi = minmax(p, T)
    return (lo >= zero(X)) & isfinite(hi)
end

"""
    numphases(result::FlashResult,active::Bool = false)

Return the number of phases stored in a `FlashResult. If `active`is set to`true`, then it will return the number of *active* phases. An active phase is a phase with non-zero fraction, nonnegative compositions and nonnegative volumes. If the result has nonfinite temperature or pressure `numphases(result,true)`will return`0`.
"""
numphases(result::FlashResult) = numphases(result, false)

function numphases(result::FlashResult, active::Bool)
    n_all = length(result.fractions)
    !active && return n_all
    n_active = 0
    !_check_pt(result.data.p, result.data.T) && return 0
    for i in 1:n_all
        n_active += _is_active_phase(result.compositions[i], result.volumes[i], result.fractions[i])
    end
    return n_active
end

"""
    each_active_phase_index(result::FlashResult)

Lazy iterator returning the indices of each active phase.
"""
each_active_phase_index(result::FlashResult) = Iterators.filter(Base.Fix1(is_active_phase, result), 1:numphases(result))

"""
    Clapeyron.properties(model, result::FlashResult)
    Clapeyron.properties(model, result::FlashResult, i::Integer)

Return a named tuple of bulk fluid properties from an existing flash, or the
contribution of active phase `i`. Volume, energies, entropy, and homogeneous
heat capacities are for the actual amounts in the flash, not one mole.
Pressure and temperature are taken from the equilibrium state.

The aggregate omits inactive phases and sums each extensive property
independently. For a multiphase aggregate the heat capacities, isothermal
compressibility, and isobaric expansivity are NaN: a weighted average of
homogeneous response functions is not a multiphase response. The `phases` field
counts the active phases represented in the returned tuple. Active solid
phases require a separate model and are not supported by this fluid API.
"""
function properties(model::EoSModel, result::FlashResult, i::Integer)
    is_active_phase(result, i) || throw(ArgumentError("phase $i is inactive"))
    fluid_phase(result, i)
    cached = __tpflash_cache_model(model, pressure(result), temperature(result), result.compositions[i], :vle)
    return flash_properties_phase(cached, result, i, Val(true))
end

function properties(model::EoSModel, result::FlashResult)
    np = numphases(result, true)
    np > 0 || throw(ArgumentError("property batch requires at least one active fluid phase"))
    phases = each_active_phase_index(result)
    i1 = first(phases)
    for i in phases
        fluid_phase(result, i)
    end
    cached = __tpflash_cache_model(model, pressure(result), temperature(result), result.compositions[i1], :vle)
    np == 1 && return flash_properties_phase(cached, result, i1, Val(true))

    p, T = pressure(result), temperature(result)
    p1 = flash_properties_phase(cached, result, i1, Val(false))
    V, A, S, U, H, G = p1.volume, p1.helmholtz_energy, p1.entropy, p1.internal_energy, p1.enthalpy, p1.gibbs_energy
    for i in phases
        i == i1 && continue
        q = flash_properties_phase(cached, result, i, Val(false))
        V += q.volume
        A += q.helmholtz_energy
        S += q.entropy
        U += q.internal_energy
        H += q.enthalpy
        G += q.gibbs_energy
    end
    nan = oftype(A, NaN)
    return flash_property_tuple(V, T, p, A, S, U, H, G, nan, nan, nan, nan, np)
end

function flash_property_tuple(V, T, p, A, S, U, H, G, Cv, Cp, κT, αp, np)
    return (volume = V, temperature = T, pressure = p,
        helmholtz_energy = A, entropy = S, internal_energy = U,
        enthalpy = H, gibbs_energy = G,
        isochoric_heat_capacity = Cv, isobaric_heat_capacity = Cp,
        isothermal_compressibility = κT, isobaric_expansivity = αp,
        phases = np)
end

function flash_properties_phase(model::EoSModel, result, i, ::Val{response}) where response
    p, T = pressure(result), temperature(result)
    v, x, n = result.volumes[i], result.compositions[i], result.fractions[i]
    if has_a_res(model)
        if response
            q = VT0.properties(model, n*v, T, n*x)
            return merge(q, (pressure = p, phases = 1))
        end
        # Only first derivatives are needed for additive properties.
        A, AV, AT = ∂f_vec(model, v, T, x)
        S, U = -AT, A-T*AT
        pv = -v*AV
        return (volume = n*v, helmholtz_energy = n*A, entropy = n*S,
            internal_energy = n*U, enthalpy = n*(U+pv), gibbs_energy = n*(A+pv))
    end

    phase = fluid_phase(result, i)
    calc(f) = PT_property(model, p, T, x, phase, false, nothing, f, v)
    V = n*v
    A = n*calc(VT_helmholtz_energy)
    S = n*calc(VT_entropy)
    U = n*calc(VT_internal_energy)
    H = n*calc(VT_enthalpy)
    G = n*calc(VT_gibbs_energy)
    response || return (volume = V, helmholtz_energy = A, entropy = S,
        internal_energy = U, enthalpy = H, gibbs_energy = G)
    Cv = n*calc(VT_isochoric_heat_capacity)
    Cp = n*calc(VT_isobaric_heat_capacity)
    κT = calc(VT_isothermal_compressibility)
    αp = calc(VT_isobaric_expansivity)
    return flash_property_tuple(V, T, p, A, S, U, H, G, Cv, Cp, κT, αp, 1)
end

function VT0.properties(model::EoSModel, result::FlashResult)
    message = "property batch requires exactly one active fluid phase"
    numphases(result, true) == 1 || throw(ArgumentError(message))
    i = only(each_active_phase_index(result))
    solid = result.data.solid_idx
    if solid > 0 && i >= solid
        throw(ArgumentError(message))
    end
    n = result.fractions[i]
    return VT0.properties(model, n*result.volumes[i], result.data.T, n*result.compositions[i])
end

"""
    supports_reduction(method::FlashMethod)::Bool

Checks if a Flash method supports index reduction (the ability to prune model components with compositions lower than a threshold).
All current Clapeyron.jl methods support index reduction, but some methods that alllow passing a cache could have problems.
"""
supports_reduction(method::FlashMethod) = true

is_vle(method::FlashMethod) = is_vle(method.equilibrium)
is_lle(method::FlashMethod) = is_lle(method.equilibrium)
is_unknown(method::FlashMethod) = is_unknown(method.equilibrium)

@noinline function incorrect_np_flash_error(method, result)
    np = numphases(result)
    s = np == 1 ? "" : "s"
    throw(ArgumentError("$method does not support an input with $np phase$s as an initial point. Got the following input: \n\n $result"))
end

include("flash/general_flash.jl")
include("flash/RRXYFlash.jl")

function xy_flash_ad(result, tup, tup_primal, spec1, spec2)
    if any(has_dual, tup)
        np = numphases(result)
        if isone(numphases(result, true))
            return xy_flash_ad1(result, tup, tup_primal, spec1, spec2)
        end

        function f!(output, input, tups)
            model0, _val1, _val2, zbulk = tups
            spec = FlashSpecifications(spec1, _val1, spec2, _val2)
            xy_flash_neq(output, model0, zbulk, np, input, spec, nothing)
            return output
        end
        model, val1, val2, z = tup
        nc = length(model)
        λx = vcat(reduce(vcat, result.compositions), result.volumes, result.fractions, result.data.T)
        ∂spec = FlashSpecifications(spec1, val1, spec2, val2)
        ∂x = __gradients_for_root_finders(λx, tup, tup_primal, f!; inplace = Val(true))
        ∂comps, ∂β, ∂volumes, ∂T = xy_input_to_result(∂spec, ∂x, np, nc, z)

        if spec1 == pressure
            ∂p, ∂T = promote(val1, ∂T)
        elseif spec2 == pressure
            ∂p, ∂T = promote(val2, ∂T)
        else
            ∂p = pressure(model, ∂volumes[end], ∂T, ∂comps[end])
        end

        #the phase identification of the primal result is kept: xy_input_to_result returns the phases in order of
        #increasing volume, which can differ from the order of the primal result
        perm = sortperm(xy_input_to_flash_vars(∂x, np, nc)[3])
        vapour_phase_index = result.data.vapour_idx > 0 ? findfirst(==(result.data.vapour_idx), perm) : result.data.vapour_idx
        solid_phase_index = result.data.solid_idx
        if result.data.g isa Number && !isnan(result.data.g)
            return FlashResult(model, ∂p, ∂T, ∂comps, ∂β, ∂volumes; sort = false, vapour_phase_index, solid_phase_index)
        end
        return FlashResult(∂comps, ∂β, ∂volumes, FlashData(∂p, ∂T, zero(∂p), vapour_phase_index, solid_phase_index))
    end
    return result
end

#=
Phase values (compositions or volumes) of a result with one active phase, under implicit differentiation
(xy_flash_ad1): `val` for the active phase `ix`; the other phases, with zero fraction, keep their values in `orig`,
converted to the type of `val` with zero partials.
=#
function __xy_flash_ad1_phases(orig::SVector{N, T}, val::V, ix) where {N, T, V}
    v = ntuple(i -> i == ix ? val : __xy_flash_ad1_primal(V, orig[i]), Val{N}())
    return SVector{N, V}(v)
end

function __xy_flash_ad1_phases(orig::AbstractVector{T}, val::V, ix) where {T, V}
    dest = similar(orig, V)
    for i in eachindex(dest)
        dest[i] = i == ix ? val : __xy_flash_ad1_primal(V, orig[i])
    end
    return dest
end

#a value of a zero-fraction phase (a volume or a composition) as the type V, with zero partials
__xy_flash_ad1_primal(::Type{V}, x::Number) where V = convert(V, x)
__xy_flash_ad1_primal(::Type{V}, x::AbstractVector) where V = convert(V, map(xi -> convert(eltype(V), xi), x))

function __xy_flash_ad1_fillβ(orig::SVector{N, T}, β::B, ix) where {N, T, B}
    v = ntuple(i -> i == ix ? β : zero(β), Val{N}())
    return SVector{N, T}(v)
end

function __xy_flash_ad1_fillβ(orig::AbstractVector{T}, β::B, ix) where {T, B}
    dest = similar(orig, B)
    fill!(dest, zero(β))
    dest[ix] = β
    return dest
end

#=
Implicit derivatives of a result with one active phase (one non-zero phase fraction): the volume and temperature of
the active phase follow from the two specifications at the feed composition. The phases with zero fraction (incipient
phases) keep the compositions and volumes of `result`, with zero partials: their derivatives are not propagated.

TODO: handle negative flashes, where the phase fraction is zero, but the composition is not the bulk composition.
=#
function xy_flash_ad1(result, tup, tup_primal, spec1, spec2)
    function f(input, tups)
        model0, _val1, _val2, zbulk = tups
        v0, T0 = input
        f1 = spec_to_vt(model0, v0, T0, zbulk, spec1) - _val1
        f2 = spec_to_vt(model0, v0, T0, zbulk, spec2) - _val2
        return SVector(f1, f2)
    end

    i = findfirst(!iszero, result.fractions)
    λT = result.data.T
    λv = result.volumes[i]*sum(result.fractions)
    λx = SVector(primalval(λv), primalval(λT))
    ∂x = __gradients_for_root_finders(λx, tup, tup_primal, f)
    ∂v, ∂T = ∂x[1], ∂x[2]
    model, val1, val2, z = tup
    ∂β1 = sum(z)
    ∂comp1 = z ./ ∂β1
    ∂β = __xy_flash_ad1_fillβ(result.fractions, ∂β1, i)
    #the zero-fraction phases keep their primal values (zero partials)
    ∂comps = __xy_flash_ad1_phases(result.compositions, ∂comp1, i)
    ∂volumes = __xy_flash_ad1_phases(result.volumes, ∂v / ∂β1, i)
    if spec1 == pressure
        ∂p, ∂T = promote(val1, ∂T)
    elseif spec2 == pressure
        ∂p, ∂T = promote(val2, ∂T)
    else
        ∂p = pressure(model, ∂v, ∂T, ∂comp1)
    end
    vapour_phase_index, solid_phase_index = result.data.vapour_idx, result.data.solid_idx
    ∂result = FlashResult(∂comps, ∂β, ∂volumes, FlashData(∂p, ∂T, zero(∂p), vapour_phase_index, solid_phase_index))

    if ∂result.data.g isa Number && !isnan(∂result.data.g)
        #g of the active phase: a zero-fraction phase adds nothing, also when its volume is NaN (no root of its phase)
        ∂g = gibbs_energy(model, ∂result, i)/(sum(∂β)*Rgas(model)*∂T)
        return FlashResult(model, ∂p, ∂T, ∂comps, ∂β, ∂volumes, ∂g; sort = false, vapour_phase_index, solid_phase_index)
    end

    return ∂result
end

include("flash/PT.jl")
include("flash/PH.jl")
include("flash/PS.jl")
include("flash/VT.jl")
include("flash/TS.jl")
include("flash/QT.jl")
include("flash/QP.jl")
include("flash/flash_HSU.jl")

export FlashResult, FlashData
export numphases, is_active_phase, each_active_phase_index
@public supports_reduction
