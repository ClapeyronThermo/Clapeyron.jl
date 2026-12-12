abstract type GroupParameter <: ClapeyronParam end
"""
    GroupParam

Struct holding group parameters. Contains:

  - `components`: a list of all components
  - `groups`: a list of groups names for each component
  - `grouptype`: used to differenciate between different group models.
  - `i_groups`: a list containing the number of groups for each component
  - `n_groups`: a list of the group multiplicity of each group corresponding to each group in `i_groups`
  - `n_intragroups`: a list containining the connectivity graph (as a matrix) between each group for each component.
  - `flattenedgroups`: a list of all unique groups--the parameters correspond to this list
  - `n_flattenedgroups`: the group multiplicities corresponding to each group in `flattenedgroups`
    You can create a group param by passing a `Vector{Tuple{String, Vector{Pair{String, Int64}}}}.
    For example:

```julia-repl
julia> groups = GroupParam(grouplist)
grouplist = [
    ("ethanol", ["CH3"=>1, "CH2"=>1, "OH"=>1]),
    ("nonadecanol", ["CH3"=>1, "CH2"=>18, "OH"=>1]),
    ("ibuprofen", ["CH3"=>3, "COOH"=>1, "aCCH"=>1, "aCCH2"=>1, "aCH"=>4])];

julia> groups.flattenedgroups
GroupParam(:unknown) with 3 components:
 "ethanol": "CH3" => 1, "CH2" => 1, "OH" => 1
 "nonadecanol": "CH3" => 1, "CH2" => 18, "OH" => 1
 "ibuprofen": "CH3" => 3, "COOH" => 1, "aCCH" => 1, "aCCH2" => 1, "aCH" => 4

julia> groups.i_groups
7-element Vector{String}:
 "CH3"
 "CH2"
 "OH"
 "COOH"
 "aCCH"
 "aCCH2"
 "aCH"

julia> groups.n_groups
3-element Vector{Vector{Int64}}:
 [1, 2, 3]
 [1, 2, 3]
 [1, 4, 5, 6, 7]

julia> groups.n_flattenedgroups
3-element Vector{Vector{Int64}}:
 [1, 1, 1]
 [1, 18, 1]
 [3, 1, 1, 1, 4]
```

If you have CSV with group data, you can also pass those, to automatically query the missing groups in your input vector:

```julia-repl
julia> grouplist = [
           "ethanol",
           ("nonadecanol", ["CH3"=>1, "CH2"=>18, "OH"=>1]),
           ("ibuprofen", ["CH3"=>3, "COOH"=>1, "aCCH"=>1, "aCCH2"=>1, "aCH"=>4])];
           julia> groups = GroupParam(grouplist, ["SAFT/SAFTgammaMie/SAFTgammaMie_groups.csv"])
           GroupParam with 3 components:
            "ethanol": "CH2OH" => 1, "CH3" => 1
            "nonadecanol": "CH3" => 1, "CH2" => 18, "OH" => 1
            "ibuprofen": "CH3" => 3, "COOH" => 1, "aCCH" => 1, "aCCH2" => 1, "aCH" => 4

```

In this case, `SAFTGammaMie` files support the second order group `CH2OH`.
"""
struct GroupParam{T <: Number} <: GroupParameter
    components::Array{String, 1}
    groups::Array{Array{String, 1}, 1}
    grouptype::Symbol
    n_groups::Array{Array{T, 1}, 1}
    n_intergroups::Vector{Matrix{T}}
    i_groups::Array{Array{Int, 1}, 1}
    flattenedgroups::Array{String, 1}
    n_flattenedgroups::Array{Array{T, 1}, 1}
    sourcecsvs::Array{String, 1}
end

function GroupParam(input::Vector{Tuple{String, Vector{Pair{String, T}}}}) where {T <: Number}
    return GroupParam(input, :unknown, String[])
end

format_components(g::GroupParameter) = g

#given components, groups, n_groups, reconstitute GroupParam
function recombine!(param::GroupParam{T}) where T
    components = param.components
    groups = param.groups
    n_groups = param.n_groups
    ℂ = length(components)
    #initialization of flattenedgroups
    #flattenedgroups = unique!(reduce(vcat,groups))

    flattenedgroups = param.flattenedgroups
    resize!(flattenedgroups, 0)
    for group ∈ groups
        append!(flattenedgroups, group)
    end
    unique!(flattenedgroups)
    #initialization of i_groups
    #i_groups = [[findfirst(isequal(group), flattenedgroups) for group ∈ componentgroups] for componentgroups ∈ groups]
    i_groups = param.i_groups
    resize!(i_groups, ℂ)
    for i in 1:ℂ
        group = groups[i]
        if !isassigned(i_groups, i)
            i_groups[i] = T[]
        end
        i_group = i_groups[i]
        resize!(i_group, length(group))
        for j in eachindex(i_group)
            i_group[j] = findfirst(isequal(group[j]), flattenedgroups)::Int
        end
    end

    #initialization of n_flattenedgroups, n_groups_cache
    #n_flattenedgroups = [zeros(Int,len_flattenedgroups) for _ ∈ 1:length(input)]
    #=for i in 1:length(input)
        setindex!(n_flattenedgroups[i],n_groups[i],i_groups[i])
        setindex!(n_groups_cache[i],n_groups[i],i_groups[i])
    end =#
    flat𝔾 = length(flattenedgroups)
    n_flattenedgroups = param.n_flattenedgroups
    resize!(n_flattenedgroups, ℂ)

    #resizing of Packed Vector of Vectors
    #=
    n_groups_cache = param.n_groups_cache
    _p,_v = n_groups_cache.p,n_groups_cache.v
    resize!(_v,flat𝔾*ℂ)
    resize!(_p,ℂ + 1)
    
    fill!(_v,0.0)

    for i in eachindex(_p)
        _p[i] = 1 + (i-1)*flat𝔾
    end =#

    for i in 1:ℂ
        if !isassigned(n_flattenedgroups, i)
            n_flattenedgroups[i] = Float64[]
        end
        n_flatgroup = n_flattenedgroups[i]
        resize!(n_flatgroup, flat𝔾)
        n_flatgroup .= 0.0
        setindex!(n_flatgroup, n_groups[i], i_groups[i])
        #setindex!(n_groups_cache[i],n_groups[i],i_groups[i])
    end

    return param
end

function GroupParam(input::Vector{Tuple{String, Vector{Pair{String, T}}}}, grouptype, sourcecsvs::Vector{String}, gc_intragroups = nothing) where {T <: Number}
    grouptype = Symbol(grouptype)
    components = [first(i) for i ∈ input]
    raw_groups = [last(i) for i ∈ input]
    groups = [first.(grouppairs) for grouppairs ∈ raw_groups]
    n_groups = [last.(grouppairs) for grouppairs ∈ raw_groups]
    flattenedgroups = String[]
    i_groups = Vector{Vector{Int}}(undef, 0)
    n_flattenedgroups = Vector{Vector{Int}}(undef, 0)
    empty_intergroup = fill(0, (0, 0)) #0x0 Matrix{Int}
    n_intergroups = fill(empty_intergroup, length(components))

    _neltype(x) = eltype(eltype(x))     # nested eltype
    _T = promote_type(_neltype(n_groups), _neltype(n_intergroups), _neltype(i_groups), _neltype(n_flattenedgroups))
    param = GroupParam{_T}(
        components,
        groups,
        grouptype,
        n_groups,
        n_intergroups,
        i_groups,
        flattenedgroups,
        n_flattenedgroups,
        sourcecsvs,
    )
    n_intergroups
    #do the rest of the work here
    if gc_intragroups !== nothing
        build_gc_intragroups!(param, gc_intragroups)
    end
    recombine!(param)
    return param
end

function GroupParam(components, groups, grouptype, n_groups, n_intergroups, i_groups, flattenedgroups, n_flattenedgroups, sourcecsvs)
    TT = eltype(eltype(n_groups))
    return GroupParam{TT}(components, groups, grouptype, n_groups, n_intergroups, i_groups, flattenedgroups, n_flattenedgroups, sourcecsvs)
end

function Solvers.primalval(param::GroupParam{T}) where T
    n_groups2 = Solvers.primalval_eager.(param.n_groups)
    n_intergroups2 = Solvers.primalval_eager.(param.n_intergroups)
    n_flattenedgroups2 = Solvers.primalval_eager.(param.n_flattenedgroups)
    T2 = Solvers.primal_eltype(eltype(eltype(n_groups2)))
    param = GroupParam{T2}(
        param.components,
        param.groups,
        param.grouptype,
        n_groups2,
        n_intergroups2,
        param.i_groups,
        param.flattenedgroups,
        n_flattenedgroups2,
        param.sourcecsvs,
    )
end

Base.eltype(param::GroupParam{T}) where T = T
Base.eltype(param::Type{<:GroupParam{T}}) where T = T

#iterator functions used by iterator macros: GroupParam dispatch

@inline groups_iterator(groups::GroupParam) = comps_iterator(length(groups.flattenedgroups))
@inline groups_iterator(groups::GroupParam, i::Int) = groups.i_groups[i]

function Base.convert(::Type{GroupParam{T1}}, param::GroupParam{T2}) where {T1 <: Number, T2 <: Number}
    n_groups2 = convert.(Vector{T1}, param.n_groups)
    n_intergroups2 = convert.(Matrix{T1}, param.n_intergroups)
    n_flattenedgroups2 = convert.(Vector{T1}, param.n_flattenedgroups)
    param = GroupParam{T1}(
        param.components,
        param.groups,
        param.grouptype,
        n_groups2,
        n_intergroups2,
        param.i_groups,
        param.flattenedgroups,
        n_flattenedgroups2,
        param.sourcecsvs,
    )
end

function Base.show(io::IO, mime::MIME"text/plain", param::GroupParam)
    print(io, string(typeof(param)), "(:", param.grouptype, ") ")
    len = length(param.components)
    println(io, "with ", len, " component", ifelse(len==1, ":", "s:"))
    show_groups(io, param)
end

function Base.show(io::IO, param::GroupParam)
    print(io, string(typeof(param)), "[")
    function wrap_print(io, val)
        print(io, '[')
        __show_group_i(io, val)
        print(io, ']')
    end
    show_pairs(io, param.components, zip(param.groups, param.n_groups), " => ", wrap_print, pair_separator = ", ")
    print(io, "]")
end

function build_gc_intragroups!(group::GroupParam{T}, gc_intragroups) where T
    groupnames = group.flattenedgroups
    n_gc = length(groupnames)
    n_comps = length(group.components)

    n_intergroups = group.n_intergroups
    for i in 1:n_comps
        n_intergroups[i] = zeros(T, n_gc, n_gc)
    end

    for i in 1:n_comps
        gc_pair_i = gc_intragroups[i]
        if isempty(gc_pair_i)
            throw(MissingError("intragroup information was requested, but is missing from component $(group.components[i])."))
        end
        n_mat = n_intergroups[i]
        for pair_ik in gc_pair_i
            k = first(pair_ik)
            val = last(pair_ik)
            k1, k2 = k
            n1, n2 = findfirst(==(k1), groupnames)::Int, findfirst(==(k2), groupnames)::Int
            n_mat[n1, n2] = val
            n_mat[n2, n1] = val
        end
    end
    return n_intergroups
end

@deprecate StructGroupParam(args...; kwargs...) GroupParam(args...; kwargs...)

#struct for n_groups_cache

"""
    MixedGCSegmentParam{T} <: ClapeyronParam

Packed group/segment parameter container used by GC models.

This type stores a compressed representation of group counts and segment
information to speed up group-combining operations. It is typically created
from a `GroupParam` via `MixedGCSegmentParam(group, ...)`.
"""
struct MixedGCSegmentParam{T} <: ClapeyronParam
    name::String
    components::Array{String, 1}
    values::PackedVector{T}
end

_param_from_values(x::PackedVector{T}, param::MixedGCSegmentParam) where T = MixedGCSegmentParam(param.name, param.components, x)
_param_from_values(x::Vector{T}, param::MixedGCSegmentParam) where T = MixedGCSegmentParam(param.name, param.components, param_from_values(x, param.values))
raw_values(param::MixedGCSegmentParam) = param.values.v

MixedGCSegmentParam{T}(name::String, components, ng::Int = 0) where T = MixedGCSegmentParam{T}(name, components, packed_zeros!(T, fill(ng, length(components))))
MixedGCSegmentParam(name::String, components) = MixedGCSegmentParam{Float64}(name, components)
MixedGCSegmentParam(name::String, components, ng) = MixedGCSegmentParam{Float64}(name, components, ng)

Base.length(param::MixedGCSegmentParam) = length(param.values)
Base.eltype(param::MixedGCSegmentParam) = eltype(typeof(param))
Base.eltype(param::Type{MixedGCSegmentParam{T}}) where T = PackedSubVector{T}

paramtype(::Type{MixedGCSegmentParam{T}}) where T = T

Base.getindex(param::MixedGCSegmentParam, i) = param.values[i]

function Base.show(io::IO, param::MixedGCSegmentParam)
    print(io, typeof(param), "(\"", param.name, "\")")
    show(io, param.components)
end

function Base.show(io::IO, ::MIME"text/plain", param::MixedGCSegmentParam)
    len = length(param.values)
    print(io, "MixedGCSegmentParam{", paramtype(param), "}(\"", param.name)
    println(io, "\") with ", len, " component", ifelse(len==1, ":", "s:"))
    separator = " => "
    show_pairs(io, param.components, param.values, separator)
end

function MixedGCSegmentParam{T}(group::GroupParam, s = ones(T, length(group.flattenedgroups)), segment = ones(T, length(group.flattenedgroups))) where T <: Number
    name = "mixed segment"
    components = group.components
    nc = length(components)
    ng = length(group.flattenedgroups)
    values = packed_zeros!(T, fill(ng, nc))# Clapeyron.PackedVectorsOfVectors.pack([zeros(T, ng) for _ in 1:nc])
    n_flattenedgroups = group.n_flattenedgroups
    for i in 1:nc
        val_i = values[i]
        n_i = n_flattenedgroups[i]
        val_i .= n_i
    end
    group_cache = MixedGCSegmentParam{T}(name, components, values)
    mix_segment!(group_cache, group, s, segment)
    return group_cache
end

MixedGCSegmentParam(group::GroupParam, s, segment) = MixedGCSegmentParam{Float64}(group, s, segment)
MixedGCSegmentParam(group::GroupParam, s) = MixedGCSegmentParam{Float64}(group, s)
MixedGCSegmentParam(group::GroupParam) = MixedGCSegmentParam{Float64}(group)

Base.convert(::Type{MixedGCSegmentParam{T1}}, param::MixedGCSegmentParam{T2}) where {T1 <: Number, T2 <: Number} = param_from_values(convert(Vector{T1}, raw_values(param)), param)
Solvers.primalval(param::MixedGCSegmentParam) = param_from_values(Solvers.primalval_eager(param.values), param)

export MixedGCSegmentParam
