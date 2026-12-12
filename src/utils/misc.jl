"""
    vec2(x1,x2,opt=true)

Generates a correct 2-length static array `[x1,x2]`, with support for non-isbits types
"""
function vec2(x1, x2, opt = true)
    V01, V02, _ = promote(x1, x2, opt)
    if V01 isa Base.IEEEFloat # MVector does not work on non bits types, like BigFloat
        return MVector((V01, V02))
    else
        return SizedVector{2, typeof(V01)}((V01, V02))
    end
end

function vec3(x1, x2, x3, opt = true)
    V01, V02, V03, _ = promote(x1, x2, x3, opt)
    if V01 isa Base.IEEEFloat # MVector does not work on non bits types, like BigFloat
        return MVector(V01, V02, V03)
    else
        return SizedVector{2, typeof(V01)}((V01, V02, V03))
    end
end

function svec2(x1, x2, opt = true)
    V01, V02, _ = promote(x1, x2, opt)
    return SVector{2}(V01, V02)
end

function svec3(x1, x2, x3, opt = true)
    V01, V02, V03, _ = promote(x1, x2, x3, opt)
    return SVector{3}(V01, V02, V03)
end

"""
    _parse_kv(str,dlm)

Parses a key-value pair from a string, returns the key and the value:

## Example

```
julia> Clapeyron._parse_kv("  a = b  ",'=')
("a", "b")
```
"""
function _parse_kv(str, dlm)
    _k, _v = split_2(str, dlm)
    return strip(_k), strip(_v)
end

DOI2BIB_CACHE = Dict{String, String}()

"""
    doi2bib(doi::String)

Given a DOI identifier, returns a BibTeX entry. Requires an internet connection. If the value is not found, returns an empty string. Results are cached in `Clapeyron.DOI2BIB_CACHE`

## Example

```julia-repl
julia> Clapeyron.doi2bib(\"10.1063/1.5136079\")
"@article{Aasen_2020,\n\tdoi = {10.1063/1.5136079},\n\turl = {https://doi.org/10.1063%2F1.5136079},\n\tyear = 2020,\n\tmonth = {feb},\n\tpublisher = {{AIP} Publishing},\n\tvolume = {152},\n\tnumber = {7},\n\tpages = {074507},\n\tauthor = {Ailo Aasen and Morten Hammer and Erich A. Müller and {\\O}ivind Wilhelmsen},\n\ttitle = {Equation of state and force fields for Feynman{\\textendash}Hibbs-corrected Mie fluids. {II}. Application to mixtures of helium, neon, hydrogen, and deuterium},\n\tjournal = {The Journal of Chemical Physics}\n}"
```
"""
function doi2bib(doi::String)
    if haskey(DOI2BIB_CACHE, doi)
        return DOI2BIB_CACHE[doi] #caching requests
    end

    headers = ["Accept"=>"application/x-bibtex",
        "charset" => "utf-8",
        "User-Agent" => "https://github.com/ClapeyronThermo/Clapeyron.jl"]

    url = "https://api.crossref.org/v1/works/" * doi * "/transform"
    out = IOBuffer()
    try
        r = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            Downloads.request(url, output = out, method = "GET", headers = headers)
        end
        if r.status == 200
            res = strip(String(take!(out)))
        else
            res = ""
        end
        DOI2BIB_CACHE[doi] = res
        return res
    catch err
        @show err
        @warn "no internet connection"
        return ""
    end
end

"""
    evalexppoly(x,n,v)

Returns ∑nᵢx^vᵢ.
"""
function evalexppoly(x, n, v)
    res = zero(x*first(n)*first(v))
    logx = log(x)
    for i in eachindex(n)
        res += n[i]*exp(logx*v[i])
    end
    return res
end

format_components(str::String) = [str]
format_components(str::Tuple) = format_components(first(str))
format_components(str::Pair) = format_components(first(str))
format_components(str::AbstractString) = format_components(String(str))
format_components(str::Vector{String}) = str
format_components(str) = map(format_component_i, str)
format_component_i(str::AbstractString) = String(str)
format_component_i(str::String) = str
format_component_i(x::Tuple) = first(x)
format_component_i(x::Pair) = first(x)

format_gccomponents(str::Tuple) = [str]
format_gccomponents(str::Pair) = [str]
format_gccomponents(str::String) = [str]
format_gccomponents(str::AbstractString) = format_components(String(str))
format_gccomponents(str::Vector{String}) = str
format_gccomponents(str::AbstractVector) = Array(str)
# format_gccomponents(str) = map(format_component_i,str)

normalize_userlocations(loc::Nothing) = loc
normalize_userlocations(loc::AbstractArray) = String.(loc)
normalize_userlocations(loc::Tuple) = String.(loc)
normalize_userlocations(loc::NamedTuple) = loc
normalize_userlocations(loc) = loc

function mole_to_mass(model, x)
    w = x .* mw(model)
    return w ./ sum(w)
end

function mass_to_mole(model, w)
    x = w ./ mw(model)
    return x ./ sum(x)
end

"""
    viewn(x,chunk,i)

Returns the ith view of x, of size `chunk`.
"""
function viewn(x, chunk, i)
    l = length(x)
    l < chunk*i && throw(BoundsError(x, chunk*i))
    @view x[((i - 1) * chunk + 1):(i * chunk)]
end

"""
    copy_without_pivot!(dst, src, pivot)

Copy all elements from `src` into `dst` except the one at index `pivot`.
`dst` must have length `length(src) - 1`.
"""
@inline function copy_without_pivot!(dst, src, pivot)
    k = 1
    @inbounds @simd for i in eachindex(src)
        if i != pivot
            dst[k] = src[i]
            k += 1
        end
    end
    return dst
end

viewlast(x, i) = @view(x[(end - i + 1):end])
viewfirst(x, i) = @view(x[begin:i])
viewlast(x, i, n) = viewfirst(viewlast(x, i), n)
linearidx(x::AbstractVector) = LinearIndices(x)
mid(a, b, c) = max(min(a, b), min(max(a, b), c))
deleteat(x, i) = deleteat!(copy(x), i)

if Base.VERSION < v"1.11"
    linearidx(x::AbstractMatrix) = diagind(x, 0)
else
    linearidx(x::AbstractMatrix) = diagind(x, 0, IndexStyle(x))
end

#iterator functions used by iterator macros
@inline comps_iterator(nc::Int) = Base.OneTo(nc)

@inline iions_iterator(Z) = Iterators.filter(!iszero ∘ Base.Fix1(Base.getindex, Z), 1:length(Z))

@inline ineutral_iterator(Z) = Iterators.filter(iszero ∘ Base.Fix1(Base.getindex, Z), 1:length(Z))

@public doi2bib

#=
@inline comps_iterator(model::EoSModel) = comps_iterator(length(model))
@inline iions_iterator(model::EoSModel) = iions_iterator(component_charges(model))
@inline ineutral_iterator(model::EoSModel) = ineutral_iterator(component_charges(model))
@inline groups_iterator(model::EoSModel) = groups_iterator(model.groups)
@inline groups_iterator(groups::GroupParam) = comps_iterator(length(groups.flattenedgroups))
@inline sites_iterator(model::EoSModel,i) = sites_iterator(getsites(model),Int64(i))
@inline sites_iterator(sites::SiteParam,i) = sites.i_sites[i]
@inline groups_iterator(model::EoSModel,i::Integer) = groups_iterator(model.groups,Int64(i))
@inline groups_iterator(groups::GroupParam,i::Int) = groups.i_groups[i]
=#
module SuperAncillaries

#=
design:

- we use the superancillary data only on specific EoS instances
no abstract types.

- data,valid::Bool = data(model,method) is our indicator function. valid indicates
if a superancillary method is available for a specific combination of model and method.
data contains all the necessary superancillary information. (piecewise chebychev coefficients). models may
return empty data instead of the full ancillary if the range is not valid.
=#

function saturation_pressure end
function critical_temperature end
function saturation_temperature end
function critical_pressure end
function critical_density end
function crit_pure end
function data end

data(model, method) = nothing, false

const SUPERANC_ENABLED = Ref(true)

"""
    use_superancillaries!(val::Bool = true)

Enable the use of cubic and PC-SAFT superancillaries as initial points for `saturation_pressure`. For `PCSAFT` it also enables the use of superancillaries for critical point calculations.
This function requires `EoSSuperancillaries.jl` to be loaded in the current session (`using EoSSuperancillaries`).
"""
function use_superancillaries!(val::Bool = true)
    SUPERANC_ENABLED[] = val
    return val
end

end

using Clapeyron.SuperAncillaries
using Clapeyron.SuperAncillaries: SUPERANC_ENABLED, use_superancillaries!

export use_superancillaries!
