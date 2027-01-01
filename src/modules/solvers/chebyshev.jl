## This is a vendored version of the code in EoSSuperancillaries.jl v1.4

struct ChebyshevRange{R, T}
    range::R
    coeffs::T
end

const ChebyshevRangeV64 = ChebyshevRange{Vector{Float64}, Vector{Vector{Float64}}}
const ChebyshevRangeVec{T} = ChebyshevRange{Vector{T}, Vector{Vector{T}}} where T

#overload of searchsortedfirst to also match the first element.
_searchsortedfirst(xx::Tuple, x) = _searchsortedfirst(SVector(xx), x)
_searchsortedfirst(xx, x) = Base.searchsortedfirst(xx, x) + isequal(x, first(xx))

function Base.show(io::IO, cheb::ChebyshevRange{R, T}) where {R, T}
    n = length(cheb.range) - 1
    min, max = extrema(cheb.range)
    print(io, typeof(cheb))
    print(io, "($n expansions from $min to $max)")
end

function Base.show(io::IO, ::MIME"text/plain", cheb::ChebyshevRange{R, T}) where {R, T}
    println(io, typeof(cheb))
    n = length(cheb.range) - 1
    min, max = extrema(cheb.range)
    println(io, "  Expansions: $n")
    println(io, "  Minimum range: $min")
    print(io, "  Maximum range: $max")
end

#evaluation of ranges of chebyshev coefficients
function cheb_eval(Base.@specialize(cheb), Base.@specialize(x̃))
    Cₙ = cheb.coeffs
    x̃range = cheb.range
    x̃min = first(x̃range)
    x̃max = last(x̃range)
    if !(x̃min <= x̃ <= x̃max)
        R = promote_type(eltype(x̃range), eltype(eltype(Cₙ)), typeof(x̃))
        #x is not in range
        return zero(R)/zero(R)
    end
    x̄, i = cheb_xrange(x̃range, x̃)
    Cₙi = Cₙ[i]
    return cheb_eval(Cₙi, x̄)
end

function cheb_xrange(x̃range, x̃)
    imax = _searchsortedfirst(x̃range, x̃)
    imin = imax - 1
    x̃minᵢ = x̃range[imin]
    x̃maxᵢ = x̃range[imax]
    i = imin
    x̄ = (2*x̃ - (x̃maxᵢ + x̃minᵢ)) / (x̃maxᵢ - x̃minᵢ)
    return x̄, i
end

function cheb_eval(cheb::AbstractVector{T}, x::S) where {T, S}
    R = promote_type(T, S)
    l = length(cheb)
    l == 0 && return zero(R)
    l == 1 && return R(cheb[1])
    c0 = cheb[l - 1]
    c1 = cheb[l]
    for i in (l - 2):-1:1
        c0, c1 = cheb[i] - c1, c0 + c1 * 2x
    end
    return R(c0 + c1 * x)
end

function ChebyshevRange(data::AbstractVector)
    first(data) isa AbstractDict || throw(ArgumentError("data must be a vector of dictionaries or named tuples"))
    n = length(data)
    c = Vector{Vector{Float64}}(undef, n)
    r = Vector{Float64}(undef, n + 1)
    r[1] = data[1][:xmin] #first value of the range, the minimum
    for i in 1:n
        data_i = data[i]
        coeff = data_i[:coef]
        xmax = data_i[:xmax]
        r[i + 1] = xmax
        c[i] = coeff
    end
    return ChebyshevRange(r, c)
end

## 2D (tensor product) chebyshev ranges
#=
A 2D superancillary is a bivariate chebyshev expansion:
    f(x,y) ≈ ∑ᵢ ∑ⱼ C[i+1,j+1] Tᵢ(x̄) Tⱼ(ȳ)
where x̄,ȳ are the affine mappings of (x,y) to [-1,1].
The coefficient matrix can be produced by `ChebyshevRange2D(f,...)`, or
loaded from any source (for example, `FastChebInterp.jl`):
`ChebyshevRange2D(coeffs,xmin,xmax,ymin,ymax)`.
=#

struct ChebyshevRange2D{RX, RY, T}
    xrange::RX
    yrange::RY
    coeffs::T
end

const ChebyshevRange2D64 = ChebyshevRange2D{NTuple{2, Float64}, NTuple{2, Float64}, Matrix{Float64}}

function Base.show(io::IO, cheb::ChebyshevRange2D)
    nx, ny = size(cheb.coeffs)
    print(io, typeof(cheb))
    print(io, "($(nx-1)x$(ny-1) expansion over x: $(cheb.xrange), y: $(cheb.yrange))")
end

function Base.show(io::IO, ::MIME"text/plain", cheb::ChebyshevRange2D)
    nx, ny = size(cheb.coeffs)
    println(io, typeof(cheb))
    println(io, "  Expansion: $(nx-1) x $(ny-1)")
    println(io, "  x range: $(cheb.xrange)")
    print(io, "  y range: $(cheb.yrange)")
end

function ChebyshevRange2D(coeffs::AbstractMatrix, xmin, xmax, ymin, ymax)
    xrange = (float(xmin), float(xmax))
    yrange = (float(ymin), float(ymax))
    return ChebyshevRange2D(xrange, yrange, Matrix{Float64}(coeffs))
end

function ChebyshevRange2D(data::AbstractDict)
    return ChebyshevRange2D(data[:coef], data[:xmin], data[:xmax], data[:ymin], data[:ymax])
end

#gauss-chebyshev nodes of the first kind, in [a,b]
function cheb_nodes(n::Integer, a, b)
    n < 1 && throw(ArgumentError("n must be positive"))
    return [(a + b)/2 + (b - a)/2*cos(π*(k - 1/2)/n) for k in 1:n]
end

#coefficients cⱼ such that f(x) ≈ ∑ⱼ cⱼ Tⱼ(x), x in [a,b]
function cheb_coeffs(f, n::Integer, a, b)
    x = cheb_nodes(n, a, b)
    c = [2/n*sum(f(x[k])*cos((j - 1)*π*(k - 1/2)/n) for k in 1:n) for j in 1:n]
    c[1] /= 2
    return c
end

#fit a bivariate function with a tensor product chebyshev expansion
function ChebyshevRange2D(f, xmin, xmax, ymin, ymax; nx::Integer = 16, ny::Integer = 16)
    xs = cheb_nodes(nx, xmin, xmax)
    ys = cheb_nodes(ny, ymin, ymax)
    F = [f(x, y) for x in xs, y in ys]
    Dx = [j == 1 ? 1/nx : 2/nx*cos((j - 1)*π*(k - 1/2)/nx) for j in 1:nx, k in 1:nx]
    Dy = [j == 1 ? 1/ny : 2/ny*cos((j - 1)*π*(k - 1/2)/ny) for j in 1:ny, k in 1:ny]
    C = Dx*F*transpose(Dy)
    return ChebyshevRange2D(C, xmin, xmax, ymin, ymax)
end

#drop trailing coefficients below a tolerance. useful to reduce the size of fitted ancillaries.
function cheb_prune(c::AbstractVector, tol = 1e-12)
    n = length(c)
    while n > 1 && abs(c[n]) <= tol
        n -= 1
    end
    return c[1:n]
end

function cheb_prune(cheb::ChebyshevRange, tol = 1e-12)
    return ChebyshevRange(cheb.range, map(c -> cheb_prune(c, tol), cheb.coeffs))
end

function cheb_prune(cheb::ChebyshevRange2D, tol = 1e-12)
    C = cheb.coeffs
    nx, ny = size(C)
    while nx > 1 && maximum(abs, view(C, nx, :)) <= tol
        nx -= 1
    end
    while ny > 1 && maximum(abs, view(C, :, ny)) <= tol
        ny -= 1
    end
    return ChebyshevRange2D(cheb.xrange, cheb.yrange, C[1:nx, 1:ny])
end

function cheb_eval(cheb::ChebyshevRange2D, x, y)
    xrange = cheb.xrange
    yrange = cheb.yrange
    xmin, xmax = first(xrange), last(xrange)
    ymin, ymax = first(yrange), last(yrange)
    C = cheb.coeffs
    R = promote_type(eltype(C), typeof(x), typeof(y))
    if !(xmin <= x <= xmax) || !(ymin <= y <= ymax)
        return zero(R)/zero(R)
    end
    x̄ = (2*x - (xmax + xmin))/(xmax - xmin)
    ȳ = (2*y - (ymax + ymin))/(ymax - ymin)
    b = Vector{R}(undef, size(C, 2))
    for j in axes(C, 2)
        b[j] = cheb_eval(view(C, :, j), x̄)
    end
    return cheb_eval(b, ȳ)
end
