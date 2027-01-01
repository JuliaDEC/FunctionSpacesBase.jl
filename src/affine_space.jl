"""
    AffineSpace(E::AbstractMatrix{T}, c₀::AbstractVector{T})

The coefficients ``c = c_0 + Ey`` that satisfy linear conditions, with the unknowns ``y``. The
columns of `E` are orthonormal. They span the coefficients of the homogeneous conditions, and `c₀`
satisfies the conditions themselves.

| function | map | use |
|:--|:--|:--|
| [`FunctionSpacesBase.extend`](@ref) | ``y \\mapsto c_0 + Ey`` | coefficients of the unknowns |
| [`FunctionSpacesBase.embed`](@ref) | ``v \\mapsto Ev`` | a change of the coefficients |
| [`FunctionSpacesBase.restrict`](@ref) | ``\\bar c \\mapsto E^*\\bar c`` | the gradient in the unknowns |
| [`FunctionSpacesBase.coordinates`](@ref) | ``c \\mapsto E^*(c - c_0)`` | the unknowns of the nearest point |

[`ndofs`](@ref) is the number of coefficients, and [`FunctionSpacesBase.nunknowns`](@ref) the number
of unknowns. The space holds copies of `E`, which can be dense or sparse, and of `c₀`.

`T` is a concrete floating-point type, real or complex. The constructor throws an `ArgumentError` for
any other `T`, if an entry of `c₀` is not finite, if the indices of `E` or `c₀` do not start at 1,
and if an entry of ``|E^*E - I|`` exceeds `64 * eps(real(T))`. It throws a `DimensionMismatch` if `E`
does not have one row per entry of `c₀`. The maps do not test their argument for `NaN` or `Inf`.

```jldoctest
julia> S = AffineSpace([0.6; 0.8;;], [1.0, 2.0]);

julia> c = FunctionSpacesBase.extend(S, [5.0])
2-element Vector{Float64}:
 4.0
 6.0

julia> FunctionSpacesBase.coordinates(S, c)
1-element Vector{Float64}:
 5.0
```
"""
struct AffineSpace{T, MT <: AbstractMatrix{T}}
    E::MT
    c₀::Vector{T}

    function AffineSpace(E::AbstractMatrix{T}, c₀::AbstractVector{T}) where {T}
        check_eltype("AffineSpace", T)
        Base.require_one_based_indexing(E, c₀)
        size(E, 1) == length(c₀) || throw(DimensionMismatch(
            "AffineSpace: E has $(size(E, 1)) rows, and c₀ has $(length(c₀)) entries"))
        all(isfinite, c₀) ||
            throw(ArgumentError("AffineSpace: an entry of c₀ is not finite"))
        # A `NaN` in E fails this comparison too.
        all(x -> abs(x) ≤ 64 * eps(real(T)), E' * E - I) ||
            throw(ArgumentError("AffineSpace: the columns of E are not orthonormal"))
        own = copy(E)
        return new{T, typeof(own)}(own, Vector{T}(c₀))
    end
end

Base.eltype(::Type{<:AffineSpace{T}}) where {T} = T
ndofs(S::AffineSpace) = size(S.E, 1)

"""
    FunctionSpacesBase.nunknowns(S::AffineSpace)

The number of unknowns of `S`, the number of columns of ``E``.
"""
nunknowns(S::AffineSpace) = size(S.E, 2)

"""
    FunctionSpacesBase.extend(S::AffineSpace, y)

The coefficients ``c_0 + Ey`` that belong to the unknowns `y`.
"""
extend(S::AffineSpace, y::AbstractVector) = S.c₀ + S.E * y

"""
    FunctionSpacesBase.embed(S::AffineSpace, v)

The change ``Ev`` of the coefficients that belongs to the change `v` of the unknowns. It is the
derivative of [`FunctionSpacesBase.extend`](@ref), so it does not add ``c_0``.
"""
embed(S::AffineSpace, v::AbstractVector) = S.E * v

"""
    FunctionSpacesBase.restrict(S::AffineSpace, c̄)

The vector ``E^*\\bar c``, with the adjoint ``E^*``. If `c̄` is the gradient of a function in the
coefficients, the result is its gradient in the unknowns.
"""
restrict(S::AffineSpace, c̄::AbstractVector) = S.E' * c̄

"""
    FunctionSpacesBase.coordinates(S::AffineSpace, c)

The unknowns ``E^*(c - c_0)`` of the point of `S` that is nearest to the coefficients `c`. For a
point of `S` they are its unknowns, so the map inverts [`FunctionSpacesBase.extend`](@ref) there.
"""
coordinates(S::AffineSpace, c::AbstractVector) = S.E' * (c - S.c₀)
