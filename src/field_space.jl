Base.eltype(::Type{<:AbstractFieldSpace{T}}) where {T} = T
Base.length(s::AbstractFieldSpace) = prod(size(s))
ndofs(s::AbstractFieldSpace) = length(s)

"""
    FieldSpace(basis::AbstractFieldBasis{T, D}, shape = (ndofs(basis),))
    FieldSpace{T}(shape)

The coefficients of one field, as an array of the given shape and of any rank. The second form
describes values that have no basis, such as multipliers or values at points; the number of its
variables is the rank of the shape.

`size`, `length`, `eltype`, [`ndofs`](@ref) and [`basis`](@ref) read the space. `basis` is `nothing`
for the second form.

`T` is a concrete floating-point type, real or complex. `shape` is a tuple of one or more sizes, and
a size can be 0. The constructor throws an `ArgumentError` for any other `T` or any other tuple, and a
`DimensionMismatch` if the shape does not have `ndofs(basis)` entries.

```jldoctest
julia> s = FieldSpace{Float64}((3, 4));

julia> size(s), ndofs(s), basis(s)
((3, 4), 12, nothing)
```
"""
struct FieldSpace{T, D, R, BT <: Union{Nothing, AbstractFieldBasis{T, D}}} <:
       AbstractFieldSpace{T, D}
    basis::BT
    shape::NTuple{R, Int}

    function FieldSpace(b::AbstractFieldBasis{T, D}, shape::Tuple = (ndofs(b),)) where {
            T, D}
        check_eltype("FieldSpace", T)
        check_shape(shape)
        prod(shape) == ndofs(b) || throw(DimensionMismatch(
            "FieldSpace: the shape $shape has $(prod(shape)) entries, the basis $(ndofs(b)) coefficients"))
        return new{T, D, length(shape), typeof(b)}(b, shape)
    end

    function FieldSpace{T}(shape::Tuple) where {T}
        check_eltype("FieldSpace", T)
        check_shape(shape)
        return new{T, length(shape), length(shape), Nothing}(nothing, shape)
    end
end

function check_shape(shape)
    !isempty(shape) && all(is_count, shape) && prod(big, shape) ≤ typemax(Int) ||
        throw(ArgumentError("FieldSpace: the shape $shape is not a tuple of sizes"))
    return nothing
end

basis(s::FieldSpace) = s.basis
Base.size(s::FieldSpace) = s.shape
