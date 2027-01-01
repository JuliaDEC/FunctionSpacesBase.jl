"""
    MultiFieldSpace(dynamical::NamedTuple, algebraic::NamedTuple = (;))

Named spaces of several fields with one element type. A dynamical field has an evolution equation or
is an unknown of the problem; an algebraic field, such as a multiplier, follows from the others. The
package uses the two groups only for the order of the fields: the dynamical ones come first.

Each entry is an [`AbstractFieldSpace`](@ref), of any rank. `keys` gives the names, `space[name]`
one entry, and `length` and [`ndofs`](@ref) the number of all coefficients.

Throws an `ArgumentError` if `dynamical` is empty, if a name is in both groups, if an entry is not a
field space, or if two fields have different element types.

```jldoctest
julia> m = MultiFieldSpace((; r = FieldSpace{Float64}((3, 4))), (; p = FieldSpace{Float64}((5,))));

julia> keys(m), length(m), size(m[:p])
((:r, :p), 17, (5,))
```
"""
struct MultiFieldSpace{T, D <: NamedTuple, A <: NamedTuple}
    dynamical::D
    algebraic::A

    function MultiFieldSpace(dynamical::D, algebraic::A = (;)) where {
            D <: NamedTuple, A <: NamedTuple}
        isempty(dynamical) &&
            throw(ArgumentError("MultiFieldSpace: there is no dynamical field"))
        for name in keys(algebraic)
            haskey(dynamical, name) &&
                throw(ArgumentError("MultiFieldSpace: the name :$name is in both groups"))
        end
        T = eltype(first(dynamical))
        for group in (dynamical, algebraic), (name, s) in pairs(group)

            s isa AbstractFieldSpace || throw(ArgumentError(
                "MultiFieldSpace: the field :$name is not a field space but a $(typeof(s))"))
            eltype(s) === T || throw(ArgumentError(
                "MultiFieldSpace: the field :$name has the element type $(eltype(s)), not $T"))
        end
        return new{T, D, A}(dynamical, algebraic)
    end
end

"""
    dynamical_fields(x)

The names of the dynamical fields of a [`MultiFieldSpace`](@ref) or a [`FieldLayout`](@ref), as a
tuple of symbols.
"""
dynamical_fields(m::MultiFieldSpace) = keys(m.dynamical)

"""
    algebraic_fields(x)

The names of the algebraic fields of a [`MultiFieldSpace`](@ref) or a [`FieldLayout`](@ref), as a
tuple of symbols. It is empty if there is none.
"""
algebraic_fields(m::MultiFieldSpace) = keys(m.algebraic)

all_fields(m::MultiFieldSpace) = merge(m.dynamical, m.algebraic)

Base.eltype(::Type{<:MultiFieldSpace{T}}) where {T} = T
Base.keys(m::MultiFieldSpace) = keys(all_fields(m))
Base.length(m::MultiFieldSpace) = sum(length, all_fields(m))
function Base.getindex(m::MultiFieldSpace, name::Symbol)
    haskey(all_fields(m), name) ? all_fields(m)[name] : throw(KeyError(name))
end
ndofs(m::MultiFieldSpace) = length(m)

"""
    FieldLayout(space::MultiFieldSpace)

The places of the fields of `space` in one vector. Each field has a range of the vector, in the order
of `keys(space)`, without a gap and without an overlap, and its entries are in column-major order.
[`field_view`](@ref) gives the part of one field. `keys` gives the names, and `length` the length of
the vector.

The names are in the type of the layout, so that the compiler knows the rank of the field that
belongs to a literal name.
"""
struct FieldLayout{dynamical, algebraic, K, S <: NTuple{K, Tuple}}
    ranges::NTuple{K, UnitRange{Int}}
    shapes::S

    function FieldLayout(m::MultiFieldSpace)
        spaces = values(all_fields(m))
        shapes = map(size, spaces)
        return new{dynamical_fields(m), algebraic_fields(m), length(spaces), typeof(shapes)}(
            field_ranges(spaces, 0), shapes)
    end
end

field_ranges(::Tuple{}, offset) = ()
function field_ranges(spaces::Tuple, offset)
    stop = offset + length(first(spaces))
    return ((offset + 1):stop, field_ranges(Base.tail(spaces), stop)...)
end

dynamical_fields(::FieldLayout{dynamical}) where {dynamical} = dynamical
function algebraic_fields(::FieldLayout{dynamical, algebraic}) where {dynamical, algebraic}
    algebraic
end
function Base.keys(::FieldLayout{dynamical, algebraic}) where {dynamical, algebraic}
    (dynamical..., algebraic...)
end
Base.length(l::FieldLayout) = last(last(l.ranges))

# The position of `name`, or `nothing`. The recursion lets the compiler find the position of a
# literal name, which a loop over the names does not.
field_index(::Tuple{}, name, i = 1) = nothing
@inline field_index(names::Tuple, name, i = 1) = first(names) === name ? i :
                                                 field_index(Base.tail(names), name, i + 1)

@noinline throw_offset() = throw(ArgumentError("field_view: the vector does not use 1-based indexing"))
@noinline throw_length(n, expected) = throw(DimensionMismatch(
    "field_view: the vector has the length $n, the layout $expected"))
@noinline throw_name(name) = throw(KeyError(name))

"""
    field_view(u::AbstractVector, layout::FieldLayout, name::Symbol)
    field_view(u::AbstractVector, layout::FieldLayout, ::Val{name})

The part of `u` that belongs to the field `name`, as an array of the shape of the field. It shares
memory with `u`, and its element type is that of `u`, which need not be that of the space.

For a literal name, and for `Val(name)`, the return type is inferred and the call allocates nothing.
For a name that is known only at run time this holds if all fields have one rank.

Throws an `ArgumentError` if the indices of `u` do not start at 1, a `DimensionMismatch` if `u` does
not have the length of the layout, and a `KeyError` if the layout has no field `name`.

```jldoctest
julia> m = MultiFieldSpace((; r = FieldSpace{Float64}((2, 2)), p = FieldSpace{Float64}((3,))));

julia> u = collect(1.0:7.0);

julia> field_view(u, FieldLayout(m), :r)[2, 1] = 20;

julia> u[2], size(field_view(u, FieldLayout(m), :p))
(20.0, (3,))
```
"""
@inline function field_view(u::AbstractVector, layout::FieldLayout, name::Symbol)
    Base.has_offset_axes(u) && throw_offset()
    length(u) == length(layout) || throw_length(length(u), length(layout))
    i = field_index(keys(layout), name)
    i === nothing && throw_name(name)
    return reshape(view(u, layout.ranges[i]), layout.shapes[i])
end
@inline field_view(u::AbstractVector, layout::FieldLayout, ::Val{name}) where {name} = field_view(
    u, layout, name)
