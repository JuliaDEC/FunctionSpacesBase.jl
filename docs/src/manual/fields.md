# Fields and layouts

Three types take a problem with several fields to one vector:

| type | holds |
|:--|:--|
| [`FieldSpace`](@ref) | the shape of the coefficients of one field, and its basis if it has one |
| [`MultiFieldSpace`](@ref) | named spaces with one element type, in two groups |
| [`FieldLayout`](@ref) | the range of each field in one vector |

[`field_view`](@ref) reads and writes one field of the vector.

## The space of one field

A space with a basis takes the element type from the basis. The shape is free as long as it has one
entry per coefficient; without a shape, the coefficients form a vector. A space without a basis
takes the element type as a parameter. It describes multipliers, profiles or values at points.

```@example fields
using FunctionSpacesBase

r = FieldSpace{Float64}((6,))
φ = FieldSpace{Float64}((4, 5))
λ = FieldSpace{Float64}((2, 3, 4))
size(λ), length(λ), basis(λ)
```

The shape has one or more sizes. A size can be 0. The element type is a concrete floating-point type,
real or complex. The constructor refuses anything else:

```@example fields
try # hide
FieldSpace{Int}((3,))
catch err; showerror(stdout, err); end # hide
```

## Several fields

The first group holds the dynamical fields, and the second, optional, the algebraic ones. The
package uses the groups for the order only. `keys` gives all names in that order:

```@example fields
space = MultiFieldSpace((; r, φ), (; λ))
keys(space), dynamical_fields(space), algebraic_fields(space), length(space)
```

There must be at least one dynamical field, a name can occur once, and all fields have one element
type. The constructor throws an `ArgumentError` otherwise.

## Views

```@example fields
layout = FieldLayout(space)
u = collect(1.0:length(layout))
field_view(u, layout, :φ)
```

The view has the element type of `u`, not that of the space. An automatic derivative with respect
to the vector therefore passes through it.

The names are in the type of the layout. Where the name is a literal, or a `Val`, the compiler knows
the rank of the result, and the call allocates nothing, also if the ranks of the fields differ. A
loop over names that are known only at run time allocates nothing if all fields have one rank. With
different ranks the type of the view depends on the value of the name, so such a loop can allocate.

`field_view` throws

- a `KeyError` if there is no field of that name,
- a `DimensionMismatch` if the vector does not have the length of the layout,
- an `ArgumentError` if the indices of the vector do not start at 1.

It does not look at the entries, so `NaN` and `Inf` pass through.

## A field space of another package

A package that stores more with a space, a mass matrix for example, makes its type a subtype of
[`AbstractFieldSpace`](@ref) and adds a method of `size`. [`MultiFieldSpace`](@ref) and
[`FieldLayout`](@ref) ask for nothing else:

```@example fields
struct WeightedSpace{T} <: AbstractFieldSpace{T, 1}
    weights::Vector{T}
end
Base.size(s::WeightedSpace) = size(s.weights)

length(MultiFieldSpace((; r, w = WeightedSpace([0.5, 1.0, 0.5]))))
```
