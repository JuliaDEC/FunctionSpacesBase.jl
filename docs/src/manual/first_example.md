# First example

A problem has two fields: a density `ρ` on a grid of 3 × 2 points, and a multiplier `p` with 2
values. A solver sees one vector. A layout connects the two.

```@example first
using FunctionSpacesBase

space = MultiFieldSpace((; ρ = FieldSpace{Float64}((3, 2))),
                        (; p = FieldSpace{Float64}((2,))))
layout = FieldLayout(space)
u = zeros(length(layout))
```

[`field_view`](@ref) gives the part of one field as an array of its own shape. The view shares
memory with `u`, so a change of the view changes the vector:

```@example first
ρ = field_view(u, layout, :ρ)
ρ .= [1 4; 2 5; 3 6]
field_view(u, layout, :p) .= [7, 8]
u
```

The entries are 1 to 8 in their order: `ρ` comes first, column by column, and `p` follows.

Now let the eight entries satisfy two linear conditions: the first entry is 1, and the last two are
equal. With `B * c == b` for the conditions, `nullspace` gives orthonormal columns, and any
solution serves as `c₀`:

```@example first
using LinearAlgebra

B = [1 0 0 0 0 0 0 0
     0 0 0 0 0 0 1 -1]
b = [1, 0]
S = AffineSpace(nullspace(B), B \ b)
ndofs(S), FunctionSpacesBase.nunknowns(S)
```

Eight coefficients and two conditions leave six unknowns. The point of this space that is nearest
to `u` keeps the first six entries and replaces 7 and 8 by their mean:

```@example first
y = FunctionSpacesBase.coordinates(S, u)
round.(FunctionSpacesBase.extend(S, y); digits = 12)
```

[Fields and layouts](fields.md) and [Linear conditions](linear_conditions.md) describe the two
parts in detail.
