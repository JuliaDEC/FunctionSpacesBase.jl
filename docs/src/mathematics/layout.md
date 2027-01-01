# Layout of several fields

This page belongs to [`FieldLayout`](@ref) and [`field_view`](@ref).

A code such as `prop:layout` on this page is the label of the same statement in the note
*Three-dimensional MHD equilibria with nested surfaces: definitions and derivations*, section
`sec:layout`. The note is not public. It treats ``\mathbb K = \mathbb R`` and a function ``W`` of class
``C^2``, and writes ``F`` and ``n`` for ``K`` and ``N``.

## The direct sum

Field ``i`` of ``K`` fields has the shape ``(s_{i,1}, \dots, s_{i,R_i})`` and therefore
``n_i = \prod_r s_{i,r}`` coefficients. The state of all fields is an element of the direct sum

```math
\mathbb K^{n_1} \oplus \dots \oplus \mathbb K^{n_K} \cong \mathbb K^{N}, \qquad N = \sum_{i=1}^K n_i .
```

The layout fixes this isomorphism (`prop:layout` (1)). With the offsets ``o_1 = 0`` and
``o_{i+1} = o_i + n_i``, field ``i`` has the range

```math
R_i = \{\,o_i + 1, \dots, o_i + n_i\,\}.
```

**The ranges cover each index once.** ``R_i`` ends at ``o_i + n_i = o_{i+1}`` and ``R_{i+1}`` starts at
``o_{i+1} + 1``. Consecutive ranges therefore leave no gap and do not overlap. The first one starts at 1
and the last one ends at ``o_K + n_K = N``. A field with ``n_i = 0`` has an empty range and moves no other
field.

## The place of one entry

Inside its range a field is stored in column-major order. The entry ``(j_1, \dots, j_R)`` of field ``i``
is at (`eq:layout`)

```math
o_i + 1 + \sum_{r=1}^{R} (j_r - 1) \prod_{t<r} s_{i,t} .
```

The sum is the number of ``(j_1 - 1, \dots, j_R - 1)`` in the mixed radix ``(s_{i,1}, \dots, s_{i,R})``. It
takes each value from 0 to ``n_i - 1`` once, so the map from the entries of a field to its range is a
bijection (`prop:layout` (1)).

## Gradients

Let ``W`` be a differentiable function of the state ``u``. The derivative in an entry of field ``i`` is the
derivative in the entry of ``u`` at the place above. The gradient of ``W`` therefore has the same layout
as ``u``: `field_view(g, layout, name)` of a gradient `g` is the gradient in the field `name`
(`prop:blocks` (1)).

## What is proved, measured and assumed

All statements of this page are proved above. The layout is exact integer arithmetic and has neither
a discretisation error nor round-off.
