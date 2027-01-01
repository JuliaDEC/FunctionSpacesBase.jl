# Linear conditions

A fixed boundary value, regularity at an axis and a symmetry are linear conditions on coefficients.
An [`AffineSpace`](@ref) holds all coefficients ``c = c_0 + Ey`` that satisfy such conditions. A
solver works with the unknowns ``y``, which satisfy no condition. The page
[Affine spaces](../mathematics/affine_space.md) derives the formulas.

## The four maps

The names of the maps are general words, so the package does not export them. Write
`FunctionSpacesBase.extend`, or import the names:

```@example conditions
using FunctionSpacesBase, LinearAlgebra
using FunctionSpacesBase: coordinates, embed, extend, nunknowns, restrict
```

| map | formula | use it for |
|:--|:--|:--|
| [`extend`](@ref FunctionSpacesBase.extend) | ``c_0 + Ey`` | the coefficients of an iterate |
| [`embed`](@ref FunctionSpacesBase.embed) | ``Ev`` | the coefficients of a step or a direction |
| [`restrict`](@ref FunctionSpacesBase.restrict) | ``E^*\bar c`` | the gradient in the unknowns |
| [`coordinates`](@ref FunctionSpacesBase.coordinates) | ``E^*(c - c_0)`` | the unknowns of a first guess |

A direction goes through `embed` and not through `extend`, because ``c_0`` is no part of a change.

## Example: a minimum under conditions

The energy ``W(c) = \tfrac12 |c|^2 - f\cdot c`` has the gradient ``c - f``. The conditions are
``c_1 = 2`` and ``c_2 = c_3``:

```@example conditions
f = [0.0, 1.0, 3.0]
∇W(c) = c - f

E = [0; 1; 1;;] / √2
S = AffineSpace(E, [2.0, 0.0, 0.0])
ndofs(S), nunknowns(S)
```

The Hessian of ``W`` is the identity, and ``E^*E = I``. One Newton step from any point therefore
gives the minimum. The gradient in the unknowns is the restricted gradient:

```@example conditions
y = [0.0]
y -= restrict(S, ∇W(extend(S, y)))
c = extend(S, y)
```

The result has ``c_1 = 2`` and ``c_2 = c_3 = 2``, the mean of 1 and 3. The gradient in the
coefficients is not zero, because the conditions hold ``c`` back. Its restriction is zero up to
round-off:

```@example conditions
∇W(c), norm(restrict(S, ∇W(c))) < 1e-14
```

## The matrix and the vector

The columns of `E` must be orthonormal. The constructor tests it: no entry of ``|E^*E - I|`` may
exceed 64 `eps`. For conditions ``Bc = b`` with a small dense ``B``, `nullspace(B)` gives such
columns and `B \ b` a vector ``c_0``, as in the [first example](first_example.md). For a large problem
write the columns down directly. A sparse `E` stays sparse.

The two arguments have the same element type, a concrete floating-point type. The space keeps
copies of them. The constructor throws

- an `ArgumentError` if the columns are not orthonormal, if an entry of `E` or `c₀` is not finite, if
  the element type is not accepted, or if the indices do not start at 1,
- a `DimensionMismatch` if `E` does not have one row per entry of `c₀`.

The maps take vectors. They throw a `DimensionMismatch` for a wrong length, and they do not test for
`NaN` or `Inf`.

`E` can have no column. Then there is no unknown, and ``c_0`` is the only point. The unknowns carry
no structure: where a solver needs blocks of unknowns, the package of the basis provides them.
