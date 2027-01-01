# Extending the package

A basis package defines two types: the basis, and its table at given points. They are two objects
because one basis is used at several sets of points, and because the table holds what would
otherwise be computed again at every evaluation.

| supertype | methods |
|:--|:--|
| [`AbstractFieldBasis{T, D}`](@ref AbstractFieldBasis) | [`ndofs`](@ref), [`tabulate`](@ref); [`prolong!`](@ref) if spaces can be nested |
| [`AbstractBasisTable{T, D}`](@ref AbstractBasisTable) | `size`, [`ndofs`](@ref), [`eval_and_derivs!`](@ref), [`assemble_dual!`](@ref) |

`T` is the element type of the coefficients, and `D` the number of variables.

## A complete basis

The basis holds the powers ``1, x, \dots, x^{n-1}`` of one variable.

```@example extending
using FunctionSpacesBase, LinearAlgebra

struct Powers{T} <: AbstractFieldBasis{T, 1}
    n::Int
end

FunctionSpacesBase.ndofs(b::Powers) = b.n
nothing # hide
```

The basis defines the form of the points. Here it is a vector of numbers. The table holds one matrix
for each derivative order from 0 to 2, with one row per point and one column per coefficient:

```@example extending
struct PowersTable{T} <: AbstractBasisTable{T, 1}
    matrices::NTuple{3, Matrix{T}}
end

# The derivative of order d of x^a.
power(x, a, d) = d > a ? zero(x) : prod((a - d + 1):a; init = 1) * x^(a - d)

FunctionSpacesBase.tabulate(b::Powers{T}, points) where {T} =
    PowersTable{T}(ntuple(d -> T[power(x, a, d - 1) for x in points, a in 0:(b.n - 1)], 3))

Base.size(t::PowersTable) = (size(t.matrices[1], 1),)
FunctionSpacesBase.ndofs(t::PowersTable) = size(t.matrices[1], 2)
nothing # hide
```

An operator is a tuple with one derivative order per variable, so `(0,)` is the value here and `(1,)`
the first derivative. The evaluation overwrites each `u[k]`. The dual uses the transposed matrices
and *adds* to `c̄`, so that a caller can assemble several terms. The evaluation leaves `c`
unchanged, and the dual leaves `u` unchanged:

```@example extending
function FunctionSpacesBase.eval_and_derivs!(u, t::PowersTable, c, ops)
    for (v, (d,)) in zip(u, ops)
        mul!(v, t.matrices[d + 1], c)
    end
end

function FunctionSpacesBase.assemble_dual!(c̄, t::PowersTable, u, ops)
    for (v, (d,)) in zip(u, ops)
        mul!(c̄, transpose(t.matrices[d + 1]), v, true, true)
    end
end
nothing # hide
```

## The shared test

[`interface_violations`](@ref FunctionSpacesBase.interface_violations) tests a table against the
contract, for the operators that the caller lists. It returns an empty vector for a correct table:

```@example extending
table = tabulate(Powers{Float64}(4), [0.1, 0.4, 0.9])
FunctionSpacesBase.interface_violations(table, ((0,), (1,), (2,)))
```

The tests of a basis package hold this line for each of its tables and element types:

```julia
@test isempty(FunctionSpacesBase.interface_violations(table, ops))
```

A dual that forgets to add shows what a violation looks like:

```@example extending
struct ForgetfulTable{T} <: AbstractBasisTable{T, 1}
    table::PowersTable{T}
end
Base.size(t::ForgetfulTable) = size(t.table)
FunctionSpacesBase.ndofs(t::ForgetfulTable) = ndofs(t.table)
FunctionSpacesBase.eval_and_derivs!(u, t::ForgetfulTable, c, ops) =
    eval_and_derivs!(u, t.table, c, ops)
FunctionSpacesBase.assemble_dual!(c̄, t::ForgetfulTable, u, ops) =
    assemble_dual!(fill!(c̄, 0), t.table, u, ops)

only(FunctionSpacesBase.interface_violations(ForgetfulTable(table), ((0,), (1,))))
```

The test does not know the basis functions. A basis package also compares the values with a second
formula, such as the sum of the powers here:

```@example extending
u = (zeros(3), zeros(3))
eval_and_derivs!(u, table, [1.0, 0.0, 2.0, 0.0], ((0,), (1,)))
u[1] ≈ [1 + 2x^2 for x in (0.1, 0.4, 0.9)], u[2] ≈ [4x for x in (0.1, 0.4, 0.9)]
```

## Prolongation

The powers below ``n`` are also powers below any larger ``m``, so the coefficients of the coarse
basis are the first ones of the fine basis. A method of [`prolong!`](@ref) refuses a pair that is not
nested with an `ArgumentError`, before it changes `c_fine`:

```@example extending
function FunctionSpacesBase.prolong!(c_fine, fine::Powers, c_coarse, coarse::Powers)
    ndofs(fine) ≥ ndofs(coarse) ||
        throw(ArgumentError("prolong!: the fine basis has fewer powers than the coarse one"))
    fill!(c_fine, 0)
    copyto!(c_fine, c_coarse)
end

prolong!(zeros(5), Powers{Float64}(5), [1.0, 2.0, 3.0], Powers{Float64}(3))
```

For two kinds of basis without a method of their own, the method of this package throws the
`ArgumentError`.

## Other interfaces

- A space of one field with more data than a shape is a subtype of [`AbstractFieldSpace`](@ref);
  [Fields and layouts](fields.md) has an example.
- [`AbstractCoordinateMap`](@ref), [`AbstractDiscreteField`](@ref) and
  [`AbstractDeRhamComplex`](@ref) are supertypes without a contract in this package. The packages that
  define a map, a field or a complex state the functions.
- The verbs [`basis`](@ref), [`nbasis`](@ref), [`degree`](@ref), [`order`](@ref), [`nodes`](@ref),
  [`nnodes`](@ref), [`weights`](@ref), [`coefficients`](@ref), [`evaluate`](@ref),
  [`evaluate!`](@ref), [`update!`](@ref) and [`nconstraints`](@ref) are the functions of
  `GeometricBase`. A package adds a method to either name, for example with
  `import FunctionSpacesBase: evaluate`, and both packages see it.
