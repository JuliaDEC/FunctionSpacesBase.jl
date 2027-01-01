"""
    AbstractFieldBasis{T, D}

A basis of a finite-dimensional space of functions of `D` variables, with coefficients of the
element type `T`.

A subtype has methods of [`ndofs`](@ref) and [`tabulate`](@ref). A subtype whose spaces can be
nested also has a method of [`prolong!`](@ref).
"""
abstract type AbstractFieldBasis{T, D} end

"""
    AbstractBasisTable{T, D}

An [`AbstractFieldBasis{T, D}`](@ref AbstractFieldBasis) at given points, made by
[`tabulate`](@ref). It holds what depends on the points, so that an evaluation does not compute it
again.

A subtype has methods of `size`, the shape of an array of values at the points, of
[`ndofs`](@ref), of [`eval_and_derivs!`](@ref) and of [`assemble_dual!`](@ref).
`FunctionSpacesBase.interface_violations(table, ops)` tests them.
"""
abstract type AbstractBasisTable{T, D} end

"""
    AbstractFieldSpace{T, D}

The space of the coefficients of one field, as an array with the element type `T`. `D` is the
number of variables of the field.

A subtype has a method of `size`, the shape of the array of coefficients. The methods of `length` and
[`ndofs`](@ref) use it, `eltype` is `T`, and [`MultiFieldSpace`](@ref) accepts the subtype.
"""
abstract type AbstractFieldSpace{T, D} end

"""
    AbstractCoordinateMap

A map from reference coordinates to physical space. This package defines no function for it.
"""
abstract type AbstractCoordinateMap end

"""
    AbstractDiscreteField{T, D}

A function of `D` variables that is given by coefficients of the element type `T` in a basis.
"""
abstract type AbstractDiscreteField{T, D} end

"""
    AbstractDeRhamComplex

A sequence of finite-dimensional spaces that are connected by discrete derivatives, where the
product of two consecutive derivatives is zero. This package defines no function for it.
"""
abstract type AbstractDeRhamComplex end

Base.eltype(::Type{<:AbstractFieldBasis{T}}) where {T} = T
Base.eltype(::Type{<:AbstractBasisTable{T}}) where {T} = T

"""
    basis(space)

The basis of `space`, or `nothing` for a [`FieldSpace`](@ref) without one.
"""
basis

"""
    nbasis(basis)

The number of basis functions. Where the coefficients of a field form a tensor product, a basis
can return one number per factor; [`ndofs`](@ref) is always the number of all coefficients.
"""
nbasis

"""
    degree(basis)

The polynomial degree of a basis.
"""
degree

"""
    order(x)

The order of `x`, for example of a spline or of a quadrature rule. The package that adds the method
says which order it is.
"""
order

"""
    nodes(x)

The nodes of a basis or of a quadrature rule.
"""
nodes

"""
    nnodes(x)

The number of [`nodes`](@ref).
"""
nnodes

"""
    weights(x)

The weights of a quadrature rule.
"""
weights

"""
    coefficients(field)

The coefficients of a discrete field.
"""
coefficients

"""
    evaluate(x, …)

The value of a function that `x` describes. The package that adds the method says which arguments
follow.
"""
evaluate

"""
    evaluate!(y, x, …)

Write the values of a function that `x` describes into `y`.
"""
evaluate!

"""
    update!(x, …)

Change the state of `x` in place.
"""
update!

"""
    nconstraints(x)

The number of linear conditions that `x` imposes.
"""
nconstraints

"""
    ndofs(x)

The number of scalar coefficients of a basis, a table, a space of fields or an
[`AffineSpace`](@ref).
"""
function ndofs end

"""
    derivative(x, …)

The derivative of a function that `x` describes. The package that adds the method says which
arguments follow.
"""
function derivative end

"""
    tabulate(basis, points)

The [`AbstractBasisTable`](@ref) of `basis` at `points`. The basis defines the form of `points`:
a tuple of vectors for a tensor product, for example, or a vector of tuples for scattered points.
"""
function tabulate end

"""
    eval_and_derivs!(u, table, c, ops)

Overwrite the array `u[k]` with the values of the operator `ops[k]` of the function with the
coefficients `c`, for every `k`.

`u` and `ops` are tuples of one length, and each `u[k]` has the shape `size(table)`. An operator is
a tuple of derivative orders, one per variable: `(0, 0)` is the value and `(1, 0)` the first
derivative in the first variable. The caller chooses the list. The transposed map is
[`assemble_dual!`](@ref).

A method leaves `c` unchanged. A table whose transform destroys its input works on a copy.
"""
function eval_and_derivs! end

"""
    assemble_dual!(c̄, table, u, ops)

Add ``\\sum_k E(\\mathrm{ops}_k)^\\top u_k`` to `c̄`, where ``E(\\mathrm{op})`` is the matrix of
the evaluation by [`eval_and_derivs!`](@ref). It is the transpose, also for a complex element type,
and not the adjoint.

A method leaves every array of `u` unchanged. A table whose transform destroys its input works on a
copy.
"""
function assemble_dual! end

"""
    prolong!(c_fine, fine, c_coarse, coarse)

Write into `c_fine` the coefficients, in the basis `fine`, of the function that has the
coefficients `c_coarse` in the basis `coarse`.

The space of `fine` must contain the space of `coarse`. A method refuses every other pair with an
`ArgumentError`, before it changes an entry of `c_fine`. The method of this package refuses all
pairs for which no basis package has a method.
"""
function prolong!(c_fine, fine::AbstractFieldBasis, c_coarse, coarse::AbstractFieldBasis)
    throw(ArgumentError("prolong!: no prolongation from $(nameof(typeof(coarse))) to " *
                        "$(nameof(typeof(fine)))"))
end

function check_eltype(caller, ::Type{T}) where {T}
    isconcretetype(T) && T <: Number && float(T) === T || throw(ArgumentError(
        "$caller: the element type $T is not a concrete floating-point type"))
    return nothing
end

# A size or a derivative order: an integer that is no `Bool`, not negative, and fits into an `Int`.
is_count(n) = n isa Integer && !(n isa Bool) && 0 ≤ n ≤ typemax(Int)

# The sum of the products without a conjugation, so that it pairs a matrix with its transpose.
pairing(a, b) = sum(a .* b)

# The values of the operators, written over arrays that are filled with `old`. The table gets a copy of
# `c`, so that a table that changes its input does not change the next comparison.
function values_over(old, table::AbstractBasisTable{T}, c, ops) where {T}
    u = map(_ -> fill(T(old), size(table)), ops)
    eval_and_derivs!(u, table, copy(c), ops)
    return u
end

# The dual of `u`, assembled onto a copy of `old`. The table gets copies of the arrays of `u`.
function dual_onto(old, table, u, ops)
    c̄ = copy(old)
    assemble_dual!(c̄, table, map(copy, u), ops)
    return c̄
end

"""
    FunctionSpacesBase.interface_violations(table::AbstractBasisTable, ops)

The ways in which `table` breaks the contract of [`AbstractBasisTable`](@ref) for the operators
`ops`, a tuple that is not empty. The result is a `Vector` of named tuples `(; f, kind, detail)`
with the function `f`, the kind of the violation and a text. It is empty for a correct table, so the
tests of a basis package contain `@test isempty(interface_violations(table, ops))`.

| `f` | `kind` | the violation |
|:--|:--|:--|
| `:eval_and_derivs!` | `:overwrite` | `u` keeps a part of its old content |
| `:eval_and_derivs!` | `:operators` | an operator gives other values alone than in the list |
| `:eval_and_derivs!` | `:input` | the coefficients `c` change |
| `:assemble_dual!` | `:transpose` | ``\\sum_k w_k^\\top E(\\mathrm{ops}_k)c \\ne \\bar c^\\top c`` for the dual ``\\bar c`` of ``w`` |
| `:assemble_dual!` | `:adds` | the result is not added to the old content of `c̄` |
| `:assemble_dual!` | `:input` | an array of `u` changes |

The comparison of the inputs is exact. Each other comparison has the tolerance `100 * eps`, relative
to the norms of the compared terms. The test uses one fixed vector of coefficients and one fixed
array of values per operator, and the table gets copies of them. These faults can pass:

- a table that evaluates a wrong function and assembles its transpose, because the test does not know
  the basis functions;
- a small error of the transpose, where the terms of ``w_k^\\top E(\\mathrm{ops}_k)c`` nearly cancel.
  An error of 1 % can pass in `Float32`, so test a table in `Float64` too;
- a change of an input that occurs only for another list of operators, because the inputs are
  compared for the whole list `ops`.

Throws an `ArgumentError` if the element type of the table is not a concrete floating-point type, or
if `ops` is empty or an entry of it is not a tuple of derivative orders, one per variable of the
table.
"""
function interface_violations(table::AbstractBasisTable{T, D}, ops::Tuple) where {T, D}
    check_eltype("interface_violations", T)
    !isempty(ops) && all(op -> op isa NTuple{D, Any} && all(is_count, op), ops) ||
        throw(ArgumentError("interface_violations: the operators $ops are not a tuple of " *
                            "derivative orders, $D per operator"))
    found = @NamedTuple{f::Symbol, kind::Symbol, detail::String}[]
    report(f, kind, detail) = push!(found, (; f, kind, detail))
    tolerance = 100 * eps(real(T))
    wave = T <: Complex ? cis : cos
    probe(n, a) = T[wave(a * k + k^2 / 7) for k in 1:n]
    c = probe(ndofs(table), 1)
    w = ntuple(k -> reshape(probe(prod(size(table)), k + 1), size(table)), length(ops))

    # An old `NaN` stays in every entry that the table does not write, or to which it adds.
    all(v -> all(isfinite, v), values_over(NaN, table, c, ops)) ||
        report(:eval_and_derivs!, :overwrite, "an entry of the output keeps its old content")

    # Zeros as the old content, so that one fault does not enter the other comparisons.
    u = values_over(0, table, c, ops)
    for (op, v) in zip(ops, u)
        alone = only(values_over(0, table, c, (op,)))
        norm(alone - v) ≤ tolerance * norm(v) ||
            report(:eval_and_derivs!, :operators, "$op gives other values alone than in the list")
    end

    given = copy(c)
    eval_and_derivs!(map(zero, u), table, given, ops)
    given == c || report(:eval_and_derivs!, :input, "the coefficients c change")

    c̄ = dual_onto(zero(c), table, w, ops)
    left, right = sum(map(pairing, w, u)), pairing(c̄, c)
    bound = sum(map((a, b) -> (tolerance * norm(a)) * norm(b), w, u)) +
            (tolerance * norm(c̄)) * norm(c)
    abs(left - right) ≤ bound ||
        report(:assemble_dual!, :transpose, "wᵀEc = $left, but (Eᵀw)ᵀc = $right")

    # The old content grows with the dual, so that its loss is not hidden by the tolerance.
    old = (1 + norm(c̄)) * c
    again = dual_onto(old, table, w, ops)
    norm(again - old - c̄) ≤ tolerance * norm(old) + tolerance * norm(c̄) ||
        report(:assemble_dual!, :adds, "the result is not added to the old content of c̄")

    given = map(copy, w)
    assemble_dual!(zero(c), table, given, ops)
    given == w || report(:assemble_dual!, :input, "an array of u changes")
    return found
end
