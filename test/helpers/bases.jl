# Two small bases, a table that can hold one fault, and a table that is given by a matrix.

# The monomials x^a y^b with a ≤ degrees[1] and b ≤ degrees[2]; a runs first.
struct Monomials{T} <: AbstractFieldBasis{T, 2}
    degrees::NTuple{2, Int}
end
FunctionSpacesBase.ndofs(b::Monomials) = prod(b.degrees .+ 1)

# The functions cos(kx) with k < n.
struct Cosines{T} <: AbstractFieldBasis{T, 1}
    n::Int
end
FunctionSpacesBase.ndofs(b::Cosines) = b.n

struct MonomialTable{T, fault} <: AbstractBasisTable{T, 2}
    basis::Monomials{T}
    x::Vector{T}
    y::Vector{T}
end
function FunctionSpacesBase.tabulate(b::Monomials{T}, (x, y)) where {T}
    MonomialTable{T, :none}(b, x, y)
end
function with_fault(t::MonomialTable{T}, fault) where {T}
    MonomialTable{T, fault}(t.basis, t.x, t.y)
end
FunctionSpacesBase.ndofs(t::MonomialTable) = ndofs(t.basis)
Base.size(t::MonomialTable) = (length(t.x), length(t.y))

# A table of functions of one variable, given by the matrix E of their values. It serves the operator
# (0,) only. The dual uses the transpose of F, and the table is correct for F = E.
struct MatrixTable{T} <: AbstractBasisTable{T, 1}
    E::Matrix{T}
    F::Matrix{T}
end
MatrixTable{T}(E) where {T} = MatrixTable{T}(E, E)
FunctionSpacesBase.ndofs(t::MatrixTable) = size(t.E, 2)
Base.size(t::MatrixTable) = (size(t.E, 1),)
function FunctionSpacesBase.eval_and_derivs!(u::Tuple, t::MatrixTable, c, ops::Tuple)
    foreach(v -> v .= t.E * c, u)
end
function FunctionSpacesBase.assemble_dual!(c̄, t::MatrixTable, u::Tuple, ops::Tuple)
    foreach(v -> c̄ .+= transpose(t.F) * v, u)
end

# The results of `table`, but the functions named in `changed` set an input to zero, as a transform in
# place can do: the evaluation the coefficients, and the dual the values of the last operator.
struct ChangesInput{T, D, S <: AbstractBasisTable{T, D}} <: AbstractBasisTable{T, D}
    table::S
    changed::Vector{Symbol}
end
ChangesInput(t) = ChangesInput(t, [:eval_and_derivs!, :assemble_dual!])
FunctionSpacesBase.ndofs(t::ChangesInput) = ndofs(t.table)
Base.size(t::ChangesInput) = size(t.table)
function FunctionSpacesBase.eval_and_derivs!(u::Tuple, t::ChangesInput, c, ops::Tuple)
    eval_and_derivs!(u, t.table, c, ops)
    :eval_and_derivs! in t.changed && fill!(c, 0)
end
function FunctionSpacesBase.assemble_dual!(c̄, t::ChangesInput, u::Tuple, ops::Tuple)
    assemble_dual!(c̄, t.table, u, ops)
    :assemble_dual! in t.changed && fill!(last(u), 0)
end

# The derivative of order d of x^a.
power(x, a, d) = d > a ? zero(x) : prod((a - d + 1):a; init = 1) * x^(a - d)

# The matrix E(op): one row per point, one column per coefficient. For a complex type the columns
# have a phase, so that the transpose and the adjoint differ.
function evaluation_matrix(t::MonomialTable{T}, op) where {T}
    X = [power(x, a, op[1]) for x in t.x, a in 0:t.basis.degrees[1]]
    Y = [power(y, b, op[2]) for y in t.y, b in 0:t.basis.degrees[2]]
    return kron(Y, X) * (T <: Complex ? T(0.6 + 0.8im) : one(T))
end

function FunctionSpacesBase.eval_and_derivs!(u::Tuple, t::MonomialTable{T, fault}, c,
        ops::Tuple) where {T, fault}
    for (v, op) in zip(u, ops)
        E = evaluation_matrix(t, fault === :first_operator ? ops[1] : op)
        values = reshape(E * (fault === :conjugates ? conj(c) : c), size(t))
        if fault === :accumulates
            v .+= values
        elseif fault === :skips_last
            v[1:(end - 1)] .= values[1:(end - 1)]
        else
            v .= values
        end
    end
    return nothing
end

function FunctionSpacesBase.assemble_dual!(c̄, t::MonomialTable{T, fault}, u::Tuple,
        ops::Tuple) where {T, fault}
    fault === :overwrites && fill!(c̄, 0)
    fault === :overwrites_first && (c̄[1] = 0)
    for (v, op) in zip(u, fault === :reverses_dual ? reverse(ops) : ops)
        E = evaluation_matrix(t, op)
        Eᵀ = fault === :adjoint ? adjoint(E) : transpose(E)
        c̄ .+= (fault === :scaled ? T(101) / 100 : one(T)) .* (Eᵀ * vec(v))
    end
    return nothing
end
