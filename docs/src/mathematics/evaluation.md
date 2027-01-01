# Evaluation and its transpose

This page belongs to [`eval_and_derivs!`](@ref), [`assemble_dual!`](@ref) and
[`FunctionSpacesBase.interface_violations`](@ref).

A code such as `prop:transpose` on this page is the label of the same statement in the note
*Three-dimensional MHD equilibria with nested surfaces: definitions and derivations*, section
`sec:evaluation`. The note is not public. It treats real coefficients and a function ``F`` of class
``C^2`` in the values ``u_k``, and writes ``\mathsf E_k`` for ``E(\alpha_k)``, ``w_q`` for the weights
``\omega_q`` and ``\ell`` for ``F``.

## Setting

Let ``\phi_1, \dots, \phi_n`` be functions of ``D`` variables on a domain ``\Omega``, and let
``\mathbb K`` be ``\mathbb R`` or ``\mathbb C``. The coefficients ``c \in \mathbb K^n`` give the
function

```math
f_c(x) = \sum_{j=1}^n c_j\,\phi_j(x).
```

**Assumption.** At the points ``x_1, \dots, x_Q \in \Omega``, each ``\phi_j`` has the derivatives that
occur below. For a function that is smooth only piecewise, such as a spline, the basis package says
which side it takes at a breakpoint.

An operator is a multi-index ``\alpha = (\alpha_1, \dots, \alpha_D)`` of derivative orders, with
``\partial^\alpha = \partial_1^{\alpha_1} \cdots \partial_D^{\alpha_D}``. The derivative is linear, so
the values of ``\partial^\alpha f_c`` at the points are

```math
u_q = \partial^\alpha f_c(x_q) = \sum_{j=1}^n E(\alpha)_{qj}\,c_j,
\qquad E(\alpha)_{qj} = \partial^\alpha\phi_j(x_q).
```

[`eval_and_derivs!`](@ref) computes ``u_k = E(\alpha_k)\,c`` for a list
``\alpha_1, \dots, \alpha_m``. The matrix ``E(\alpha)`` is a name for the linear map. A table need not
store it.

## Why the transpose occurs

A discrete energy is a sum over the points, with the quadrature weights ``\omega_q``:

```math
W(c) = \sum_{q=1}^Q \omega_q\,F\bigl(x_q, u_{1,q}, \dots, u_{m,q}\bigr), \qquad u_k = E(\alpha_k)\,c.
```

Let ``F`` be differentiable in its arguments ``u_{k,q}``. The chain rule gives, for each ``j``,

```math
\frac{\partial W}{\partial c_j}
 = \sum_{k=1}^m \sum_{q=1}^Q \omega_q\,\frac{\partial F}{\partial u_k}(x_q, \dots)\,
   \frac{\partial u_{k,q}}{\partial c_j}
 = \sum_{k=1}^m \sum_{q=1}^Q E(\alpha_k)_{qj}\,\bar u_{k,q},
\qquad \bar u_{k,q} = \omega_q\,\frac{\partial F}{\partial u_k}(x_q, \dots),
```

because ``\partial u_{k,q}/\partial c_j = E(\alpha_k)_{qj}``. The sum over ``q`` is a product with the
transposed matrix (`prop:transpose`, the gradient in `eq:transpose`):

```math
\nabla W(c) = \sum_{k=1}^m E(\alpha_k)^\top\,\bar u_k .
```

[`assemble_dual!`](@ref) adds this sum to its output. The model supplies ``\bar u_k`` point by point,
with the weights, and never sees the basis.

The derivation uses no conjugation. For a complex type and a function ``F`` that is complex
differentiable in ``u``, the same formula holds with ``E^\top`` and not with the adjoint ``E^*``. This
is why the contract demands the transpose.

## Tensor products

Let ``D = 2`` and ``\phi_{(i,j)}(x, y) = \psi_i(x)\,\chi_j(y)``, and let the points form a grid
``(x_p, y_q)``. With ``X_{pi} = \psi_i^{(\alpha_1)}(x_p)`` and ``Y_{qj} = \chi_j^{(\alpha_2)}(y_q)``, and
with the coefficients as a matrix ``C``,

```math
U_{pq} = \sum_{i,j} X_{pi}\,C_{ij}\,Y_{qj}, \qquad\text{that is}\qquad U = X\,C\,Y^\top .
```

The transpose follows from the sum over all entries:

```math
\sum_{p,q} \bar U_{pq} U_{pq}
 = \sum_{i,j} \Bigl(\sum_{p,q} X_{pi}\,\bar U_{pq}\,Y_{qj}\Bigr) C_{ij}
\qquad\Longrightarrow\qquad \bar C = X^\top\,\bar U\,Y .
```

With ``N`` points and ``n`` functions per direction, both maps cost ``O(N n^2 + N^2 n)`` operations
in place of the ``O(N^2 n^2)`` of the full matrix. The same argument, one factor after the other, holds
for more variables. `prop:factorisation` (1) and (2) state it for three.

## The identity that the test uses

For every ``c`` and all ``w_1, \dots, w_m``,

```math
\sum_{k=1}^m w_k^\top \bigl(E(\alpha_k)\,c\bigr)
 = \Bigl(\sum_{k=1}^m E(\alpha_k)^\top w_k\Bigr)^{\!\top} c .
```

Both sides are the same double sum in another order. Let a table assemble
``\sum_k (E(\alpha_k)^\top + \Delta_k^\top) w_k`` in place of the transpose. Then the two sides differ by
``\sum_k w_k^\top \Delta_k c``. This is a polynomial in the entries of ``c`` and ``w``. If some
``\Delta_k`` is not zero, it is not the zero polynomial, and its zeros have measure zero. One vector in
general position therefore finds the fault, as long as the difference exceeds the tolerance of the
test. The tolerance is relative to the norms of the terms. Where the terms of
``\sum_k w_k^\top E(\alpha_k) c`` nearly cancel, a small relative error of the dual gives an even
smaller difference and can pass in a low precision.

[`FunctionSpacesBase.interface_violations`](@ref) evaluates both sides for one fixed choice. It
also tests four properties that the identity does not see:

- **Overwriting.** The arrays `u[k]` start with `NaN`. An entry that the table does not write, or to
  which it adds, is still `NaN` afterwards.
- **Operators.** Each operator alone gives the same values as in the list.
- **Adding.** The dual assembled onto the vector ``s = (1 + \lvert\bar c\rvert)\,c`` is
  ``s + \bar c``. A table that loses ``s`` leaves a difference of the size of ``s``, which grows with
  ``\bar c`` and therefore stays above the tolerance also for a large dual, as long as the norms of
  ``s`` and ``\bar c`` do not overflow.
- **Inputs.** The coefficients ``c`` and the arrays ``w_k`` are the same numbers before and after a
  call.

## What is proved, measured and assumed

| statement | status |
|:--|:--|
| The gradient is ``\sum_k E(\alpha_k)^\top \bar u_k``, and the tensor-product formulas hold | proved above, in exact arithmetic |
| A linear fault ``\Delta`` changes the identity for almost all ``c``, ``w`` | proved above |
| The fixed vectors of the test are in general position for a given fault | assumed |
| The round-off of a correct table stays below 100 `eps`, relative to ``\sum_k \lvert w_k\rvert \lvert u_k\rvert + \lvert\bar c\rvert\lvert c\rvert`` | assumed; measured in the tests of this package for monomials in `Float32`, `Float64`, `BigFloat` and `ComplexF64` |

The maps of this page add no discretisation error: they are exact for the functions of the space. The
error of the approximation by ``f_c`` and the error of the quadrature depend on the basis and on the
rule, and the packages that define them state the orders of convergence.
