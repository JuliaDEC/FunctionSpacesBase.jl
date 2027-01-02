# Affine spaces

This page belongs to [`AffineSpace`](@ref) and its maps. ``\mathbb K`` is ``\mathbb R`` or
``\mathbb C``, ``\langle a, b\rangle = a^*b`` is the Euclidean product, and ``|a|`` its norm.

A code such as `prop:affine` on this page is the label of the same statement in the note
*Three-dimensional MHD equilibria with nested surfaces: definitions and derivations*, section
`sec:affine`. The note is not public. It treats ``\mathbb K = \mathbb R`` and a function ``W`` of class
``C^2``, and writes ``\mathsf C, d, \mathsf P, z`` for ``B, b, E, y``.

## From conditions to unknowns

Let ``B \in \mathbb K^{p\times n}`` and ``b \in \mathbb K^p``. The coefficients that satisfy the conditions
are

```math
\mathcal A = \{\,c \in \mathbb K^n : Bc = b\,\}.
```

**Assumption.** The conditions do not contradict each other: there is a ``c_0`` with ``Bc_0 = b``.

Let the columns of ``E \in \mathbb K^{n\times m}`` be an orthonormal basis of ``\ker B``, so that
``E^*E = I``. Then (`prop:affine` (1))

```math
\mathcal A = \{\,c_0 + Ey : y \in \mathbb K^m\,\}.
```

*Proof.* ``B(c_0 + Ey) = b + (BE)y = b``. Conversely, ``Bc = b`` gives ``B(c - c_0) = 0``, so
``c - c_0 \in \ker B`` is a combination ``Ey`` of the columns. ∎

The conditions may be redundant: ``m = n - \operatorname{rank} B``. Another choice of ``c_0`` in
``\mathcal A`` moves the origin of ``y`` and does not change ``\mathcal A``.

## The four maps

**Extension**, ``y \mapsto c_0 + Ey`` (`prop:affine` (1)). By the statement above it reaches every point of
``\mathcal A``. It is injective, because ``E^*E = I``.

**Embedding**, ``v \mapsto Ev``. It is the derivative of the extension (`prop:affine` (3)):
``\bigl(c_0 + E(y + tv)\bigr) - \bigl(c_0 + Ey\bigr) = tEv``. A change of the coefficients satisfies the
homogeneous conditions ``BEv = 0``, so it does not contain ``c_0``.

**Restriction**, ``\bar c \mapsto E^*\bar c``. It is the adjoint of the embedding (`prop:affine` (3)):

```math
\langle Ev, \bar c\rangle = v^*E^*\bar c = \langle v, E^*\bar c\rangle .
```

**Coordinates**, ``c \mapsto E^*(c - c_0)``. For ``c = c_0 + Ey`` it returns ``E^*Ey = y``, so it
inverts the extension on ``\mathcal A``. For any other ``c`` it gives the nearest point of
``\mathcal A`` (`prop:affine` (2)):

*Proof.* Let ``y = E^*(c - c_0)`` and ``r = c - c_0 - Ey``. Then ``E^*r = E^*(c - c_0) - y = 0``. For any
``z \in \mathbb K^m``,

```math
|c - c_0 - Ez|^2 = |r + E(y - z)|^2 = |r|^2 + 2\operatorname{Re}\langle E(y - z), r\rangle + |E(y - z)|^2
 = |r|^2 + |y - z|^2,
```

because ``\langle E(y - z), r\rangle = \langle y - z, E^*r\rangle = 0`` and ``E^*E = I``. The right side is
smallest for ``z = y`` only. ∎

The composition ``P(c) = c_0 + EE^*(c - c_0)`` is the orthogonal projection onto ``\mathcal A``.

## The gradient in the unknowns

Let ``W`` be a differentiable real function of the coefficients. Its gradient ``\nabla W`` is the vector
with

```math
\frac{\mathrm d}{\mathrm dt} W(c + t\,\delta c)\Big|_{t=0} = \operatorname{Re}\langle \nabla W(c), \delta c\rangle
\qquad\text{for all } \delta c \in \mathbb K^n .
```

A solver minimises ``w(y) = W(c_0 + Ey)``. A change ``v`` of the unknowns changes the coefficients by
``\delta c = Ev``, so with ``c = c_0 + Ey`` (`prop:constrained` (1))

```math
\frac{\mathrm d}{\mathrm dt} w(y + tv)\Big|_{t=0}
 = \operatorname{Re}\langle \nabla W(c), Ev\rangle = \operatorname{Re}\langle E^*\nabla W(c), v\rangle
 \qquad\Longrightarrow\qquad \nabla w(y) = E^*\,\nabla W(c_0 + Ey).
```

This is [`FunctionSpacesBase.restrict`](@ref) of the gradient in the coefficients. For
``\mathbb K = \mathbb R`` and an energy that is a sum over points, [`assemble_dual!`](@ref) gives
``\nabla W``, as [Evaluation and its transpose](evaluation.md) shows, and

```math
\nabla w(y) = E^\top \sum_k E(\alpha_k)^\top \bar u_k .
```

The matrix ``E`` of the conditions and the matrices ``E(\alpha_k)`` of the evaluation are different
objects. In the real case, where ``W`` has the second derivative ``H``, one more derivative of the gradient
gives the second derivative ``E^\top H E`` of ``w`` (`prop:constrained` (1)).

**A stationary point.** ``\nabla w(y) = 0`` does not say that ``\nabla W(c) = 0``. It says that
``\nabla W(c)`` is orthogonal to the range of ``E``, which is ``\ker B``. The orthogonal complement of
``\ker B`` is the range of ``B^*``, so there is a ``\lambda \in \mathbb K^p`` with

```math
\nabla W(c) = B^*\lambda .
```

These are the Lagrange multipliers of the conditions. The stationary points of ``w`` are therefore the
stationary points of ``W`` under the conditions ``Bc = b`` (`prop:constrained` (2)).

## Round-off

The constructor accepts ``E`` if every entry of ``G = E^*E - I`` satisfies ``|G_{ij}| \le \delta`` with
``\delta = 64\,\varepsilon``, where ``\varepsilon`` is the `eps` of the real type. In exact arithmetic with
such an ``E``,

```math
E^*\bigl((c_0 + Ey) - c_0\bigr) - y = Gy, \qquad |Gy| \le m\,\delta\,|y| ,
```

because the Frobenius norm of the ``m\times m`` matrix ``G`` is at most ``m\delta``. The coordinates
invert the extension up to this error and the round-off of the products. The bound grows with ``m`` if
all entries of ``G`` are at the limit. For an ``E`` whose columns have few common rows, most entries of
``G`` are exactly zero.

## What is proved, measured and assumed

| statement | status |
|:--|:--|
| The form of ``\mathcal A``, the four maps, the nearest point, ``\nabla w = E^*\nabla W`` and the multipliers | proved above, for ``E^*E = I`` in exact arithmetic |
| The bound ``m\delta\lvert y\rvert`` | proved above, without the round-off of the products |
| The maps satisfy their identities to 50 `eps`, relative to 1 plus the norm of the result | measured in the tests for a dense and a sparse 7 × 4 matrix in `Float32`, `Float64`, `BigFloat` and `ComplexF64` |
| ``c_0`` satisfies the conditions, and the columns span ``\ker B`` | assumed: the constructor does not know ``B`` |

The affine space is exact for linear conditions on coefficients, so it adds no discretisation error. An
error arises where the conditions on the coefficients only approximate a condition on the function,
such as a boundary value that is not in the space of the basis. The package of the basis states it.
