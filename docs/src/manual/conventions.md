# Conventions

**Storage.** The entries of a field are in Julia's column-major order: the first index runs first.
The fields of a layout follow each other in the order of `keys`, the dynamical ones first. All
indices start at 1.

**Operators.** An operator is a tuple of derivative orders, one per variable, in the order of the
variables: `(1, 0)` is ``\partial/\partial x_1`` of a function of two variables. The orders are
integers that are not negative. The caller chooses the list of operators.

**Overwriting and adding.** [`eval_and_derivs!`](@ref) overwrites its output.
[`assemble_dual!`](@ref) adds to its output, so the caller sets `c̄` to zero first. A name with an
overbar, such as `c̄`, is a dual vector: a gradient in the quantity without the bar.

**Inputs.** [`eval_and_derivs!`](@ref) leaves `c` unchanged, and [`assemble_dual!`](@ref) leaves `u`
unchanged, so a caller can use them again without a copy. A table with a transform that destroys its
input, such as some transforms from complex to real numbers, keeps a work array.

**Transpose and adjoint.** [`assemble_dual!`](@ref) applies the transpose ``E^\top``, without a
conjugation. [`FunctionSpacesBase.restrict`](@ref) and [`FunctionSpacesBase.coordinates`](@ref)
apply the adjoint ``E^*``. The two agree for real numbers. For complex numbers, conjugate a
holomorphic derivative from `assemble_dual!` before passing it to `restrict` — for example,
`FunctionSpacesBase.restrict(conj(c̄), space)` for a real-inner-product gradient.

**Quadrature weights.** No function of this package multiplies with a quadrature weight. The caller
puts the weights into the values that [`assemble_dual!`](@ref) gets.

**Norms.** The nearest point of [`FunctionSpacesBase.coordinates`](@ref) is the nearest one in the
Euclidean norm of the coefficients. That is not the ``L^2`` norm of the function, unless the basis
is orthonormal.

**Element types.** Each [`FieldSpace`](@ref) and [`AffineSpace`](@ref) has one concrete
floating-point type, real or complex; custom [`AbstractFieldSpace`](@ref) subtypes and a
[`MultiFieldSpace`](@ref) wrapping them are not restricted by this package to floating-point types.
The maps of an [`AffineSpace`](@ref) and the views of a layout also accept a vector of another
element type, such as dual numbers for automatic differentiation.

**Angles, mode numbers and units.** This package contains none. The packages of the bases and of the
coordinate maps define the period of an angle, the factors ``2\pi`` and the signs of mode numbers.
