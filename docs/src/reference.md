# Reference

## Abstract types

```@docs
AbstractFieldBasis
AbstractBasisTable
AbstractFieldSpace
AbstractCoordinateMap
AbstractDiscreteField
AbstractDeRhamComplex
```

## Bases and tables

```@docs
ndofs
derivative
tabulate
eval_and_derivs!
assemble_dual!
prolong!
FunctionSpacesBase.interface_violations
```

`interface_violations` is a function of `GeometricBase`. It is public here and not exported.

## Fields and layouts

```@docs
FieldSpace
MultiFieldSpace
FieldLayout
dynamical_fields
algebraic_fields
field_view
```

## Affine spaces

The type is exported. Its functions are public and not exported.

```@docs
AffineSpace
FunctionSpacesBase.nunknowns
FunctionSpacesBase.extend
FunctionSpacesBase.embed
FunctionSpacesBase.restrict
FunctionSpacesBase.coordinates
```

## Verbs of GeometricBase

These functions belong to `GeometricBase`, and this package exports them. The docstrings say what they
mean for the types of a function space.

```@docs
basis
nbasis
degree
order
nodes
nnodes
weights
coefficients
evaluate
evaluate!
update!
nconstraints
```
