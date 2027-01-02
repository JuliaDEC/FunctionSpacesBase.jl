# Changelog

All notable changes to FunctionSpacesBase.jl are documented here.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] — 2027-01-02

The first release.

### New Features

- **The interface of a basis and its table.** `AbstractFieldBasis` and `AbstractBasisTable` with
  `ndofs`, `tabulate`, `eval_and_derivs!`, `assemble_dual!` and `prolong!` let a solver use any basis.
  An operator is a tuple of derivative orders. `FunctionSpacesBase.interface_violations(table, ops)`
  tests a table against the contract, which includes that a table leaves its inputs unchanged, and
  `prolong!` refuses two kinds of basis without a method of their own with an `ArgumentError`.
- **Layouts of several fields in one vector.** `FieldSpace`, `MultiFieldSpace` and `FieldLayout` place
  fields of any ranks in one vector. `field_view` returns one field as an array that shares memory with
  the vector, without an allocation for a literal name. A package can use its own subtype of
  `AbstractFieldSpace`.
- **Linear conditions on coefficients.** `AffineSpace` holds the coefficients `c₀ + E y` with
  orthonormal columns of `E`, dense or sparse. Its maps `extend`, `embed`, `restrict` and
  `coordinates` are public and not exported.
- **The verbs of `GeometricBase`.** `basis`, `nbasis`, `degree`, `order`, `nodes`, `nnodes`, `weights`,
  `coefficients`, `evaluate`, `evaluate!`, `update!` and `nconstraints` are exported, as the same
  functions. `AbstractCoordinateMap`, `AbstractDiscreteField`, `AbstractDeRhamComplex` and the function
  `derivative` are names for other packages to extend.
- **A manual and a mathematical description** of the interfaces, the layouts and the linear
  conditions.

### Changed

- **The package requires Julia 1.13 or later.** The packages that build on it require Julia 1.13 and no
  check runs on an earlier version. Pkg does not install it on an older Julia.
- **The mathematics pages name the labels of the derivation note.** A reader who has the note finds the
  same statement there. The note is not public.
