- **The interface of a basis and its table.** `AbstractFieldBasis` and `AbstractBasisTable` with
  `ndofs`, `tabulate`, `eval_and_derivs!`, `assemble_dual!` and `prolong!` let a solver use any basis.
  An operator is a tuple of derivative orders. `FunctionSpacesBase.interface_violations(table, ops)`
  tests a table against the contract, which includes that a table leaves its inputs unchanged, and
  `prolong!` refuses two kinds of basis without a method of
  their own with an `ArgumentError`.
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
