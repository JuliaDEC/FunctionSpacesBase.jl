# FunctionSpacesBase

```@docs
FunctionSpacesBase
```

The package defines no basis. It holds what packages with a basis, and packages that use one, share:

- **Interfaces** of a basis and of its table at given points, with a function that tests a table
  against its contract. See [Extending the package](manual/extending.md).
- **Layouts** that place several fields, of any ranks, in one vector, with views that share memory
  with it. See [Fields and layouts](manual/fields.md).
- **Linear conditions** on coefficients, in the form ``c = c_0 + Ey`` with the unknowns ``y``. See
  [Linear conditions](manual/linear_conditions.md).

The manual starts with a [first example](manual/first_example.md). The mathematical half derives
what the code evaluates: [the transpose of the evaluation](mathematics/evaluation.md),
[the layout](mathematics/layout.md) and [the affine space](mathematics/affine_space.md). The
[reference](reference.md) holds the docstrings of all public names.
