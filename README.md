# FunctionSpacesBase

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaDEC.github.io/FunctionSpacesBase.jl/dev/)
[![Build Status](https://github.com/JuliaDEC/FunctionSpacesBase.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaDEC/FunctionSpacesBase.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Documentation](https://github.com/JuliaDEC/FunctionSpacesBase.jl/actions/workflows/Documenter.yml/badge.svg?branch=main)](https://github.com/JuliaDEC/FunctionSpacesBase.jl/actions/workflows/Documenter.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaDEC/FunctionSpacesBase.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaDEC/FunctionSpacesBase.jl)

Shared interfaces for finite-dimensional function spaces in Julia: bases and their tables at
given points, layouts of several fields in one vector, and linear conditions on coefficients. The
package defines no basis of its own; other packages implement the interfaces.

```julia
using FunctionSpacesBase

# A matrix and a vector of coefficients in one state vector
space = MultiFieldSpace((; ρ = FieldSpace{Float64}((3, 2)), p = FieldSpace{Float64}((2,))))
layout = FieldLayout(space)
u = zeros(length(layout))
field_view(u, layout, :ρ) .= 1      # shares memory with u
```

The [documentation](https://JuliaDEC.github.io/FunctionSpacesBase.jl/dev/) has a manual, with a page on
how a package implements a basis, and the mathematics of the interfaces.

The package is under construction: a minor version can change an interface.
