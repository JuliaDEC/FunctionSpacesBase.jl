"""
Shared interfaces for finite-dimensional function spaces: bases and their tables, layouts of
several fields in one vector, and linear conditions on coefficients.
"""
module FunctionSpacesBase

using LinearAlgebra: I, norm
import GeometricBase: basis, nbasis, degree, order, nodes, nnodes, weights, coefficients,
                      evaluate, evaluate!, update!, nconstraints, interface_violations

export basis, nbasis, degree, order, nodes, nnodes, weights, coefficients,
       evaluate, evaluate!, update!, nconstraints
export AbstractFieldBasis, AbstractBasisTable, AbstractFieldSpace, AbstractCoordinateMap,
       AbstractDiscreteField, AbstractDeRhamComplex
export ndofs, derivative, tabulate, eval_and_derivs!, assemble_dual!, prolong!
export FieldSpace, MultiFieldSpace, FieldLayout, dynamical_fields, algebraic_fields,
       field_view
export AffineSpace
public extend, embed, restrict, coordinates, nunknowns, interface_violations

include("abstract_types.jl")
include("field_space.jl")
include("multi_field.jl")
include("affine_space.jl")

end
