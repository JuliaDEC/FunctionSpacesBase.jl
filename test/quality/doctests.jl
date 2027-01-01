using Documenter
using FunctionSpacesBase
using Test

DocMeta.setdocmeta!(
    FunctionSpacesBase, :DocTestSetup, :(using FunctionSpacesBase); recursive = true)

doctest(FunctionSpacesBase)
