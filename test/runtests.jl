using SafeTestsets

const GROUPS = isempty(ARGS) ? ["core", "slow"] : ARGS

if "core" in GROUPS
    @safetestset "Abstract types" include("abstract_types.jl")
    @safetestset "Field space" include("field_space.jl")
    @safetestset "Layout of several fields" include("multi_field.jl")
    @safetestset "Affine space" include("affine_space.jl")
    @safetestset "Aqua" include("quality/aqua.jl")
    @safetestset "ExplicitImports" include("quality/explicit_imports.jl")
end
if "doctests" in GROUPS
    @safetestset "Doctests" include("quality/doctests.jl")
end
