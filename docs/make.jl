using FunctionSpacesBase
using Documenter

DocMeta.setdocmeta!(
    FunctionSpacesBase, :DocTestSetup, :(using FunctionSpacesBase); recursive = true)

makedocs(;
    modules = [FunctionSpacesBase],
    authors = "Michael Kraus",
    repo = Remotes.GitHub("JuliaDEC", "FunctionSpacesBase.jl"),
    sitename = "FunctionSpacesBase.jl",
    checkdocs = :exports,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://JuliaDEC.github.io/FunctionSpacesBase.jl",
        edit_link = "main",
        assets = String[]
    ),
    pages = [
        "Home" => "index.md",
        "Manual" => [
            "First example" => "manual/first_example.md",
            "Fields and layouts" => "manual/fields.md",
            "Linear conditions" => "manual/linear_conditions.md",
            "Extending the package" => "manual/extending.md",
            "Conventions" => "manual/conventions.md"
        ],
        "Mathematics" => [
            "Evaluation and its transpose" => "mathematics/evaluation.md",
            "Layout of several fields" => "mathematics/layout.md",
            "Affine spaces" => "mathematics/affine_space.md"
        ],
        "Reference" => "reference.md"
    ]
)

deploydocs(;
    repo = "github.com/JuliaDEC/FunctionSpacesBase.jl",
    devbranch = "main"
)
