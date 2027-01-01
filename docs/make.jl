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
    pages = ["Home" => "index.md"]
)

deploydocs(;
    repo = "github.com/JuliaDEC/FunctionSpacesBase.jl",
    devbranch = "main"
)
