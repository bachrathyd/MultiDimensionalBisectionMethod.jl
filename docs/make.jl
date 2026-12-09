using MultiDimensionalBisectionMethod
using Documenter

makedocs(;
    modules=[MultiDimensionalBisectionMethod],
    authors="Daniel Bachrathy",
    sitename="MultiDimensionalBisectionMethod.jl",
    format=Documenter.HTML(; prettyurls=get(ENV, "CI", "false") == "true"),
    pages=["Home" => "index.md", "Choosing the settings" => "settings.md", "Reference" => "reference.md"],
    checkdocs=:none,
)
