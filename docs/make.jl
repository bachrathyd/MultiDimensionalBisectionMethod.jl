# Build:   julia --project=docs docs/make.jl
# First use: julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
using MultiDimensionalBisectionMethod
using Documenter
using CairoMakie                       # loads the Makie extension, so that mdbmplot is documented

const MakieExt = Base.get_extension(MultiDimensionalBisectionMethod, :MultiDimensionalBisectionMethodMakieExt)

DocMeta.setdocmeta!(MultiDimensionalBisectionMethod, :DocTestSetup, :(import MultiDimensionalBisectionMethod as MDBM; using MultiDimensionalBisectionMethod); recursive=true)

pages = [
    "Home" => "index.md",
    "Getting started" => "getting_started.md",
    "Tutorials" => [
        "Curves, surfaces and points" => "tutorials/curves_surfaces.md",
        "Constraints and regions" => "tutorials/constraints.md",
        "Plotting" => "tutorials/plotting.md",
        "Writing the function" => "tutorials/function.md",
    ],
    "Choosing the settings" => "settings.md",
    "Advanced usage" => [
        "Adaptive refinement" => "advanced/adaptive.md",
        "Expensive functions" => "advanced/expensive.md",
        "Side data" => "advanced/sidedata.md",
        "Non-smooth and fractal sets" => "advanced/nonsmooth.md",
        "Periodic axes, range extension, step-by-step use" => "advanced/axes.md",
        "More than three parameters" => "advanced/highdim.md",
        "Accuracy: order 2 and the smooth form" => "advanced/accuracy.md",
        "Number types, units and user-defined parameters" => "advanced/types.md",
    ],
    "Examples" => [
        "Stability chart of a delayed oscillator" => "examples/delayed_oscillator.md",
    ],
    "How it works" => "method.md",
    "Reference" => [
        "Public API" => "api/public.md",
        "Internals" => "api/internals.md",
    ],
    "Troubleshooting and FAQ" => "faq.md",
    "Coming from MDBM.jl v0.2" => "migration.md",
]
pages = filter(pages) do p                    # allows building while pages are being written
    v = p.second
    v isa String ? isfile(joinpath(@__DIR__, "src", v)) : true
end
pages = [p.second isa String ? p : p.first => [q for q in p.second if isfile(joinpath(@__DIR__, "src", q.second))] for p in pages]
pages = [p for p in pages if p.second isa String || !isempty(p.second)]

makedocs(;
    modules=MakieExt === nothing ? [MultiDimensionalBisectionMethod] : [MultiDimensionalBisectionMethod, MakieExt],
    authors="Daniel Bachrathy",
    sitename="MultiDimensionalBisectionMethod.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://bachrathyd.github.io/MultiDimensionalBisectionMethod.jl",
        edit_link="master",
        size_threshold=600_000, size_threshold_warn=300_000,
    ),
    pages=pages,
    checkdocs=:exports,
    warnonly=get(ENV, "CI", "false") == "true" ? false : [:missing_docs, :cross_references, :docs_block],
)

deploydocs(; repo="github.com/bachrathyd/MultiDimensionalBisectionMethod.jl", devbranch="master", push_preview=true)
