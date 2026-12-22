# Build:   julia --project=docs docs/make.jl
# First use: julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
using MultiDimensionalBisectionMethod
using Documenter
using Literate
using CairoMakie                       # loads the Makie extension, so that mdbmplot is documented

const MakieExt = Base.get_extension(MultiDimensionalBisectionMethod, :MultiDimensionalBisectionMethodMakieExt)

DocMeta.setdocmeta!(MultiDimensionalBisectionMethod, :DocTestSetup, :(import MultiDimensionalBisectionMethod as MDBM; using MultiDimensionalBisectionMethod); recursive=true)

# the case studies are runnable scripts; their pages are generated, figures included, at every build
const CASES = ["cusp_catastrophe", "turning_lobes", "delayed_mathieu", "shimmy", "two_delays", "four_bar_linkage", "rpr_manipulator", "stirred_tank", "fermi_surface"]
for c in CASES
    Literate.markdown(joinpath(@__DIR__, "..", "examples", "case_studies", c * ".jl"), joinpath(@__DIR__, "src", "case_studies");
        documenter=true, credit=false, repo_root_url="https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl/blob/main")
end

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
    "Python and MATLAB" => "languages.md",
    "Examples" => [
        "Stability chart of a delayed oscillator" => "examples/delayed_oscillator.md",
    ],
    "Case studies" => [
        "Overview" => "case_studies.md",
        "Cusp catastrophe" => "case_studies/cusp_catastrophe.md",
        "Stability lobes of turning" => "case_studies/turning_lobes.md",
        "Delayed Mathieu equation" => "case_studies/delayed_mathieu.md",
        "Shimmy of a towed wheel" => "case_studies/shimmy.md",
        "Two delays: crossing curves" => "case_studies/two_delays.md",
        "Four-bar linkage" => "case_studies/four_bar_linkage.md",
        "Singularities of a parallel manipulator" => "case_studies/rpr_manipulator.md",
        "Stirred tank reactor" => "case_studies/stirred_tank.md",
        "Fermi surface" => "case_studies/fermi_surface.md",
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
        edit_link="main",
        size_threshold=600_000, size_threshold_warn=300_000,
    ),
    pages=pages,
    checkdocs=:exports,
    warnonly=get(ENV, "CI", "false") == "true" ? false : [:missing_docs, :cross_references, :docs_block],
)

deploydocs(; repo="github.com/bachrathyd/MultiDimensionalBisectionMethod.jl", devbranch="main", push_preview=true)
