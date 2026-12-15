# Runs the case studies without their figures and returns one module per case, so that the test suite
# can check the numbers.   include("examples/case_studies/run_all.jl"); runcase("shimmy").error_line
isfigure(ex) = ex isa Expr && ((ex.head === :(=) && ex.args[1] === :fig) || (ex.head === :using && occursin("CairoMakie", string(ex))))
function runcase(name)
    M = Module(Symbol(name))
    Core.eval(M, :(using Base; include(args...) = Base.include($M, args...)))
    Base.include(ex -> isfigure(ex) ? nothing : ex, M, joinpath(@__DIR__, name * ".jl"))
    return M
end
const CASES = ("cusp_catastrophe", "turning_lobes", "delayed_mathieu", "shimmy", "two_delays", "four_bar_linkage")
