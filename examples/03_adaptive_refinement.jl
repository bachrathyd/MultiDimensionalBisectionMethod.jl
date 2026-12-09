# Adaptive refinement: small n-cubes only where the solution is strongly curved.
#
# `abstol` is the requested accuracy (same unit as the parameters), `refinementratio` the
# fraction of the n-cubes refined in one step, `selection` the rule that picks them.
import MultiDimensionalBisectionMethod as MDBM

f(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)      # a curve with a sharp peak
grid = (:x => -2:0.5:2, :y => -2:0.5:2)

adaptive = MDBM.MDBM_Problem(f, grid)
MDBM.solve!(adaptive, 80; abstol=1e-4, refinementratio=0.5, selection=:count, verbosity=2)

uniform = MDBM.solve!(MDBM.MDBM_Problem(f, grid), 7; verbosity=0)

levels = MDBM.getcubelevel(adaptive)
println("adaptive: ", length(adaptive.ncubes), " n-cubes of levels ", minimum(levels), "…", maximum(levels),
    ", ", length(adaptive.fcache), " evaluations")
println("uniform, 7 steps: ", length(uniform.ncubes), " n-cubes, ", length(uniform.fcache), " evaluations")

# Options worth knowing (see the docstrings of MDBM.FitOptions and MDBM.refine!):
#   errorindicator = :model (default) | :parent | :residual | :max
#   selection      = :count | :minmax | :meanmax
#   maxleveldiff   = 1      neighbouring n-cubes differ by at most one level (0: off)
#   timelimit, evaluationlimit: stop before a step that is predicted to exceed the budget

if @isdefined(Makie)
    fig, ax, _ = MDBM.mdbmplot(adaptive; cubes=true, markersize=0)
    MDBM.mdbmplot!(ax, MDBM.reconstruct(adaptive); color=:crimson)
    display(fig)
end
