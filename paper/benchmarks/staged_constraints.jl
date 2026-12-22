# How many evaluations of an expensive second constraint c2 would be saved if c2 were evaluated
# only in the cubes that are not entirely infeasible in a cheap first constraint c1?
# Constraint-only problem, feasible region B = {c1 >= 0 and c2 >= 0}.
# Run: julia --project=. -t 1 paper/benchmarks/staged_constraints.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf
c1(x, y) = 1 - (x^2 + y^2) / 1.5^2                                   # cheap: disc A of radius 1.5
c2in(x, y) = 0.8 + 0.4 * cos(3 * atan(y, x)) - hypot(x, y)           # expensive: three-lobed region inside A
c2cross(x, y) = 1.2 + 0.6 * cos(3 * atan(y, x)) - hypot(x, y)        # expensive: lobes reach beyond A
function needed(m)                                                    # points of c2 needed with staging
    pts = Set{NTuple{2,Int64}}()
    for nc in MDBM.examinedcubes(m.core.tree)
        keys = [MDBM.cornerkey(nc, b) for b in 0:3]
        any(k -> m.ccache[k][1] >= 0, keys) && union!(pts, keys)
    end
    return length(pts)
end
println("case,initial_step,tolerance,points_all,points_c2_staged,saving_percent")
for (name, c2) in (("B inside A", c2in), ("B crosses A", c2cross)), step in (0.5, 0.1, 0.02), tol in (1e-2, 1e-3)
    m = MDBM.MDBMProblem(nothing, [-2.0:step:2.0, -2.0:step:2.0]; constraint=(x, y) -> (c1(x, y), c2(x, y)))
    MDBM.solve!(m, 40; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=tol, selection=:count)
    all = length(m.ccache); st = needed(m)
    @printf("%s,%g,%g,%d,%d,%.1f\n", name, step, tol, all, st, 100 * (1 - st / all))
end
