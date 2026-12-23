# Correction of the points (`smooth`) for an axis whose ticks are vectors: largest error of the second parameter r before and after.
# Needs version 1.4.1 of the package. Run:  julia --project=. paper/benchmarks/vector_axis.jl
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, Printf
const TICKS = [-1.0, -0.7, 0.1, 0.35, 1.0]                                  # not equidistant
const TRIANGLE = [[-1.0, 1.0], [-1.0, -1.0], [1.5, -0.5], [-1.0, 1.0]]
height(v) = sqrt(exp(v[1]) + v[2]^2)
cases = (("vectors along a line", (v, r) -> height(v)^2 - r^2, ([[a, 0.5a] for a in TICKS], 0.1:0.3:2.2), height),
    ("the same with a real parameter", (a, r) -> height((a, 0.5a))^2 - r^2, (TICKS, 0.1:0.3:2.2), a -> height((a, 0.5a))),
    ("vectors along the sides of a triangle", (v, r) -> norm(v) - r, (TRIANGLE, 0.4:0.3:1.9), norm))
for (name, f, axes, exact) in cases
    println(name)
    for steps in 2:7
        m = MDBM.solve!(MDBM.MDBMProblem(f, axes), steps; verbosity=0)
        R = MDBM.reconstruct(m)
        worst(Q) = maximum(p -> abs(exact(p[1]) - p[2]), Q.points)
        @printf("  %d steps: %.2e, corrected %.2e\n", steps, worst(R), worst(MDBM.smooth(R, m; subdivisions=1)))
    end
end
