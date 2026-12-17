# Interpolation orders 0, 1, 2: error of the n-cube points and number of evaluations.
# Error = distance from the true solution set, |f| / ‖∇f‖ with the exact gradient
# (for two equations: norm of the least-squares Newton correction).
# Run: julia --project=. -t 1 paper/benchmarks/interpolation_orders.jl
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, Printf
circle(x, y) = hypot(x, y) - 1.0
skew(x, y) = (x - 0.13)^2 / 1.3 + (y + 0.07)^2 + 0.2 * x * y + 0.15 * sin(3x) - 1.0     # closed curve, no symmetry with respect to the mesh
dskew(x, y) = hypot(2 * (x - 0.13) / 1.3 + 0.2y + 0.45 * cos(3x), 2 * (y + 0.07) + 0.2x)
sphere(x, y, z) = norm((x, y, z)) - 1.0
curve3(x, y, z) = (norm((x, y, z)) - 1.0, z - 0.3x + 0.013)
function dist_curve3(x, y, z)
    r = collect(curve3(x, y, z)); n = norm((x, y, z))
    J = [x/n y/n z/n; -0.3 0.0 1.0]
    return norm(J' * ((J * J') \ r))
end
cases = [("circle (2D)", circle, (x, y) -> abs(circle(x, y)), [-2.0:1.0:2.0, -2.0:1.0:2.0], 3:9),
    ("skew closed curve (2D)", skew, (x, y) -> abs(skew(x, y)) / dskew(x, y), [-2.0:1.0:2.0, -2.0:1.0:2.0], 3:9),
    ("sphere (3D)", sphere, (x, y, z) -> abs(sphere(x, y, z)), [-2.0:1.0:2.0 for _ in 1:3], 2:5),
    ("curve, 2 eq. (3D)", curve3, dist_curve3, [-2.0:1.0:2.0 for _ in 1:3], 2:6)]
open(joinpath(@__DIR__, "results", "interpolation_orders.csv"), "w") do io
    println(io, "case;order;steps;h;ncubes;evaluations;max_error;observed_order")
    for (name, f, dist, axes, steps) in cases, o in (0, 1, 2)
        prev = NaN
        for k in steps
            m = MDBM.solve!(MDBM.MDBMProblem(f, axes), k; verbosity=0, jumpcheck=0, interpolationorder=o)
            pts = collect(zip(MDBM.getinterpolatedsolution(m)...))
            e = maximum(p -> dist(p...), pts)
            ord = log2(prev / e)
            line = @sprintf("%s;%d;%d;%.6f;%d;%d;%.3e;%.2f", name, o, k, 2.0^-k, length(m.ncubes), length(m.fcache), e, ord)
            println(io, line); println(line)
            prev = e
        end
    end
end
