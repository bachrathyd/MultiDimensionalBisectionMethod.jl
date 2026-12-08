# Cost of reaching a given accuracy: uniform vs adaptive refinement (indicator :model).
# Error = distance of the interpolated points from the true set, |f|/‖∇f‖ with the exact gradient.
# Run: julia --project=. -t 1 paper/benchmarks/adaptive_cost.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf, LinearAlgebra
bump(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
dbump(x, y) = hypot(0.9 * cos(3x) - 64 * (x - 0.31) * exp(-40 * (x - 0.31)^2), 1.0)
circle(x, y) = hypot(x, y) - 1.0
sphere(x, y, z) = sqrt(x^2 + y^2 + z^2) - 1.0
ellipsoid(x, y, z) = sqrt(x^2 + (4y)^2 + (4z)^2) - 1.0          # needle: curvature varies strongly
dell(x, y, z) = norm((x, 16y, 16z)) / sqrt(x^2 + (4y)^2 + (4z)^2)
cases = [("bump2D", bump, dbump, [-2.0:0.5:2.0, -2.0:0.5:2.0]),
    ("circle2D", circle, (x...) -> 1.0, [-2.0:1.0:2.0, -2.0:1.0:2.0]),
    ("sphere3D", sphere, (x...) -> 1.0, [-2.0:1.0:2.0, -2.0:1.0:2.0, -2.0:1.0:2.0]),
    ("needle3D", ellipsoid, dell, [-2.0:0.5:2.0, -2.0:0.5:2.0, -2.0:0.5:2.0])]
open(joinpath(@__DIR__, "results", "adaptive_cost.csv"), "w") do io
    println(io, "case,mode,parameter,ncubes,nevals,maxdist,minlevel,maxlevel,seconds")
    for (name, f, df, axes) in cases
        function row(mode, par; kw...)
            m = MDBM.MDBM_Problem(f, axes)
            t = @elapsed MDBM.solve!(m, mode == "uniform" ? par : 80; verbosity=0, kw...)
            s = MDBM.getinterpolatedsolution(m)
            d = maximum(i -> abs(f(getindex.(s, i)...)) / df(getindex.(s, i)...), eachindex(s[1]))
            lv = MDBM.getcubelevel(m)
            str = @sprintf("%s,%s,%g,%d,%d,%.3e,%d,%d,%.4f", name, mode, par, length(m.ncubes), length(m.fcache), d, minimum(lv), maximum(lv), t)
            println(io, str); println(str)
        end
        row("uniform", 1)
        for k in (length(axes) == 2 ? (4, 5, 6, 7, 8, 9) : (2, 3, 4, 5))
            row("uniform", k)
        end
        for tol in (length(axes) == 2 ? (1e-2, 1e-3, 1e-4, 1e-5) : (1e-2, 3e-3, 1e-3))
            row("adaptive", tol; refinementratio=0.5, abstol=tol, selection=:count)
            row("adaptive_nobalance", tol; refinementratio=0.5, abstol=tol, selection=:count, maxleveldiff=0)
        end
    end
end
