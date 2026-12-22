# The present package against the legacy code MDBM.jl v0.2.2 at the same settings: uniform steps, order 1, neighbour check
# after the last step. Run time (smallest of several runs), number of evaluations and of n-cubes; one thread.
# Run in an environment with both packages:  julia --project=<env> -t 1 paper/benchmarks/legacy.jl
#   (env: Pkg.add(name="MDBM", version="0.2.2"); Pkg.develop(path="."))
import MultiDimensionalBisectionMethod as New
import MDBM as Legacy
using Printf

cases = (
    ("circle, 6 steps", (x, y) -> sqrt(x^2 + y^2) - 1.0, nothing, ntuple(_ -> -2.0:1.0:2.0, 2), 6),
    ("circle, 9 steps", (x, y) -> sqrt(x^2 + y^2) - 1.0, nothing, ntuple(_ -> -2.0:1.0:2.0, 2), 9),
    ("circle with a constraint, 6 steps", (x, y) -> x^2 + y^2 - 4.0, (x, y) -> x - y, (-5.0:2.5:5.0, -5.0:2.0:5.0), 6),
    ("sphere, 3 steps", (x, y, z) -> sqrt(x^2 + y^2 + z^2) - 1.0, nothing, ntuple(_ -> -2.0:1.0:2.0, 3), 3),
    ("sphere, 5 steps", (x, y, z) -> sqrt(x^2 + y^2 + z^2) - 1.0, nothing, ntuple(_ -> -2.0:1.0:2.0, 3), 5),
    ("ring (two equations), 6 steps", (x, y, z) -> (sqrt(x^2 + y^2 + z^2) - 1.0, z - 0.3x), nothing, ntuple(_ -> -2.0:1.0:2.0, 3), 6),
    ("3-sphere (four parameters), 3 steps", (x, y, z, w) -> sqrt(x^2 + y^2 + z^2 + w^2) - 1.0, nothing, ntuple(_ -> -2.0:1.0:2.0, 4), 3))

function best(run; budget=8.0)
    run()
    t, total = Inf, 0.0
    for _ in 1:7
        GC.gc()
        dt = @elapsed run()
        t, total = min(t, dt), total + dt
        total > budget && break
    end
    return t
end

open(joinpath(@__DIR__, "results", "legacy.csv"), "w") do io
    println(io, "case;ncubes_legacy;ncubes_new;evaluations_legacy;evaluations_new;seconds_legacy;seconds_new;ratio;us_per_evaluation_legacy;us_per_evaluation_new")
    for (name, f, c, ax, steps) in cases
        con = c === nothing ? (;) : (constraint=c,)
        old() = Legacy.solve!(Legacy.MDBM_Problem(f, collect(ax); con...), steps; verbosity=0)
        new() = New.solve!(New.MDBMProblem(f, ax; con...), steps; verbosity=0, jumpcheck=0, warnings=false, ncubetolerance=0.5)     # the acceptance limit of the legacy code
        a, b = old(), new()
        ta, tb = best(old), best(new)
        na, nb = length(a.fc.fvalarg), length(b.fcache)
        row = @sprintf("%s;%d;%d;%d;%d;%.5f;%.5f;%.1f;%.2f;%.2f", name, length(a.ncubes), length(b.ncubes), na, nb, ta, tb, ta / tb, 1e6ta / na, 1e6tb / nb)
        println(io, row)
        println(row)
    end
end
