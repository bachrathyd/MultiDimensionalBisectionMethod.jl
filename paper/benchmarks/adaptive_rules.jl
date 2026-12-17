# Adaptive refinement: selection rules and error indicators on a curve with a locally sharp bump.
# Run: julia --project=. -t 1 paper/benchmarks/adaptive_rules.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf
f(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
axes = [-2.0:0.5:2.0, -2.0:0.5:2.0]
open(joinpath(@__DIR__, "results", "adaptive_rules.csv"), "w") do io
    println(io, "indicator,selection,ratio,steps,ncubes,nevals,maxabs_f,minlevel,maxlevel,isolated,seconds")
    function row(ind, sel, r, maxit; uniform=false)
        m = MDBM.MDBMProblem(f, axes)
        t = @elapsed MDBM.solve!(m, maxit; verbosity=0, jumpcheck=0, refinementratio=uniform ? 1.0 : r, abstol=uniform ? 0.0 : 1e-4,
            selection=sel, errorindicator=ind)
        x, y = MDBM.getinterpolatedsolution(m)
        lv = MDBM.getcubelevel(m)
        deg = zeros(Int, length(m.ncubes))
        for (a, b) in MDBM.connect(m; mode=:touching)
            deg[a] += 1; deg[b] += 1
        end
        steps = count(s -> s.kind === :refine, m.log)
        s = @sprintf("%s,%s,%.2f,%d,%d,%d,%.3e,%d,%d,%d,%.4f", uniform ? "uniform" : ind, uniform ? "all" : sel, r, steps,
            length(m.ncubes), length(m.fcache), maximum(abs.(f.(x, y))), minimum(lv), maximum(lv), count(==(0), deg), t)
        println(io, s); println(s)
    end
    row(:model, :minmax, 0.5, 1)                      # compile
    for k in (4, 5, 6, 7, 8, 10)
        row(:model, :minmax, 1.0, k; uniform=true)
    end
    for ind in (:model, :parent, :max), sel in (:count,)
        row(ind, sel, 0.5, 80)
    end
    for r in (0.2, 0.8)
        row(:model, :count, r, 80)
    end
end
