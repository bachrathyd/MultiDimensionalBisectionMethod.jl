# Secondary numbers of the supplement: steps of the three selection rules, effect of the grading, sharpness of the
# error indicator, mixed sizes. Deterministic. Run:  julia --project=. -t auto paper/benchmarks/indicator_stats.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf, Statistics
include("problems.jl")
base = (; verbosity=0, warnings=false, jumpcheck=0)
for mode in (:auto, :all)
    for sel in (:count, :minmax, :meanmax)
        m = MDBM.MDBMProblem(bump, P2); steps = 0
        while true                                             # count the steps one by one
            n = length(m.fcache)
            MDBM.solve!(m, 1; base..., selection=sel, refinementratio=0.5, abstol=1e-4, directions=mode, neighbourcheck=:never)
            length(m.fcache) == n && break
            steps += 1
        end
        println("selection $sel, $mode: $steps steps, $(length(m.ncubes)) n-cubes, $(length(m.fcache)) evaluations")
    end
    for (name, tols) in (("peak", (1e-2, 1e-3, 1e-4)), ("needle", (1e-2, 3e-3, 1e-3)), ("circle", (1e-2, 1e-4)), ("sphere", (1e-2,)), ("dcurves", (1e-2, 1e-3))), tol in tols
        c = problem(name)
        ev = map((0, 1)) do g
            m = MDBM.solve!(MDBM.MDBMProblem(c.f, c.axes), 200; adaptive(tol; directions=mode)..., maxleveldiff=g)
            x = MDBM.getinterpolatedsolution(m)
            length(m.fcache), maximum(i -> c.d(getindex.(x, i)...), eachindex(x[1]))
        end
        ev[1] == ev[2] || println("grading changes $name, $mode, $tol: none ", ev[1], ", 2:1 ", ev[2])
    end
    m = MDBM.solve!(MDBM.MDBMProblem(bump, P2), 200; adaptive(1e-4; directions=mode)...)
    x, y = MDBM.getinterpolatedsolution(m)
    q = [dbump(x[i], y[i]) / e for (i, e) in enumerate(MDBM.getcubeerror(m)) if isfinite(e) && e > 0]
    @printf("sharpness, %s: true error / indicator max %.2f, median %.2f (%d n-cubes)\n", mode, maximum(q), median(q), length(q))
end
m = MDBM.solve!(MDBM.MDBMProblem(needle, P3), 200; adaptive(3e-3)...)
R = MDBM.reconstruct(m)
println("needle 3e-3: $(length(m.ncubes)) n-cubes, $(length(R.simplices)) triangles, levels per axis ", sort(unique(c.level for c in m.ncubes)), ", open edges ", length(MDBM.boundaryfacets(R)))
m = MDBM.solve!(MDBM.MDBMProblem(nothing, P2; constraint=(x, y) -> 1 - x^2 - y^2), 200; adaptive(1e-3)...)
println("disc: ", length(m.ncubes), " n-cubes")
