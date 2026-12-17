# Numbers of the section on the engineering examples.
# Run:  julia --project=. -t 1 paper/benchmarks/engineering_run.jl   (and with -t 6 for the run time on six threads)
import MultiDimensionalBisectionMethod as MDBM
using Printf
include("engineering.jl")
BLAS.set_num_threads(1)
settings = (refinementratio=0.5, selection=:count, verbosity=0, jumpcheck=0)

m = MDBM.solve!(MDBM.MDBMProblem(turning, TURNBOX); abstol=TURNTOL, settings...)
m = MDBM.MDBMProblem(turning, TURNBOX)
t = @elapsed MDBM.solve!(m; abstol=TURNTOL, settings...)
R = MDBM.reconstruct(m)
lobes = sort(unique(exactlobe(p[1], p[3])[2] for p in R.points))
growth = map(MDBM.getinterpolatedgradient(m)) do g          # Re dλ/dw > 0: the root moves to the right with growing w
    real(-im * complex(g[2, 1], g[2, 2]) / complex(g[3, 1], g[3, 2]))
end
println("turning: n-cubes ", length(m.ncubes), ", evaluations ", length(m.fcache), @sprintf(", %.4f s", t), ", error/tolerance: points ", maximum(p -> turningdistance(p...), zip(MDBM.getinterpolatedsolution(m)...)),
    ", reconstruction ", maximum(p -> turningdistance(p...), R.points), "; lobes ", lobes, ", polylines ", length(MDBM.polylines(R)), ", smallest w [mm] ", minimum(p -> p[2], R.points),
    " exact ", 2TURN.ζ * (1 + TURN.ζ) * W0, "; Re dλ/dw > 0 at all points: ", all(>(0), growth))
lv = maximum.(MDBM.getcubelevel(m))
println("    largest level ", maximum(lv), "; brute-force grid with the step of the smallest n-cubes ", prod(length(r) * 2^maximum(lv) for (_, r) in TURNBOX))

margin(1.0, 0.1)
t1 = minimum(@elapsed(margin(1.0 + 0.01i, 0.1)) for i in 1:50)
println(@sprintf("\nMathieu: one call of the constraint (r = 80, %d x %d matrix) %.3f ms", 82, 82, 1e3t1))
for tol in (1e-2, 5e-3, 2e-3)
    c = MDBM.MDBMProblem(nothing, MATHIEUBOX; constraint=margin)
    local t = @elapsed MDBM.solve!(c; abstol=tol, settings...)
    lev = maximum(maximum, MDBM.getcubelevel(c))
    grid = (48 * 2^lev + 1) * (24 * 2^lev + 1)
    Rc = MDBM.reconstruct(c)
    area = sum(s -> abs(det([Rc.points[s[2]][1]-Rc.points[s[1]][1] Rc.points[s[3]][1]-Rc.points[s[1]][1]; Rc.points[s[2]][2]-Rc.points[s[1]][2] Rc.points[s[3]][2]-Rc.points[s[1]][2]])) / 2, Rc.simplices)
    println(@sprintf("tolerance %g: n-cubes %d, eigenvalue problems %d, %.2f s on %d threads; brute-force grid of the same finest step (%g) %d points = %.0f s on one thread; area %.4f",
        tol, length(c.ncubes), length(c.ccache), t, Threads.nthreads(), 0.125 / 2^lev, grid, grid * t1, area))
end

# the boundary as an equation, against Hill's method
plus, minus = criticalstiffness(0), criticalstiffness(1 / 2)
for r in (20, 40, 80)
    p = MDBM.solve!(MDBM.MDBMProblem((δ, b) -> margin(δ, b; r), MATHIEUBOX); abstol=1e-3, settings...)
    e = Float64[]
    for q in MDBM.reconstruct(p).points
        μ = multipliers(q...; r)
        μ = μ[argmax(abs.(μ))]
        abs(imag(μ)) < 1e-8 || continue
        push!(e, real(μ) > 0 ? minimum(abs, plus .- (q[1] - q[2])) / √2 : minimum(abs, minus .- (q[1] + q[2])) / √2)
    end
    sort!(e)
    println(@sprintf("boundary against Hill's method, r = %d: %d points, distance median %.2e, 99 %% %.2e, max %.2e; evaluations %d", r, length(e), e[end÷2], e[ceil(Int, 0.99end)], e[end], length(p.fcache)))
end
