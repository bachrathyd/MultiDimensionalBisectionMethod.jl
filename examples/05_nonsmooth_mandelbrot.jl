# A function that is neither smooth nor cheap: the boundary of the Mandelbrot set.
#
# The method needs only the sign of f, so an iteration count, an eigenvalue or a measured
# quantity can be used. For a non-smooth function use interpolationorder = 0: every n-cube with
# a sign change is kept and no hyperplane is fitted.
import MultiDimensionalBisectionMethod as MDBM

function mandelbrot(x, y)
    c = complex(x, y)
    z = zero(c)
    for _ in 1:500
        z = z * z + c
        abs2(z) > 16 && break
    end
    return abs(z) - 2
end

problem = MDBM.MDBM_Problem(mandelbrot, (:re => -2:0.5:1, :im => -1.5:0.5:1.5))
MDBM.solve!(problem, 9; interpolationorder=0, verbosity=2)      # verbosity 2 prints the prediction of the next step

p = MDBM.predictstep(problem)
println("running box-counting dimension: ", round(p.dimension; digits=2),
    "  -> one more step would need about ", p.evaluations, " evaluations")

# a budget: stop before the step that would exceed it
limited = MDBM.MDBM_Problem(mandelbrot, (:re => -2:0.5:1, :im => -1.5:0.5:1.5))
MDBM.solve!(limited, 20; interpolationorder=0, evaluationlimit=20_000)

if @isdefined(Makie)
    display(MDBM.mdbmplot(problem; markersize=1.5, color=:black, axis=(aspect=Makie.DataAspect(),)))
end
