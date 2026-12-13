# Quick start: a curve in the plane, with a constraint.
#
#     f(x, y) = x² + y² - 4 = 0     (circle of radius 2)
#     c(x, y) = x - y >= 0          (only the part below the line y = x)
#
# Plots appear if a Makie backend is loaded first:  using GLMakie   (or CairoMakie)
import MultiDimensionalBisectionMethod as MDBM

f(x, y) = x^2 + y^2 - 4.0
c(x, y) = x - y

# the initial grid may be coarse and non-uniform; the names are used as axis labels
problem = MDBM.MDBMProblem(f, (:x => [-5, -2.5, 0, 2.5, 5], :y => -5:2:5); constraint=c)
MDBM.solve!(problem, 5; verbosity=2)          # 5 halvings; verbosity 2: steps, efficiency, error histogram
println(problem)

x, y = MDBM.getinterpolatedsolution(problem)  # one point per bracketing n-cube
xe, ye = MDBM.getevaluatedpoints(problem)     # where f was evaluated
println("largest |f| at the points: ", maximum(abs.(f.(x, y))))
println("evaluations: ", length(xe), " instead of ", (4 * 2^5 + 1) * (5 * 2^5 + 1), " on the full fine grid")

curve = MDBM.reconstruct(problem)             # line segments, cut at the constraint boundary
println(curve)

if @isdefined(Makie)
    fig, ax, _ = MDBM.mdbmplot(problem; cubes=true, evaluated=true, color=:red, axis=(aspect=Makie.DataAspect(),))
    MDBM.mdbmplot!(ax, curve; color=:black, linewidth=1.5)
    display(fig)
end
