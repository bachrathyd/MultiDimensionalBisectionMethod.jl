# Constraint-only problems: a region instead of a curve.
#
# With `f = nothing` the result is the region where every constraint is non-negative. The
# adaptive refinement works on the boundary only; the interior stays coarse.
import MultiDimensionalBisectionMethod as MDBM

inside_disc(x, y) = 1.5^2 - (x^2 + y^2)                               # cheap
lobes(x, y) = 1.2 + 0.6 * cos(3 * atan(y, x)) - hypot(x, y)           # think of it as expensive

# A tuple of constraint functions is evaluated in the given order, each only in the n-cubes that
# are not entirely infeasible for the previous ones: put the cheap ones first.
problem = MDBM.MDBMProblem(nothing, (:x => -2:0.1:2, :y => -2:0.1:2); constraint=(inside_disc, lobes))
MDBM.solve!(problem, 40; abstol=1e-3, refinementratio=0.5, selection=:count, verbosity=2)

region = MDBM.reconstruct(problem)                                    # triangles, cut at the boundaries
area = sum(region.simplices) do s
    a, b, c = region.points[s[1]], region.points[s[2]], region.points[s[3]]
    abs((b[1] - a[1]) * (c[2] - a[2]) - (c[1] - a[1]) * (b[2] - a[2])) / 2
end
println("area of the region: ", round(area; digits=4))
println("constraint 1 evaluated at ", length(problem.ccache), " points, constraint 2 at ",
    count(v -> !isnan(v[2]), values(problem.ccache)))

if @isdefined(Makie)
    fig, ax, _ = MDBM.mdbmplot(region; color=(:steelblue, 0.5), wireframe=true, axis=(aspect=Makie.DataAspect(),))
    display(fig)
end
