# # Cusp catastrophe: surface, fold curve and cusp point
#
# One model, three questions, and one, two or three equations in the same three parameters.
# The equilibria of a structure with an imperfection (buckling, snap-through) are locally described by
#
# ```math
# f(a, b, x) = x^3 + a\,x + b = 0 ,
# ```
#
# with the load parameter ``a``, the imperfection ``b`` and the state ``x``. Where the equilibrium
# surface folds, two equilibria meet and disappear; where two folds meet there is a cusp.

import MultiDimensionalBisectionMethod as MDBM
using CairoMakie

equilibrium(a, b, x) = x^3 + a * x + b
fold(a, b, x) = (equilibrium(a, b, x), 3x^2 + a)          # f = 0 and ∂f/∂x = 0
cusp(a, b, x) = (fold(a, b, x)..., 6x)                    # and ∂²f/∂x² = 0
box = (:a => -3.1:1:1.9, :b => -2.6:1:2.4, :x => -2.1:0.8:1.9)
nothing #hide

# The dimension of the solution is the number of parameters minus the number of equations.
# Nothing else changes in the call:

surface = MDBM.MDBMProblem(equilibrium, box)
MDBM.solve!(surface, 40; abstol = 1e-2, refinementratio = 0.5, selection = :count, verbosity = 0)

foldcurve = MDBM.MDBMProblem(fold, box)
MDBM.solve!(foldcurve, 40; abstol = 1e-3, refinementratio = 0.5, selection = :count, verbosity = 0)

cusppoint = MDBM.MDBMProblem(cusp, box)
MDBM.solve!(cusppoint, 12; verbosity = 0)
MDBM.interpolate!(cusppoint; refit = true, interpolationorder = 1)   # from the centres of the n-cubes to the fitted points

(surface = length(surface.ncubes), fold = length(foldcurve.ncubes), cusp = length(cusppoint.ncubes))

# A curve or a surface that is lost in one n-cube of a coarse grid is found again from its neighbours; an
# isolated point has no neighbours. With as many equations as parameters the solver therefore keeps every
# n-cube in which all equations change sign (`interpolationorder = 0` is the default there) and returns its
# centre. The last line of the cusp moves the points from the centres to the roots of the linear fit, without new evaluations.
#
# The surface is coloured by the state; the fold curve is drawn on it and in the plane of the two
# parameters, where it is the boundary of the region with three equilibria.

fig = let fig = Figure(size = (900, 420))
    S, F = MDBM.reconstruct(surface), MDBM.reconstruct(foldcurve)
    ax = Axis3(fig[1, 1]; xlabel = "a [–]", ylabel = "b [–]", zlabel = "x [–]", azimuth = 0.9π)
    MDBM.mdbmplot!(ax, S; color = getindex.(S.points, 3), colormap = :viridis)
    MDBM.mdbmplot!(ax, F; color = :crimson, linewidth = 3)
    ax2 = Axis(fig[1, 2]; xlabel = "a [–]", ylabel = "b [–]")
    MDBM.mdbmplot!(ax2, F; dims = (1, 2), color = :crimson, linewidth = 2)
    limits!(ax2, -3.1, 1.9, -2.6, 2.4)
    text!(ax2, -2.6, 0; text = "3 equilibria")
    text!(ax2, 0.2, 1; text = "1 equilibrium")
    fig
end

# ## Check
#
# The fold curve is known: ``a = -3x^2``, ``b = 2x^3``, and the cusp is the origin.

a, b, x = MDBM.getinterpolatedsolution(foldcurve)
error_fold = maximum(hypot.(a .+ 3x .^ 2, b .- 2x .^ 3))
cusp_position = [sum(v) / length(v) for v in MDBM.getinterpolatedsolution(cusppoint)]
(; error_fold, cusp_position)

# ``3x^2+a`` and ``x^3+ax+b`` are compared here at the computed ``x``, which is an upper bound of the
# distance from the curve.
