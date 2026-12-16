# # Singular positions of a planar parallel manipulator
#
# In the 3-R**P**R manipulator three legs of variable length connect the corners of a fixed triangle (circumradius
# ``R_\mathrm{b}``) with those of a moving one (``R_\mathrm{p}``). The position ``(x, y)`` and the angle
# ``\varphi`` of the moving platform are controlled by the three leg lengths. Where the lines of the three legs meet in one
# point (or are parallel) the actuators cannot resist a load, and the manipulator must not work near
# such a position. With the leg vectors ``\mathbf l_i`` and the platform corners ``\mathbf r_i`` (relative to its centre)
#
# ```math
# f(x,y,\varphi) = \det\begin{bmatrix} l_{1x} & l_{1y} & r_{1x}l_{1y}-r_{1y}l_{1x}\\
#   l_{2x} & l_{2y} & r_{2x}l_{2y}-r_{2y}l_{2x}\\ l_{3x} & l_{3y} & r_{3x}l_{3y}-r_{3y}l_{3x}\end{bmatrix} = 0
# ```
#
# is one equation in three parameters: a surface. The legs have a limited stroke, which is the constraint, and the
# angle is a periodic parameter.

import MultiDimensionalBisectionMethod as MDBM
using CairoMakie

const Rb, Rp = 2.0, 1.0                                  # circumradii [m]
const Lmin, Lmax = 0.8, 2.9                              # stroke of the legs [m]
const corners = (0.0, 2π / 3, 4π / 3)

function legs(x, y, φ)                                   # (leg vector, platform corner) of the three legs
    map(corners) do a
        r = (Rp * cos(a + φ), Rp * sin(a + φ))
        (x + r[1] - Rb * cos(a), y + r[2] - Rb * sin(a)), r
    end
end
function singularity(x, y, φ)
    (a, b, c) = map(((l, r),) -> (l[1], l[2], r[1] * l[2] - r[2] * l[1]), legs(x, y, φ))
    return a[1] * (b[2] * c[3] - b[3] * c[2]) - a[2] * (b[1] * c[3] - b[3] * c[1]) + a[3] * (b[1] * c[2] - b[2] * c[1])
end
stroke(x, y, φ) = minimum(((l, _),) -> min(hypot(l...) - Lmin, Lmax - hypot(l...)), legs(x, y, φ))

box = (:x => -2.5:0.5:2.5, :y => -2.5:0.5:2.5, MDBM.GridAxis(range(-π, π; length = 13) .+ 0.1, :φ; periodic = true))
problem = MDBM.MDBMProblem(singularity, box; constraint = stroke)
MDBM.solve!(problem; abstol = (0.02, 0.02, 0.02), refinementratio = 0.5, selection = :count, verbosity = 0)
(n_cubes = length(problem.ncubes), evaluations = length(problem.fcache))

# The grid of the angle starts at ``-\pi+0.1``: the start of a periodic axis is free, and this choice keeps the
# plane ``\varphi=0``, which belongs to the solution, off the grid planes.

fig = let fig = Figure(size = (700, 520))
    ax = Axis3(fig[1, 1]; xlabel = "x [m]", ylabel = "y [m]", zlabel = "φ [°]", azimuth = 0.3π,
        zticks = (-π/2:π/4:π/2, string.(-90:45:90)))
    R = MDBM.reconstruct(problem)
    plt = MDBM.mdbmplot!(ax, R; color = [stroke(p...) for p in R.points], colormap = :viridis)
    zlims!(ax, -π/2, π/2)
    Colorbar(fig[1, 2], plt; label = "distance from the end of the stroke [m]")
    fig
end

# The colour is the remaining stroke of the leg that is closest to its limit; the surface ends where it is zero.
#
# ## Check
#
# For similar triangles the determinant has the factors ``\sin\varphi`` and
# ``x^2+y^2-R_\mathrm{b}^2-R_\mathrm{p}^2+2R_\mathrm{b}R_\mathrm{p}\cos\varphi``: the singular positions are the planes
# ``\varphi=0,\pi`` and a surface of revolution. The method is not told that the surface has two parts, or
# they intersect. (``\varphi=\pi`` is out of reach of the legs.)

x, y, φ = MDBM.getinterpolatedsolution(problem)
radius(φ) = sqrt(Rb^2 + Rp^2 - 2Rb * Rp * cos(φ))
error_surface = maximum(i -> min(abs(rem2pi(φ[i], RoundNearest)), abs(rem2pi(φ[i] - π, RoundNearest)), abs(hypot(x[i], y[i]) - radius(φ[i]))), eachindex(x))
smallest_stroke = minimum(stroke.(x, y, φ))
(; error_surface, smallest_stroke)
