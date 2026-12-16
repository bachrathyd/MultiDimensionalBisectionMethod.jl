# # Four-bar linkage: all branches of the coupler curve
#
# A four-bar linkage can often be assembled in two ways that cannot be reached from each other
# without taking it apart. Continuation from one position finds one of these circuits; here both are
# found from the geometric equations alone, without a starting position.
#
# The crank of length ``r_1`` turns around ``A=(0,0)``, the rocker of length ``r_2`` around
# ``B=(g,0)``. The coupler, a rigid plate, connects their ends ``C`` and ``E``. Unknown are the position
# ``(x,y)`` of the coupler point and the angle ``\theta`` of the plate, which is a cyclic parameter:
# three unknowns, two equations.

import MultiDimensionalBisectionMethod as MDBM
using CairoMakie

const g, r₁, c = 4.0, 2.0, 4.5                           # ground, crank, coupler [m]
const P = (2.0, 1.5)                                     # coupler point in the frame of the plate, origin C [m]

joints(x, y, θ) = begin
    s, k = sincos(θ)
    C = (x - P[1] * k + P[2] * s, y - P[1] * s - P[2] * k)
    (C, (C[1] + c * k, C[2] + c * s))                    # C and E
end
function closure(x, y, θ, r₂)
    C, E = joints(x, y, θ)
    return (hypot(C...) - r₁, hypot(E[1] - g, E[2]) - r₂)
end

box = (:x => -2.5:1.0:5.5, :y => -4.5:1.0:4.5, MDBM.GridAxis(range(-π, π; length = 9), :θ; periodic = true))
function linkage(r₂; kw...)
    p = MDBM.MDBMProblem((x, y, θ) -> closure(x, y, θ, r₂), box; kw...)
    return MDBM.solve!(p, 40; abstol = 1e-3, refinementratio = 0.5, selection = :count, verbosity = 0)
end

# ## Two circuits or one
#
# By Grashof's rule the crank can turn around completely if the sum of the shortest and the longest
# link is smaller than the sum of the other two, here for ``r_2>2.5`` m. Then there are two circuits;
# below the limit they join.

circuits(m) = length(MDBM.polylines(MDBM.reconstruct(m)))
grashof, nongrashof = linkage(3.5), linkage(2.3)
(grashof = circuits(grashof), nongrashof = circuits(nongrashof))

# ## Only positions with a good transmission angle
#
# The force transmission is poor if the coupler and the rocker are nearly parallel. A constraint keeps
# the positions in which the angle between them is at least 45°:

function transmission(x, y, θ)
    C, E = joints(x, y, θ)
    u, v = (C[1] - E[1], C[2] - E[2]), (g - E[1], -E[2])
    return cosd(45) - abs(u[1] * v[1] + u[2] * v[2]) / (hypot(u...) * hypot(v...))
end
good = linkage(3.5; constraint = transmission)

#-

fig = let fig = Figure(size = (950, 420))
    for (k, (m, title)) in enumerate(((grashof, "r₂ = 3.5 m"), (nongrashof, "r₂ = 2.3 m")))
        ax = Axis(fig[1, k]; xlabel = "x [m]", ylabel = "y [m]", aspect = DataAspect(), title)
        R = MDBM.reconstruct(m)
        for (q, line) in enumerate(MDBM.polylines(R))
            lines!(ax, [Point2f(R.points[i][1], R.points[i][2]) for i in line]; linewidth = 2, color = Cycled(q))
        end
        k == 1 && MDBM.mdbmplot!(ax, MDBM.reconstruct(good); dims = (1, 2), color = (:gold, 0.6), linewidth = 7)
        scatter!(ax, [(0.0, 0.0), (g, 0.0)]; color = :black, marker = :utriangle, markersize = 14)
    end
    fig
end

# Coupler curves; the colours are the circuits, the yellow parts have a transmission angle of at
# least 45°, the triangles are the fixed pivots.
#
# ## The linkage in motion
#
# `polylines` returns every circuit as a chain of points in order, so the position along the chain is a phase
# that moves the linkage. The phase is proportional to the distance in ``(x,y,\theta)``, with 1 rad counted as 1 m.

function motion(R, line, frames)
    X = [collect(R.points[i]) for i in line]
    for k in 2:length(X)                                 # θ without the jumps at ±π
        X[k][3] += 2π * round((X[k-1][3] - X[k][3]) / 2π)
    end
    s = cumsum([0.0; [hypot(d...) for d in diff(X)]])
    return map(s[end] .* (0:frames-1) ./ frames) do t
        k = searchsortedlast(s, t)
        X[k] + (X[k+1] - X[k]) * (t - s[k]) / (s[k+1] - s[k])
    end
end
function motions(m, frames)                              # all circuits in the same total number of frames
    R = MDBM.reconstruct(m)
    lines = MDBM.polylines(R)
    return [motion(R, line, frames ÷ length(lines)) for line in lines]
end
moves = (motions(grashof, 240), motions(nongrashof, 240))

#-

animation = let fig = Figure(size = (900, 430))
    frame = Observable(1)
    for (k, (circuits, r₂)) in enumerate(zip(moves, (3.5, 2.3)))
        ax = Axis(fig[1, k]; xlabel = "x [m]", ylabel = "y [m]", aspect = DataAspect(), title = "r₂ = $r₂ m",
            limits = (-2.8, 7.2, -4.2, 4.6))
        n = length(first(circuits))
        colors = Makie.wong_colors()
        for (q, X) in enumerate(circuits)
            lines!(ax, [Point2f(p[1], p[2]) for p in [X; X[1:1]]]; color = (colors[q], 0.35), linewidth = 2)
        end
        now = @lift(fld1($frame, n))                     # the circuit and the position in it
        X = @lift(circuits[$now][mod1($frame, n)])
        plate = @lift(Point2f[joints($X...)..., ($X[1], $X[2])])
        trace = @lift([Point2f(p[1], p[2]) for p in circuits[$now][1:mod1($frame, n)]])
        poly!(ax, plate; color = (:gray, 0.35), strokecolor = :gray30, strokewidth = 2)
        lines!(ax, @lift([Point2f(0, 0), $plate[1]]); color = :black, linewidth = 5)
        lines!(ax, @lift([Point2f(g, 0), $plate[2]]); color = :black, linewidth = 5)
        lines!(ax, trace; color = @lift(colors[$now]), linewidth = 3)
        scatter!(ax, plate; color = [:white, :white, :crimson], strokecolor = :black, strokewidth = 1.5, markersize = 11)
        scatter!(ax, [(0.0, 0.0), (g, 0.0)]; color = :black, marker = :utriangle, markersize = 16)
    end
    record(fig, "four_bar_linkage.gif", 1:240; framerate = 24, px_per_unit = 1) do i
        frame[] = i
    end
end
nothing #hide

# ![The two linkages in motion](four_bar_linkage.gif)
#
# Left: the linkage runs through the first circuit, then jumps to the second one. The jump is not a
# motion: the linkage has to be taken apart for it. Right: all positions belong to one continuous motion.
# Black: crank and rocker, gray: the coupler, red: the coupler point.
#
# ## Check
#
# For a given crank angle the position follows from the intersection of two circles.

function exactpositions(α, r₂)
    C = r₁ .* (cos(α), sin(α))
    d = (g - C[1], -C[2])
    l = hypot(d...)
    h = (c^2 - r₂^2 + l^2) / (2l)
    abs(h) <= c || return NTuple{3,Float64}[]
    return map((1, -1)) do sign
        θ = atan(d[2], d[1]) + sign * acos(h / c)
        (C[1] + P[1] * cos(θ) - P[2] * sin(θ), C[2] + P[1] * sin(θ) + P[2] * cos(θ), rem2pi(θ, RoundNearest))
    end
end
function positionerror(m, r₂)                            # near the ends of the crank's range the step in α
    maximum(zip(MDBM.getinterpolatedsolution(m)...)) do (x, y, θ)      # must shrink with the square
        C, _ = joints(x, y, θ)
        α = atan(C[2], C[1])
        minimum(u -> minimum(p -> hypot(x - p[1], y - p[2], rem2pi(θ - p[3], RoundNearest)),
                             exactpositions(α + sign(u) * u^2, r₂); init = Inf),
                range(-0.07, 0.07; length = 4001))
    end
end
error_grashof, error_nongrashof = positionerror(grashof, 3.5), positionerror(nongrashof, 2.3)
(; error_grashof, error_nongrashof)
