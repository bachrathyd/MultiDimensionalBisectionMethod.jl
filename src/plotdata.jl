# Plot data that does not depend on a plotting package, and recipes for Plots.jl (RecipesBase).
# Makie plots are in the package extension `ext/MultiDimensionalBisectionMethodMakieExt.jl` (functions `mdbmplot`, `mdbmplot!`).

using RecipesBase

_dims(n::Int, dims) = dims === nothing ? ntuple(identity, min(n, 3)) : Tuple(dims)
_npar(::Reconstruction{D1,PT}) where {D1,PT} = fieldcount(PT)

"""
    linecoordinates(R::Reconstruction{2}; dims = nothing) -> (xs, ys[, zs])

The segments of a reconstructed curve as coordinate vectors with `NaN` between the segments —
the form that every plotting package draws with one line command. `dims` selects the parameters
(default: the first two, or the first three if there are three or more).

The segments are in no particular order; for the points of a branch in order use
[`polylines`](@ref).

# Examples
```julia
R = reconstruct(problem)
xs, ys = linecoordinates(R)
lines(xs, ys)                                # Makie;  plot(xs, ys) with Plots.jl
xs, zs = linecoordinates(R; dims = (1, 3))   # another projection
```

See also [`cubeoutlines`](@ref), [`mdbmplot`](@ref).
"""
function linecoordinates(R::Reconstruction{2}; dims=nothing)
    d = _dims(_npar(R), dims)
    return ntuple(length(d)) do k
        out = Vector{Float64}(undef, 3 * length(R.simplices))
        for (j, s) in enumerate(R.simplices)
            out[3j-2] = R.points[s[1]][d[k]]
            out[3j-1] = R.points[s[2]][d[k]]
            out[3j] = NaN
        end
        out
    end
end

"""
    cubeoutlines(mdbm; dims = (1, 2)) -> (xs, ys)

The outlines of the bracketing n-cubes projected to the two parameters `dims`, as coordinate
vectors of rectangles separated by `NaN` — the form that every plotting package draws with one
line command.

# Examples
```julia
xs, ys = cubeoutlines(problem)
lines(xs, ys)                                # Makie;  plot(xs, ys) with Plots.jl
```
"""
function cubeoutlines(m::MDBMProblem; dims=(1, 2))
    core = m.core
    a, b = dims
    xs = Float64[]
    ys = Float64[]
    for nc in core.ncubes
        x0 = axisvalue(core.axes[a], nc.corner[a])
        x1 = axisvalue(core.axes[a], nc.corner[a] + (UNIT >> nc.level[a]))
        y0 = axisvalue(core.axes[b], nc.corner[b])
        y1 = axisvalue(core.axes[b], nc.corner[b] + (UNIT >> nc.level[b]))
        append!(xs, (x0, x1, x1, x0, x0, NaN))
        append!(ys, (y0, y0, y1, y1, y0, NaN))
    end
    return xs, ys
end

"""
    EvaluatedPoints(mdbm)

Wrapper that makes Plots.jl draw the points at which the function was evaluated:
`plot!(EvaluatedPoints(problem))`. With Makie use `mdbmplot(problem; evaluated = true)`.
"""
struct EvaluatedPoints{M<:MDBMProblem}
    mdbm::M
end
"""
    CubeOutlines(mdbm)

Wrapper that makes Plots.jl draw the outlines of the bracketing n-cubes (two parameters):
`plot!(CubeOutlines(problem))`. With Makie use `mdbmplot(problem; cubes = true)`; the plain
coordinates are returned by [`cubeoutlines`](@ref).
"""
struct CubeOutlines{M<:MDBMProblem}
    mdbm::M
end

# --- Plots.jl ------------------------------------------------------------------------------

"Lines or surfaces are drawn by default for solution sets of dimension 1 or 2 in at most 3 plotted parameters."
autoconnection(m::MDBMProblem{N,Nf}) where {N,Nf} = 1 <= N - Nf <= 2 && N <= 3

# plot(mdbm): the reconstruction (lines, surface) if `connection` is true, otherwise the interpolated points.
# `connection = :auto`: lines and surfaces for curves and surfaces in at most 3 parameters.
@recipe function f(m::MDBMProblem; dims=nothing, connection=:auto)
    if connection === true || (connection === :auto && autoconnection(m))
        (reconstruct(m),)
    else
        sol = getinterpolatedsolution(m)
        d = _dims(length(sol), dims)
        seriestype --> :scatter
        markersize --> 2
        markerstrokewidth --> 0
        label --> ""
        xguide --> string(m.axes[d[1]].name)
        yguide --> string(m.axes[d[2]].name)
        if length(d) == 3
            zguide --> string(m.axes[d[3]].name)
        end
        ntuple(k -> sol[d[k]], length(d))
    end
end

@recipe function f(e::EvaluatedPoints; dims=nothing)
    pts = getevaluatedpoints(e.mdbm)
    d = _dims(length(pts), dims)
    seriestype --> :scatter
    markersize --> 1
    markerstrokewidth --> 0
    label --> ""
    ntuple(k -> pts[d[k]], length(d))
end

@recipe function f(c::CubeOutlines; dims=(1, 2))
    seriestype --> :path
    linewidth --> 0.5
    label --> ""
    cubeoutlines(c.mdbm; dims=dims)
end

# plot(reconstruct(mdbm)): points, polyline or triangles
@recipe function f(R::Reconstruction{1}; dims=nothing)
    d = _dims(_npar(R), dims)
    seriestype --> :scatter
    label --> ""
    ntuple(k -> [p[d[k]] for p in R.points], length(d))
end

@recipe function f(R::Reconstruction{2}; dims=nothing)
    seriestype --> :path
    label --> ""
    d = _dims(_npar(R), dims)
    xguide --> string(R.names[d[1]])
    yguide --> string(R.names[d[2]])
    linecoordinates(R; dims=dims)
end

@recipe function f(R::Reconstruction{3}; dims=nothing)
    d = _dims(_npar(R), dims)
    label --> ""
    if length(d) == 2
        # triangles in the plane: one filled shape per triangle
        seriestype := :shape
        linewidth --> 0
        xs = Float64[]
        ys = Float64[]
        for s in R.simplices
            for i in s
                push!(xs, R.points[i][d[1]])
                push!(ys, R.points[i][d[2]])
            end
            push!(xs, NaN)
            push!(ys, NaN)
        end
        xs, ys
    else
        seriestype := :mesh3d
        connections := ([s[1] - 1 for s in R.simplices], [s[2] - 1 for s in R.simplices], [s[3] - 1 for s in R.simplices])
        ntuple(k -> [p[d[k]] for p in R.points], 3)
    end
end

# --- Makie (methods are added by the extension) ---------------------------------------------

# One value per n-cube for the colours computed from the problem (`:error`, `:cubesize`, the name
# of an axis) and the label of the colour bar; `nothing` for any other colour.
function cubequantity(m::MDBMProblem, color)
    color isa Symbol || return nothing
    color === :error && return (values=[isfinite(e) && e > 0 ? Float64(log10(e)) : NaN for e in getcubeerror(m)],
        label="log10(error indicator)")
    edges(nc) = 2 .* halfsize(m.core, nc)
    color === :cubesize && return (values=[Float64(sum(log10, edges(nc))) for nc in m.ncubes], label="log10(n-cube size)")
    d = findfirst(a -> Symbol(a.name) === color, collect(m.axes))
    d === nothing && return nothing
    return (values=[Float64(log10(edges(nc)[d])) for nc in m.ncubes], label="log10(n-cube edge along $color)")
end

"""
    mdbmplot(x; kwargs...) -> figure, axis, plot
    mdbmplot!(axis, x; kwargs...)

Makie plot of an `MDBMProblem` or of a `Reconstruction`. Load a Makie backend
(`using GLMakie` or `using CairoMakie`) to make the methods available.

For a problem: `connection = :auto` (default) draws the reconstruction — line segments for a
curve, triangles for a surface or a planar region — when the solution set has dimension 1 or 2
in at most 3 parameters, and the interpolated points otherwise; `connection = false` draws the
points only, `connection = true` forces the reconstruction. `points = true` adds the points of
the n-cubes, `evaluated = true` the evaluated points, `cubes = true` the outlines of the
n-cubes (2D).

`color` is a Makie colour, or, for a problem, a quantity of the n-cubes (as `log10`, with a colour
bar in `mdbmplot`): `:error` — the error indicator ([`getcubeerror`](@ref)); `:cubesize` — the size
of the n-cube, the product of its edge lengths; the name of an axis, e.g. `:x` — the edge length
along that axis. The parts without a value (n-cubes without an error estimate) are black; change it
with `nan_color`.

For a reconstruction: segments, triangles, or, for a 3-dimensional set, the triangles of its
boundary. Points on the two sides of the seam of a periodic parameter are separate points, so
nothing is drawn across the range.
"""
function mdbmplot end

"""
    mdbmplot!(axis, x; kwargs...)

Draw a problem or a [`Reconstruction`](@ref) into an existing Makie axis. The keywords are those
of [`mdbmplot`](@ref). Needs a Makie backend (`using GLMakie` or `using CairoMakie`).

# Examples
```julia
using CairoMakie
fig = Figure(); ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "y")
mdbmplot!(ax, problem; cubes = true)
mdbmplot!(ax, reconstruct(problem); color = :red)
```
"""
function mdbmplot! end
