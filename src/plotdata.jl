# Plot data that does not depend on a plotting package, and recipes for Plots.jl (RecipesBase).
# Makie plots are in the package extension `ext/MDBMMakieExt.jl` (functions `mdbmplot`, `mdbmplot!`).

using RecipesBase

_dims(n::Int, dims) = dims === nothing ? ntuple(identity, min(n, 3)) : Tuple(dims)
_npar(::Reconstruction{D1,PT}) where {D1,PT} = fieldcount(PT)

"""
    linecoordinates(R::Reconstruction{2}; dims = nothing) -> (xs, ys[, zs])

The segments of a reconstructed curve as coordinate vectors with `NaN` between the segments.
`dims` selects the parameters to plot (default: the first two or three).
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

Outlines of the bracketing n-cubes projected to two parameters, `NaN`-separated rectangles.
"""
function cubeoutlines(m::MDBM_Problem; dims=(1, 2))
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

"Wrapper for plotting the evaluated points of a problem: `plot(EvaluatedPoints(mdbm))`."
struct EvaluatedPoints{M<:MDBM_Problem}
    mdbm::M
end
"Wrapper for plotting the outlines of the bracketing n-cubes: `plot(CubeOutlines(mdbm))`."
struct CubeOutlines{M<:MDBM_Problem}
    mdbm::M
end

# --- Plots.jl ------------------------------------------------------------------------------

# plot(mdbm): the interpolated points
@recipe function f(m::MDBM_Problem; dims=nothing)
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

"""
    mdbmplot(x; kwargs...) -> figure, axis, plot
    mdbmplot!(axis, x; kwargs...)

Makie plot of an `MDBM_Problem` (interpolated points; with `evaluated = true` also the
evaluated points and with `cubes = true` the outlines of the n-cubes, in 2D) or of a
`Reconstruction` (segments or triangles; `color` may be `:level`, `:facedim` or any Makie
colour). Load a Makie backend (`using GLMakie` or `using CairoMakie`) to make them available.
"""
function mdbmplot end
function mdbmplot! end
