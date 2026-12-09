module MultiDimensionalBisectionMethodMakieExt

using MultiDimensionalBisectionMethod
using Makie
import MultiDimensionalBisectionMethod: mdbmplot, mdbmplot!

const MDBM = MultiDimensionalBisectionMethod

_point(p, d::NTuple{2,Int}) = Makie.Point2f(p[d[1]], p[d[2]])
_point(p, d::NTuple{3,Int}) = Makie.Point3f(p[d[1]], p[d[2]], p[d[3]])
_axis(fig, ::NTuple{2,Int}, names; kw...) = Makie.Axis(fig[1, 1]; xlabel=names[1], ylabel=names[2], kw...)
_axis(fig, ::NTuple{3,Int}, names; kw...) = Makie.Axis3(fig[1, 1]; xlabel=names[1], ylabel=names[2], zlabel=names[3], kw...)

function mdbmplot(x; dims=nothing, names=nothing, figure=(;), axis=(;), kwargs...)
    d = MDBM._dims(_n(x), dims)
    fig = Makie.Figure(; figure...)
    ax = _axis(fig, d, names === nothing ? _names(x, d) : names; axis...)
    plt = mdbmplot!(ax, x; dims=d, kwargs...)
    return Makie.FigureAxisPlot(fig, ax, plt)
end

_n(m::MDBMProblem) = length(m.axes)
_n(R::MDBM.Reconstruction) = MDBM._npar(R)
_names(m::MDBMProblem, d) = map(k -> string(m.axes[k].name), d)
_names(R::MDBM.Reconstruction, d) = map(k -> string(R.names[k]), d)

# the reconstruction (default for curves and surfaces) or the points of the n-cubes;
# optionally evaluated points and cube outlines
function mdbmplot!(ax, m::MDBMProblem; dims=nothing, connection=:auto, points=nothing, evaluated::Bool=false, cubes::Bool=false,
    markersize=4, kwargs...)
    d = MDBM._dims(length(m.axes), dims)
    connect = connection === true || (connection === :auto && MDBM.autoconnection(m))
    showpoints = points === nothing ? !connect : points
    if cubes && length(d) == 2
        xs, ys = MDBM.cubeoutlines(m; dims=d)
        Makie.lines!(ax, xs, ys; color=(:gray, 0.6), linewidth=0.5)
    end
    if evaluated
        ev = getevaluatedpoints(m)
        Makie.scatter!(ax, [_point(getindex.(ev, i), d) for i in eachindex(ev[1])]; markersize=2, color=(:black, 0.5))
    end
    plt = nothing
    if connect
        plt = showpoints ? mdbmplot!(ax, reconstruct(m); dims=d) : mdbmplot!(ax, reconstruct(m); dims=d, kwargs...)
    end
    if showpoints
        sol = getinterpolatedsolution(m)
        plt = Makie.scatter!(ax, [_point(getindex.(sol, i), d) for i in eachindex(sol[1])]; markersize=markersize, kwargs...)
    end
    return plt
end

_vertexcolor(R, c) = c === :facedim ? Float32.(R.facedim) : c

function mdbmplot!(ax, R::MDBM.Reconstruction{1}; dims=nothing, kwargs...)
    d = MDBM._dims(MDBM._npar(R), dims)
    return Makie.scatter!(ax, [_point(p, d) for p in R.points]; kwargs...)
end

# curve: one line segment per simplex; `color` may be a vector with one value per simplex
function mdbmplot!(ax, R::MDBM.Reconstruction{2}; dims=nothing, color=:black, kwargs...)
    d = MDBM._dims(MDBM._npar(R), dims)
    pts = [_point(R.points[i], d) for s in R.simplices for i in s]
    col = color isa AbstractVector && length(color) == length(R.simplices) ? repeat(color; inner=2) : color
    return Makie.linesegments!(ax, pts; color=col, kwargs...)
end

# surface or planar region: triangle mesh; `color` may be a vector with one value per point
function mdbmplot!(ax, R::MDBM.Reconstruction{3}; dims=nothing, color=:steelblue, wireframe::Bool=false, kwargs...)
    d = MDBM._dims(MDBM._npar(R), dims)
    pts = [_point(p, d) for p in R.points]
    faces = [Makie.GeometryBasics.TriangleFace(s...) for s in R.simplices]
    plt = Makie.mesh!(ax, pts, faces; color=_vertexcolor(R, color), kwargs...)
    if wireframe
        seg = [pts[s[k]] for s in R.simplices for k in (1, 2, 2, 3, 3, 1)]
        Makie.linesegments!(ax, seg; color=(:black, 0.35), linewidth=0.4)
    end
    return plt
end


# 3-dimensional solution set (tetrahedra): the triangles of its boundary
function mdbmplot!(ax, R::MDBM.Reconstruction{4}; dims=nothing, color=:steelblue, kwargs...)
    d = MDBM._dims(MDBM._npar(R), dims)
    pts = [_point(p, d) for p in R.points]
    faces = [Makie.GeometryBasics.TriangleFace(f...) for f in boundaryfacets(R)]
    return Makie.mesh!(ax, pts, faces; color=color, kwargs...)
end

end
