module MultiDimensionalBisectionMethodMakieExt

using MultiDimensionalBisectionMethod
using Makie
import MultiDimensionalBisectionMethod: mdbmplot, mdbmplot!

const MDBM = MultiDimensionalBisectionMethod

_point(p, d::NTuple{1,Int}) = Makie.Point2f(p[d[1]], 0)          # one parameter: on a line
_point(p, d::NTuple{2,Int}) = Makie.Point2f(p[d[1]], p[d[2]])
_point(p, d::NTuple{3,Int}) = Makie.Point3f(p[d[1]], p[d[2]], p[d[3]])
_axis(fig, ::NTuple{1,Int}, names; kw...) = Makie.Axis(fig[1, 1]; xlabel=names[1], yticksvisible=false, yticklabelsvisible=false, ygridvisible=false, kw...)
_axis(fig, ::NTuple{2,Int}, names; kw...) = Makie.Axis(fig[1, 1]; xlabel=names[1], ylabel=names[2], kw...)
_axis(fig, ::NTuple{3,Int}, names; kw...) = Makie.Axis3(fig[1, 1]; xlabel=names[1], ylabel=names[2], zlabel=names[3], kw...)

function mdbmplot(x; dims=nothing, names=nothing, figure=(;), axis=(;), kwargs...)
    d = MDBM._dims(_n(x), dims)
    fig = Makie.Figure(; figure...)
    ax = _axis(fig, d, names === nothing ? _names(x, d) : names; axis...)
    plt = mdbmplot!(ax, x; dims=d, kwargs...)
    if plt !== nothing && x isa MDBMProblem
        q = MDBM.cubequantity(x, get(kwargs, :color, nothing))
        q !== nothing && any(isfinite, q.values) && Makie.Colorbar(fig[1, 2], plt; label=q.label)
    end
    return Makie.FigureAxisPlot(fig, ax, plt)
end

mdbmplot!(x::Union{MDBMProblem,MDBM.Reconstruction}; kwargs...) = mdbmplot!(Makie.current_axis(), x; kwargs...)

# the values of the n-cubes per simplex (curve) or per point (mean over the simplices that have a value)
function _reconstructioncolor(v::Vector{Float64}, R::MDBM.Reconstruction)
    R isa MDBM.Reconstruction{2} && return v[R.cube]
    s, n = zeros(length(R.points)), zeros(Int, length(R.points))
    for (k, simp) in enumerate(R.simplices), i in simp
        isfinite(v[R.cube[k]]) || continue
        s[i] += v[R.cube[k]]
        n[i] += 1
    end
    return [n[i] > 0 ? s[i] / n[i] : NaN for i in eachindex(s)]
end

# Parts without a value (NaN) are drawn in black. Makie finds no colour range if no value is
# finite, and only a degenerate one if all of them are equal.
function _colorattributes(v::Vector{Float64})
    f = filter(isfinite, v)
    isempty(f) && return (; color=:black)
    lo, hi = extrema(f)
    return hi - lo > 1e-6 ? (; color=v, nan_color=:black) : (; color=v, nan_color=:black, colorrange=(lo - 0.5, hi + 0.5))
end

_n(m::MDBMProblem) = length(m.axes)
_n(R::MDBM.Reconstruction) = MDBM._npar(R)
_names(m::MDBMProblem, d) = map(k -> string(m.axes[k].name), d)
_names(R::MDBM.Reconstruction, d) = map(k -> string(R.names[k]), d)

# the reconstruction (default for curves and surfaces) or the points of the n-cubes;
# optionally evaluated points, cube outlines and gradient arrows
function mdbmplot!(ax, m::MDBMProblem; dims=nothing, connection=:auto, points=nothing, evaluated::Bool=false, cubes::Bool=false,
    markersize=4, gradient::Symbol=:none, arrowlength::Real=0.07, arrowspacing::Real=0.05, arrowcolor=:auto, kwargs...)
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
    q = MDBM.cubequantity(m, get(kwargs, :color, nothing))
    kw = q === nothing ? kwargs : (; (k => v for (k, v) in kwargs if k !== :color)...)
    if connect
        R = reconstruct(m)
        ckw = q === nothing ? kw : (; _colorattributes(_reconstructioncolor(q.values, R))..., kw...)
        plt = showpoints ? mdbmplot!(ax, R; dims=d) : mdbmplot!(ax, R; dims=d, ckw...)
    end
    if showpoints
        sol = getinterpolatedsolution(m)
        pkw = q === nothing ? kw : (; _colorattributes(q.values)..., kw...)
        plt = Makie.scatter!(ax, [_point(getindex.(sol, i), d) for i in eachindex(sol[1])]; markersize=markersize, pkw...)
    end
    if gradient !== :none
        if plt === nothing                        # arrows do not count for the limits of the axis, so the points do
            sol = getinterpolatedsolution(m)
            Makie.scatter!(ax, [_point(getindex.(sol, i), d) for i in eachindex(sol[1])]; markersize=0)
        end
        arrows = _arrows!(ax, m, d, gradient, Float64(arrowlength), Float64(arrowspacing), arrowcolor)
        plt = plt === nothing ? arrows : plt
    end
    return plt
end

# --- gradient arrows ------------------------------------------------------------------------
# A gradient is not a displacement: with x measured in other units than y, the vector (∂f/∂x, ∂f/∂y)
# drawn in the coordinates of the data is not normal to the curve f = 0. The arrows are therefore
# computed in the coordinates u of the picture (pixels in 2D, the box of the axis in 3D), where
# ∂f/∂u = (∂f/∂x) / (du/dx), and again whenever the limits change.

# position and derivative du/dx of one axis of the picture; `nothing` outside the limits
function _pixel(x, lo, hi, width, scale, reversed)
    lo <= x <= hi || return nothing
    h = 1e-6 * (x == 0 ? hi - lo : abs(x))
    slope = scale === identity ? 1.0 : (scale(x + h) - scale(x)) / h
    f = width / (scale(hi) - scale(lo))
    u = f * (scale(x) - scale(lo))
    return reversed ? (width - u, -f * slope) : (u, f * slope)
end

# Start and end (in u) of the arrows of every kind. The vectors have one entry per n-cube, NaN without an arrow:
# with a constant length the attributes of a plot can be updated one after the other.
function _arrowends(u::Vector{NTuple{D,Float64}}, slopes, shown, vectors, scaled::Bool, len, spacing) where {D}
    has = [shown[i] && any(v -> v[i] !== nothing, vectors) for i in eachindex(u)]
    keep = MDBM.thinpoints(u, has, spacing)
    none = ntuple(_ -> NaN, D)
    return map(vectors) do v
        g = [v[i] === nothing ? none : v[i] ./ slopes[i] for i in keep]
        norms = [sqrt(sum(abs2, x)) for x in g]
        longest = maximum(x -> isfinite(x) ? x : 0.0, norms; init=0.0)
        a, b = fill(none, length(u)), fill(none, length(u))
        for (k, i) in enumerate(keep)
            isfinite(norms[k]) && norms[k] > 0 || continue
            a[i] = u[i]
            b[i] = u[i] .+ (len / (scaled ? longest : norms[k])) .* g[k]
        end
        (a, b)
    end
end

_arrowcolor(c, j) = c === :auto ? (cs = Makie.wong_colors(); cs[mod1(j, length(cs))]) : c isa AbstractVector ? c[mod1(j, length(c))] : c
const _HEAD = 8                                   # size of the arrow head [px]

# room for the arrows of the points at the edge of the data
function _arrowmargin!(ax, len, names)
    m = Float32(len / (1 - 2 * min(len, 0.4)))
    for n in names
        old = getproperty(ax, n)[]
        new = max.(Float32.(old), m)
        new == Float32.(old) || (getproperty(ax, n)[] = new)
    end
end

function _arrows!(ax::Makie.Axis, m, d::NTuple{2,Int}, mode, len, spacing, color)
    points, vectors, labels = MDBM.gradientarrows(m, d, mode)
    _arrowmargin!(ax, len, (:xautolimitmargin, :yautolimitmargin))
    ends = Makie.lift(ax.finallimits, ax.scene.viewport, ax.xscale, ax.yscale, ax.xreversed, ax.yreversed) do lim, vp, sx, sy, rx, ry
        (x0, y0), (wx, wy), (w, h) = Float64.(lim.origin), Float64.(lim.widths), Float64.(vp.widths)
        side = max(min(w, h), 1.0)
        px = [(_pixel(p[1], x0, x0 + wx, w, sx, rx), _pixel(p[2], y0, y0 + wy, h, sy, ry)) for p in points]
        shown = [a !== nothing && b !== nothing for (a, b) in px]
        u = [s ? (a[1], b[1]) : (NaN, NaN) for ((a, b), s) in zip(px, shown)]
        slopes = [s ? (a[2], b[2]) : (NaN, NaN) for ((a, b), s) in zip(px, shown)]
        _arrowends(u, slopes, shown, vectors, mode === :scaled, len * side, spacing * side)
    end
    plots = map(eachindex(vectors)) do j
        c = _arrowcolor(color, j)
        # the line ends at the base of the head, so that the point of the head is the end of the arrow
        unit(a, b) = (b .- a) ./ max(hypot((b .- a)...), 1e-9)
        line = Makie.@lift([Makie.Point2f((q == 1 ? a : b .- min(0.6 * _HEAD, hypot((b .- a)...)) .* unit(a, b))...) for (a, b) in zip($ends[j]...) for q in 1:2])
        head = Makie.@lift([Makie.Point2f((b .- 0.5 * _HEAD .* unit(a, b))...) for (a, b) in zip($ends[j]...)])
        rotation = Makie.@lift([isnan(a[1]) ? 0.0f0 : Float32(atan(b[2] - a[2], b[1] - a[1]) - π / 2) for (a, b) in zip($ends[j]...)])
        Makie.scatter!(ax, head; marker=:utriangle, rotation=rotation, markersize=_HEAD, color=c, space=:pixel, label=labels[j])
        Makie.linesegments!(ax, line; color=c, linewidth=1.2, space=:pixel)
    end
    return isempty(plots) ? nothing : first(plots)
end

function _arrows!(ax::Makie.Axis3, m, d::NTuple{3,Int}, mode, len, spacing, color)
    points, vectors, labels = MDBM.gradientarrows(m, d, mode)
    _arrowmargin!(ax, len, (:xautolimitmargin, :yautolimitmargin, :zautolimitmargin))
    scene = ax.scene
    # the axis maps the data to its box with a scale per parameter, the diagonal of the model matrix
    ends = Makie.lift(ax.finallimits, scene.transformation.model) do lim, model
        s = ntuple(k -> Float64(model[k, k]), 3)
        lo, w = Float64.(Tuple(lim.origin)), Float64.(Tuple(lim.widths))
        side = minimum(abs.(w .* s))
        shown = [all(lo .<= p .<= lo .+ w) for p in points]
        e = _arrowends([p .* s for p in points], fill(s, length(points)), shown, vectors, mode === :scaled, len * side, spacing * side)
        [(map(x -> Makie.Point3f((x ./ s)...), a), map(x -> Makie.Point3f((x ./ s)...), b)) for (a, b) in e]
    end
    plots = map(eachindex(vectors)) do j
        c = _arrowcolor(color, j)
        line = Makie.@lift([p for (a, b) in zip($ends[j]...) for p in (a, b)])
        head = Makie.@lift($ends[j][2])
        rotation = Makie.lift(ends, scene.camera.projectionview, scene.viewport) do e, pv, vp
            M = pv * scene.transformation.model[]
            screen(p) = (q = M * Makie.Vec4f(p..., 1); (q[1] / q[4] * vp.widths[1], q[2] / q[4] * vp.widths[2]))
            [isnan(a[1]) ? 0.0f0 : (v = screen(b) .- screen(a); Float32(atan(v[2], v[1]) - π / 2)) for (a, b) in zip(e[j]...)]
        end
        Makie.scatter!(ax, head; marker=:utriangle, rotation=rotation, markersize=_HEAD, color=c, label=labels[j])
        Makie.linesegments!(ax, line; color=c, linewidth=1.2)
    end
    return isempty(plots) ? nothing : first(plots)
end

_arrows!(ax, m, d, mode, args...) =
    throw(ArgumentError("gradient = :$mode: the arrows are drawn into an `Axis` (2 parameters) or an `Axis3` (3 parameters); choose `dims` accordingly"))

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
