"Physical coordinates of the local point `ξ` of the cube `nc`."
@inline function physicalpoint(m::MDBMCore{N}, nc::NCube{N}, ξ) where {N}
    # linear between the two ends of the n-cube, also for a point outside it: the widths of the
    # n-cube itself are used, as in the fit, and not those of a neighbouring initial cell
    ntuple(d -> lerp(axisvalue(m.axes[d], nc.corner[d]), axisvalue(m.axes[d], nc.corner[d] + (UNIT >> nc.level[d])), (1 + ξ[d]) / 2), Val(N))
end

"""
    getinterpolatedsolution(mdbm)        -> (x1, x2, …)
    getinterpolatedsolution(mdbm, i)     -> (x1, x2, …) of n-cube `i`

The interpolated solution points, one per bracketing n-cube: a tuple with one vector per
parameter (or the coordinates of the point of n-cube `i`). The points are not ordered and not
connected; for lines and triangles use [`reconstruct`](@ref).

With the default order 1 a point is the closest point to the centre of its n-cube on the fitted
solution set (and inside the constraints); it may lie slightly outside its n-cube, so two
neighbouring n-cubes can return almost the same point.

# Examples
```julia
problem = MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (:x => -3:1.0:3, :y => -3:1.0:3))
solve!(problem, 4)
x, y = getinterpolatedsolution(problem)
maximum(abs, x .^ 2 .+ y .^ 2 .- 4)          # residual at the points
```

See also [`getinterpolatedgradient`](@ref), [`getcubeerror`](@ref), [`reconstruct`](@ref).
"""
getinterpolatedsolution(m::MDBMCore, i::Integer) = physicalpoint(m, m.ncubes[i], m.data[i].p)
# The results are defined only when every n-cube has been evaluated and fitted.
checksolved(m::MDBMCore) = all(m.fitted) ||
                           throw(ArgumentError("the problem has n-cubes that have not been evaluated yet: call `solve!` (or `interpolate!`) first"))
function getinterpolatedsolution(m::MDBMCore{N}) where {N}
    checksolved(m)
    pts = [physicalpoint(m, m.ncubes[i], m.data[i].p) for i in eachindex(m.ncubes)]
    return ntuple(d -> [p[d] for p in pts], Val(N))
end

"""
    getinterpolatedgradient(mdbm) -> Vector{SMatrix{N, Nf+Nc}}

The fitted gradients of every bracketing n-cube, in the units of the parameters: column `j` of
the `N × (Nf+Nc)` matrix of n-cube `i` is the gradient of equation (or constraint) `j`. The
columns of the constraints that are not active in the n-cube are zero.

The gradient of one equation is normal to the solution set; for a curve in the plane the
tangent is `(-g[2], g[1])`.

# Examples
```julia
problem = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (-3:1.0:3, -3:1.0:3)), 4)
G = getinterpolatedgradient(problem)
G[1]                                         # ≈ (2x, 2y) at the first point
```

To draw the gradients as arrows use the keyword `gradient` of [`mdbmplot`](@ref).

See also [`getinterpolatedsolution`](@ref).
"""
function getinterpolatedgradient(m::MDBMCore)
    return [maskcolumns(m.data[i].g, m.data[i].active) ./ halfsize(m, m.ncubes[i]) for i in eachindex(m.ncubes)]
end

_evalkeys(m::MDBMCore{N,0}) where {N} = sort!(collect(keys(m.ccache)))
_evalkeys(m::MDBMCore) = sort!(collect(keys(m.fcache)))

"""
    getevaluatedpoints(mdbm) -> (x1, x2, …)

The points at which the function was evaluated (the constraints, for a problem without an
equation): one vector per parameter, sorted by grid position. Use it to see where the
evaluations were spent, or to reuse the values with [`getevaluatedfunctionvalues`](@ref).

# Examples
```julia
problem = solve!(MDBMProblem((x, y) -> x^2 + y^2 - 4.0, (-3:1.0:3, -3:1.0:3)), 4)
xe, ye = getevaluatedpoints(problem)
fe = getevaluatedfunctionvalues(problem)     # fe[i] belongs to (xe[i], ye[i])
```
"""
function getevaluatedpoints(m::MDBMCore{N}) where {N}
    pts = [coordinates(m, k) for k in _evalkeys(m)]
    return ntuple(d -> [p[d] for p in pts], Val(N))
end
"""
    getevaluatedfunctionvalues(mdbm) -> Vector{SVector{Nf}}

The stored function values, in the order of the points returned by
[`getevaluatedpoints`](@ref); every entry holds the values of all equations at one point (minus
the contour level, if one was given).
"""
getevaluatedfunctionvalues(m::MDBMCore) = [m.fcache[k] for k in sort!(collect(keys(m.fcache)))]
"""
    getevaluatedconstraintvalues(mdbm) -> Vector{SVector{Nc}}

The stored constraint values, sorted by grid position. The constraints are evaluated at more
points than the function (also where the function is skipped), so the order is that of the
constraint points, not that of [`getevaluatedpoints`](@ref). With several constraint functions
an entry is `NaN` for a constraint that was not evaluated at that point because an earlier one
already excluded it.
"""
getevaluatedconstraintvalues(m::MDBMCore) = [m.ccache[k] for k in sort!(collect(keys(m.ccache)))]

"""
    getcubeerror(mdbm) -> Vector

The error indicator of every bracketing n-cube: the estimated distance of its point from the
solution, in the units of the parameters (relative to the tolerances, if `abstol` was given per
parameter, or in the metric `errormetric`). It is the quantity that the adaptive refinement compares with `abstol`. `Inf` marks
an n-cube without a parent to compare with (initial grid, or found by the last neighbour
check); `0` an n-cube in the interior of a region.

# Examples
```julia
problem = MDBMProblem((x, y) -> y - sin(3x), (-2:0.5:2, -2:0.5:2))
solve!(problem, 40; abstol = 1e-3, refinementratio = 0.5, selection = :count)
maximum(getcubeerror(problem))               # below the tolerance
```

See also [`getcubelevel`](@ref), [`solve!`](@ref).
"""
getcubeerror(m::MDBMCore) = [d.err for d in m.data]
"""
    getcubelevel(mdbm) -> Vector{Int}

The refinement level of every bracketing n-cube: the number of times its initial cell was
halved (the largest over the parameters). The edge of an n-cube of level `k` is `2^-k` times
the initial cell.

See also [`getcubeerror`](@ref).
"""
getcubelevel(m::MDBMCore) = [Int(maximum(nc.level)) for nc in m.ncubes]

for fn in (:getinterpolatedsolution, :getinterpolatedgradient, :getevaluatedpoints, :getevaluatedfunctionvalues,
    :getevaluatedconstraintvalues, :getcubeerror, :getcubelevel)
    @eval $fn(m::MDBMProblem, args...) = ifconcrete($fn, m.core, args...)
end

"""
    getsidedata(mdbm) -> (points, values)

The side data stored during the solution (keyword `sidedata` of [`MDBMProblem`](@ref)):
`points` is a tuple with one coordinate vector per parameter and `values[i]` is what the
side-data function returned at point `i`. The points are the corners of the bracketing
n-cubes at which every constraint is satisfied.

# Examples
```julia
problem = MDBMProblem(nothing, (:x => -2:0.5:2, :y => -2:0.5:2);
                      constraint = (x, y) -> 1 - x^2 - y^2,
                      sidedata = (x, y) -> (r = hypot(x, y), angle = atan(y, x)))
solve!(problem, 3)
(xs, ys), values = getsidedata(problem)
values[1].r
```

See also [`interpolatesidedata`](@ref) for the values at the points of a reconstruction.
"""
function getsidedata(m::MDBMProblem{N}) where {N}
    # problems of several levels (`solvelevels`) share the stored values: only the points feasible for this one
    ks = sort!([k for k in keys(m.sidecache) if all(>=(0), cvalue(m.core, k))])
    pts = [coordinates(m.core, k) for k in ks]
    return ntuple(d -> [p[d] for p in pts], Val(N)), [m.sidecache[k] for k in ks]
end

"""
    jumpcubes(mdbm; levels = 4, shallow = false) -> Vector{Bool}

Flags the n-cubes whose sign change comes from a jump or a pole of the function rather than
from a root: one flag per n-cube, in the order of [`getinterpolatedsolution`](@ref).

The corner values of one n-cube cannot tell a jump from a root (the values `-a` and `+a` on the
two sides fit a linear function either way), but their history can. At a root of a continuous
function the range of the values over the corners shrinks with the n-cube, by `2^-levels` over
`levels` halvings for a differentiable function; at a jump it stays the height of the jump, and
at a pole it grows. An n-cube is flagged if this range has not halved over `levels` levels, for
the n-cube and for its parent. (The range of the ancestor is taken without its most extreme
corner, which may lie right next to a pole.) It needs the corners of the ancestors, so n-cubes less than
`levels + 1` levels deep, and those found by the neighbour check, are never flagged.

With `shallow = true` the n-cubes over which the range has *grown* since one of their ancestors are
flagged too. This finds poles, not jumps, after one or two halvings already, e.g. where a loose tolerance was
reached before the test above applies. Where the initial grid does not resolve the function it can also flag a root.

A root of a function that is continuous but not Lipschitz (a cusp like `|x|^p`, `p < 1`) shrinks
the range only by `2^(-p·levels)`; with `levels = 4` no such root was flagged down to `p = 0.2`
in the tests, but a larger `levels` is safer for small `p`.

Remove the flagged n-cubes with [`dropcubes!`](@ref); stop refining them during the solution
with `solve!(…; jumpcheck = levels)`.

# Examples
```julia
import MultiDimensionalBisectionMethod as MDBM

p = MDBM.solve!(MDBM.MDBMProblem((x, y) -> tan(x) - y, (0:0.5:6, -3:0.5:3)), 7; verbosity = 0)
jump = MDBM.jumpcubes(p)                     # the n-cubes on the poles of tan
MDBM.dropcubes!(p, jump)                     # only y = tan(x) is left
```
"""
jumpcubes(m::MDBMProblem; kwargs...) = jumpcubes(m.core; kwargs...)
function jumpcubes(m::MDBMCore{N,Nf}; levels::Integer=4, shallow::Bool=false) where {N,Nf}
    levels >= 1 || throw(ArgumentError("levels must be positive"))
    out = zeros(Bool, length(m.ncubes))
    Nf == 0 && return out
    threaded(i -> (@inbounds out[i] = isjump(m, i, levels) || (shallow && growsrange(m, i))), length(out), PARALLELCUBES)
    return out
end

"""
    dropcubes!(mdbm, drop) -> mdbm

Remove the n-cubes `i` with `drop[i] == true` from the result (one flag per n-cube, in the order
of [`getinterpolatedsolution`](@ref)), e.g. those of [`jumpcubes`](@ref) or those whose residual
is too large. The stored function values are kept. Removed n-cubes are not found again by the
neighbour check, but a later refinement may grow into the same region from a neighbour: drop
after the last `solve!`.
"""
dropcubes!(m::MDBMProblem, drop::AbstractVector{Bool}) = (dropcubes!(m.core, drop); m)
function dropcubes!(m::MDBMCore, drop::AbstractVector{Bool})
    length(drop) == length(m.ncubes) ||
        throw(DimensionMismatch("drop has $(length(drop)) flags for $(length(m.ncubes)) n-cubes"))
    idx = findall(drop)
    deleteat!(m.ncubes, idx)
    deleteat!(m.data, idx)
    deleteat!(m.fitted, idx)
    return m
end

"""
    errorhistogram([io], problem; abstol = 0, width = 52, limits = nothing)

Print the distribution of the error indicators of the n-cubes ([`getcubeerror`](@ref)) as a
text histogram over `log10(error)`, in the style of BenchmarkTools. With `abstol > 0` its bin
is marked by `▲`. n-cubes without an estimate (no parent) are counted separately.
`limits = (lo, hi)` (values of the error) fixes the range, e.g. to compare two runs; it is extended
if the data need more. `solve!` prints the histogram with `verbosity >= 2`; in a terminal it is redrawn
in place after every step.
"""
errorhistogram(m::MDBMProblem; kwargs...) = errorhistogram(stdout, m; kwargs...)
errorhistogram(io::IO, m::MDBMProblem; kwargs...) = errorhistogram(io, m.core; kwargs...)
function errorhistogram(io::IO, m::MDBMCore; abstol::Real=0.0, width::Integer=52, limits=nothing)
    e = getcubeerror(m)
    good = [log10(x) for x in e if isfinite(x) && x > 0]
    nnone = length(e) - length(good)
    if isempty(good)
        println(io, "  error indicator: no estimate yet (", nnone, " n-cubes without a parent)")
        return
    end
    lo, hi = extrema(good)
    if abstol > 0
        lo, hi = min(lo, log10(abstol)), max(hi, log10(abstol))
    end
    if limits !== nothing
        (length(limits) == 2 && all(x -> isfinite(x) && x > 0, limits)) ||
            throw(ArgumentError("limits = $limits: two positive numbers are needed (the axis is logarithmic)"))
        lo, hi = min(lo, log10(limits[1])), max(hi, log10(limits[2]))
    end
    hi - lo < 1e-9 && (lo -= 0.5; hi += 0.5)
    w = Int(width)
    bin(x) = clamp(1 + floor(Int, (x - lo) / (hi - lo) * w), 1, w)
    counts = zeros(Int, w)
    for x in good
        counts[bin(x)] += 1
    end
    cmax = maximum(counts)
    bars = collect(" ▁▂▃▄▅▆▇█")
    levels = [c == 0 ? 0 : max(1, round(Int, 16c / cmax)) for c in counts]   # two rows of 8 levels
    top = String([bars[clamp(l - 8, 0, 8)+1] for l in levels])
    bot = String([bars[clamp(l, 0, 8)+1] for l in levels])
    println(io, "  ", top)
    println(io, "  ", bot)
    if abstol > 0
        k = bin(log10(abstol))
        println(io, "  ", " "^(k - 1), "▲ abstol")
    end
    l, r = string(round(10.0^lo; sigdigits=2)), string(round(10.0^hi; sigdigits=2))
    mid = " error indicator, log scale "
    pad = max(2, w - length(l) - length(r) - length(mid))
    println(io, "  ", l, " ", "─"^(pad ÷ 2 - 1), mid, "─"^(pad - pad ÷ 2 - 1), " ", r)
    a = count(x -> x < log10(max(abstol, floatmin())), good)
    print(io, "  ", length(good), " n-cubes with an estimate")
    abstol > 0 && print(io, ", ", a, " below abstol")
    nnone > 0 && print(io, "; ", nnone, " without one (no parent)")
    println(io)
    return
end

# The histogram that `solve!` redraws in place below the lines of the steps. `lines` is the
# height of the block on the screen. The range of the axis only grows during a run: with a range
# fitted to every step the histogram would not be seen to move.
mutable struct LiveHistogram
    const io::IO
    const on::Bool
    const abstol::Float64
    lines::Int
    lo::Float64
    hi::Float64
end
# The indicators of a finished run end between abstol/2 and about abstol/100 (a quarter per split that
# was not needed for the tolerance, e.g. by the grading), so the axis starts at abstol/100.
function LiveHistogram(io::IO, on::Bool, abstol::Real)
    tol = Float64(abstol)
    return LiveHistogram(io, on, tol, 0, tol > 0 ? tol / 100 : Inf, 0.0)
end

# only a terminal can move the cursor back; a block wider than the window would wrap
canredraw(io::IO) = io isa Base.TTY && displaysize(io)[2] >= 72 && displaysize(io)[1] >= 12

function erase!(h::LiveHistogram)
    h.lines > 0 && print(h.io, "\e[", h.lines, "A\r\e[J")
    h.lines = 0
    return
end

function draw!(h::LiveHistogram, m::MDBMCore)
    h.on || return
    for d in m.data
        (isfinite(d.err) && d.err > 0) || continue
        h.lo, h.hi = min(h.lo, d.err), max(h.hi, d.err)
    end
    block = sprint(io -> errorhistogram(io, m; abstol=h.abstol, limits=h.hi > 0 ? (h.lo, h.hi) : nothing))
    erase!(h)
    print(h.io, block)                      # one write: no flicker
    h.lines = count('\n', block)
    return
end
