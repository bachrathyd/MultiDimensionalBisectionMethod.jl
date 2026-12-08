"Physical coordinates of the local point `ξ` of the cube `nc`."
@inline function physicalpoint(m::MDBM_Core{N}, nc::NCube{N}, ξ) where {N}
    ntuple(d -> axisvalue(m.axes[d], Float64(nc.corner[d]) + (1 + ξ[d]) / 2 * (UNIT >> nc.level[d])), Val(N))
end

"""
    getinterpolatedsolution(mdbm)        -> (x1, x2, …)  one vector per parameter
    getinterpolatedsolution(mdbm, i)     -> coordinates of the point of cube `i`
"""
getinterpolatedsolution(m::MDBM_Core, i::Integer) = physicalpoint(m, m.ncubes[i], m.data[i].p)
function getinterpolatedsolution(m::MDBM_Core{N}) where {N}
    pts = [physicalpoint(m, m.ncubes[i], m.data[i].p) for i in eachindex(m.ncubes)]
    return ntuple(d -> [p[d] for p in pts], Val(N))
end

"""
    getinterpolatedgradient(mdbm)

For every cube the `N × (Nf+Nc)` matrix of the fitted gradients in physical units
(columns of constraints that are not pinned in the cube are zero).
"""
function getinterpolatedgradient(m::MDBM_Core)
    return [maskcolumns(m.data[i].g, m.data[i].active) ./ halfsize(m, m.ncubes[i]) for i in eachindex(m.ncubes)]
end

_evalkeys(m::MDBM_Core{N,0}) where {N} = sort!(collect(keys(m.ccache)))
_evalkeys(m::MDBM_Core) = sort!(collect(keys(m.fcache)))

"Coordinates of the evaluated points, one vector per parameter (sorted by grid position)."
function getevaluatedpoints(m::MDBM_Core{N}) where {N}
    pts = [coordinates(m, k) for k in _evalkeys(m)]
    return ntuple(d -> [p[d] for p in pts], Val(N))
end
"Function values at the points of [`getevaluatedpoints`](@ref) (one `SVector` per point)."
getevaluatedfunctionvalues(m::MDBM_Core) = [m.fcache[k] for k in sort!(collect(keys(m.fcache)))]
"Constraint values at the evaluated constraint points, sorted by grid position."
getevaluatedconstraintvalues(m::MDBM_Core) = [m.ccache[k] for k in sort!(collect(keys(m.ccache)))]

"Error indicator of every cube (physical units)."
getcubeerror(m::MDBM_Core) = [d.err for d in m.data]
"Refinement level of every cube (largest over the axes)."
getcubelevel(m::MDBM_Core) = [Int(maximum(nc.level)) for nc in m.ncubes]

for fn in (:getinterpolatedsolution, :getinterpolatedgradient, :getevaluatedpoints, :getevaluatedfunctionvalues,
    :getevaluatedconstraintvalues, :getcubeerror, :getcubelevel)
    @eval $fn(m::MDBM_Problem, args...) = $fn(m.core, args...)
end

"""
    getsidedata(mdbm) -> (points, values)

The stored side data: `points` as one vector per parameter, `values[i]` at point `i`.
"""
function getsidedata(m::MDBM_Problem{N}) where {N}
    ks = sort!(collect(keys(m.sidecache)))
    pts = [coordinates(m.core, k) for k in ks]
    return ntuple(d -> [p[d] for p in pts], Val(N)), [m.sidecache[k] for k in ks]
end
