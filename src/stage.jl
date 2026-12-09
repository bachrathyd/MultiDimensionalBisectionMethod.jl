"""
Options of the in-cube interpolation.

- `interpolationorder`: `0` keeps every cube with a sign change of all equations and uses
  its midpoint; `1` fits a hyperplane to every equation and takes the fitted solution
  point closest to the cube centre.
- `normp`, `ncubetolerance`: an order-1 cube is kept if `norm(ξ*, normp) < 1 + ncubetolerance`
  (ξ* is the fitted point in the local coordinate of the cube).
- `requiresignchange`: order 1 additionally requires a sign change of every equation.
- `constraintpinning`: `:infeasible` pins the point to `c = 0` only if the fitted point of
  the equations violates the constraint; `:mixed` pins it in every cube where the
  constraint changes sign; `:auto` is `:mixed` for constraint-only problems, else `:infeasible`.
- `errorindicator`:
  - `:model` — largest difference, inside the cube, between the linear model of the parent
    cube and the linear model of this cube, as a distance and divided by 4 (the expected
    reduction of the error of a smooth function by one halving);
  - `:parent` — distance of the parent's interpolated point from the fit of this cube;
  - `:residual` — corner residual of the linear fit;
  - `:max` — the largest of the three.
  A cube without a parent (initial grid, neighbour check) counts as not converged, except
  with `:residual`.
- `inheritederror`: the indicator of a cube is at least this fraction of its parent's
  indicator (default 1/4, the reduction expected from one halving; `0` switches it off).
  It keeps a cube from being declared converged by one accidental agreement with its
  parent, e.g. where the curvature changes sign inside the parent.
- `predictive`: after a split, evaluate only the children that the linear model of the
  parent predicts to bracket the solution: those for which the fitted solution set of the
  parent passes within `1 + predictivetolerance` half-sizes of the child's centre. The
  other children are not evaluated and not marked as examined, so the neighbour check
  still finds them if the solution does pass through them. Fewer evaluations, at the
  risk of missing a part that the neighbour check cannot reach. Equations only
  (ignored for constraint-only problems).
"""
Base.@kwdef struct FitOptions
    interpolationorder::Int = 1
    normp::Float64 = 20.0
    ncubetolerance::Float64 = 0.5
    requiresignchange::Bool = false
    constraintpinning::Symbol = :auto
    errorindicator::Symbol = :model
    inheritederror::Float64 = 0.25
    predictive::Bool = false
    predictivetolerance::Float64 = 1.0
end

function missingkeys(cache::Dict{PointKey{N},V}, cubes::Vector{NCube{N}}) where {N,V}
    miss = Set{PointKey{N}}()
    for nc in cubes, b in 0:(1<<N)-1
        k = cornerkey(nc, b)
        haskey(cache, k) || push!(miss, k)
    end
    return sort!(collect(miss))
end

function evaluate_f!(m::MDBM_Problem{N,Nf,Nc,Nfc,NL,FT}, keys::Vector{PointKey{N}}) where {N,Nf,Nc,Nfc,NL,FT}
    isempty(keys) && return 0
    vals = Vector{SVector{Nf,FT}}(undef, length(keys))
    if m.fvec === nothing
        f = m.f
        core = m.core
        Threads.@threads for i in eachindex(keys)
            @inbounds vals[i] = tosv(Val(Nf), FT, f(coordinates(core, keys[i])...))
        end
    else
        raw = m.fvec([coordinates(m.core, k) for k in keys])
        length(raw) == length(keys) || error("the vectorized function returned $(length(raw)) values for $(length(keys)) points")
        for i in eachindex(keys)
            vals[i] = tosv(Val(Nf), FT, raw[i])
        end
    end
    sizehint!(m.fcache, length(m.fcache) + length(keys))
    for i in eachindex(keys)
        m.fcache[keys[i]] = vals[i]
    end
    return length(keys)
end

"Evaluate the constraint function `c` (components `rng` of the constraint vector) at `keys`."
function evaluate_c!(core::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}, c::C, rng::UnitRange{Int}, keys::Vector{PointKey{N}}) where {N,Nf,Nc,Nfc,NL,FT,C}
    isempty(keys) && return 0
    nanv = SVector{Nc,FT}(ntuple(_ -> FT(NaN), Val(Nc)))
    vals = Vector{SVector{Nc,FT}}(undef, length(keys))
    cache = core.ccache
    Threads.@threads for i in eachindex(keys)
        @inbounds vals[i] = setcomponents(get(cache, keys[i], nanv), rng, c(coordinates(core, keys[i])...))
    end
    sizehint!(cache, length(cache) + length(keys))
    for i in eachindex(keys)
        cache[keys[i]] = vals[i]
    end
    return length(keys)
end
@inline setcomponents(v::SVector, rng::UnitRange{Int}, y::Number) = setindex(v, y, first(rng))
@inline function setcomponents(v::SVector, rng::UnitRange{Int}, y)
    length(y) == length(rng) || error("a constraint function returned $(length(y)) values instead of $(length(rng))")
    for (j, yj) in zip(rng, y)
        v = setindex(v, yj, j)
    end
    return v
end

"Corner points of the cubes at which component `j` of the constraint vector is not known yet."
function missingckeys(cache::Dict{PointKey{N},V}, cubes::Vector{NCube{N}}, j::Int) where {N,V}
    miss = Set{PointKey{N}}()
    for nc in cubes, b in 0:(1<<N)-1
        k = cornerkey(nc, b)
        v = get(cache, k, nothing)
        (v === nothing || isnan(v[j])) && push!(miss, k)
    end
    return sort!(collect(miss))
end

function evaluate_side!(m::MDBM_Problem{N}, cubes::Vector{NCube{N}}) where {N}
    core = m.core
    need = Set{PointKey{N}}()
    for nc in cubes, b in 0:(1<<N)-1
        k = cornerkey(nc, b)
        haskey(m.sidecache, k) || !all(>=(0), cvalue(core, k)) || push!(need, k)
    end
    keys = sort!(collect(need))
    isempty(keys) && return 0
    vals = Vector{valtype(m.sidecache)}(undef, length(keys))
    s = m.sidedata
    Threads.@threads for i in eachindex(keys)
        @inbounds vals[i] = s(coordinates(core, keys[i])...)
    end
    for i in eachindex(keys)
        m.sidecache[keys[i]] = vals[i]
    end
    return length(keys)
end

@inline fvalue(m::MDBM_Core{N,0,Nc,Nfc,NL,FT}, key) where {N,Nc,Nfc,NL,FT} = SVector{0,FT}()
@inline fvalue(m::MDBM_Core, key) = m.fcache[key] - m.flevel
@inline cvalue(m::MDBM_Core{N,Nf,0,Nfc,NL,FT}, key) where {N,Nf,Nfc,NL,FT} = SVector{0,FT}()
@inline cvalue(m::MDBM_Core, key) = m.ccache[key] - m.clevel

"Every constraint component in `rng` is non-negative in at least one corner."
function feasible(m::MDBM_Core{N,Nf,Nc}, nc::NCube{N}, rng::UnitRange{Int}) where {N,Nf,Nc}
    anypos = zero(SVector{Nc,Bool})
    for b in 0:(1<<N)-1
        anypos = anypos .| (cvalue(m, cornerkey(nc, b)) .>= 0)
    end
    for j in rng
        anypos[j] || return false
    end
    return true
end

"Half edge lengths of the cube in physical units."
@inline function halfsize(m::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}, nc::NCube{N}) where {N,Nf,Nc,Nfc,NL,FT}
    SVector{N,FT}(ntuple(d -> _half(FT, axisvalue(m.axes[d], nc.corner[d]),
            axisvalue(m.axes[d], nc.corner[d] + (UNIT >> nc.level[d]))), Val(N)))
end
@inline _half(::Type{FT}, a::Real, b::Real) where {FT} = FT(b - a) / 2
@inline _half(::Type{FT}, a, b) where {FT} = one(FT)

# Minimum-norm solution ξ = -G (GᵀG)⁻¹ f̄ of the fitted linear equations selected by `mask`,
# computed with unit-length gradient columns so that the rank test is scale independent.
@inline function minnormpoint(G::SMatrix{N,M,FT}, fbar::SVector{M,FT}, mask::SVector{M,Bool}) where {N,M,FT}
    w = SVector{M,FT}(ntuple(Val(M)) do j
        mask[j] || return zero(FT)
        n = norm(G[:, j])
        n > 0 ? inv(n) : FT(Inf)
    end)
    Ghat = SMatrix{N,M,FT}(ntuple(i -> (j = (i - 1) ÷ N + 1; mask[j] ? G[i] * w[j] : zero(FT)), Val(N * M)))
    all(isfinite, w) || return false, zero(SVector{N,FT}), Ghat, SMatrix{M,M,FT}(I)
    A = Ghat' * Ghat + SMatrix{M,M,FT}(Diagonal(SVector{M,FT}(ntuple(j -> mask[j] ? zero(FT) : one(FT), Val(M)))))
    det(A) > 1e-12 || return false, zero(SVector{N,FT}), Ghat, A
    ξ = Ghat * (A \ (-(fbar .* w)))
    return true, ξ, Ghat, A
end

"Mean, sum of squares, fitted gradient and sign flags of the corner values of a cube."
@inline function cornerstats(m::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}, nc::NCube{N}) where {N,Nf,Nc,Nfc,NL,FT}
    nco = 1 << N
    fbar = zero(SVector{Nfc,FT})
    ss = zero(SVector{Nfc,FT})
    G = zero(SMatrix{N,Nfc,FT,NL})
    anypos = zero(SVector{Nfc,Bool})
    anyneg = zero(SVector{Nfc,Bool})
    for b in 0:nco-1
        key = cornerkey(nc, b)
        v = SVector{Nfc,FT}(vcat(fvalue(m, key), cvalue(m, key)))
        fbar += v
        ss += v .* v
        G += cornersign(Val(N), FT, b) * v'
        anypos = anypos .| (v .>= 0)
        anyneg = anyneg .| (v .<= 0)
    end
    return fbar / nco, ss, G / nco, anypos, anyneg
end

@inline equationmask(fbar::SVector{M,FT}, G::SMatrix{N,M,FT}, ::Val{Nf}) where {N,M,FT,Nf} =
    SVector{M,Bool}(ntuple(j -> j <= Nf && !(fbar[j] == 0 && iszero(G[:, j])), Val(M)))

@inline maskcolumns(G::SMatrix{N,M,FT,NL}, mask::SVector{M,Bool}) where {N,M,FT,NL} =
    SMatrix{N,M,FT,NL}(ntuple(i -> mask[(i-1)÷N+1] ? G[i] : zero(FT), Val(NL)))

"""
Fit the cube: returns `(accepted, CubeData)`.
All corner values must already be in the caches.
"""
function fitcube(m::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}, nc::NCube{N}, seed::CubeData{N,Nfc,FT,NL}, opt::FitOptions) where {N,Nf,Nc,Nfc,NL,FT}
    nco = 1 << N
    fbar, ss, G, anypos, anyneg = cornerstats(m, nc)
    blank = seed
    parent = seed.parent

    signok = true
    for j in 1:Nf
        signok &= anypos[j] & anyneg[j]
    end
    for j in Nf+1:Nfc
        anypos[j] || return false, blank
    end

    # equations that are identically zero in the linear model put no condition on ξ
    mask = equationmask(fbar, G, Val(Nf))
    nactive = count(mask)
    ok, ξ, Ghat, A = minnormpoint(G, fbar, mask)

    if Nc > 0 && nactive < N
        pinmixed = opt.constraintpinning === :mixed || (opt.constraintpinning === :auto && Nf == 0)
        added = false
        while nactive < N
            best = 0
            bestscore = FT(Inf)
            for j in Nf+1:Nfc
                (mask[j] || !anyneg[j]) && continue              # only constraints that change sign
                gj = G[:, j]
                pinmixed || !ok || fbar[j] + dot(gj, ξ) < 0 || continue
                gn = norm(gj)
                score = gn > 0 ? abs(fbar[j]) / gn : FT(Inf)
                if score < bestscore
                    best, bestscore = j, score
                end
            end
            best == 0 && break
            mask = setindex(mask, true, best)
            nactive += 1
            added = true
        end
        if added
            basemask = equationmask(fbar, G, Val(Nf))
            ok, ξ, Ghat, A = minnormpoint(G, fbar, mask)
            if Nf == 0 && !(ok && norm(ξ, opt.normp) < 1 + opt.ncubetolerance)
                # Constraint-only problem, several boundaries in one n-cube, and their common point is
                # not in it. The n-cube still contains a part of the region and must not be dropped:
                # pin one boundary only (the first whose point is acceptable), or none.
                found = false
                for j in 1:Nfc
                    (mask[j] && !basemask[j]) || continue
                    m1 = setindex(basemask, true, j)
                    ok1, ξ1, Ghat1, A1 = minnormpoint(G, fbar, m1)
                    if ok1 && norm(ξ1, opt.normp) < 1 + opt.ncubetolerance
                        mask, ok, ξ, Ghat, A = m1, ok1, ξ1, Ghat1, A1
                        found = true
                        break
                    end
                end
                if !found
                    mask = basemask
                    ok, ξ, Ghat, A = minnormpoint(G, fbar, mask)
                end
                nactive = count(mask)
            end
        end
    end

    if opt.interpolationorder == 0
        signok || return false, blank
        ok || return true, CubeData{N,Nfc,FT,NL}(zero(SVector{N,FT}), fbar, G, mask, parent, seed.pfbar, seed.pg, seed.perr, FT(NaN))
    else
        ok || return false, blank
        norm(ξ, opt.normp) < 1 + opt.ncubetolerance || return false, blank
        (!opt.requiresignchange || signok) || return false, blank
    end

    half = halfsize(m, nc)
    # corner residual of the linear fits, expressed as a distance
    r2 = zero(FT)
    for j in 1:Nfc
        mask[j] || continue
        g2 = sum(abs2, G[:, j])
        r2 += max(ss[j] / nco - fbar[j]^2 - g2, zero(FT)) / g2
    end
    e_res = sqrt(r2) * norm(half) / sqrt(FT(N))
    # A cube without a parent (initial grid, neighbour check) has no parent-based estimate;
    # the corner residual alone cannot see pure axis-aligned curvature, so such a cube
    # counts as not converged.
    e_par = FT(Inf)
    e_mod = FT(Inf)
    if all(isfinite, parent)
        e = Ghat * (A \ (Ghat' * (parent - ξ)))
        e_par = norm(e .* half)
        # largest difference of the two linear models over the cube: |Δf̄| + Σ_d |ΔG_d|
        d2 = zero(FT)
        for j in 1:Nfc
            mask[j] || continue
            Δ = abs(fbar[j] - seed.pfbar[j]) + sum(abs, G[:, j] - seed.pg[:, j])
            d2 += (Δ / norm(G[:, j] ./ half))^2
        end
        e_mod = sqrt(d2) / 4
    end
    ind = opt.errorindicator
    err = ind === :model ? e_mod : ind === :parent ? e_par : ind === :residual ? e_res : max(e_mod, e_par, e_res)
    if ind !== :residual && isfinite(seed.perr)
        err = max(err, FT(opt.inheritederror) * seed.perr)
    end
    # nothing is fitted in an n-cube without an equation and without a pinned constraint (the
    # interior of the feasible region of a constraint-only problem): there is nothing to refine
    nactive == 0 && (err = zero(FT))
    p = opt.interpolationorder == 0 ? zero(SVector{N,FT}) : ξ
    return true, CubeData{N,Nfc,FT,NL}(p, fbar, G, mask, parent, seed.pfbar, seed.pg, seed.perr, err)
end

"""
One stage of the method for the candidate cubes: evaluate the missing constraint values
as one batch, drop the infeasible cubes, evaluate the missing function values as one
batch, fit and select. Returns the accepted cubes and their data.
"""
function stage!(m::MDBM_Problem{N,Nf,Nc,Nfc,NL,FT}, cands::Vector{NCube{N}}, parents::Vector{CubeData{N,Nfc,FT,NL}},
    opt::FitOptions, kind::Symbol) where {N,Nf,Nc,Nfc,NL,FT}
    t0 = time_ns()
    core = m.core
    ncand = length(cands)
    union!(core.visited, cands)
    newc = 0
    newf = 0
    # constraint functions in the given order: each is evaluated only in the cubes that are
    # not entirely infeasible for the previous ones
    for g in eachindex(m.c)
        rng = m.cgroups[g]
        newc += evaluate_c!(core, m.c[g], rng, missingckeys(core.ccache, cands, first(rng)))
        cands, parents = dropinfeasible(core, cands, parents, rng)
    end
    if Nf > 0
        newf = evaluate_f!(m, missingkeys(core.fcache, cands))
    end
    outc, outd = fitstage(core, cands, parents, opt)
    m.sidedata === nothing || evaluate_side!(m, outc)
    push!(core.log, StepLog(kind, ncand, length(outc), newf, newc, (time_ns() - t0) / 1e9))
    return outc, outd
end

function dropinfeasible(core::MDBM_Core{N}, cands::Vector{NCube{N}}, parents, rng::UnitRange{Int}) where {N}
    keep = [feasible(core, nc, rng) for nc in cands]
    return cands[keep], parents[keep]
end

function fitstage(core::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}, cands::Vector{NCube{N}}, parents::Vector{CubeData{N,Nfc,FT,NL}},
    opt::FitOptions) where {N,Nf,Nc,Nfc,NL,FT}
    outc = NCube{N}[]
    outd = CubeData{N,Nfc,FT,NL}[]
    for i in eachindex(cands)
        ok, d = fitcube(core, cands[i], parents[i], opt)
        if ok
            push!(outc, cands[i])
            push!(outd, d)
        end
    end
    return outc, outd
end

"""
    interpolate!(mdbm; refit = false, kwargs...)

Evaluate and fit the cubes that have not been fitted yet (all cubes with `refit = true`)
and drop those that do not bracket the solution. Keywords: see [`FitOptions`](@ref).
"""
function interpolate!(m::MDBM_Problem; refit::Bool=false, kwargs...)
    interpolate!(m, FitOptions(; kwargs...); refit=refit)
end
function interpolate!(m::MDBM_Problem, opt::FitOptions; refit::Bool=false, kind::Symbol=:interpolate)
    cands, parents = takeunfitted!(m.core, refit)
    opt.predictive && ((cands, parents) = predictedchildren(m.core, cands, parents, opt))
    isempty(cands) && return m
    outc, outd = stage!(m, cands, parents, opt, kind)
    appendcubes!(m.core, outc, outd)
    return m
end

function takeunfitted!(core::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}, refit::Bool) where {N,Nf,Nc,Nfc,NL,FT}
    refit && fill!(core.fitted, false)
    idx = findall(!, core.fitted)
    cands = core.ncubes[idx]
    parents = core.data[idx]
    deleteat!(core.ncubes, idx)
    deleteat!(core.data, idx)
    deleteat!(core.fitted, idx)
    return cands, parents
end

function appendcubes!(core::MDBM_Core, outc, outd)
    append!(core.ncubes, outc)
    append!(core.data, outd)
    append!(core.fitted, fill(true, length(outc)))
    return core
end

"Children whose parent's linear model predicts a solution within `1 + predictivetolerance` of the child's centre."
function predictedchildren(core::MDBM_Core{N,Nf,Nc,Nfc,NL,FT}, cands::Vector{NCube{N}}, seeds::Vector{CubeData{N,Nfc,FT,NL}},
    opt::FitOptions) where {N,Nf,Nc,Nfc,NL,FT}
    Nf == 0 && return cands, seeds
    keep = trues(length(cands))
    for i in eachindex(cands)
        sd = seeds[i]
        all(isfinite, sd.pfbar) || continue                 # no parent: keep
        mask = equationmask(sd.pfbar, sd.pg, Val(Nf))
        ok, ξ, _, _ = minnormpoint(sd.pg, sd.pfbar, mask)
        keep[i] = !ok || norm(ξ, opt.normp) < 1 + opt.predictivetolerance
    end
    return cands[keep], seeds[keep]
end
