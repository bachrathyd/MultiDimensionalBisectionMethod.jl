"""
Options of the in-cube interpolation.

- `interpolationorder` (default 1, with as many equations as parameters 0): `0` keeps every cube with a sign change of all equations and uses
  its midpoint; `1` fits a hyperplane to every equation and takes the fitted solution
  point closest to the cube centre; `2` selects the n-cubes as order 1 and then improves
  the point with a quadratic fit on the `4^N` points of the n-cube and its halo (one more
  grid point in every direction). The halo points that are not known are evaluated, which
  costs additional evaluations; an n-cube at the edge of the range keeps its order-1 point.
- `normp`, `ncubetolerance`: an order-1 cube is kept if `norm(ξ*, normp) < 1 + ncubetolerance`
  (ξ* is the fitted point in the local coordinate of the cube). The default tolerance is
  `max(1/2, N^(1/normp)·(√N + 1)/2 - 1)` for `N` parameters (0.5 up to three parameters,
  0.61, 0.75, 0.89 for four, five, six): the smallest value for which every n-cube that is
  cut by its own fitted solution set is kept.
- `requiresignchange`: order 1 additionally requires a sign change of every equation.
- `constraintpinning`: the point of an n-cube is always the closest point to its centre on
  the fitted solution set that satisfies the linear model of every constraint (any number
  of parameters, equations and constraints); an n-cube without such a point is dropped.
  `:closest` pins a constraint to `c = 0` only where that is necessary; `:mixed` first tries
  to pin every constraint boundary that passes through the n-cube (the representation of the
  boundary of a region) and falls back to `:closest`; `:auto` is `:mixed` for constraint-only
  problems and `:closest` otherwise.
- `errorindicator`:
  - `:model` — largest difference, inside the cube, between the linear model of the parent
    cube and the linear model of this cube, as a distance and divided by 4 (the expected
    reduction of the error of a smooth function by one halving);
  - `:parent` — distance of the parent's interpolated point from the fit of this cube;
  - `:residual` — corner residual of the linear fit;
  - `:max` — the largest of the three.
  A cube without a parent (initial grid, neighbour check) counts as not converged, except
  with `:residual`.
- `errormetric`: how the error indicator measures the displacement `Δx` of a point (`Δx` in
  the units of the parameters): `nothing` — Euclidean length (with `abstol` given per
  parameter: in units of these tolerances); a symmetric positive definite `N×N` matrix `W` —
  `√(Δxᵀ W Δx)`, and the closest points are computed in this metric; a function
  `(Δx, x) -> distance`, `x` being the point of the n-cube as a tuple of parameter values (as
  passed to `f`) — the displacements are computed in the parameter units and the function
  gives their size, e.g. a tolerance that depends on the position. Usually given to
  [`solve!`](@ref).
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
- `directional`: find for every n-cube the axes whose halving reduces its error, as needed by
  `directions = :auto`. Set by [`solve!`](@ref); give it to [`interpolate!`](@ref) and
  [`checkneighbour!`](@ref) if the steps are written out with `refine!(m; directions = :auto)`.
  The error indicator `:model` is then the sum of the errors along the axes (see
  "Halving only the axes that need it" in the documentation), with order 0 the size of the n-cube
  across the solution.
- `directionratio`: with `directional`, an axis is halved if this removes at least this fraction
  of the error that the best axis removes (default 0.5; 0 halves every axis, 1 only the best one).
"""
Base.@kwdef struct FitOptions
    interpolationorder::Int = 1                 # `solve!` and the stepwise functions: `defaultorder`
    normp::Float64 = 20.0
    ncubetolerance::Float64 = NaN
    errorscale::Vector{Float64} = Float64[]
    errormetric::Any = nothing
    errorfactor::Matrix{Float64} = zeros(0, 0)
    requiresignchange::Bool = false
    constraintpinning::Symbol = :auto
    errorindicator::Symbol = :model
    inheritederror::Float64 = 0.25
    predictive::Bool = false
    predictivetolerance::Float64 = 1.0
    directional::Bool = false
    directionratio::Float64 = 0.5
end

# A hyperplane that cuts the n-cube [-1,1]^N has its closest point to the centre within
# max-norm (√N + 1)/2, and this is attained; the p-norm is larger by at most N^(1/p). The default
# tolerance is therefore the smallest one that keeps every n-cube cut by its own fitted model, and
# at least 1/2.
@inline function acceptancetolerance(opt::FitOptions, ::Val{N}) where {N}
    isnan(opt.ncubetolerance) || return opt.ncubetolerance
    return max(0.5, (isfinite(opt.normp) ? N^(1 / opt.normp) : 1.0) * (sqrt(N) + 1) / 2 - 1 + 1e-9)
end

# Distance between the solution sets of two linear models whose equations differ by at most Δ_j
# over the n-cube. For one equation it is Δ/‖g‖. For several equations the displacement that
# changes equation j by ±Δ_j is Ĝ(ĜᵀĜ)⁻¹(±Δ̂), which is larger than the single distances when the
# gradients are close to parallel; the largest norm over the sign patterns is taken.
# `measure` gives the size of a displacement vector in the coordinates of `Gp` (default: its length).
@inline modeldistance(Gp::SMatrix{N,M,FT}, Δ::SVector{M,FT}, mask::SVector{M,Bool}, measure::F=norm) where {N,M,FT,F} =
    modeldistance(distancefactors(Gp, mask), Gp, Δ, measure)
@inline function distancefactors(Gp::SMatrix{N,M,FT}, mask::SVector{M,Bool}) where {N,M,FT}
    w = SVector{M,FT}(ntuple(Val(M)) do j
        mask[j] || return zero(FT)
        n = norm(Gp[:, j])
        n > 0 ? inv(n) : zero(FT)
    end)
    k = count(>(0), w)
    Ghat = SMatrix{N,M,FT}(ntuple(i -> Gp[i] * w[(i-1)÷N+1], Val(N * M)))
    (k <= 1 || k > N || k > 6) && return (w, 0, Ghat)
    A = Ghat' * Ghat + SMatrix{M,M,FT}(Diagonal(SVector{M,FT}(ntuple(j -> w[j] > 0 ? zero(FT) : one(FT), Val(M)))))
    det(A) > 1e-12 || return (w, 0, Ghat)
    return (w, k, Ghat / A)
end
@inline function modeldistance((w, k, B)::Tuple{SVector{M,FT},Int,SMatrix{N,M,FT}}, Gp::SMatrix{N,M,FT}, Δ::SVector{M,FT}, measure::F) where {N,M,FT,F}
    dist = Δ .* w
    k == 0 && return separatedistance(Gp, dist, w, measure)
    worst = zero(FT)
    for bits in 0:(1<<(k-1))-1
        s = dist
        r = -1                                       # position of equation j among the active ones, from 0
        for j in 1:M
            w[j] > 0 || continue
            r += 1
            r > 0 && ((bits >> (r - 1)) & 1) == 1 && (s = setindex(s, -dist[j], j))
        end
        worst = max(worst, FT(measure(B * s)))
    end
    return worst
end

# The distances of the single equations combined as independent displacements along their normals.
@inline function separatedistance(Gp::SMatrix{N,M,FT}, dist::SVector{M,FT}, w::SVector{M,FT}, measure::F) where {N,M,FT,F}
    measure === norm && return norm(dist)
    s = zero(FT)
    for j in 1:M
        w[j] > 0 || continue
        s += FT(measure(Gp[:, j] * (w[j] * dist[j])))^2
    end
    return sqrt(s)
end

"""
    fitoptions(; kwargs...) -> FitOptions

`FitOptions` from keywords, with a message that names the keyword or value that is not valid.
`also` lists further keywords that the calling function accepts (for the message only).
"""
function fitoptions(; also=(), kwargs...)
    valid = fieldnames(FitOptions)
    for k in keys(kwargs)
        k in valid || throw(ArgumentError("unknown keyword `$k`. Valid keywords: " * join((also..., valid...), ", ")))
    end
    opt = FitOptions(; kwargs...)
    opt.interpolationorder in (0, 1, 2) || throw(ArgumentError("interpolationorder = $(opt.interpolationorder): it must be 0, 1 or 2"))
    opt.errorindicator in (:model, :parent, :residual, :max) || throw(ArgumentError("errorindicator = :$(opt.errorindicator): it must be :model, :parent, :residual or :max"))
    opt.constraintpinning in (:auto, :closest, :mixed) || throw(ArgumentError("constraintpinning = :$(opt.constraintpinning): it must be :auto, :closest or :mixed"))
    (isnan(opt.ncubetolerance) || opt.ncubetolerance >= 0) || throw(ArgumentError("ncubetolerance must not be negative"))
    0 <= opt.directionratio <= 1 || throw(ArgumentError("directionratio must be between 0 and 1"))
    em = opt.errormetric
    if em isa AbstractMatrix
        isempty(opt.errorscale) || throw(ArgumentError("give either `abstol` per parameter or `errormetric`, not both"))
        W = Matrix{Float64}(em)
        (size(W, 1) == size(W, 2) && all(isfinite, W) && W ≈ W') || throw(ArgumentError("errormetric: the matrix must be square and symmetric"))
        C = cholesky(Symmetric((W + W') / 2); check=false)
        issuccess(C) || throw(ArgumentError("errormetric: the matrix must be positive definite"))
        opt = FitOptions(; (k => getfield(opt, k) for k in fieldnames(FitOptions) if k !== :errorfactor)..., errorfactor=Matrix(C.U))
    elseif em !== nothing
        em isa Function || throw(ArgumentError("errormetric must be `nothing`, a symmetric positive definite matrix or a function (Δx, x) -> distance"))
        isempty(opt.errorscale) || throw(ArgumentError("give either `abstol` per parameter or `errormetric`, not both"))
    end
    return opt
end

"""
Positions of the corners of the n-cubes in the table `t` (`2^N` per n-cube, in the order of `cornerkey`). A corner that is
not in the table is added with the value `v` if `add`, else it gets 0. The children of one n-cube follow each other
in the order of `splitinto!`: a corner that belongs also to a sibling before it is taken over from there.
"""
function cornerpositions!(pos::Vector{Int32}, t::GridTable{PointKey{N}}, cubes::Vector{NCube{N}}, parents::Vector{<:CubeData}, v, add::Bool, block) where {N}
    nco = 1 << N
    @inbounds for i in block
        nc = cubes[i]
        o = (i - 1) << N
        # the sibling next to it on the lower side of every halved axis (0: this is the lower one, or it is not there)
        origin = parents[i].origin
        sib = ntuple(Val(N)) do d
            hasaxis(origin, d) || return 0
            s = UNIT >> nc.level[d]
            nc.corner[d] & s == 0 && return 0
            k = i - (1 << count_ones(origin >> d))
            (k >= first(block) && cubes[k] == NCube{N}(Base.setindex(nc.corner, nc.corner[d] - s, d), nc.level)) ? k : 0
        end
        for b in 0:nco-1
            q = Int32(0)
            for d in 1:N
                (sib[d] != 0 && (b >> (d - 1)) & 1 == 0) || continue
                q = pos[((sib[d]-1)<<N)+(b|(1<<(d-1)))+1]
                break
            end
            if q == 0
                k = cornerkey(nc, b)
                q = add ? position!(t, k, v) % Int32 : findslot(t, k)[2] % Int32
            end
            pos[o+b+1] = q
        end
    end
    return pos
end

"The same for all n-cubes; the corners that are not in the table are added with the value `v`, after the entries that are there."
function cornerpositions(t::GridTable{PointKey{N}}, cubes::Vector{NCube{N}}, parents::Vector{<:CubeData}, v) where {N}
    pos = Vector{Int32}(undef, length(cubes) << N)
    length(blocks(length(cubes))) == 1 && return cornerpositions!(pos, t, cubes, parents, v, true, 1:length(cubes))
    overblocks(block -> cornerpositions!(pos, t, cubes, parents, v, false, block), length(cubes))      # search on several threads
    @inbounds for j in eachindex(pos)                                                                  # add on one
        pos[j] == 0 && (pos[j] = position!(t, cornerkey(cubes[((j-1)>>N)+1], (j - 1) & ((1 << N) - 1)), v))
    end
    return pos
end

"Run `evaluate()`; if it is stopped by an error, the entries of the table `t` after the first `n`, which have no value yet, are removed."
function filltable(evaluate::F, t::GridTable, n::Int) where {F}
    try
        evaluate()
    catch
        truncate!(t, n)
        rethrow()
    end
    return
end

nanvalue(::GridTable{K,SVector{M,FT}}) where {K,M,FT} = SVector{M,FT}(ntuple(_ -> FT(NaN), Val(M)))

"""
Positions of the corners of the n-cubes among the stored values of `f` (see `cornerpositions!`), after the evaluation
at the missing ones, and the number of evaluations.
"""
function evaluate_f!(m::MDBMProblem{N}, cubes::Vector{NCube{N}}, parents::Vector{<:CubeData}) where {N}
    n = length(m.fcache)
    pos = cornerpositions(m.fcache, cubes, parents, nanvalue(m.fcache))
    return pos, evaluatenew!(m, n)
end
"Evaluate `f` at the points of the table after the first `n`; returns their number."
function evaluatenew!(m::MDBMProblem, n::Int)
    new = n+1:length(m.fcache)
    isempty(new) || filltable(() -> evaluatenew!(m, new), m.fcache, n)
    return length(new)
end
function evaluatenew!(m::MDBMProblem{N,Nf,Nc,Nfc,NL,FT}, new::UnitRange{Int}) where {N,Nf,Nc,Nfc,NL,FT}
    keys, vals = m.fcache.keys, m.fcache.vals
    if m.fvec === nothing
        f = m.f
        core = m.core
        errs = Vector{Any}(nothing, length(new))
        n0 = first(new) - 1
        Threads.@threads for i in new
            y = @inbounds guarded(f, coordinates(core, keys[i]), errs, i - n0)
            @inbounds errs[i-n0] === nothing && (vals[i] = tosv(Val(Nf), FT, y))
        end
        recordfailures!(core, :f, view(keys, new), errs)
    else                                                  # one call with the points in the order of the grid
        order = sort(new; by=i -> @inbounds(keys[i]))
        raw = m.fvec([coordinates(m.core, keys[i]) for i in order])
        length(raw) == length(new) || error("the vectorized function returned $(length(raw)) values for $(length(new)) points")
        for (k, i) in enumerate(order)
            vals[i] = tosv(Val(Nf), FT, raw[k])
        end
    end
    return
end

# An error thrown by the user's function (e.g. `sin(Inf)`) is stored as NaN, like an undefined
# value, instead of stopping the solution; `solve!` warns about it.
@inline function guarded(f, x, errs, i)
    try
        return f(x...)
    catch e
        e isa InterruptException && rethrow()
        errs[i] = e
        return nothing
    end
end

function recordfailures!(core::MDBMCore, name::Symbol, keys, errs)
    for i in eachindex(errs)
        errs[i] === nothing && continue
        core.failures[] += 1
        isempty(core.firstfailure) && push!(core.firstfailure, (name, coordinates(core, keys[i]), errs[i]))
    end
    return
end

"""
Evaluate the constraint function `c` (components `rng` of the constraint vector) at the points of the table with the
positions `pos` where these components are not known yet; the points after the first `n` are new. Returns the number of evaluations.
"""
function evaluate_c!(core::MDBMCore, c::C, rng::UnitRange{Int}, pos::Vector{Int32}, n::Int) where {C}
    points, vals = core.ccache.keys, core.ccache.vals
    j = first(rng)
    need = unique!(sort!([p for p in pos if p <= n && isnan(vals[p][j])]))
    append!(need, n+1:length(vals))
    isempty(need) && return 0
    errs = Vector{Any}(nothing, length(need))
    filltable(core.ccache, n) do
        Threads.@threads for q in eachindex(need)
            i = need[q]
            y = guarded(c, coordinates(core, points[i]), errs, q)
            errs[q] === nothing && (vals[i] = setcomponents(vals[i], rng, y))
        end
    end
    recordfailures!(core, :c, view(points, need), errs)
    return length(need)
end
@inline setcomponents(v::SVector, rng::UnitRange{Int}, y::Number) = setindex(v, toreal(eltype(v), y), first(rng))
@inline function setcomponents(v::SVector, rng::UnitRange{Int}, y)
    (y isa Tuple || y isa AbstractArray) || throw(ArgumentError(outputmessage(y)))
    length(y) == length(rng) || throw(DimensionMismatch("a constraint function returned $(length(y)) values instead of $(length(rng))"))
    for (j, yj) in zip(rng, y)
        v = setindex(v, toreal(eltype(v), yj), j)
    end
    return v
end

function evaluate_side!(m::MDBMProblem{N}, cubes::Vector{NCube{N}}) where {N}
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

@inline fvalue(m::MDBMCore{N,0,Nc,Nfc,NL,FT}, key) where {N,Nc,Nfc,NL,FT} = SVector{0,FT}()
@inline fvalue(m::MDBMCore, key) = m.fcache[key] - m.flevel
@inline cvalue(m::MDBMCore{N,Nf,0,Nfc,NL,FT}, key) where {N,Nf,Nfc,NL,FT} = SVector{0,FT}()
@inline cvalue(m::MDBMCore, key) = m.ccache[key] - m.clevel

"Every constraint component in `rng` is non-negative in at least one corner of the `i`-th n-cube (`pos`: positions of the corners)."
function feasible(m::MDBMCore{N,Nf,Nc}, pos::Vector{Int32}, i::Int, rng::UnitRange{Int}) where {N,Nf,Nc}
    anypos = zero(SVector{Nc,Bool})
    for q in ((i-1)<<N)+1:(i<<N)
        @inbounds anypos = anypos .| (m.ccache.vals[pos[q]] - m.clevel .>= 0)
    end
    return all(j -> anypos[j], rng)
end

"""
Half edge lengths of the cube in physical units. Along an axis whose ticks are not numbers
(vectors, user types) the unit is the cell of the initial grid.
"""
@inline function halfsize(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, nc::NCube{N}) where {N,Nf,Nc,Nfc,NL,FT}
    SVector{N,FT}(ntuple(d -> _half(FT, axisvalue(m.axes[d], nc.corner[d]),
            axisvalue(m.axes[d], nc.corner[d] + (UNIT >> nc.level[d])), nc.level[d]), Val(N)))
end
@inline _half(::Type{FT}, a::Real, b::Real, level) where {FT} = FT(b - a) / 2
@inline _half(::Type{FT}, a, b, level) where {FT} = ldexp(one(FT), -level - 1)

# Minimum-norm solution ξ = -G (GᵀG)⁻¹ f̄ of the fitted linear equations selected by `mask`,
# computed with unit-length gradient columns so that the rank test is scale independent.
@inline function minnormpoint(G::SMatrix{N,M,FT}, fbar::SVector{M,FT}, mask::SVector{M,Bool}) where {N,M,FT}
    w = SVector{M,FT}(ntuple(Val(M)) do j
        mask[j] || return zero(FT)
        n = norm(G[:, j])
        n > 0 ? inv(n) : FT(Inf)
    end)
    Ghat = SMatrix{N,M,FT}(ntuple(i -> (j = (i - 1) ÷ N + 1; mask[j] ? G[i] * w[j] : zero(FT)), Val(N * M)))
    all(isfinite, w) || return false, zero(SVector{N,FT}), Ghat, SMatrix{M,M,FT}(I), zero(SVector{M,FT})
    A = Ghat' * Ghat + SMatrix{M,M,FT}(Diagonal(SVector{M,FT}(ntuple(j -> mask[j] ? zero(FT) : one(FT), Val(M)))))
    det(A) > 1e-12 || return false, zero(SVector{N,FT}), Ghat, A, zero(SVector{M,FT})
    y = A \ (-(fbar .* w))             # ξ = Σ_j y_j ĝ_j: y_j has the sign of the Lagrange multiplier of row j
    return true, Ghat * y, Ghat, A, y
end

"A threshold for round-off: `tol`, but not below what the number type can resolve (`Float32`)."
@inline roundoff(::Type{FT}, tol) where {FT} = max(FT(tol), 10 * eps(FT))

"Every constraint of the linear model holds at ξ (up to round-off)."
@inline function modelfeasible(G::SMatrix{N,M,FT}, fbar::SVector{M,FT}, ξ::SVector{N,FT}, ::Val{Nf}) where {N,M,FT,Nf}
    for j in Nf+1:M
        gj = G[:, j]
        fbar[j] + dot(gj, ξ) < -roundoff(FT, 1e-10) * (abs(fbar[j]) + norm(gj)) && return false
    end
    return true
end

"""
Closest point to the cube centre that satisfies the linear models of the equations selected by
`eqmask` (rows `1:Nf`) and of all constraints `c >= 0` (rows `Nf+1:M`): the least-distance
problem  min ‖ξ‖  s.t.  ḡ_iᵀξ + f̄_i = 0,  ḡ_jᵀξ + c̄_j ≥ 0,  solved by an active-set iteration.
The most violated constraint is pinned (made an equation); a pinned constraint whose
multiplier is negative is released. At most `N` rows can be pinned; if a constraint is
still violated then, the linear model has no feasible point and `ok = false`.
Returns `(ok, ξ, Ĝ, A, mask)` with `mask` = equations and pinned constraints.
"""
function closestfeasible(G::SMatrix{N,M,FT}, fbar::SVector{M,FT}, eqmask::SVector{M,Bool}, ::Val{Nf}) where {N,M,FT,Nf}
    mask = eqmask
    ok, ξ, Ghat, A, y = minnormpoint(G, fbar, mask)
    ok || return false, ξ, Ghat, A, mask
    for _ in 1:(2 * (M - Nf) + 2)
        worst = 0
        worstdist = zero(FT)
        for j in Nf+1:M
            mask[j] && continue
            gj = G[:, j]
            gn = norm(gj)
            v = fbar[j] + dot(gj, ξ)
            v < -roundoff(FT, 1e-10) * (abs(fbar[j]) + gn) || continue
            gn > 0 || return false, ξ, Ghat, A, mask        # a constraint that is negative everywhere in the model
            if v / gn < worstdist
                worst, worstdist = j, v / gn
            end
        end
        if worst != 0
            count(mask) < N || return false, ξ, Ghat, A, mask
            mask = setindex(mask, true, worst)
        else
            release = 0
            lowest = zero(FT)
            for j in Nf+1:M
                if mask[j] && y[j] < lowest
                    release, lowest = j, y[j]
                end
            end
            release == 0 && return true, ξ, Ghat, A, mask
            mask = setindex(mask, false, release)
        end
        ok, ξ, Ghat, A, y = minnormpoint(G, fbar, mask)
        ok || return false, ξ, Ghat, A, mask
    end
    return modelfeasible(G, fbar, ξ, Val(Nf)), ξ, Ghat, A, mask
end

"Values of the equations and constraints at the corners of an n-cube, minus the contour levels; the order is that of `cornerkey`."
@inline cornervalues(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, nc::NCube{N}) where {N,Nf,Nc,Nfc,NL,FT} =
    ntuple(b -> (k = cornerkey(nc, b - 1); SVector{Nfc,FT}(vcat(fvalue(m, k), cvalue(m, k)))), Val(1 << N))

"Positions of the corner values of the candidates of one stage in the tables (see `cornerpositions!`)."
struct CornerPositions
    f::Vector{Int32}
    c::Vector{Int32}
end
@inline cornervalue(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, pos::CornerPositions, j::Int) where {N,Nf,Nc,Nfc,NL,FT} =
    @inbounds SVector{Nfc,FT}(vcat(Nf == 0 ? SVector{Nf,FT}(ntuple(_ -> zero(FT), Val(Nf))) : m.fcache.vals[pos.f[j]] - m.flevel,
        Nc == 0 ? SVector{Nc,FT}(ntuple(_ -> zero(FT), Val(Nc))) : m.ccache.vals[pos.c[j]] - m.clevel))
@inline cornervalues(m::MDBMCore{N}, pos::CornerPositions, i::Int) where {N} = ntuple(b -> cornervalue(m, pos, ((i - 1) << N) + b), Val(1 << N))

"Mean, sum of squares, fitted gradient and sign flags of the corner values of a cube."
@inline function cornerstats(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, vals) where {N,Nf,Nc,Nfc,NL,FT}
    nco = 1 << N
    fbar = zero(SVector{Nfc,FT})
    ss = zero(SVector{Nfc,FT})
    G = zero(SMatrix{N,Nfc,FT,NL})
    anypos = zero(SVector{Nfc,Bool})
    anyneg = zero(SVector{Nfc,Bool})
    inf = SVector{Nfc,FT}(ntuple(_ -> FT(Inf), Val(Nfc)))
    lo1, lo2, hi1, hi2 = inf, inf, -inf, -inf             # smallest two and largest two values
    for b in 0:nco-1
        @inbounds v = vals[b+1]
        fbar += v
        ss += v .* v
        G += cornersign(Val(N), FT, b) * v'
        anypos = anypos .| (v .>= 0)
        anyneg = anyneg .| (v .<= 0)
        lo2 = ifelse.(v .< lo1, lo1, min.(lo2, v))
        lo1 = min.(lo1, v)
        hi2 = ifelse.(v .> hi1, hi1, max.(hi2, v))
        hi1 = max.(hi1, v)
    end
    rng = hi1 - lo1
    trng = N >= 2 ? min.(hi2 - lo1, hi1 - lo2) : rng
    return fbar / nco, ss, G / nco, anypos, anyneg, rng, trng
end

@inline equationmask(fbar::SVector{M,FT}, G::SMatrix{N,M,FT}, ::Val{Nf}) where {N,M,FT,Nf} =
    SVector{M,Bool}(ntuple(j -> j <= Nf && !(fbar[j] == 0 && iszero(G[:, j])), Val(M)))

@inline maskcolumns(G::SMatrix{N,M,FT,NL}, mask::SVector{M,Bool}) where {N,M,FT,NL} =
    SMatrix{N,M,FT,NL}(ntuple(i -> mask[(i-1)÷N+1] ? G[i] : zero(FT), Val(NL)))

"""
Fit the cube: returns `(accepted, CubeData)`.
All corner values must already be in the caches.
"""
fitcube(m::MDBMCore, nc::NCube, seed::CubeData, opt::FitOptions) = fitcube(m, nc, seed, opt, cornervalues(m, nc), (d, b) -> nothing)
function fitcube(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, nc::NCube{N}, seed::CubeData{N,Nfc,FT,NL}, opt::FitOptions, vals::Tuple, far::F) where {N,Nf,Nc,Nfc,NL,FT,F}
    fbar, ss, G, anypos, anyneg, rng, trng = cornerstats(m, vals)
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
    eqmask = equationmask(fbar, G, Val(Nf))
    # constraints whose sign changes in the n-cube: its boundary passes through
    mixed = SVector{Nfc,Bool}(ntuple(j -> j > Nf && anyneg[j], Val(Nfc)))

    tol = acceptancetolerance(opt, Val(N))
    # The point of the n-cube: the closest point to its centre on the fitted solution set that
    # satisfies every constraint. A constraint is pinned (becomes an equation) only where needed.
    ok, ξ, Ghat, A, mask = closestfeasible(G, fbar, eqmask, Val(Nf))
    pinmixed = opt.constraintpinning === :mixed || (opt.constraintpinning === :auto && Nf == 0)
    if pinmixed && any(mixed) && count(eqmask) < N
        # Boundary representation: pin the boundaries that pass through the n-cube (nearest first, as
        # many as there are free dimensions) if their common point is feasible and acceptable.
        m2 = eqmask
        n2 = count(eqmask)
        while n2 < N
            best = 0
            bestscore = FT(Inf)
            for j in Nf+1:Nfc
                (mixed[j] && !m2[j]) || continue
                gn = norm(G[:, j])
                score = gn > 0 ? abs(fbar[j]) / gn : FT(Inf)
                if score < bestscore
                    best, bestscore = j, score
                end
            end
            best == 0 && break
            m2 = setindex(m2, true, best)
            n2 += 1
        end
        ok2, ξ2, Ghat2, A2, _ = minnormpoint(G, fbar, m2)
        if ok2 && norm(ξ2, opt.normp) < 1 + tol && modelfeasible(G, fbar, ξ2, Val(Nf))
            ok, ξ, Ghat, A, mask = ok2, ξ2, Ghat2, A2, m2
        elseif n2 > count(eqmask) + 1
            # several boundaries whose common point is not acceptable: the nearest one alone
            for j in Nf+1:Nfc
                (m2[j] && !eqmask[j]) || continue
                m1 = setindex(eqmask, true, j)
                ok1, ξ1, Ghat1, A1, _ = minnormpoint(G, fbar, m1)
                if ok1 && norm(ξ1, opt.normp) < 1 + tol && modelfeasible(G, fbar, ξ1, Val(Nf))
                    ok, ξ, Ghat, A, mask = ok1, ξ1, Ghat1, A1, m1
                    break
                end
            end
        end
    end
    # the indicator covers everything whose zero set passes through the n-cube
    errmask = eqmask .| mixed .| mask
    nactive = count(errmask)

    if opt.interpolationorder == 0
        signok || return false, blank
        # midpoint of the n-cube, moved to the closest point that satisfies the constraints
        ok0, ξ0, _, _, mask0 = closestfeasible(G, fbar, zero(SVector{Nfc,Bool}), Val(Nf))
        ok0 || return false, blank
        norm(ξ0, opt.normp) < 1 + tol || return false, blank
        ok || return true, CubeData{N,Nfc,FT,NL}(ξ0, fbar, G, mask0, parent, seed.pfbar, seed.pg, seed.perr, FT(NaN), rng, trng, seed.dd, allaxes(Val(N)), seed.origin, sidemask(m, vals))
    else
        ok || return false, blank
        norm(ξ, opt.normp) < 1 + tol || return false, blank
        (!opt.requiresignchange || signok) || return false, blank
    end

    half = halfsize(m, nc)
    # with a tolerance per parameter the distances are measured in units of these tolerances
    isempty(opt.errorscale) || (half = half ./ SVector{N,FT}(ntuple(d -> FT(opt.errorscale[d]), Val(N))))
    metric = opt.errormetric
    dd = opt.directional ? seconddifferences(m, nc, seed, FT(opt.inheritederror), vals, far) : seed.dd
    # An n-cube of the initial grid has only a rough estimate, which limits that of its children from below
    parts = opt.directional && all(isfinite, seed.dd) | (seed.origin != 0) ? axisparts(m, vals, G, dd, opt) : nothing
    e_res, e_par, e_mod, best = if metric === nothing
        Gm = G ./ half
        (errorestimates(G, fbar, ss, errmask, ξ, Ghat, A, parent, seed, half, Gm, norm, norm)...,
            axischoice(Gm, parts, errmask, norm, opt))
    elseif metric isa AbstractMatrix
        # W = UᵀU: lengths ‖UΔx‖, closest points in the coordinates y = Ux (gradients U⁻ᵀ∇f)
        U = SMatrix{N,N,FT}(opt.errorfactor)
        Gm = transpose(U) \ (G ./ half)
        (errorestimates(G, fbar, ss, errmask, ξ, Ghat, A, parent, seed, half, Gm, norm, dx -> norm(U * dx))...,
            axischoice(Gm, parts, errmask, norm, opt))
    else
        usermetricestimates(m, nc, metric, G, fbar, ss, errmask, ξ, Ghat, A, parent, seed, half, parts, opt)
    end
    isfinite(best[1]) && (e_mod = best[1])
    ind = opt.errorindicator
    err = ind === :model ? e_mod : ind === :parent ? e_par : ind === :residual ? e_res : max(e_mod, e_par, e_res)
    # with an estimate per axis the second differences carry this lower limit (`seconddifferences`)
    if ind !== :residual && isfinite(seed.perr) && !(ind === :model && isfinite(best[1]))
        err = max(err, FT(opt.inheritederror) * seed.perr)
    end
    # nothing is fitted in an n-cube without an equation and without a pinned constraint (the
    # interior of the feasible region of a constraint-only problem): there is nothing to refine
    nactive == 0 && (err = zero(FT))
    p = opt.interpolationorder == 0 ? closestfeasible(G, fbar, zero(SVector{Nfc,Bool}), Val(Nf))[2] : ξ
    return true, CubeData{N,Nfc,FT,NL}(p, fbar, G, mask, parent, seed.pfbar, seed.pg, seed.perr, err, rng, trng, dd, best[2], seed.origin, sidemask(m, vals))
end

"""
Expected |second difference| `|f(-1) + f(1) - 2f(0)|` of the equations and constraints along each axis
of the n-cube. Along an axis that was just halved it is measured over the parent (this n-cube and
the one next to it) and divided by 4, the reduction of a smooth function; along the other axes
that of the parent is kept. `keep` is the part of the parent's value below which it never falls.
"""
@inline function seconddifferences(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, nc::NCube{N}, seed::CubeData{N,Nfc,FT,NL}, keep::FT, vals, farvalue::F) where {N,Nf,Nc,Nfc,NL,FT,F}
    (seed.origin == 0 || isnan(seed.pfbar[1])) && return griddifferences(m, nc, seed, vals)
    dd = MMatrix{N,Nfc,FT,NL}(seed.dd)
    for d in 1:N
        hasaxis(seed.origin, d) || continue
        s = UNIT >> nc.level[d]
        lower = (nc.corner[d] & s) == 0                 # the n-cube is the lower half of its parent
        q = SVector{Nfc,FT}(ntuple(_ -> FT(-1), Val(Nfc)))
        for b in 0:(1<<N)-1
            ((b >> (d - 1)) & 1) == 0 || continue
            far = farvalue(d, b)                          # from the sibling, if it is there
            if far === nothing
                k0 = cornerkey(nc, b)
                far = storedvalue(m, Base.setindex(k0, k0[d] + (lower ? 2s : -s), d))
                far === nothing && continue
            end
            @inbounds v0, v1 = vals[b+1], vals[(b|(1<<(d-1)))+1]
            a = abs.(lower ? far + v0 - 2 * v1 : far + v1 - 2 * v0)
            q = ifelse.(a .> q, a, q)                    # not evaluated or not finite (NaN): skipped
        end
        for j in 1:Nfc
            p = dd[d, j]
            q[j] >= 0 && isfinite(q[j]) || continue        # nothing to compare with: keep the parent's value
            dd[d, j] = isfinite(p) ? max(q[j] / 4, keep * p) : q[j] / 4
        end
    end
    return SMatrix{N,Nfc,FT,NL}(dd)
end
# The same for an n-cube without a fitted parent, over the n-cube and the next one on either side, as far as
# they were evaluated. An n-cube found by the neighbour check starts with the values of the n-cube next to it.
function griddifferences(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, nc::NCube{N}, seed::CubeData{N,Nfc,FT,NL}, vals) where {N,Nf,Nc,Nfc,NL,FT}
    dd = MMatrix{N,Nfc,FT,NL}(seed.dd)
    for d in 1:N
        s = UNIT >> nc.level[d]
        q = SVector{Nfc,FT}(ntuple(_ -> FT(-1), Val(Nfc)))
        for b in 0:(1<<N)-1
            k0 = cornerkey(nc, b)
            out = ((b >> (d - 1)) & 1) == 0 ? -s : s
            far = storedvalue(m, Base.setindex(k0, k0[d] + out, d))
            far === nothing && continue
            w = cellratio(m.axes[d], k0[d], out)
            @inbounds f0, f1 = vals[b+1], vals[xor(b, 1 << (d - 1))+1]
            a = w == 1 ? abs.(far + f1 - 2 * f0) : abs.(2 / (1 + FT(w)) * ((far - f0) / FT(w) + f1 - f0))
            q = ifelse.(a .> q, a, q)
        end
        for j in 1:Nfc
            q[j] >= 0 && isfinite(q[j]) && (dd[d, j] = isfinite(dd[d, j]) ? max(dd[d, j], q[j] / 4) : q[j] / 4)
        end
    end
    return SMatrix{N,Nfc,FT,NL}(dd)
end
# Width of the initial cell on the side `out` of the grid coordinate `I`, divided by that on the other side:
# 1 unless `I` is an initial tick at which the spacing changes. A linear function then has no second difference.
@inline function cellratio(ax::GridAxis{T}, I::Int64, out::Int64) where {T}
    (T <: Real && I & (UNIT - 1) == 0) || return 1.0
    c = I >> MAXLEVEL
    1 <= c < ncells(ax) || return 1.0
    @inbounds lower, upper = ax.ticks[c+1] - ax.ticks[c], ax.ticks[c+2] - ax.ticks[c+1]
    stepsequal(lower, upper) && return 1.0
    return Float64(out > 0 ? upper / lower : lower / upper)
end
@inline function storedvalue(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, key) where {N,Nf,Nc,Nfc,NL,FT}
    f = Nf > 0 ? get(m.fcache, key, nothing) : zero(SVector{Nf,FT})
    c = Nc > 0 ? get(m.ccache, key, nothing) : zero(SVector{Nc,FT})
    (f === nothing || c === nothing) && return nothing
    return vcat(f - m.flevel, c - m.clevel)
end

# Error of the linear fit that each axis contributes and what one halving of that axis removes, as
# changes of the function values (rows: axes, columns: equations and constraints). With
# f = f̄ + Σ g_d ξ_d + Σ ½ δ_d ξ_d² + Σ_{i<j} t_ij ξ_i ξ_j a halving along d leaves ¼ of δ_d and ½ of t_dj.
# With order 0 the point is the centre, and its error is also the size of the n-cube across the set.
@inline function axisparts(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, vals, G::SMatrix{N,Nfc,FT,NL}, dd::SMatrix{N,Nfc,FT,NL}, opt::FitOptions) where {N,Nf,Nc,Nfc,NL,FT}
    t = zeros(MMatrix{N,N,SVector{Nfc,FT}})
    for b in 0:(1<<N)-1
        @inbounds v = vals[b+1] / (1 << N)
        for i in 1:N, j in i+1:N
            t[i, j] += ((b >> (i - 1)) & 1) == ((b >> (j - 1)) & 1) ? v : -v
        end
    end
    mix = zeros(MMatrix{N,Nfc,FT})                      # Σ_j |t_dj|
    for i in 1:N, j in i+1:N, e in 1:Nfc
        a = abs(t[i, j][e])
        mix[i, e] += a
        mix[j, e] += a
    end
    M = SMatrix{N,Nfc,FT,NL}(mix)
    opt.interpolationorder == 0 && return (abs.(G) + (dd + M) / 2, abs.(G) / 2 + 3 * dd / 8 + M / 2)
    return ((dd + M) / 2, 3 * dd / 8 + M / 2)
end

# Error of the n-cube (a distance in the given metric) and the axes to halve. Without second
# differences (Inf) there is no estimate, and every axis is halved.
@inline axischoice(Gm, ::Nothing, mask, measure::F, opt) where {F} = (eltype(Gm)(NaN), UInt16((1 << size(Gm, 1)) - 1))
@inline function axischoice(Gm::SMatrix{N,M,FT}, parts::Tuple, mask::SVector{M,Bool}, measure::F, opt::FitOptions) where {N,M,FT,F}
    err, gain = parts
    all(ntuple(j -> !mask[j] || all(isfinite, err[:, j]), Val(M))) || return FT(NaN), allaxes(Val(N))
    fac = distancefactors(Gm, mask)
    total = modeldistance(fac, Gm, SVector{M,FT}(ntuple(j -> mask[j] ? sum(err[:, j]) : zero(FT), Val(M))), measure)
    g = SVector{N,FT}(ntuple(d -> modeldistance(fac, Gm, SVector{M,FT}(ntuple(j -> mask[j] ? gain[d, j] : zero(FT), Val(M))), measure), Val(N)))
    top = maximum(g)
    top > 0 || return total, allaxes(Val(N))
    axes = UInt16(0)
    for d in 1:N
        g[d] >= FT(opt.directionratio) * top && (axes |= UInt16(1) << (d - 1))
    end
    return total, axes
end

# A function barrier: the type of the user's metric is not known to the compiler, the result is.
@noinline function usermetricestimates(m::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, nc, metric, G, fbar, ss, errmask, ξ, Ghat, A, parent, seed,
    half, parts, opt)::Tuple{FT,FT,FT,Tuple{FT,UInt16}} where {N,Nf,Nc,Nfc,NL,FT}
    x = physicalpoint(m, nc, ξ)
    measure = dx -> FT(metric(dx, x))::FT
    Gm = G ./ half
    return (errorestimates(G, fbar, ss, errmask, ξ, Ghat, A, parent, seed, half, Gm, measure, measure)...,
        axischoice(Gm, parts, errmask, measure, opt))
end

# The three error indicators of an n-cube. `measure` is the size of a displacement given in the
# parameter units; `Gm` are the gradients in the coordinates in which the closest points are
# computed and `gmeasure` the size of a displacement in those coordinates.
@inline function errorestimates(G::SMatrix{N,Nfc,FT}, fbar, ss, errmask, ξ, Ghat, A, parent, seed, half::SVector{N,FT},
    Gm::SMatrix{N,Nfc,FT}, gmeasure::F1, measure::F2) where {N,Nfc,FT,F1,F2}
    nco = 1 << N
    # corner residual of the linear fits, expressed as a distance
    r2 = zero(FT)
    for j in 1:Nfc
        errmask[j] || continue
        g2 = sum(abs2, G[:, j])
        g2 > 0 || continue
        r2 += max(ss[j] / nco - fbar[j]^2 - g2, zero(FT)) / g2
    end
    e_res = sqrt(r2) * FT(measure(half)) / sqrt(FT(N))
    # A cube without a parent (initial grid, neighbour check) has no parent-based estimate;
    # the corner residual alone cannot see pure axis-aligned curvature, so such a cube
    # counts as not converged.
    e_par = FT(Inf)
    e_mod = FT(Inf)
    if all(isfinite, parent)
        e = Ghat * (A \ (Ghat' * (parent - ξ)))
        e_par = FT(measure(e .* half))
        # largest difference of the two linear models over the cube: |Δf̄| + Σ_d |ΔG_d|
        Δ = SVector{Nfc,FT}(ntuple(j -> errmask[j] ? abs(fbar[j] - seed.pfbar[j]) + sum(abs, G[:, j] - seed.pg[:, j]) : zero(FT), Val(Nfc)))
        e_mod = modeldistance(Gm, Δ, errmask, gmeasure) / 4
    end
    return e_res, e_par, e_mod
end

"""
One stage of the method for the candidate cubes: evaluate the missing constraint values
as one batch, drop the infeasible cubes, evaluate the missing function values as one
batch, fit and select. Returns the accepted cubes and their data.
"""
function stage!(m::MDBMProblem{N,Nf,Nc,Nfc,NL,FT}, cands::Vector{NCube{N}}, parents::Vector{CubeData{N,Nfc,FT,NL}},
    opt::FitOptions, kind::Symbol) where {N,Nf,Nc,Nfc,NL,FT}
    t0 = time_ns()
    core = m.core
    ncand = length(cands)
    union!(core.visited, cands)
    newc = 0
    newf = 0
    # constraint functions in the given order: each is evaluated only in the cubes that are
    # not entirely infeasible for the previous ones
    cpos = fpos = Int32[]
    for g in eachindex(m.c)
        n = length(core.ccache)
        g == 1 && (cpos = cornerpositions(core.ccache, cands, parents, nanvalue(core.ccache)))
        newc += evaluate_c!(core, m.c[g], m.cgroups[g], cpos, n)
        cands, parents, cpos = dropinfeasible(core, cands, parents, cpos, m.cgroups[g])
    end
    if Nf > 0
        fpos, newf = evaluate_f!(m, cands, parents)
    end
    outc, outd = fitstage(core, cands, parents, CornerPositions(fpos, cpos), opt)
    if opt.interpolationorder == 2 && !isempty(outc)
        halo = halokeys(core, outc)
        if Nf > 0
            n = length(core.fcache)
            foreach(k -> position!(core.fcache, k, nanvalue(core.fcache)), halo)
            newf += evaluatenew!(m, n)
        end
        n = length(core.ccache)
        pos = isempty(m.c) ? Int32[] : Int32[position!(core.ccache, k, nanvalue(core.ccache)) for k in halo]
        for g in eachindex(m.c)
            newc += evaluate_c!(core, m.c[g], m.cgroups[g], pos, g == 1 ? n : length(core.ccache))
        end
        quadraticpoints!(core, outc, outd, opt)
    end
    m.sidedata === nothing || evaluate_side!(m, outc)
    push!(core.log, StepLog(kind, ncand, length(outc), newf, newc, (time_ns() - t0) / 1e9))
    return outc, outd
end

function dropinfeasible(core::MDBMCore{N}, cands::Vector{NCube{N}}, parents, pos::Vector{Int32}, rng::UnitRange{Int}) where {N}
    keep = reduce(vcat, overblocks(b -> Bool[feasible(core, pos, i, rng) for i in b], length(cands)))
    all(keep) && return cands, parents, pos
    return cands[keep], parents[keep], vec(reshape(pos, 1 << N, :)[:, keep])
end

function fitstage(core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, cands::Vector{NCube{N}}, parents::Vector{CubeData{N,Nfc,FT,NL}},
    pos::CornerPositions, opt::FitOptions) where {N,Nf,Nc,Nfc,NL,FT}
    (opt.errormetric isa AbstractMatrix && size(opt.errorfactor) != (N, N)) &&
        throw(ArgumentError("errormetric: the matrix must be $N×$N, one row and column per parameter"))
    parts = overblocks(length(cands)) do block
        outc = NCube{N}[]
        outd = CubeData{N,Nfc,FT,NL}[]
        for i in block
            nc = cands[i]
            # value on the far side of the sibling along axis d, for the second differences
            far = (d, b) -> begin
                s = UNIT >> nc.level[d]
                lower = nc.corner[d] & s == 0
                off = 1 << count_ones(parents[i].origin >> d)
                k = lower ? i + off : i - off
                (1 <= k <= length(cands) && @inbounds(cands[k]) == NCube{N}(Base.setindex(nc.corner, nc.corner[d] + (lower ? s : -s), d), nc.level)) || return nothing
                return cornervalue(core, pos, ((k - 1) << N) + (lower ? b | (1 << (d - 1)) : b) + 1)
            end
            ok, d = fitcube(core, nc, parents[i], opt, cornervalues(core, pos, i), far)
            if ok
                push!(outc, cands[i])
                push!(outd, d)
            end
        end
        (outc, outd)
    end
    length(parts) == 1 && return parts[1]
    return reduce(vcat, first.(parts)), reduce(vcat, last.(parts))
end

"""
    interpolate!(mdbm; refit = false, kwargs...)

Evaluate and fit the cubes that have not been fitted yet (all cubes with `refit = true`)
and drop those that do not bracket the solution. Keywords: see [`FitOptions`](@ref).
Returns the problem. It is the first and the last half of every step of [`solve!`](@ref); see
[`refine!`](@ref) for the loop written out.

# Examples
```julia
interpolate!(problem)                                         # after refine!, or on a new problem
interpolate!(problem; refit = true, interpolationorder = 0)   # the same n-cubes with another rule
```
"""
function interpolate!(m::MDBMProblem; refit::Bool=false, kwargs...)
    interpolate!(m, fitoptions(; also=(:refit,), interpolationorder=defaultorder(m), kwargs...); refit=refit)
end
function interpolate!(m::MDBMProblem, opt::FitOptions; refit::Bool=false, kind::Symbol=:interpolate)
    cands, parents = takeunfitted!(m.core, refit)
    opt.predictive && ((cands, parents) = predictedchildren(m.core, cands, parents, opt))
    isempty(cands) && return m
    outc, outd = stage!(m, cands, parents, opt, kind)
    appendcubes!(m.core, outc, outd)
    return m
end

function takeunfitted!(core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, refit::Bool) where {N,Nf,Nc,Nfc,NL,FT}
    refit && fill!(core.fitted, false)
    n0 = something(findfirst(!, core.fitted), length(core.fitted) + 1)
    if !any(@view core.fitted[n0:end])                       # the children of the last refinement are at the end
        cands, parents = core.ncubes[n0:end], core.data[n0:end]
        resize!(core.ncubes, n0 - 1)
        resize!(core.data, n0 - 1)
        resize!(core.fitted, n0 - 1)
        return cands, parents
    end
    idx = findall(!, core.fitted)
    cands = core.ncubes[idx]
    parents = core.data[idx]
    deleteat!(core.ncubes, idx)
    deleteat!(core.data, idx)
    deleteat!(core.fitted, idx)
    return cands, parents
end

function appendcubes!(core::MDBMCore, outc, outd)
    append!(core.ncubes, outc)
    append!(core.data, outd)
    append!(core.fitted, fill(true, length(outc)))
    return core
end

"Children whose parent's linear model predicts a solution within `1 + predictivetolerance` of the child's centre."
function predictedchildren(core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, cands::Vector{NCube{N}}, seeds::Vector{CubeData{N,Nfc,FT,NL}},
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

# ---- order 2: quadratic fit on the n-cube and its halo --------------------------------------

"Grid key of the stencil point `j ∈ {-1,0,1,2}^N` of an n-cube (ξ = 2j - 1 ∈ {-3,-1,1,3}); `nothing` outside a non-periodic range."
@inline function stencilkey(core::MDBMCore{N}, nc::NCube{N}, j::NTuple{N,Int}) where {N}
    key = nc.corner
    for d in 1:N
        k = nc.corner[d] + j[d] * (UNIT >> nc.level[d])
        span = Int64(ncells(core.axes[d])) << MAXLEVEL
        if core.axes[d].periodic
            k = mod(k, span)
        elseif k < 0 || k > span
            return nothing
        end
        key = Base.setindex(key, k, d)
    end
    return key
end

"All stencil points of the n-cubes whose whole stencil lies in the range (sorted, unique)."
function halokeys(core::MDBMCore{N}, cubes::Vector{NCube{N}}) where {N}
    keys = Set{PointKey{N}}()
    idx = CartesianIndices(ntuple(_ -> -1:2, Val(N)))
    for nc in cubes
        all(I -> stencilkey(core, nc, Tuple(I)) !== nothing, idx) || continue
        for I in idx
            push!(keys, stencilkey(core, nc, Tuple(I))::PointKey{N})
        end
    end
    return sort!(collect(keys))
end

"""
Quadratic model of every component on the stencil {-3,-1,1,3}^N of an n-cube. The functions
1, ξ_j, ξ_j² - 5 and ξ_j ξ_l (j ≠ l) are mutually orthogonal on the stencil, so the least-squares
coefficients are plain averages:
    a = ⟨φ⟩,  b_j = ⟨ξ_j φ⟩ / 5,  d_j = ⟨(ξ_j² - 5) φ⟩ / 16,  q_jl = ⟨ξ_j ξ_l φ⟩ / 25,
    φ(ξ) ≈ a + Σ b_j ξ_j + Σ d_j (ξ_j² - 5) + Σ_{j<l} q_jl ξ_j ξ_l .
Returns `(ok, a, b, d, q)`; `ok = false` if a stencil point is outside the range or not evaluated.
"""
function quadraticmodel(core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, nc::NCube{N}) where {N,Nf,Nc,Nfc,NL,FT}
    a = zero(SVector{Nfc,FT})
    b = zero(SMatrix{N,Nfc,FT,NL})
    d = zero(SMatrix{N,Nfc,FT,NL})
    q = zero(SMatrix{N,N,FT}) * zero(FT)                      # placeholder for the type of ξ ξᵀ
    Q = zero(vec(q) * a')                                     # (N²) × Nfc
    n = 0
    for I in CartesianIndices(ntuple(_ -> -1:2, Val(N)))
        key = stencilkey(core, nc, Tuple(I))
        key === nothing && return false, a, b, d, Q
        (Nf == 0 || haskey(core.fcache, key)) || return false, a, b, d, Q
        if Nc > 0
            cv = get(core.ccache, key, nothing)
            (cv === nothing || any(isnan, cv)) && return false, a, b, d, Q
        end
        v = SVector{Nfc,FT}(vcat(fvalue(core, key), cvalue(core, key)))
        ξ = SVector{N,FT}(ntuple(k -> FT(2 * I[k] - 1), Val(N)))
        a += v
        b += ξ * v'
        d += (ξ .* ξ .- 5) * v'
        Q += vec(ξ * ξ') * v'
        n += 1
    end
    return true, a / n, b / (5n), d / (16n), Q / (25n)
end

# The quadratic fit assumes an equidistant stencil. The halo point beyond an initial tick lies in
# the neighbouring initial cell; if that cell has another width the stencil is not equidistant.
function stenciluniform(core::MDBMCore{N}, nc::NCube{N}) where {N}
    for d in 1:N
        ax = core.axes[d]
        lo = nc.corner[d]
        hi = lo + (UNIT >> nc.level[d])
        cell = clamp(lo >> MAXLEVEL, 0, ncells(ax) - 1)
        if lo == cell << MAXLEVEL
            prev = cell > 0 ? cell - 1 : ax.periodic ? ncells(ax) - 1 : cell
            samestep(ax, cell, prev) || return false
        end
        if hi == (cell + 1) << MAXLEVEL
            next = cell < ncells(ax) - 1 ? cell + 1 : ax.periodic ? 0 : cell
            samestep(ax, cell, next) || return false
        end
    end
    return true
end
@inline samestep(ax::GridAxis, c1, c2) = c1 == c2 ||
                                         @inbounds stepsequal(ax.ticks[c1+2] - ax.ticks[c1+1], ax.ticks[c2+2] - ax.ticks[c2+1])
@inline stepsequal(a::Real, b::Real) = abs(a - b) <= 1e-6 * max(abs(a), abs(b))
@inline stepsequal(a, b) = a == b

"Value and gradient (columns) of the quadratic model at ξ."
@inline function quadraticeval(a::SVector{M,FT}, b::SMatrix{N,M,FT}, d::SMatrix{N,M,FT}, Q, ξ::SVector{N,FT}) where {N,M,FT}
    r = a + b' * ξ + d' * (ξ .* ξ .- 5)
    J = b + 2 * (d .* ξ)
    for i in 1:M
        Qi = SMatrix{N,N,FT}(Q[:, i])
        Qo = Qi - Diagonal(diag(Qi))                          # mixed terms only
        r = setindex(r, r[i] + dot(ξ, Qo * ξ) / 2, i)
        g = Qo * ξ
        J = J + SMatrix{N,M,FT}(ntuple(k -> (k - 1) ÷ N + 1 == i ? g[(k-1)%N+1] : zero(FT), Val(N * M)))
    end
    return r, J
end

"""
Replace the order-1 point of every accepted n-cube by a point on the solution set of its
quadratic model: minimum-norm Newton steps from the order-1 point, with the same equations and
pinned constraints. The order-1 point is kept if the stencil is incomplete or not equidistant
(across an initial tick at which the tick spacing changes), the iteration does
not converge within half a half-size of the order-1 point, or the new point violates a constraint.
"""
function quadraticpoints!(core::MDBMCore{N,Nf,Nc,Nfc,NL,FT}, cubes::Vector{NCube{N}}, data::Vector{CubeData{N,Nfc,FT,NL}},
    opt::FitOptions) where {N,Nf,Nc,Nfc,NL,FT}
    for i in eachindex(cubes)
        dt = data[i]
        any(dt.active) || continue
        stenciluniform(core, cubes[i]) || continue
        ok, a, b, d, Q = quadraticmodel(core, cubes[i])
        ok || continue
        ξ = dt.p
        converged = false
        for _ in 1:10
            r, J = quadraticeval(a, b, d, Q, ξ)
            okk, step, _, _, _ = minnormpoint(J, r, dt.active)
            okk || break
            ξ += step
            maximum(abs, ξ - dt.p) < 0.5 || break            # the correction of an accepted point must be small
            if maximum(abs, step) < roundoff(FT, 1e-13)
                converged = true
                break
            end
        end
        (converged && modelfeasible(dt.g, dt.fbar, ξ, Val(Nf))) || continue
        data[i] = CubeData{N,Nfc,FT,NL}(ξ, dt.fbar, dt.g, dt.active, dt.parent, dt.pfbar, dt.pg, dt.perr, dt.err, dt.rng, dt.trng, dt.dd, dt.axes, dt.origin, dt.sides)
    end
    return data
end
