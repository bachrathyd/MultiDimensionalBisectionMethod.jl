"""
    Interop

The package for programs written in another language: plain arrays, strings and numbers only. The wrappers for Python
(`python/`) and MATLAB (`matlab/`) are built on it; in Julia use the package itself.

- Points and values are matrices with one column per point.
- The functions of the user are one function `evaluate(which, points) -> values`, with `which = 0` for the equations,
  `k` for the constraint function `k` and `-1` for the side data. It gets all new points of a step in one call.
- A language that can be called back from Julia gives this function to `problem`. One that cannot
  asks for the points and sends the values: `open`, `start`, `answer`.
"""
module Interop

import ..MultiDimensionalBisectionMethod as MDBM
using ..MultiDimensionalBisectionMethod: MDBMProblem, Batched, GridAxis, Reconstruction

"One parameter: its name, the ticks of the initial grid, and whether the last tick is the first one again."
struct Axis
    name::String
    ticks::Vector{Float64}
    periodic::Bool
end

"One keyword: a word (`text`) or numbers."
struct Option
    name::String
    text::String
    numbers::Vector{Float64}
end

# ---- the problem
# The type of the user's function is hidden: everything that calls it is compiled once, with the package.
struct Evaluate
    f::Any
    which::Int
end
function (e::Evaluate)(points::Vector{NTuple{N,Float64}}) where {N}
    P = Matrix{Float64}(undef, N, length(points))
    copyto!(P, reinterpret(Float64, points))
    Y = convert(Matrix{Float64}, e.f(e.which, P))::Matrix{Float64}
    size(Y, 2) == length(points) || throw(DimensionMismatch("$(functionname(e.which)) returned values for $(size(Y, 2)) points instead of $(length(points))"))
    size(Y, 1) == 1 && return vec(Y)
    return [Tuple(y) for y in eachcol(Y)]
end
functionname(which::Int) = which == 0 ? "the function" : which < 0 ? "the side-data function" : "constraint function $which"

oneormore(v::Vector{Float64}) = isempty(v) ? nothing : length(v) == 1 ? v[1] : Tuple(v)

"""
    problem(evaluate, axes, hasfunction, constraints, hassidedata, levelf, levelc) -> MDBMProblem

`constraints`: number of constraint functions. `levelf`, `levelc`: the contour levels (empty: zero).
"""
function problem(@nospecialize(evaluate), axes::Vector{Axis}, hasfunction::Bool, constraints::Int, hassidedata::Bool, levelf::Vector{Float64}, levelc::Vector{Float64})
    batched(k) = Batched(Evaluate(evaluate, k))
    return MDBMProblem(hasfunction ? batched(0) : nothing, [GridAxis(a.ticks, a.name; periodic=a.periodic) for a in axes];
        constraint=ntuple(batched, constraints), sidedata=hassidedata ? batched(-1) : nothing,
        contour_level_f=oneormore(levelf), contour_level_c=oneormore(levelc))
end

function keywords(options::Vector{Option})
    given = Dict{Symbol,Any}()
    for o in options
        k = Symbol(o.name)
        given[k] = if !isempty(o.text)
            k === :directions && !(o.text in ("auto", "all")) ? Symbol.(strip.(split(o.text, ','))) : Symbol(o.text)
        elseif k === :directions
            Int.(o.numbers)
        elseif k === :errormetric
            n = isqrt(length(o.numbers))
            n^2 == length(o.numbers) || throw(ArgumentError("errormetric: a square matrix is needed"))
            reshape(o.numbers, n, n)
        elseif k === :abstol && length(o.numbers) > 1
            o.numbers
        else
            length(o.numbers) == 1 || throw(ArgumentError("$k: one value is needed, not $(length(o.numbers))"))
            v = o.numbers[1]
            k === :jumpcheck ? Int(v) : v
        end
    end
    return given
end

"`solve!` with `steps` steps, or without a number of steps if it is negative."
solve(p::MDBMProblem, steps::Real, options::Vector{Option}) = MDBM.solvegiven!(p, steps < 0 ? nothing : Int(steps), keywords(options))

"`checkneighbour!`; returns the number of n-cubes that were added."
function checkneighbour(p::MDBMProblem, options::Vector{Option})
    given = keywords(options)
    haskey(given, :jumpcheck) || (given[:jumpcheck] = 0)
    haskey(given, :maxiteration) && (given[:maxiteration] = Int(given[:maxiteration]))
    return MDBM.checkneighbour!(p; given...)
end

"`axesextend!`: new ticks before and after those of the axis `name`."
axesextend(p::MDBMProblem, name::String, prepend::Vector{Float64}, append::Vector{Float64}, initialcubes::Bool) =
    MDBM.axesextend!(p, Symbol(name); prepend, append, initialcubes)

"New problem for other contour levels that shares the stored values."
recreate(p::MDBMProblem, levelf::Vector{Float64}, levelc::Vector{Float64}) =
    MDBM.recreate(p; contour_level_f=oneormore(levelf), contour_level_c=oneormore(levelc))

# ---- the results
columns(x::Tuple) = isempty(x[1]) ? zeros(length(x), 0) : permutedims(reduce(hcat, map(v -> Vector{Float64}(v), x)))
columns(x::AbstractVector{<:Real}) = Matrix{Float64}(reshape(x, 1, :))
columns(x::AbstractVector) = isempty(x) ? zeros(0, 0) : Float64[x[j][i] for i in eachindex(x[1]), j in eachindex(x)]

const RESULTS = ("points", "gradients", "errors", "levels", "cubes", "evaluatedpoints", "functionvalues", "constraintvalues", "sidepoints", "sidevalues", "jumpcubes")
"""
    result(p, what) -> Matrix{Float64}

`"points"` (one column per n-cube), `"gradients"` (the columns of the gradient matrix one below the other), `"errors"`, `"levels"`,
`"cubes"` (lower corner, then upper corner), `"evaluatedpoints"`, `"functionvalues"`, `"constraintvalues"`, `"sidepoints"`,
`"sidevalues"`, `"jumpcubes"` (0 or 1).
"""
function result(p::MDBMProblem, what::String)::Matrix{Float64}
    c = p.core
    what == "points" && return columns(MDBM.getinterpolatedsolution(p))
    what == "gradients" && return columns(MDBM.getinterpolatedgradient(p))
    what == "errors" && return columns(MDBM.getcubeerror(p))
    what == "levels" && return columns(MDBM.getcubelevel(p))
    what == "cubes" && return columns([(MDBM.physicalpoint(c, nc, map(_ -> -1.0, nc.corner))..., MDBM.physicalpoint(c, nc, map(_ -> 1.0, nc.corner))...) for nc in c.ncubes])
    what == "evaluatedpoints" && return columns(MDBM.getevaluatedpoints(p))
    what == "functionvalues" && return columns(MDBM.getevaluatedfunctionvalues(p))
    what == "constraintvalues" && return columns(MDBM.getevaluatedconstraintvalues(p))
    what == "sidepoints" && return columns(MDBM.getsidedata(p)[1])
    what == "sidevalues" && return columns(identity.(MDBM.getsidedata(p)[2]))
    what == "jumpcubes" && return columns(MDBM.jumpcubes(p))
    throw(ArgumentError("unknown result \"$what\"; there are: $(join(RESULTS, ", "))"))
end

dropcubes(p::MDBMProblem, drop::Vector{Float64}) = MDBM.dropcubes!(p, Vector{Bool}(drop .!= 0))

"Numbers of n-cubes, of evaluations of the function and of the constraints, and the text that Julia prints for the problem."
summary(p::MDBMProblem) = (ncubes=Float64(length(p.ncubes)), fevaluations=Float64(length(p.fcache)), cevaluations=Float64(length(p.ccache)), text=sprint(show, p))

"`reconstruct`, then `smooth` with `subdivisions` pieces per edge if that is positive."
function mesh(p::MDBMProblem, constraints::String, subdivisions::Real)
    R = MDBM.reconstruct(p; constraints=Symbol(constraints))
    return subdivisions > 0 ? MDBM.smooth(R, p; subdivisions=Int(subdivisions)) : R
end
"The mesh as matrices. Indices start from 1."
meshdata(R::Reconstruction) = (points=columns(R.points), simplices=meshindices(R.simplices), cube=Float64.(R.cube), twin=Float64.(R.twin))
meshindices(s::Vector{NTuple{D,Int}}) where {D} = Matrix{Float64}(reshape(reinterpret(Int, s), D, :))
"The branches of a curve one after the other as point indices, with a 0 after each."
branches(R::Reconstruction) = Float64[i for line in MDBM.polylines(R) for i in (line..., 0)]
boundary(R::Reconstruction) = columns(MDBM.boundaryfacets(R))
"Component `k` of the side data at the points of the mesh."
sidedata(p::MDBMProblem, R::Reconstruction, k::Real) = MDBM.interpolatesidedata(p, R; metric=v -> Float64(v[Int(k)]))

# ---- for a language that Julia cannot call back
# The method runs in a task of its own that stops at every call of `evaluate` until the values arrive.
mutable struct Session
    problem::Union{Nothing,MDBMProblem}
    meshes::Vector{Reconstruction}
    questions::Channel{Any}
    answers::Channel{Any}
    running::Bool
    "a call was stopped by an error: the n-cubes of that step are lost"
    broken::Bool
end
struct Aborted <: Exception end
const SESSIONS = Dict{Int,Session}()
const LASTID = Ref(0)

"What the caller has to do: evaluate function `which` at `points` and call `answer`; or nothing more (`done`)."
const Request = @NamedTuple{id::Float64, done::Bool, which::Float64, points::Matrix{Float64}}

session(id::Float64) = get(() -> throw(ArgumentError("this problem does not exist any more in the Julia process (was it restarted?)")), SESSIONS, Int(id))
problemof(id::Float64) = (p = session(id).problem; p === nothing ? throw(ArgumentError("the problem was not created")) : p)::MDBMProblem

function newsession(p=nothing)
    LASTID[] += 1
    SESSIONS[LASTID[]] = Session(p, Reconstruction[], Channel{Any}(0), Channel{Any}(0), false, false)
    return Float64(LASTID[])
end

function run(@nospecialize(work), id::Float64)
    s = session(id)
    s.running && throw(ArgumentError("the previous call of this problem has not ended"))
    s.broken && throw(ArgumentError(BROKEN))
    s.running = true
    @async try
        work(s)
        put!(s.questions, nothing)
    catch e
        put!(s.questions, e isa Aborted ? e : CapturedException(e, catch_backtrace()))
    end
    return nextquestion(id, s)
end
const BROKEN = "an earlier call of this problem was stopped by an error and its result is not complete: create the problem again"
function nextquestion(id::Float64, s::Session)::Request
    q = take!(s.questions)
    q isa Tuple && return (id=id, done=false, which=Float64(q[1]), points=q[2])
    s.running = false
    q === nothing && return (id=id, done=true, which=0.0, points=zeros(0, 0))
    # a wrong keyword is found before anything is changed, an error of an evaluation is not
    s.broken = !(q isa CapturedException && q.ex isa ArgumentError)
    q isa CapturedException ? throw(q.ex) : throw(q)
end
function ask(s::Session, which::Int, points::Matrix{Float64})
    put!(s.questions, (which, points))
    values = take!(s.answers)
    values isa Exception && throw(values)
    return values
end

"[`problem`](@ref) without a function that can be called; returns the first request."
function open(axes::Vector{Axis}, hasfunction::Bool, constraints::Float64, hassidedata::Bool, levelf::Vector{Float64}, levelc::Vector{Float64})
    id = newsession()
    try
        return run(s -> s.problem = problem((which, points) -> ask(s, which, points), axes, hasfunction, Int(constraints), hassidedata, levelf, levelc), id)
    catch
        delete!(SESSIONS, Int(id))
        rethrow()
    end
end
"[`solve`](@ref); returns the first request."
start(id::Float64, steps::Float64, options::Vector{Option}) = run(s -> solve(problemof(id), steps, options), id)
"The neighbour check alone; returns the first request."
startneighbours(id::Float64, options::Vector{Option}) = run(s -> checkneighbour(problemof(id), options), id)
"The values of the last request (one column per point); returns the next request."
function answer(id::Float64, values::Matrix{Float64})
    s = session(id)
    s.running || throw(ArgumentError("no values are expected"))
    put!(s.answers, values)
    return nextquestion(id, s)
end
"Stop the running call: the values cannot be computed."
function abort(id::Float64)
    s = get(SESSIONS, Int(id), nothing)
    while s !== nothing && s.running
        put!(s.answers, Aborted())
        take!(s.questions) isa Tuple || (s.running = false; s.broken = true)
    end
    return true
end
close(id::Float64) = (abort(id); delete!(SESSIONS, Int(id)); true)

sessionresult(id::Float64, what::String) = result(problemof(id), what)
sessionsummary(id::Float64) = summary(problemof(id))
sessiondrop(id::Float64, drop::Vector{Float64}) = (dropcubes(problemof(id), drop); true)
sessionextend(id::Float64, name::String, prepend::Vector{Float64}, append::Vector{Float64}, initialcubes::Bool) = (axesextend(problemof(id), name, prepend, append, initialcubes); true)
"[`recreate`](@ref): a new problem that asks through the same channels as the old one; returns its number."
function sessionrecreate(id::Float64, levelf::Vector{Float64}, levelc::Vector{Float64})
    s, new = session(id), newsession(recreate(problemof(id), levelf, levelc))
    session(new).questions, session(new).answers = s.questions, s.answers
    return new
end
function sessionmesh(id::Float64, constraints::String, subdivisions::Float64)
    R = mesh(problemof(id), constraints, subdivisions)
    push!(session(id).meshes, R)
    return (id=id, number=Float64(length(session(id).meshes)), meshdata(R)...)
end
sessionbranches(id::Float64, number::Float64) = branches(session(id).meshes[Int(number)])
sessionboundary(id::Float64, number::Float64) = boundary(session(id).meshes[Int(number)])
sessionsidedata(id::Float64, number::Float64, k::Float64) = sidedata(problemof(id), session(id).meshes[Int(number)], k)

end
