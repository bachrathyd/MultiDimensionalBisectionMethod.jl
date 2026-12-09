# What happens when the user's function is not written with types in mind (results.md R29):
# return types that are not Float64, that change from call to call, or that the compiler cannot
# infer; values that are not numbers; exceptions.
# Run:  julia --project=. -t 1 paper/benchmarks/usertypes.jl      (and with -t 6)
import MultiDimensionalBisectionMethod as MDBM
using Printf, StaticArrays

const AX2 = ntuple(_ -> -2.0:0.5:2.0, 2)
const AX3 = ntuple(_ -> -2.0:0.5:2.0, 3)
const STEPS2, STEPS3 = 7, 4

# --- one equation in two parameters: the circle x² + y² = 1.3² (no grid node on it) -------------
ref2(x, y) = x^2 + y^2 - 1.69
mixed(x, y) = (r = x^2 + y^2; r > 3 ? 1 : r - 1.69)                    # Int far from the curve, Float64 near it
allint(x, y) = round(Int, 1e6 * (x^2 + y^2 - 1.69))                    # always an Int
radius = 1.3                                                           # non-constant global: the return type is not inferable
untyped(x, y) = x^2 + y^2 - radius^2
const PAR = Any[1.69, 2]                                               # parameters in an untyped container
anypar(x, y) = x^PAR[2] + y^PAR[2] - PAR[1]
f32(x, y) = Float32(x^2 + y^2 - 1.69)
big(x, y) = BigFloat(x)^2 + BigFloat(y)^2 - BigFloat("1.69")
rational(x, y) = rationalize(x)^2 + rationalize(y)^2 - 169 // 100
boolean(x, y) = x^2 + y^2 < 1.69                                       # true / false
cplx(x, y) = complex(x^2 + y^2 - 1.69, 0.0)
cplx2(x, y) = complex(x^2 + y^2 - 1.69, x)
nanpart(x, y) = x < -0.3 ? NaN : x^2 + y^2 - 1.69                      # not defined on a part of the range
infpart(x, y) = x < -0.3 ? Inf : x^2 + y^2 - 1.69
nothingpart(x, y) = x < -0.3 ? nothing : x^2 + y^2 - 1.69
missingpart(x, y) = x < -0.3 ? missing : x^2 + y^2 - 1.69
throws(x, y) = sqrt(x + 0.3) * 0 + x^2 + y^2 - 1.69                    # DomainError for x < -0.3
stringy(x, y) = string(x^2 + y^2 - 1.69)
onevec(x, y) = [x^2 + y^2 - 1.69]                                      # a vector with one element

# --- two equations in three parameters ------------------------------------------------------------
ref3(x, y, z) = (x^2 + y^2 + z^2 - 1.69, z - 0.3x - 0.1)
vec3(x, y, z) = [x^2 + y^2 + z^2 - 1.69, z - 0.3x - 0.1]               # allocates a Vector at every call
mixedtuple(x, y, z) = (x^2 + y^2 + z^2 - 1.69, z - 0.3x - 0.1 > 1 ? 2 : z - 0.3x - 0.1)
anyvec(x, y, z) = Any[x^2 + y^2 + z^2 - 1.69, z - 0.3x - 0.1]
varlen(x, y, z) = x > 0.9 ? (x^2 + y^2 + z^2 - 1.69,) : (x^2 + y^2 + z^2 - 1.69, z - 0.3x - 0.1)

function firstline(e)
    while e isa TaskFailedException || e isa CompositeException
        e = e isa TaskFailedException ? e.task.exception : first(e.exceptions)
    end
    s = sprint(showerror, e)
    return replace(first(split(s, '\n')), r"\s+" => " ")
end

function run(io, name, f, axes, steps, reference)
    local m
    t = Inf
    bytes = 0
    try
        MDBM.solve!(MDBM.MDBM_Problem(f, axes), 1; verbosity=0)        # compile
        for _ in 1:7
            GC.gc()
            stats = @timed (m = MDBM.solve!(MDBM.MDBM_Problem(f, axes), steps; verbosity=0))
            t = min(t, stats.time)
            bytes = stats.bytes
        end
    catch e
        s = @sprintf("%-34s ERROR: %s", name, first(firstline(e), 150))
        println(s); println(io, s)
        return
    end
    nev = length(m.fcache)
    same = reference === nothing ? "" : (Set(m.ncubes) == Set(reference.ncubes) ? "same n-cubes as the reference" : "n-cubes differ from the reference ($(length(m.ncubes)) / $(length(reference.ncubes)))")
    s = @sprintf("%-34s %7d evaluations  %8.2f ms  %6.2f us/evaluation  %8.1f bytes/evaluation  %s", name, nev, 1e3t, 1e6t / nev, bytes / nev, same)
    println(s); println(io, s)
    return m
end

open(joinpath(@__DIR__, "results", "usertypes_t$(Threads.nthreads()).txt"), "w") do io
    println(io, "# threads: ", Threads.nthreads())
    r2 = run(io, "Float64 (reference)", ref2, AX2, STEPS2, nothing)
    for (name, f) in (("Int or Float64 (Union)", mixed), ("always Int", allint), ("non-constant global (Any)", untyped), ("Any[] parameters (Any)", anypar),
        ("Float32", f32), ("BigFloat", big), ("Rational", rational), ("vector with one element", onevec), ("Bool", boolean), ("Complex, zero imaginary part", cplx),
        ("Complex, non-zero imaginary part", cplx2), ("NaN on a part of the range", nanpart), ("Inf on a part of the range", infpart),
        ("nothing on a part of the range", nothingpart), ("missing on a part of the range", missingpart), ("exception on a part of the range", throws), ("String", stringy))
        run(io, name, f, AX2, STEPS2, r2)
    end
    println(io)
    r3 = run(io, "tuple of Float64 (reference)", ref3, AX3, STEPS3, nothing)
    for (name, f) in (("Vector{Float64}", vec3), ("tuple (Float64, Int or Float64)", mixedtuple), ("Vector{Any}", anyvec), ("1 or 2 values", varlen))
        run(io, name, f, AX3, STEPS3, r3)
    end
end
