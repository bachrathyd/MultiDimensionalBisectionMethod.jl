# Run time and memory of the bookkeeping, against limits: the functions here cost a few nanoseconds.
#     julia --project -t 1 test/speed.jl
# runtests.jl starts it as a process of its own: Pkg.test switches on bounds checks and coverage, which
# change the times. The unit of time is a fixed piece of work of the same kind, measured in turn with the
# package, so that the limits hold on any computer. The memory hardly depends on the computer.
# The limits are about twice the largest time and 1.3 times the largest memory of v1.3.3 on Linux, Windows
# and macOS with Julia 1.10 to 1.14; v1.3.2 exceeds all of them except the time of `reconstruct`.
import MultiDimensionalBisectionMethod as MDBM

peak(x, y) = y - 0.3 * sin(3x) - 0.8 * exp(-40 * (x - 0.31)^2)
sphere(x, y, z) = sqrt(x^2 + y^2 + z^2) - 1
ring(x, y, z) = (sqrt(x^2 + y^2 + z^2) - 1, z - 0.3x)
const BOX2, BOX3 = ntuple(_ -> -2.0:0.5:2.0, 2), ntuple(_ -> -2.0:1.0:2.0, 3)
solved(f, box, args...; constraint=nothing, kw...) = MDBM.solve!(MDBM.MDBMProblem(f, box; constraint), args...; verbosity=0, kw...)

# The first call must come first. Its memory is that of the compiler: the same in every run, unlike its time.
first2() = MDBM.solve!(MDBM.MDBMProblem((x, y) -> x^2 + y^2 - 1, BOX2); abstol=1e-3, verbosity=0)
first3() = MDBM.solve!(MDBM.MDBMProblem((x, y, z) -> (x^2 + y^2 + z^2 - 1, x - y), BOX3); abstol=1e-2, verbosity=0)
const FIRST = (@timed first2()), (@timed first3())

function reference(n=30_000)
    table, list = Dict{NTuple{3,Int64},Float64}(), NTuple{4,Float64}[]
    for i in 1:n
        k = (i % 97, 7i % 89, i ÷ 64)
        table[k] = sqrt(1.0 + i)
        a, b = get(table, (k[1] - 1, k[2], k[3]), 0.0), get(table, (k[1], k[2] - 1, k[3]), 1.0)
        push!(list, (a, b, a * b, a / (1 + b^2)))
    end
    return sum(last, list) + length(table)
end

const SURFACE = solved(sphere, BOX3, 4)
# name, work, limit of the time [reference], limit of the memory [MB]
const CASES = (
    ("uniform, 3 parameters", () -> solved(sphere, BOX3, 4), 5.4, 8.2),
    ("tolerance, 2 parameters", () -> solved(peak, BOX2; abstol=1e-5), 2.3, 3.1),
    ("tolerance, 3 parameters", () -> solved(sphere, BOX3; abstol=1e-2), 8.0, 9.4),
    ("tolerance, 2 equations", () -> solved(ring, BOX3; abstol=1e-4), 6.2, 16.2),
    ("uniform, constraint", () -> solved(sphere, BOX3, 4; constraint=(x, y, z) -> x + y - 0.2), 3.8, 6.9),
    ("reconstruct", () -> MDBM.reconstruct(SURFACE), 20.5, 14.6),
)

function measure(cases; rounds=15, most=60)
    reference()
    foreach(c -> c[2](), cases)
    unit, times, bytes = Inf, fill(Inf, length(cases)), fill(Inf, length(cases))
    for r in 1:most
        unit = min(unit, @elapsed reference())
        for (i, c) in enumerate(cases)
            s = @timed c[2]()
            times[i], bytes[i] = min(times[i], s.time), min(bytes[i], s.bytes)
        end
        # the smallest time counts; a busy computer gets more rounds before the check fails
        r >= rounds && all(i -> times[i] <= cases[i][3] * unit, eachindex(times)) && break
    end
    return unit, times, bytes
end

column(x) = lpad(x isa Real ? string(round(x; digits=2)) : x, 9)
line(name, columns...; ok=true) = println(rpad(name, 26), column.(columns)..., ok ? "" : "  <-- above the limit")

function check()
    unit, times, bytes = measure(CASES)
    println("Julia ", VERSION, ", ", Sys.MACHINE, ", MDBM ", pkgversion(MDBM), ", unit of time ", round(1e3unit; digits=2), " ms")
    line("", "ms", "units", "limit", "MB", "limit")
    good = true
    for ((name, _, most, mostMB), t, b) in zip(CASES, times, bytes)
        ok = t <= most * unit && b <= 1e6mostMB
        line(name, 1e3t, t / unit, most, b / 1e6, mostMB; ok)
        good &= ok
    end
    for (n, s, mostMB) in zip(2:3, FIRST, (100, 50))
        ok = s.bytes <= 1e6mostMB
        line("first call, $n parameters", 1e3s.time, "", "", s.bytes / 1e6, mostMB; ok)
        good &= ok
    end
    return good
end
exit(check() ? 0 : 1)
