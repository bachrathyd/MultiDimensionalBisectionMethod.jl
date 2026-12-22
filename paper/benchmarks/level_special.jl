# Cases outside of one smooth function on commensurate axes: LEVEL (segments written by level_special.m) against MDBM.
#   julia --project=. -t 1 paper/benchmarks/level_special.jl <output folder of level_special.m> > paper/benchmarks/results/level_special.csv
# error: largest distance of the segments from the exact set; missing: largest distance of the exact set from the segments;
# false: number of segments that are further than 0.02 from the exact set (they are left out of the error).
import MultiDimensionalBisectionMethod as MDBM
using Printf, DelimitedFiles
const cx, cy = 0.0123, 0.0071
circ(x, y) = hypot(x - cx, y - cy) - 1
noise(x, y) = 2 * mod(abs(sin(x * 12.9898 + y * 78.233) * 43758.5453), 1) - 1
iterate2(z, c) = (for _ in 1:1000; z = z * z + c; abs(z) > 4 && break; end; abs(z) - 2)
polyline(x, y) = [((x[i], y[i]), (x[i+1], y[i+1])) for i in 1:length(x)-1]
round_(r, a, b, x0=cx, y0=cy; n=4000) = (s = range(a, b; length=n); polyline(x0 .+ r .* cos.(s), y0 .+ r .* sin.(s)))
const whole = round_(1, 0, 2π)
arc = (h = acos((0.5 - cx - cy) / sqrt(2)); round_(1, π / 4 + h, π / 4 + 2π - h))        # the part x + y <= 0.5
hyperbola = (x = [range(-2, 0.1234 - 0.5; length=3000); NaN; range(0.1234 + 0.5, 2; length=3000)]; filter(s -> !isnan(s[1][1] + s[2][1]), polyline(x, 1 ./ (x .- 0.1234))))
diagonal(s) = (t = [x for x in range(-2, 2; length=3000) if abs(cy + s * (x - cx)) <= 2]; polyline(t, cy .+ s .* (t .- cx)))
diamond = polyline(cx .+ [1, 0, -1, 0, 1], cy .+ [0, 1, 0, -1, 0])
sq = (-2.0, 2.0, -2.0, 2.0)
adaptive = (refinementratio=0.5, selection=:count, abstol=1e-3)
cases = [
    ("circle", circ, sq, whole, (;), adaptive),
    ("value_1e-3", (x, y) -> 1e-3 * circ(x, y), sq, whole, (;), adaptive),
    ("value_1e-1", (x, y) -> 1e-1 * circ(x, y), sq, whole, (;), adaptive),
    ("value_1e3", (x, y) -> 1e3 * circ(x, y), sq, whole, (;), adaptive),
    ("axis_10", (x, y) -> circ(x / 10, y), (-20.0, 20.0, -2.0, 2.0), nothing, (;), (; adaptive..., abstol=(1e-2, 1e-3))),
    ("axis_100", (x, y) -> circ(x / 100, y), (-200.0, 200.0, -2.0, 2.0), nothing, (;), (; adaptive..., abstol=(1e-1, 1e-3))),
    ("axis_1000", (x, y) -> circ(x / 1000, y), (-2000.0, 2000.0, -2.0, 2.0), nothing, (;), (; adaptive..., abstol=(1.0, 1e-3))),
    ("axis_5000", (x, y) -> circ(x / 5000, y), (-10000.0, 10000.0, -2.0, 2.0), nothing, (;), (; adaptive..., abstol=(5.0, 1e-3))),
    ("undefined", (x, y) -> x + y > 0.5 ? NaN : circ(x, y), sq, arc, (;), adaptive),
    ("constraint", circ, sq, arc, (; constraint=(x, y) -> 0.5 - x - y), adaptive),
    ("exact_zero", (x, y) -> hypot(x, y) - 1, sq, round_(1, 0, 2π, 0.0, 0.0), (;), adaptive),
    ("pole", (x, y) -> 1 / (x - 0.1234) - y, sq, hyperbola, (;), adaptive),
    ("indicator", (x, y) -> circ(x, y) < 0 ? -1.0 : 1.0, sq, whole, (;), (; adaptive..., interpolationorder=0)),
    ("touching", (x, y) -> circ(x, y)^2, sq, whole, (;), adaptive),
    ("crossing", (x, y) -> (x - cx)^2 - (y - cy)^2, sq, [diagonal(1); diagonal(-1)], (;), adaptive),
    ("corner", (x, y) -> abs(x - cx) + abs(y - cy) - 1, sq, diamond, (;), adaptive),
    ("small", (x, y) -> hypot(x - 0.2123, y - 0.2071) - 0.1, sq, round_(0.1, 0, 2π, 0.2123, 0.2071), (;), adaptive),
    ("noise_1e-3", (x, y) -> circ(x, y) + 1e-3 * noise(x, y), sq, whole, (;), adaptive),
    ("julia", (x, y) -> iterate2(complex(x, y), complex(-1.0, 0.0)), sq, nothing, (;), (; interpolationorder=0)),
    ("mandelbrot", (x, y) -> iterate2(zero(complex(x, y)), complex(x, y)), (-2.5, 1.5, -2.0, 2.0), nothing, (;), (; interpolationorder=0))]

function away(p, segments)
    d = Inf
    for ((ax, ay), (bx, by)) in segments
        ux, uy = bx - ax, by - ay
        l = ux^2 + uy^2
        t = l > 0 ? clamp(((p[1] - ax) * ux + (p[2] - ay) * uy) / l, 0.0, 1.0) : 0.0
        d = min(d, hypot(p[1] - ax - t * ux, p[2] - ay - t * uy))
    end
    return d
end
function compare(found, exact)
    (isempty(found) || exact === nothing) && return NaN, isempty(found) ? Inf : NaN, 0
    e = [maximum(t -> away((1 - t) .* s[1] .+ t .* s[2], exact), 0:0.25:1) for s in found]
    good = filter(<=(0.02), e)
    return isempty(good) ? NaN : maximum(good), maximum(s -> away(s[1], found), exact), count(>(0.02), e)
end
function mdbm(f, r, problem, settings; steps=60)
    m = MDBM.MDBMProblem(f, (range(r[1], r[2]; length=11), range(r[3], r[4]; length=11)); problem...)
    MDBM.solve!(m, steps; verbosity=0, warnings=false, settings...)
    get(settings, :interpolationorder, 1) == 0 || MDBM.dropcubes!(m, MDBM.jumpcubes(m))
    R = MDBM.reconstruct(m)
    return [(Tuple(R.points[s[1]]), Tuple(R.points[s[2]])) for s in R.simplices if length(s) == 2], length(m.fcache), length(m.ncubes)
end
L = readdlm(joinpath(ARGS[1], "level_special.csv"), ','; skipstart=1)
println("case,program,evaluations,segments,error,missing,false,end")
for (name, f, r, exact, problem, settings) in cases
    i = findfirst(==(name), L[:, 1])
    if i !== nothing
        file = joinpath(ARGS[1], name * ".csv")
        q = filesize(file) == 0 ? zeros(0, 4) : readdlm(file, ',')
        s = [((a, b), (c, d)) for (a, b, c, d) in eachrow(q) if isfinite(a + b + c + d)]
        @printf("%s,LEVEL,%d,%d,%.2g,%.2g,%d,%s\n", name, L[i, 2], size(q, 1), compare(s, exact)..., L[i, 9])
    end
    s, n, c = mdbm(f, r, problem, settings; steps=name in ("julia", "mandelbrot") ? 5 : 60)
    @printf("%s,MDBM,%d,%d,%.2g,%.2g,%d,%d n-cubes\n", name, n, length(s), compare(s, exact)..., c)
end
