# Accuracy of the points of the smoothed (cubic Bezier) reconstruction, measured by evaluating
# the exact distance from the solution set at every generated point (results.md R27).
# Run:  julia --project=. paper/benchmarks/smooth_accuracy.jl
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, StaticArrays, Printf, Statistics

const UNIT = MDBM.UNIT

struct Case{F,D,G}
    name::String
    f::F            # function given to the method
    dist::D         # exact distance of a point from the solution set
    grad::G         # exact gradients (columns) at a point
    axes::Any
    steps::Vector{Int}
end

sphere_q(x, y, z) = x^2 + y^2 + z^2 - 1.0
torus(x, y, z) = (sqrt(x^2 + y^2) - 1.1)^2 + z^2 - 0.5^2
circle_q(x, y) = x^2 + y^2 - 1.0
space(x, y, z) = (x^2 + y^2 + z^2 - 1.0, z - 0.3)

const CASES = [
    Case("circle, 2 parameters", circle_q, p -> abs(norm(p) - 1), p -> SMatrix{2,1}(2p[1], 2p[2]), ntuple(_ -> -2.0:1.0:2.0, 2), [2, 3, 4, 5]),
    Case("sphere, 3 parameters", sphere_q, p -> abs(norm(p) - 1), p -> SMatrix{3,1}(2p[1], 2p[2], 2p[3]), ntuple(_ -> -2.0:1.0:2.0, 3), [1, 2, 3, 4]),
    Case("torus, 3 parameters", torus, p -> abs(hypot(hypot(p[1], p[2]) - 1.1, p[3]) - 0.5),
        p -> (r = hypot(p[1], p[2]); SMatrix{3,1}(2 * (r - 1.1) * p[1] / r, 2 * (r - 1.1) * p[2] / r, 2p[3])), ntuple(_ -> -2.0:1.0:2.0, 3), [2, 3, 4]),
    Case("circle from 2 equations, 3 parameters", space, p -> hypot(hypot(p[1], p[2]) - sqrt(0.91), p[3] - 0.3),
        p -> SMatrix{3,2}(2p[1], 2p[2], 2p[3], 0.0, 0.0, 1.0), ntuple(_ -> -2.0:1.0:2.0, 3), [2, 3, 4, 5]),
]

"Dihedral angles [deg] between neighbouring triangles: across the edges of the original triangles and inside them."
function creases(S, per)
    owner = Dict{Tuple{Int,Int},Tuple{Int,SVector{3,Float64}}}()
    across = Float64[]
    inside = Float64[]
    for (j, s) in enumerate(S.simplices)
        p = [SVector{3,Float64}(S.points[i]) for i in s]
        nrm = cross(p[2] - p[1], p[3] - p[1])
        norm(nrm) < 1e-14 && continue
        nrm /= norm(nrm)
        orig = (j - 1) ÷ per
        for (a, b) in ((s[1], s[2]), (s[2], s[3]), (s[3], s[1]))
            key = minmax(a, b)
            if haskey(owner, key)
                o, n2 = owner[key]
                ang = acosd(clamp(abs(dot(nrm, n2)), -1, 1))
                push!(o == orig ? inside : across, ang)
            else
                owner[key] = (orig, nrm)
            end
        end
    end
    return across, inside
end

stat(v) = isempty(v) ? (NaN, NaN) : (maximum(v), mean(v))

function run(c::Case; n=5, io=stdout)
    println(io, "\n== ", c.name, " (every edge in $n parts) ==")
    println(io, "steps  h        simplices  dist. vertices      flat pieces         cube gradients      point gradients     exact gradients     corrected vertices  corrected patches   gradient angle cube/point [deg]")
    N = length(c.axes)
    for st in c.steps
        m = MDBM.solve!(MDBM.MDBMProblem(c.f, c.axes), st; verbosity=0, jumpcheck=0)
        R = MDBM.reconstruct(m)
        core = m.core
        D1 = length(first(R.simplices))
        Nf = N + 1 - D1
        new(S) = [c.dist(SVector(S.points[i])) for i in length(R.points)+1:length(S.points)]
        dv = [c.dist(SVector(p)) for p in R.points]
        flat = MDBM.smoothpatches(R, core, fill(zero(SMatrix{N,Nf,Float64}), length(R.points)), n)
        Sfit = MDBM.smoothpatches(R, core, MDBM.meancubegradients(R, core), n)
        Simp = MDBM.smooth(R, m; subdivisions=n, correct=false)
        Scor = MDBM.smooth(R, m; subdivisions=n, correct=true)
        dc = [c.dist(SVector(Scor.points[i])) for i in eachindex(R.points)]
        Aex = [c.grad(SVector(p)) for p in R.points]
        Sex = MDBM.smoothpatches(R, core, Aex, n)
        ang(A) = [Nf == 1 ? acosd(clamp(abs(dot(A[i][:, 1], Aex[i][:, 1])) / (norm(A[i][:, 1]) * norm(Aex[i][:, 1])), -1, 1)) : NaN for i in eachindex(A)]
        a1 = stat(ang(MDBM.meancubegradients(R, core)))
        a2 = stat(ang(MDBM.pointgradients(R, core)))
        @printf(io, "%-5d  %-7.4f  %-9d  %.2e %.2e   %.2e %.2e   %.2e %.2e   %.2e %.2e   %.2e %.2e   %.2e %.2e   %.2e %.2e   %.2f %.2f / %.2f %.2f\n", st, 1 / 2^st, length(R.simplices),
            stat(dv)..., stat(new(flat))..., stat(new(Sfit))..., stat(new(Simp))..., stat(new(Sex))..., stat(dc)..., stat(new(Scor))..., a1..., a2...)
        if D1 == 3
            for (lab, S) in (("flat", flat), ("cube", Sfit), ("point", Simp), ("exact", Sex), ("corrected", Scor))
                ac, ins = creases(S, n^2)
                @printf(io, "         crease angle [deg] %-9s across the original edges max %.2f mean %.2f, inside max %.2f mean %.2f\n", lab, stat(ac)..., stat(ins)...)
            end
        end
    end
end

open(joinpath(@__DIR__, "results", "smooth_accuracy.txt"), "w") do io
    println(io, "# distance from the exact solution set: max and mean over the points; h in units of the range -2..2 (initial cell 1)")
    for c in CASES
        run(c; io=io)
    end
end
print(read(joinpath(@__DIR__, "results", "smooth_accuracy.txt"), String))
