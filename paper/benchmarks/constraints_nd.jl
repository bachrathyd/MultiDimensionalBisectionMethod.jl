# Constraints in n dimensions: lines, surfaces and volumes in 2–6 parameters.
# For each case: are all points feasible, does the reconstruction end on the constraint boundary,
# and is its measure (length / area / volume) right?
# Run: julia --project=. -t 4 paper/benchmarks/constraints_nd.jl
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, Printf

"d-dimensional measure of a simplex with d+1 vertices in R^n"
function measure(P)
    d = length(P) - 1
    E = hcat((collect(P[k+1]) .- collect(P[1]) for k in 1:d)...)
    return sqrt(max(det(E' * E), 0.0)) / factorial(d)
end
total(R) = sum(s -> measure(map(i -> R.points[i], s)), R.simplices; init=0.0)
ax(n, s=1.0) = [-2.0:s:2.0 for _ in 1:n]

function report(io, name, m, cons, exact; kw...)
    t = @elapsed R = MDBM.reconstruct(m)
    pts = collect(zip(MDBM.getinterpolatedsolution(m)...))
    minc_pts = isempty(pts) ? NaN : minimum(p -> minimum(cons(p...)), pts)                       # points of the n-cubes
    used = unique(Iterators.flatten(R.simplices))
    minc_rec = isempty(used) ? NaN : minimum(i -> minimum(cons(R.points[i]...)), used)          # points of the reconstruction
    bnd = unique(Iterators.flatten(MDBM.boundaryfacets(R)))
    onb = isempty(bnd) ? NaN : maximum(i -> minimum(abs, cons(R.points[i]...)), bnd)             # boundary points: distance of the nearest constraint from zero
    meas = total(R)
    line = @sprintf("%s,%d,%d,%d,%d,%.3e,%.3e,%.3e,%.5f,%.5f,%.2f,%.3f", name, length(m.ncubes), length(m.fcache), length(m.ccache), length(R.simplices),
        minc_pts, minc_rec, onb, meas, exact, 100 * (meas / exact - 1), t)
    println(io, line)
    @printf("%-44s cubes=%6d f=%7d c=%7d simplices=%8d  min c: points %+.1e, reconstruction %+.1e  boundary |c|=%.1e  measure=%.4f (exact %.4f, %+.2f%%)  t_rec=%.2fs\n",
        name, length(m.ncubes), length(m.fcache), length(m.ccache), length(R.simplices), minc_pts, minc_rec, onb, meas, exact, 100 * (meas / exact - 1), t)
end

open(joinpath(@__DIR__, "results", "constraints_nd.csv"), "w") do io
    println(io, "case;ncubes;f_evaluations;c_evaluations;simplices;min_c_cube_points;min_c_reconstruction;max_abs_c_on_boundary;measure;exact;error_percent;t_reconstruct")
    S = MDBM.solve!
    P = MDBM.MDBMProblem
    # --- 2 parameters
    c = (x, y) -> (x + 1, y + 1, 2.5 - x - y)
    report(io, "2D curve, 3 constraints (arcs in a triangle)", S(P((x, y) -> hypot(x, y) - 2.0, [-3.0:1.0:3.0, -3.0:1.0:3.0]; constraint=c), 6; verbosity=0, jumpcheck=0), c,
        2 * (2π - 210π / 180 - 2 * acos(2.5 / (2 * sqrt(2)))))               # removed: 120°…330° (two overlapping arcs) and the arc beyond x + y = 2.5
    # --- 3 parameters
    c = (x, y, z) -> z - 0.2
    report(io, "3D surface, 1 constraint (spherical cap)", S(P((x, y, z) -> norm((x, y, z)) - 1.0, ax(3); constraint=c), 4; verbosity=0, jumpcheck=0), c, 2π * 0.8)
    c = (x, y, z) -> (x, y, z + 0.5)
    report(io, "3D surface, 3 constraints (patch)", S(P((x, y, z) -> norm((x, y, z)) - 1.0, ax(3); constraint=c), 4; verbosity=0, jumpcheck=0), c, 2π * 1.5 / 4)
    c = (x, y, z) -> y + 0.3
    f2 = (x, y, z) -> (norm((x, y, z)) - 1.0, z - 0.3x + 0.013)
    exact_curve = let n = [0.3, 0.0, -1.0] / hypot(0.3, 1.0), d = 0.013 / hypot(0.3, 1.0), r = sqrt(1 - d^2)
        # circle of radius r in the plane; the part with y >= -0.3: y = r cos(t) along the plane's y direction
        2 * r * acos(-0.3 / r)
    end
    report(io, "3D curve (2 eq.), 1 constraint", S(P(f2, ax(3); constraint=c), 6; verbosity=0, jumpcheck=0), c, exact_curve)
    c = (x, y, z) -> (1 - x^2 - y^2 - z^2, z)
    report(io, "3D volume (no eq.), 2 constraints (half ball)", S(P(nothing, ax(3); constraint=c), 40; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=2e-2, selection=:count), c, 2π / 3)
    # --- 4 parameters
    c = (x, y, z, w) -> z - 0.1
    f2 = (x, y, z, w) -> (norm((x, y, z, w)) - 1.0, w - 0.3x + 0.013)
    exact_s = let d = 0.013 / hypot(0.3, 1.0), r = sqrt(1 - d^2)
        2π * r * (r - 0.1)                                                                            # cap of a 2-sphere of radius r in the hyperplane
    end
    report(io, "4D surface (2 eq.), 1 constraint", S(P(f2, ax(4); constraint=c), 3; verbosity=0, jumpcheck=0), c, exact_s)
    c = (x, y, z, w) -> w - 0.2
    θ0 = acos(0.2)
    report(io, "4D volume (1 eq.), 1 constraint (3-sphere cap)", S(P((x, y, z, w) -> norm((x, y, z, w)) - 1.0, ax(4); constraint=c), 3; verbosity=0, jumpcheck=0), c, 4π * (θ0 / 2 - sin(2θ0) / 4))
    c = (x, y, z, w) -> (y + 0.3, 0.6 - y)
    f3 = (x, y, z, w) -> (norm((x, y, z, w)) - 1.0, w - 0.3x + 0.013, z + 0.2y - 0.021)
    report(io, "4D curve (3 eq.), 2 constraints", S(P(f3, ax(4); constraint=c), 5; verbosity=0, jumpcheck=0), c, NaN)
    c = (x, y, z, w) -> (1 - x^2 - y^2 - z^2 - w^2, w)
    report(io, "4D region (no eq.), 2 constraints (half 4-ball)", S(P(nothing, ax(4); constraint=c), 40; verbosity=0, jumpcheck=0, refinementratio=0.5, abstol=2.5e-2, selection=:count), c, π^2 / 4)
    # --- 5 and 6 parameters
    c = (x, y, z, w, v) -> (y + 0.3, v + 0.5)
    f3 = (x, y, z, w, v) -> (norm((x, y, z, w, v)) - 1.0, w - 0.3x + 0.013, z + 0.2y - 0.021)
    report(io, "5D surface (3 eq.), 2 constraints", S(P(f3, ax(5); constraint=c), 2; verbosity=0, jumpcheck=0), c, NaN)
    c = (x, y, z, w, v, u) -> (y + 0.3, x - 0.2)
    f5 = (x, y, z, w, v, u) -> (norm((x, y, z, w, v, u)) - 1.0, w - 0.3x + 0.013, z + 0.2y - 0.021, v - 0.1x - 0.017, u - 0.2z - 0.011)
    ax6 = [-1.2:0.6:1.2 for _ in 1:6]                       # 4 cells per axis; a mesh size of 1 loses the curve in 6D
    report(io, "6D curve (5 eq.), 2 constraints", S(P(f5, ax6; constraint=c), 2; verbosity=0, jumpcheck=0), c, NaN)
    report(io, "6D curve (5 eq.), 2 constraints, predictive", S(P(f5, ax6; constraint=c), 2; verbosity=0, jumpcheck=0, predictive=true), c, NaN)
end
