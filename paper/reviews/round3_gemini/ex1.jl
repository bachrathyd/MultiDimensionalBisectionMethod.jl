import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, StaticArrays

const Rb, Rp = 2.0, 1.0
const Lmin, Lmax = 0.8, 3.0
const αs = (0.0, 2π / 3, 4π / 3)
const As = SVector{3}(SVector(Rb * cos(a), Rb * sin(a)) for a in αs)
const bs = SVector{3}(SVector(Rp * cos(a), Rp * sin(a)) for a in αs)

function jacobian_3rpr(x, y, φ)
s, c = sincos(φ)
R = @SMatrix [c -s; s c]
p = SVector(x, y)
rows = ntuple(3) do i
rb = R * bs[i]
l = p + rb - As[i]
SVector(l[1], l[2], rb[1] * l[2] - rb[2] * l[1])
end
return vcat(rows[1]', rows[2]', rows[3]')
end

function leg_bounds(x, y, φ)
s, c = sincos(φ)
R = @SMatrix [c -s; s c]
p = SVector(x, y)
m = Inf
for i in 1:3
L2 = sum(abs2, p + R * bs[i] - As[i])
m = min(m, L2 - Lmin^2, Lmax^2 - L2)
end
return m
end

singularity(x, y, φ) = det(jacobian_3rpr(x, y, φ))

box = (:x => -2.5:0.5:2.5, :y => -2.5:0.5:2.5,
MDBM.GridAxis(range(-π, π; length=13), :φ; periodic=true))
prob = MDBM.MDBMProblem(singularity, box; constraint=leg_bounds)
MDBM.solve!(prob, 40; abstol=2e-2, refinementratio=0.5, selection=:count, verbosity=0)

# Independent check against exact closed form
x, y, φ = MDBM.getinterpolatedsolution(prob)
err = maximum(eachindex(x)) do i
r = hypot(x[i], y[i])
r_exact = sqrt(Rb^2 + Rp^2 - 2Rb * Rp * cos(φ[i]))
min(abs(sin(φ[i])), abs(r - r_exact))
end
println("3-RPR singularity: ", length(x), " n-cubes, max distance to exact locus = ", round(err; sigdigits=3))
