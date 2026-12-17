import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra, StaticArrays

const t1, t2 = 1.0, -0.25
dispersion(kx, ky, kz) = -2t1 * (cos(kx) + cos(ky) + cos(kz)) -
4t2 * (cos(kx) * cos(ky) + cos(ky) * cos(kz) + cos(kz) * cos(kx))
exact_grad(kx, ky, kz) = SVector(
2t1 * sin(kx) + 4t2 * sin(kx) * (cos(ky) + cos(kz)),
2t1 * sin(ky) + 4t2 * sin(ky) * (cos(kx) + cos(kz)),
2t1 * sin(kz) + 4t2 * sin(kz) * (cos(kx) + cos(ky)))

bz = (MDBM.GridAxis(range(-π, π; length=9), :kx; periodic=true),
MDBM.GridAxis(range(-π, π; length=9), :ky; periodic=true),
MDBM.GridAxis(range(-π, π; length=9), :kz; periodic=true))

template = MDBM.MDBMProblem(dispersion, bz)
levels = [-3.0, -1.0, 1.0] # closed pocket -> open necked Fermi surface (Lifshitz transition)
surfaces = MDBM.solvelevels(template, levels, 3; verbosity=0)

for (μ, p) in zip(levels, surfaces)
R = MDBM.reconstruct(p)
G = MDBM.getinterpolatedgradient(p)
kx, ky, kz = MDBM.getinterpolatedsolution(p)
e_err = maximum(i -> abs(dispersion(kx[i], ky[i], kz[i]) - μ), eachindex(kx))
v_err = maximum(i -> norm(G[i][:, 1] - exact_grad(kx[i], ky[i], kz[i])), eachindex(kx))
println("μ = $μ: ", length(R.simplices), " triangles, open edges = ", length(MDBM.boundaryfacets(R)),
", max |E-μ| = ", round(e_err; sigdigits=3), ", max |∇E err| = ", round(v_err; sigdigits=3))
end
println("Total shared evaluations: ", length(template.fcache))
