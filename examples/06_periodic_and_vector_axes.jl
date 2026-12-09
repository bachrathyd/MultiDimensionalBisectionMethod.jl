# Special axes.
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra

# 1) Periodic (cyclic) parameter: the neighbour check and the connection wrap around.
#    Closed curve r = 1.5 + 0.3 cos φ in polar coordinates.
polar(φ, r) = r - 1.5 - 0.3 * cos(φ)
axes = (MDBM.GridAxis(range(-π, π; length=9), :φ; periodic=true), :r => 0:0.5:3)
closed = MDBM.solve!(MDBM.MDBMProblem(polar, axes), 4; verbosity=0)
curve = MDBM.reconstruct(closed)
println("periodic axis: ", curve, "; open ends: ", length(MDBM.boundaryfacets(curve)),
    " (the points on the two sides of the seam φ = ±π are paired in `curve.twin`)")

# 2) Axis with vector-valued ticks: the parameter runs along a polygon in the plane.
#    Where do the edges of a triangle cross circles of radius r?
triangle = [[-1.0, 1.0], [-1.0, -1.0], [1.5, -0.5], [-1.0, 1.0]]
onpolygon(v, r) = norm(v) - r
m = MDBM.MDBMProblem(onpolygon, (MDBM.GridAxis(triangle, :v), :r => 0.9:0.3:1.8))
MDBM.solve!(m, 5; ncubetolerance=0.0, verbosity=0)      # keep the points inside their n-cubes: no extrapolation across a vertex
v, r = MDBM.getinterpolatedsolution(m)
println("vector axis: ", length(v), " points, largest | ‖v‖ - r | = ", maximum(abs.(norm.(v) .- r)))
