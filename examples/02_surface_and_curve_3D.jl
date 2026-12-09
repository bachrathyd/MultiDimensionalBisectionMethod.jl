# Surfaces and their intersection curve in three parameters.
#
#   one equation in 3D  -> surface (triangles)
#   two equations in 3D -> curve   (segments)
import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra

axes3 = (:x => -2:2, :y => -2:2, :z => -2:2)

sphere1(x, y, z) = norm((x, y, z)) - 1.0
sphere2(x, y, z) = norm((x - 0.5, y - 0.5, z - 0.5)) - 1.0
both(x, y, z) = (sphere1(x, y, z), sphere2(x, y, z))       # several equations: return a tuple

s1 = MDBM.solve!(MDBM.MDBMProblem(sphere1, axes3), 4; verbosity=0)
s2 = MDBM.solve!(MDBM.MDBMProblem(sphere2, axes3), 4; verbosity=0)
cut = MDBM.solve!(MDBM.MDBMProblem(both, axes3), 6; verbosity=0)

surface1 = MDBM.reconstruct(s1)
circle = MDBM.reconstruct(cut)
println("sphere 1: ", surface1, ",  open edges: ", length(MDBM.boundaryfacets(surface1)))
println("intersection: ", circle, ",  open ends: ", length(MDBM.boundaryfacets(circle)))
println("largest distance of the intersection points from sphere 1: ", maximum(p -> abs(sphere1(p...)), circle.points))

# gradients of the fitted equations at the points (physical units), e.g. for a tangent direction
gradients = MDBM.getinterpolatedgradient(cut)
println("gradients of the two equations at the first point of the curve (columns):
", gradients[1])

if @isdefined(Makie)
    fig, ax, _ = MDBM.mdbmplot(surface1; color=(:steelblue, 0.3), transparency=true, axis=(aspect=:data,))
    MDBM.mdbmplot!(ax, MDBM.reconstruct(s2); color=(:orange, 0.3), transparency=true)
    MDBM.mdbmplot!(ax, circle; color=:black, linewidth=3)
    display(fig)
end
