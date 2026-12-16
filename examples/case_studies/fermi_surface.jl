# # Fermi surface: three periodic parameters and a changing topology
#
# The energy of an electron in a simple cubic crystal (tight-binding model with nearest and next-nearest neighbours),
#
# ```math
# E(\mathbf k) = -2t_1\sum_i\cos k_i - 4t_2\sum_{i<j}\cos k_i\cos k_j ,
# ```
#
# is periodic in the three components of the wave vector (``k_i`` is multiplied by the lattice constant, energies are
# in units of ``t_1``). The Fermi surface is the level set ``E=\mu``, and the gradient of ``E`` on it, the group
# velocity of the electrons, determines the conductivity.

import MultiDimensionalBisectionMethod as MDBM
using CairoMakie

const t₁, t₂ = 1.0, -0.1

E(k...) = -2t₁ * sum(cos, k) - 4t₂ * (cos(k[1]) * cos(k[2]) + cos(k[2]) * cos(k[3]) + cos(k[3]) * cos(k[1]))

zone = Tuple(MDBM.GridAxis(range(-π, π; length = 9), name; periodic = true) for name in (:k₁, :k₂, :k₃))
template = MDBM.MDBMProblem(E, zone)

# The energy has saddle points at ``(\pi,0,0)`` with ``E=-2.4`` and at ``(\pi,\pi,0)`` with ``E=1.6``, where the topology of
# the surface changes. One level is taken below, one between and one above them. `solvelevels`
# shares the evaluations between the levels.

levels = [-3.5, -1.0, 3.5]
surfaces = MDBM.solvelevels(template, levels, 3; verbosity = 0)
meshes = MDBM.reconstruct.(surfaces)
(evaluations = length(template.fcache), triangles = [length(R.simplices) for R in meshes])

#-

fig = let fig = Figure(size = (1050, 380))
    local plt
    for (i, (μ, R)) in enumerate(zip(levels, meshes))
        ax = Axis3(fig[1, i]; xlabel = "k₁ [rad]", ylabel = "k₂ [rad]", zlabel = "k₃ [rad]", title = "μ = $μ t₁", aspect = :data)
        speed = [hypot((2t₁ * sin(k[i]) + 4t₂ * sin(k[i]) * (sum(cos, k) - cos(k[i])) for i in 1:3)...) for k in R.points]
        plt = MDBM.mdbmplot!(ax, R; color = speed, colorrange = (0, 4.5), colormap = :viridis)
        limits!(ax, -π, π, -π, π, -π, π)
    end
    Colorbar(fig[1, 4], plt; label = "group velocity |∇E| [t₁]")
    fig
end

# A level exactly at a saddle point is a degenerate case: the surface has a cone there, and the reconstruction can be open
# around it if the saddle point is also a grid point.
#
# ## Check
#
# The surfaces are closed on the torus, so they have no boundary edges, and their Euler characteristic
# ``\chi=V-E+F`` must be 2 for the closed pockets (spheres) and ``-4`` for the surface between the saddle points
# (genus 3, one tube through each pair of opposite faces). The points on the two sides of a periodic seam are the same
# points (`twin`).

function eulercharacteristic(R)
    triangles = [Tuple(sort([R.twin[i] for i in s])) for s in R.simplices]
    edges = Set((s[i], s[j]) for s in triangles for (i, j) in ((1, 2), (1, 3), (2, 3)))
    return length(Set(Iterators.flatten(triangles))) - length(edges) + length(triangles)
end
χ = eulercharacteristic.(meshes)
open_edges = [length(MDBM.boundaryfacets(R)) for R in meshes]
error_energy = maximum(zip(levels, surfaces)) do (μ, p)
    maximum(k -> abs(E(k...) - μ), zip(MDBM.getinterpolatedsolution(p)...))
end
(; χ, open_edges, error_energy)
