# Step-by-step use: continuation from a known piece, and extension of the examined range.
import MultiDimensionalBisectionMethod as MDBM

f(x, y) = (x^2 + y^2)^2 - 4 * (x^2 - y^2)            # lemniscate, a figure eight through the origin

# The building blocks of solve! can be called one by one.
m = MDBM.MDBM_Problem(f, (:x => 0.5:0.5:1.5, :y => -0.5:0.5:0.5))   # a small window on the right loop
MDBM.interpolate!(m)
for _ in 1:4
    MDBM.refine!(m)
    MDBM.interpolate!(m)
end
println("in the small window: ", length(m.ncubes), " n-cubes")

# The window was too small: extend the axes. Nothing is computed twice.
# initialcubes = false: do not add the new cells of the coarse grid; instead follow the curve from
# the known piece. The neighbour check is a continuation with n-cubes (":facing" tests all face
# neighbours, which also gets through the self-crossing at the origin).
MDBM.axesextend!(m, :x; prepend=-2.5:0.5:0.0, append=2.0:0.5:2.5, initialcubes=false)
MDBM.axesextend!(m, :y; prepend=-1.5:0.5:-1.0, append=1.0:0.5:1.5, initialcubes=false)
before = length(m.fcache)

added = MDBM.checkneighbour!(m; neighbourmode=:facing)
println("continuation added ", added, " n-cubes with ", length(m.fcache) - before, " new evaluations")

curve = MDBM.reconstruct(m)
println(curve, ", open ends: ", length(MDBM.boundaryfacets(curve)))

if @isdefined(Makie)
    fig, ax, _ = MDBM.mdbmplot(m; evaluated=true, markersize=0, axis=(aspect=Makie.DataAspect(),))
    MDBM.mdbmplot!(ax, curve; color=:crimson)
    display(fig)
end
