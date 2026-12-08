# Time to first result in a fresh session. Run: julia --project=. paper/benchmarks/ttfx.jl
t_load = @elapsed import MultiDimensionalBisectionMethod as MDBM
using LinearAlgebra
f2(x, y) = x^2 + y^2 - 2.0                                   # user functions unknown to the package
f3(x, y, z) = (sqrt(x^2 + y^2 + z^2) - 1.0, z - 0.3x)
c3(x, y, z) = x + 0.5
t_2d = @elapsed begin
    m = MDBM.solve!(MDBM.MDBM_Problem(f2, [-2.0:2.0, -2.0:2.0]), 4; verbosity=0)
    MDBM.getinterpolatedsolution(m); MDBM.connect(m)
end
t_3d = @elapsed begin
    m = MDBM.solve!(MDBM.MDBM_Problem(f3, [-2.0:2.0, -2.0:2.0, -2.0:2.0]; constraint=c3), 4; verbosity=0)
    MDBM.getinterpolatedsolution(m); MDBM.connect(m)
end
t_again = @elapsed MDBM.solve!(MDBM.MDBM_Problem(f3, [-2.0:2.0, -2.0:2.0, -2.0:2.0]; constraint=c3), 4; verbosity=0)
println("load=$(round(t_load, digits=2)) s  first2D=$(round(t_2d, digits=2)) s  first3D_codim2_constraint=$(round(t_3d, digits=2)) s  second_run=$(round(t_again, digits=4)) s")
