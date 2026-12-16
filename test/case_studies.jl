# The scripts of examples/case_studies, without their figures, compared with independent references.
include(joinpath(@__DIR__, "..", "examples", "case_studies", "run_all.jl"))

function checkcase(::Val{:cusp_catastrophe}, M)
    @test M.error_fold < 1e-3                                   # tolerance 1e-3
    @test maximum(abs, M.cusp_position) < 1e-6
end
function checkcase(::Val{:turning_lobes}, M)
    @test M.error_lobes < 2.5e-3                                # two equations: up to twice the tolerance 1e-3
    @test M.lowest_w ≈ 2M.ζ * (1 + M.ζ) atol = 1e-3
    @test all(>(0), M.rootvelocity)                             # every lobe destabilizes
    arrows = M.MDBM.gradientarrows(M.problem, (1, 2), :normal)[2][1]
    @test all(g -> g[2] > 0, arrows)                            # the arrows of the figure say the same
end
function checkcase(::Val{:delayed_mathieu}, M)
    @test M.error_r40.largest < 3e-3 && M.error_r20.largest < 9e-3
    @test M.error_r40.points > 300
    @test 3 < M.error_r20.p99 / M.error_r40.p99 < 5             # second order in the step length
    @test length(M.chart.ccache) < 2000
    @test M.found == [false, true, true]                        # the narrow first interval needs a finer grid
end
function checkcase(::Val{:shimmy}, M)
    @test M.error_line < 5e-3
    @test length(M.points) == 2
    @test M.published[3] ≈ 1.63 atol = 0.02                     # Takács, Orosz, Stépán 2009
    @test M.published[4] ≈ 6.20 atol = 0.05
    ζ = M.MDBM.getinterpolatedsolution(M.damped)[4]
    @test minimum(ζ) < 0.005 && maximum(ζ) > 0.045
end
function checkcase(::Val{:two_delays}, M)
    @test M.error_kernel < 2e-3 && M.error_direct < 2e-2
    @test isempty(M.MDBM.boundaryfacets(M.curve))               # closed on the torus
    @test length(M.kernel.fcache) < length(M.direct.fcache) / 5
end
function checkcase(::Val{:four_bar_linkage}, M)
    @test M.circuits(M.grashof) == 2 && M.circuits(M.nongrashof) == 1
    @test M.error_grashof < 1.5e-3 && M.error_nongrashof < 1.5e-3
    @test all(p -> M.transmission(p...) >= -1e-3, zip(M.MDBM.getinterpolatedsolution(M.good)...))
    @test 0 < length(M.good.ncubes) < length(M.grashof.ncubes)
    for (circuits, r₂) in zip(M.moves, (3.5, 2.3)), X in circuits   # the animation: rigid links, closed and continuous motion
        @test maximum(p -> maximum(abs, M.closure(p..., r₂)), X) < 1e-3
        @test maximum(i -> hypot((X[mod1(i + 1, end)]-X[i])[1:2]...), eachindex(X)) < 0.15
    end
end
function checkcase(::Val{:rpr_manipulator}, M)
    @test M.error_surface < 0.05                                # tolerance 0.02; largest where the two parts intersect
    @test M.smallest_stroke > -0.03
end
function checkcase(::Val{:stirred_tank}, M)
    @test M.error_fold < 1.5 && M.error_hopf < 1.5              # in units of the tolerances
end
function checkcase(::Val{:fermi_surface}, M)
    @test M.χ == [2, -4, 2]
    @test M.open_edges == [0, 0, 0]
    @test M.error_energy < 0.02
end

@testset "isolated points on coarse grids" begin
    systems = ((3, (a, b, x) -> (x^3 + a * x + b, 3x^2 + a, 6x)),
               (2, (x, y) -> (x^3 - 3x * y^2 + x - y, 3x^2 * y - y^3 + y + x)),
               (2, (x, y) -> (sin(1.5x) + 0.5y, cos(y) - 1 + x + 0.6y)))
    for (n, f) in systems, s in range(0.03, 0.97; length=25)     # position of the root in its first n-cube
        offset = ntuple(i -> mod(s * (1, 1.618, 2.414)[i], 1), n)
        m = solve!(MDBMProblem(f, [(-2-o):1.0:3.0 for o in offset]), 8; verbosity=0)
        x = getinterpolatedsolution(m)
        @test any(k -> norm(getindex.(x, k)) < 0.02, eachindex(m.ncubes))
    end
end

@testset "case studies" begin
    @testset "$name" for name in CASES
        M = runcase(name)
        Base.invokelatest(checkcase, Val(Symbol(name)), M)
    end
end
