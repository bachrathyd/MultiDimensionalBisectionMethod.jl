"""
    MultiDimensionalBisectionMethod

Multi-Dimensional Bisection Method (MDBM): finds the solution set of `f(x) = 0`,
`c(x) >= 0` for a black-box `f: R^N -> R^Nf`, `c: R^N -> R^Nc` in a box of the
parameter space, by refining the n-cubes that bracket the solution.

Typical use: `import MultiDimensionalBisectionMethod as MDBM`.
"""
module MultiDimensionalBisectionMethod

using StaticArrays
using LinearAlgebra
import CommonSolve: solve!      # the `solve!` of the SciML packages: no name clash when both are loaded

export MDBMProblem, Batched, GridAxis, NCube,
    solve!, interpolate!, refine!, checkneighbour!,
    connect, triangulation, reconstruct, boundaryfacets, polylines, Reconstruction, smooth,
    linecoordinates, cubeoutlines, EvaluatedPoints, CubeOutlines, mdbmplot, mdbmplot!,
    getinterpolatedsolution, getinterpolatedgradient,
    getevaluatedpoints, getevaluatedfunctionvalues, getevaluatedconstraintvalues,
    getcubeerror, errorhistogram, getcubelevel, jumpcubes, dropcubes!, getsidedata, interpolatesidedata, recreate, solvelevels, predictstep, axesextend!

include("grid.jl")
include("table.jl")
include("tree.jl")
include("problem.jl")
include("parallel.jl")
include("stage.jl")
include("refine.jl")
include("neighbours.jl")
include("connect.jl")
include("solve.jl")
include("output.jl")
include("reconstruct.jl")
include("plotdata.jl")
include("interop.jl")

function __init__()
    # `mdbmplot` gets its methods from the Makie extension; say so when it is called without Makie
    Base.Experimental.register_error_hint(MethodError) do io, exc, argtypes, kwargs
        if (exc.f === mdbmplot || exc.f === mdbmplot!) && isempty(methods(exc.f))
            print(io, "\n`mdbmplot` needs a Makie backend: load one first, for example `using GLMakie` or `using CairoMakie`.")
        end
    end
    return nothing
end

# name of the problem type in MDBM.jl v0.2
Base.@deprecate_binding MDBM_Problem MDBMProblem

include("precompile.jl")

end
