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

export MDBM_Problem, GridAxis, NCube,
    solve!, interpolate!, refine!, checkneighbour!,
    connect, triangulation, reconstruct, boundaryfacets, Reconstruction, smooth,
    linecoordinates, cubeoutlines, EvaluatedPoints, CubeOutlines, mdbmplot, mdbmplot!,
    getinterpolatedsolution, getinterpolatedgradient,
    getevaluatedpoints, getevaluatedfunctionvalues, getevaluatedconstraintvalues,
    getcubeerror, getcubelevel, getsidedata, interpolatesidedata, recreate, predictstep, axesextend!

include("grid.jl")
include("problem.jl")
include("stage.jl")
include("refine.jl")
include("neighbours.jl")
include("connect.jl")
include("solve.jl")
include("output.jl")
include("reconstruct.jl")
include("plotdata.jl")
include("precompile.jl")

end
