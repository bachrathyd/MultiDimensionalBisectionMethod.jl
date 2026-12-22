```@meta
CurrentModule = MultiDimensionalBisectionMethod
```

# Public API

Everything listed here is exported and covered by semantic versioning. With
`import MultiDimensionalBisectionMethod as MDBM` the names are used as `MDBM.solve!`, …;
with `using MultiDimensionalBisectionMethod` they are available directly.

Help in the REPL: `?MDBM.solve!`. To find a function by keyword: `apropos("constraint")`.

```@docs
MultiDimensionalBisectionMethod
```

## Defining a problem

```@docs
MDBMProblem
Batched
GridAxis
recreate
axesextend!
```

## Solving

```@docs
solve!(::MDBMProblem, ::Integer)
solvelevels
FitOptions
interpolate!
refine!
checkneighbour!
predictstep
```

## Reading the result

```@docs
getinterpolatedsolution
getinterpolatedgradient
getcubeerror
errorhistogram
getcubelevel
jumpcubes
dropcubes!
getevaluatedpoints
getevaluatedfunctionvalues
getevaluatedconstraintvalues
getsidedata
interpolatesidedata
NCube
```

## Reconstruction

```@docs
reconstruct
Reconstruction
smooth
polylines
boundaryfacets
connect
triangulation
```

## Plot functions

```@docs
mdbmplot
mdbmplot!
linecoordinates
cubeoutlines
CubeOutlines
EvaluatedPoints
```

## Index

```@index
Pages = ["public.md"]
```
