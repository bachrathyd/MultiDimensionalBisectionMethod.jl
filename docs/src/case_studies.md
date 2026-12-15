# Case studies

Complete problems from mechanics, each with an independent check of the result. The scripts are in
[`examples/case_studies`](https://github.com/bachrathyd/MultiDimensionalBisectionMethod.jl/tree/main/examples/case_studies);
the pages are generated from them, and the test suite runs the same code and compares the numbers.

| Case | Parameters, equations | What it shows | Checked against |
|:--|:--|:--|:--|
| [Cusp catastrophe](case_studies/cusp_catastrophe.md) | 3; 1, 2 and 3 | surface, fold curve and cusp point of one model; settings for isolated points | closed form |
| [Stability lobes of turning](case_studies/turning_lobes.md) | 3; 2 | direction of the crossing roots from the stored gradients | closed form |
| [Delayed Mathieu equation](case_studies/delayed_mathieu.md) | 2; none, 1 constraint | time-periodic system, spectral radius of a monodromy matrix as black box | Hill's method |
| [Shimmy of a towed wheel](case_studies/shimmy.md) | 3 and 4; 2 and 4 | curves, a surface in four parameters, double Hopf points | exact line, published frequencies |
| [Two delays](case_studies/two_delays.md) | 3; 2 | cyclic parameters, infinitely many curves from one kernel | closed form |
| [Four-bar linkage](case_studies/four_bar_linkage.md) | 3; 2 | disconnected branches without a starting point, cyclic angle, constraint | intersection of two circles |

To run one of them, start Julia in the folder of the repository with `julia --project=docs` and call
`include("examples/case_studies/shimmy.jl")`; the figure is the variable `fig`.
