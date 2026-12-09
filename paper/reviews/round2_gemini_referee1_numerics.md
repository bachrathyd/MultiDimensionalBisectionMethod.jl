# Review round 2 — Gemini, referee G1 (numerical analysis and scientific computing)

- Date: 2026-12-09. Reviewer: Google Gemini (web app, mode "Auto").
- Conversation: https://gemini.google.com/app/5b520bf8a35de627
- Input: `paper/manuscript/main.pdf` (56 pages, compiled 2026-12-09 after review round 1); the supplement was not given.
- Role asked for: independent, critical referee for *Advances in Engineering Software*; background root finding, continuation, adaptive mesh refinement, isosurface extraction, interval methods.
- The report is reproduced in the referee's wording; formulas that the web page returned in garbled form are written in plain text. The referee read the text layer of the PDF, in which several mathematical symbols were missing at that time (see `round2_response.md`).

## 1. Summary of the contribution

The manuscript formalizes and extends the multi-dimensional bisection method (MDBM), originally sketched in a 2012 paper [2], for approximating implicitly defined solution sets S = {x in Omega : f(x) = 0, c(x) >= 0} (f: R^n -> R^m, 0 <= m <= n; c: R^n -> R^k, k >= 0) when f and c are evaluated as derivative-free black boxes on the corners of axis-aligned hyper-rectangles ("n-cubes"). Starting from an initial coarse grid, the algorithm refines cells that bracket the solution set, so that the evaluation effort scales with the dimension and size of the manifold rather than with the volume of the parameter space.

Specifically, the paper provides:

- closed-form least-squares linear fits on the 2^n corners of [-1,1]^n (exploiting orthogonality of the basis {1, xi_1, …, xi_n}), minimum-norm (closest-to-centre) solution points xi*, an n-dependent l_p acceptance tolerance epsilon around [-1,1]^n, and an optional second-order correction on a 4^n halo stencil;
- a neighbour-check continuation sweep across candidate adjacent n-cubes (including periodic axes and multiple refinement levels) to recover branches or segments dropped at coarser levels;
- inequality constraint handling via active-set closest-feasible-point projection on linearized constraints, ordered constraint/equation evaluation ("cheap first"), simplex cutting/moving at constraint boundaries, and optional storage/interpolation of side data s(x);
- adaptive mesh refinement using a parent–child model-difference error indicator (evaluated without extra function calls), safeguarded by inherited error and 2:1 level grading along the solution set, alongside a simplex-based interior/face/edge reconstruction;
- an accompanying open-source Julia implementation (MultiDimensionalBisectionMethod.jl v1.0.0) benchmarked on synthetic test problems and a delayed-oscillator stability chart.

## 2. Novelty against the state of the art

Closest existing methods and software:

- Set-oriented / subdivision / cell-mapping methods: Dellnitz, Schütze, Sertl, Junge and Froyland's multilevel subdivision and GAIO [21, 22], Hsu's cell-to-cell mapping [23]; Chueca-Díez and Gañán-Calvo [24] and Razbani [25] for bracketing / root finding.
- Interval analysis and contractors: Jaulin & Walter (SIVIA) [3], Chabert & Jaulin [4], Moore et al. [6], IntervalRootFinding.jl [5], which give rigorous enclosures with interval arithmetic and contractors (requiring inclusion functions / derivatives, unlike pure black-box calls).
- Numerical and piecewise-linear continuation: AUTO [11], MatCont [12], DDE-BIFTOOL [13], COCO [14], BifurcationKit.jl [15], Henderson's multi-parameter manifold continuation [16], Allgower & Georg [18], HomotopyContinuation.jl [20].
- Isosurface / manifold extraction: Marching Cubes [7], Dual Contouring [8], Bhaniramka et al. [9], Bloomenthal [10], curved patch / PN-triangle smoothing [29, 30].

Genuinely new (within the MDBM line): writing out the complete mathematical specification of MDBM beyond the conceptual note of 2012; deriving the dimension-dependent acceptance tolerance bound in Eq. (8) and showing why a fixed epsilon = 0.5 breaks for n >= 5; combining active-set linear constraint projection with ordered evaluation and simplex boundary cutting; formulating the parent–child linear-model indicator with conditioning scaling, inherited error and 2:1 grading; extending the face-to-cell simplex reconstruction to m >= 2 and mixed-size cells with a zero-cost second-difference point correction.

Not new / incremental: the core idea of recursive box/cell subdivision around zero sets and manifolds is well established in subdivision / set-oriented methods [21–23] and cell-based reconstruction [7–10]. Likewise, h against h/2 hierarchical error indicators, maximum/fraction marking and 2:1 mesh balancing are standard in adaptive finite elements [26, 27] and quadtree/octree meshing, here specialized to zero-function-cost parameter-space distances on bracketing cells.

## 3. Technical soundness

The manuscript is commendably candid that MDBM is a heuristic sampling method rather than an interval-guaranteed solver, and it documents several failure modes. Nevertheless, several statements need tighter formulation or proof.

**Acceptance region bound and norm-equivalence constants (Section 3.3, Eqs. (7)–(8)).** The text states that for a fitted flat passing through q in [-1,1]^n the closest point xi* to the origin satisfies |xi*_j| <= (1/2)|q_j| + (1/2)||q||_2 <= (1/2)(1 + sqrt(n)). For m = 1 (a hyperplane g^T xi + fbar = 0 through q) the projection of 0 onto the hyperplane is xi* = (g^T q / ||g||^2) g. By Cauchy–Schwarz ||xi*||_2 <= ||q||_2 <= sqrt(n), and ||xi*||_inf <= ||xi*||_2 <= sqrt(n), whereas (1/2)(1 + sqrt(n)) is smaller than sqrt(n) for n > 1 (n = 2: 1.414 against 1.207). The manuscript's bound only matches the text if "closest point" is read alongside a specific geometric argument (or if a typo crept into the derivation), and converting between l_inf and l_p via n^(1/p) introduces an additional factor that is asserted rather than proved for general m >= 1 and active constraints.

**Underdetermined linear systems and rank deficiency in Eqs. (5) and (9).** For m > 1 (or when active constraints are appended in Eq. (9), giving m + |A| linear equations in n unknowns), G^T xi = -fbar may be inconsistent or rank-deficient. Eq. (5) writes xi* = -G (G^T G)^-1 fbar (and Eq. (9) the same with the extended matrices), which assumes full column rank and treats the minimum-norm least-squares solution as a root of the linear system even when the residual is non-zero. Section 3.2 tests det(Ghat^T Ghat) < 1e-12 on unit-length columns, which is scale-invariant with respect to the scaling of f_i but still scale-dependent on parameter units if g_i is formed in xi-coordinates on non-uniform initial meshes.

**Order-2 quadratic fit stencil and Newton correction (Section 3.4).** The 4^n stencil has 4^n points while a full n-variate quadratic has 1 + 2n + n(n-1)/2 terms. The manuscript states that the coefficients are averages over stencil points and that a few Newton steps of the form (5) are applied, but omits the explicit formulas (deferred to the supplement), does not specify how the Newton steps behave when the Jacobian of the quadratic model is singular or when a step leaves the stencil region, and notes that order 2 was only tested on four smooth problems.

**Error indicator scaling and the "no additional function evaluation" claim (Sections 6 and 6.1).** Calling indicator (c) free of additional evaluations is true only once the corners of a child have been evaluated during refinement, and the rate claim ("halving the n-cube divides the error of a linear model by four", eta = d_1/4 in Eq. (11)) relies on smooth second-derivative behaviour and local coordinate alignment. Eq. (11) appears to contain (Ghat^dagger Ghat)^-1 while the prose on p. 25 has (Ghat^T Ghat)^-1 — a typographical mismatch. On the two-equation problem (D-curves) the largest error reaches 1.9 times the tolerance even with the safeguards, and the author states: "The cause of the excess was not isolated". For a D1 journal an unexplained tolerance violation in a core benchmark is a notable gap.

**Simplex reconstruction topology and mixed-size grading (Sections 7.1–7.5).** For m > 1 and k > m a k-face can have several lower-dimensional sub-faces carrying points, or non-convex / curved intersections where a single face point (or the mean of the side points when the linear fit falls outside) can yield self-intersecting or non-manifold simplices, especially near coarse–fine transitions. The author states that no proof of a gap-free result is given and relies on merging vertices within 1e-8 of the edge length and collapsing degenerate simplices. A tolerance of 1e-8 of the cell size can merge distinct branches if two branches approach within that fraction of a cell, and it is not shown that the merging preserves orientation or normal consistency across mixed-size boundaries.

**Constraint handling and non-smoothness (Sections 5.1, 7.3, 8.1).** Section 5.1 notes that a single merged min_l c_l(x) has a kink that distorts fitted boundaries, yet in Section 8.1 the stability constraint is c(x) = -max_q Re lambda_q(x) >= 0, which itself has kinks where dominant eigenvalues cross or switch from complex-conjugate pairs to real roots. How this non-differentiability affects the gradient estimation and the simplex cutting is not analysed.

## 4. Numerical experiments and internal consistency

**Test problems.** The suite in Table 2 spans d = 0, 1, 2 and n = 2, 3 (plus constraint tests up to n = 6 in Section 5.1 and a stability example in Section 8.2 / Appendix B). Most core benchmarks (circle, skew curve, sphere, needle, ring) are smooth analytic shapes, with one sharp feature (peak) and one delay-differential stability chart (D-curves). Higher-dimensional manifolds (n >= 4 with m >= 1), closed loops / disconnected components in adaptive mode and non-convex constraint boundaries are lightly tested in the main body.

**Error measure.** The exact distance where available and the first-order distance ||J^T (J J^T)^-1 f|| with exact Jacobians otherwise is reasonable for smooth problems, but exact Jacobians are unavailable in true black-box applications, and first-order estimates degrade where the curvature is high or J is nearly rank-deficient. "Largest error" is a one-sided worst-case metric over the points; a two-sided (Hausdorff) distance is only checked on the peak problem.

**Baselines and fairness.** The only baseline in the work–precision curves (Fig. 9, Table 3, Section 9) is uniform MDBM refinement (and the full grid for counts and timing). There is no comparison with continuation / bifurcation tools (BifurcationKit.jl, MatCont, DDE-BIFTOOL), subdivision methods (GAIO) or interval solvers (IntervalRootFinding.jl), although Section 1 discusses all of them. Comparing adaptive refinement (tolerance on a continuous scale, rho = 0.5 by count) with the discrete steps of uniform refinement — where adaptive refinement can cost up to four times more on uniform-curvature problems (sphere: 70 965 against about 17 300 evaluations at 1e-3) — shows that adaptive MDBM is not uniformly superior.

**Internal consistency audit** (the referee notes that it cannot inspect the pixels of the figures):

- Table 3, sphere, second row, against the prose of Section 6.3: 22 928 n-cubes, levels 4–6, 70 965 evaluations, error printed as "10^-4" (prose on p. 31: 9.8e-4; error/eta_abs 0.98 is consistent with 9.8e-4), ratio 0.24, uniform 17 300; 17 300 / 70 965 = 0.244, so the ratio is uniform / adaptive, consistent with "a ratio below 1 means that the adaptive run is more expensive".
- Table 3, peak, third row: 3 648 n-cubes, levels 6–10, 13 406 evaluations, error 9.8e-6, error/eta_abs 0.98, then "2.6" in the slot of the uniform evaluations and "34 600" below the ratio — a column-alignment error in the table.
- Table 3, needle: eta_abs of the first row is 3e-3; the last row has error/eta_abs 1.00 (3.2e-4 / 3.2e-4).
- Table 2, needle: the equation is sqrt(x^2 + (4y)^2 + (4z)^2) - 1 with the note "(half axes 1, 1, 1)", which contradicts (4y)^2 and (4z)^2 unless the note is a typo for (1, 1/4, 1/4).
- Section 8.2 / Fig. 11: the oscillator is written in "(d, b)" in the text on p. 39, while Eq. (14) has delta and b, and Fig. 11 labels the axes delta [-] and b [-]. Fig. 11a: 728 n-cubes on levels 0–5, 1 505 evaluations of the gain limit, 1 455 of the stability constraint, 677 of the amplitude; Fig. 11b: 2 417 n-cubes, 3 471 and 2 655.
- Appendix B against Table 3 (D-curves): 2 036 n-cubes, 23 784 evaluations, largest error 1.3e-3 (n-cube points) and 5.2e-4 (reconstructed points) at 1e-3 — consistent (ratio 0.80, uniform 19 100).

## 5. Presentation

- Structure and length: at 56 pages with dense multi-part figures the manuscript is long and reads in places like a combined research paper, user manual and benchmark report. Moving routine usage details (Appendix A) and verbose benchmark commentary to the supplement would sharpen the core contribution.
- Notation and formulas: several equations have defects in the PDF: Eq. (1) has c(x) >= 0 concatenated with Omega = prod … without clear separation; line 121 says "All formulas of the paper are written in ;" with a missing symbol; Eq. (8) renders as "= max(0.5, n^(1/p) (n + 1) - 1)", losing epsilon and the square root; Eq. (11) mixes Ghat^dagger Ghat and Ghat^T Ghat; p. 27 defines T_min and eta_max with inconsistent notation. Inconsistent parameter naming across sections (delta against d, omega against w).
- Figures: the multi-panel figures (Figs. 1–11, B.1) pack much information; the extracted text shows overlapping or garbled axis labels or legends in several panels (Fig. 1, Fig. 4 bottom right, Fig. 9, Fig. B.1).
- Language, title, abstract: clear and direct, some sentences long or telegraphic. A space inside the package name ("MultiDimensionalBisection Method" on p. 47) and a typo in Data availability ("version 1.0.0 the of Julia package"). The title reflects the scope; the abstract summarizes strengths and limitations (including the negative results) transparently.

## 6. Reproducibility and software

Julia 1.12.6, package v1.0.0 (MIT), hardware (Intel Core i5-10400, Windows 11), deterministic evaluation counts and repository paths are given. However, the supplement is not part of the PDF, and several key formulas (order-2 stencil, curved Bézier / second-difference correction, full benchmark tables) are delegated to it. Timings are the minimum of up to five runs on one desktop machine — a best-case floor rather than the typical spread — and parallel scaling is reported only up to 90 µs per evaluation.

## 7. Major comments

1. **Acceptance-region tolerance (Section 3.3, Eqs. (7)–(8), pp. 15–16).** The bound (1/2)(1 + sqrt(n)) and its l_p extension in Eq. (8) do not immediately match standard projection bounds for general m >= 1 and active constraints. Provide a clean, self-contained derivation (or state the geometric assumptions and norms) and verify Eq. (8) for one and several equations / constraints.
2. **Rank deficiency, inconsistent linear systems and the unexplained error excess for m >= 2 (Sections 3.2, 5.1, 6.1, 6.3; pp. 13–14, 20, 25, 31).** Clarify how xi* is computed when Ghat has nearly dependent columns or G^T xi = -fbar has no exact solution, fix the dagger / transpose notation in Eq. (11), and investigate why the D-curve error reaches 1.9 times the tolerance with conditioning and safeguards enabled.
3. **Order-2 stencil, Newton termination and validity of the reconstruction (Sections 3.4, 7.1–7.5; pp. 16–17, 32–38).** Give the explicit order-2 fit and the Newton safeguards in the main text, explain how non-convex / curved or multiple-intersection faces are triangulated without self-intersection, and bound the risk of false branch merging from the relative threshold 1e-8.
4. **Broader evaluation; adaptive against uniform (Sections 2.5, 6.3, 9; pp. 11–12, 28–31, 42–43).** Include at least one quantitative comparison with an established continuation or set-based / root-finding library (e.g. BifurcationKit.jl or IntervalRootFinding.jl) on a shared benchmark, report two-sided distances beyond the peak example, and test a higher-dimensional (n >= 4) or disconnected manifold in adaptive mode.
5. **Table/text discrepancies and typesetting defects (Tables 2 and 3, Section 8.2; pp. 12, 30–31, 39–41).** Fix the misaligned entries in the third peak row of Table 3, reconcile 1e-4 against 9.8e-4 for the sphere, check the needle description in Table 2, and repair the broken symbols in the PDF.

## Minor comments

1. Package name (abstract, Section 9, Data availability; pp. 1, 41, 47): no space inside `MultiDimensionalBisectionMethod`; fix "version 1.0.0 the of Julia package" on p. 47.
2. Parameter symbols (Section 8.2, Appendix B; pp. 39–40, 49–51): one set of symbols for the oscillator (delta against d, omega against w) in text, equations, code and figure labels.
3. Figure legibility (Figs. 1, 4, 9, B.1; pp. 7, 15, 29, 51): remove overlapping text / legends (bottom-right panel of Fig. 4), crisp axis labels and units.
4. Timing methodology (Section 9, pp. 42–43): report median / mean and spread besides the minimum.
5. Scope of the delayed-oscillator example (Section 8.2, Appendix B): since the abstract and Section 1 highlight time-periodic delay systems (machining chatter, monodromy matrices) as a primary motivation, say why an autonomous / forced delay equation was used and how the workflow generalizes to periodic systems.

## 8. Recommendation

**Major revision.** The manuscript addresses a practical engineering computing problem — extracting implicitly defined curves, surfaces and constraint-bounded regions of expensive black-box functions without derivatives or starting points — and pairs a transparent discussion of the limitations with a well-structured open-source implementation. Before publication the author needs to fix several mathematical / typesetting issues in equations and tables, clarify the behaviour of underdetermined / ill-conditioned fits and of the reconstruction for several equations and mixed sizes, investigate the unexplained tolerance overshoot on the D-curves, and provide stronger comparative context and two-sided accuracy metrics.
