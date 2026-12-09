# Round 1, referee 1 (numerical methods) - internal agent review of commit 00a9d3c

REFEREE REPORT

Manuscript: "Adaptive multi-dimensional bisection method for implicitly defined manifolds of black-box functions" (D. Bachrathy), submitted to Advances in Engineering Software.
Reviewed: the 52-page review PDF built 2026-12-09 14:44 and the package sources at commit 00a9d3c (branch v1). Locations are given as page / line number of that PDF.

---------------------------------------------------------------------
1. SUMMARY OF THE SUBMISSION

The paper describes the multi-dimensional bisection method (MDBM) for m equations in n >= m parameters with k inequality constraints, using function values on the corners of recursively halved boxes. Each box gets a least-squares linear model (Eq. 4), a representative point (minimum-norm solution, Eq. 5) and is kept if that point lies in a p-norm ball of radius 1+eps (Eq. 7). An optional quadratic fit on a 4^n halo stencil improves the points (Eq. 8). Constraints are handled by a small active-set least-distance problem (Eq. 9). The part declared as new is an adaptive refinement with boxes of mixed size, driven by a parent-child comparison of linear models (Eq. 10), an "inherited error" safeguard and 2:1 grading. A reconstruction builds simplices from points on nested faces (Eq. 13), with claimed gap-free treatment of mixed sizes, and a curved (Bezier) form with a second-difference correction of the points (Eqs. 14-15). A Julia implementation is described, with cost measurements against full-grid evaluation, a box-counting-dimension estimate and a delayed-oscillator example.

The paper is clearly written, most formulas are correct (I re-derived them, Section 5 below), and the evaluation counts I re-ran reproduce exactly. Several limits are stated honestly. The weaknesses are in the justification and validation of the adaptive part, in several overstated robustness claims, and in the positioning against the literature.

---------------------------------------------------------------------
2. RECOMMENDATION: MAJOR REVISION

Three main reasons:

(R1) The main new contribution, the error indicator and adaptive refinement, is heuristic, is validated on four scalar (m = 1) closed-form problems only, and has two demonstrable defects: it depends on the units/scaling of the parameters (M3) and it ignores the conditioning of the system for m >= 2 (M4). The presentation of Table 2 hides a case in which adaptivity costs 4.3 times more than uniform refinement for the same error (M6).

(R2) Several claims of robustness and accuracy are stated more strongly than the evidence allows or are contradicted by my runs: "all branches", "no point with a negative constraint", non-equidistant ticks, noisy data, "any dimension", default acceptance tolerance in n >= 5, third order (M1, M2, M7, M8, M10, M12). One table row is internally inconsistent and does not reproduce (M9).

(R3) Prior work is covered by 14 references; the literature on adaptive refinement / a-posteriori indicators, on isosurface extraction beyond marching cubes, and on continuation software is missing from the paper, and the only numerical baseline is the full grid (M11, M13).

None of this is fatal: the method is useful and the software is real. But the paper must separate what is proven, what is measured and what is hoped for.

---------------------------------------------------------------------
3. MAJOR COMMENTS

M1. No statement of what is guaranteed; "all branches" is overstated; order 1 is not a sign-change method.
Locations: abstract; p.4 l.48-50; p.4 l.58-61; p.6 l.98-99; p.11 l.165-170; p.15 l.231-233; p.44 l.752-755.
(a) The paper says "what is detected is a sign change, not a root" (l.60-61, l.98-99). This is true for order 0 only. With the default order 1 the test is Eq. (7); a sign change is neither necessary nor sufficient (in the code `requiresignchange=false` is the default). A box with corner values (0.1, 0.1, 1, 1) and no sign change is accepted (xi* = -1.22), and boxes with a sign change are dropped.
(b) Verified example of the latter: f = xy - 0.05 on the single initial cell [-1,1]^2. The corner signs are (+,-,-,+), the fitted gradient vanishes, the cell is dropped, and after 5 steps with default settings the result is empty. Order 0 returns 62 boxes. The paper presents the default as "robust" (Table 4).
(c) p.11 l.168 says the symmetric saddle box "is not kept by order 1". In the reviewed code a box with f-bar = 0 and g = 0 exactly (f = xy on [-1,1]^2) IS kept, with point xi = 0 ("an equation that is identically zero in the linear model puts no condition"). Text and implementation disagree, and the rank test (determinant of the normalised Gram matrix > 1e-12) is not described.
(d) "obtain all branches" (l.49-50, l.753) contradicts l.124-126 and l.756-757. "nothing that continues the solution is missed" (l.232) is wrong as stated: the candidate still has to pass the selection rule.
(e) Zeros of even multiplicity and tangential contacts (f >= 0 touching zero) are invisible to every variant; this is nowhere said explicitly.
Request: give a precise statement, e.g. under a bound on the second derivatives relative to h every box intersected by S is selected, or call the selection heuristic. Add the failure cases (b), (e) to the limits. Reconcile (c). Remove "all branches".

M2. Acceptance region (Section 3.3, Eq. 7, p.12 l.183-185).
I re-derived the bound: for a hyperplane that cuts [-1,1]^n, sup ||xi*||_inf = (sqrt(n)+1)/2, attained for g = (1,a,...,a), a = 1/(sqrt(n)+1). The statement and its sharpness are correct. However:
(a) The bound is for p = infinity; the default is p = 20, whose ball is strictly smaller. For n = 4 the default eps = 0.5 is exactly at the limit.
(b) For n = 5 and 6 the required eps is 0.618 and 0.725, above the default, although the paper targets n up to 5-6 (p.4 l.51-52) and Table 1 contains n = 5 and 6. Verified: in n = 5, for 20 tilted hyperplanes on a 4^5 mesh, 634 of the 10 125 cells that are cut by the plane are not kept. The lost pieces are small corner cuts (< 0.01 % of the plane in a Monte-Carlo sample), but they are holes in the cover, and the closedness of the reconstruction in n >= 5 is untested.
(c) The restriction "for one equation" is unnecessary. If a flat F of any codimension meets the box at p and q is its point closest to the centre, F lies in the hyperplane through q normal to q, which also contains p; so the same bound holds for every m. The author may want to state this.
(d) The bound concerns the box's own fitted flat, not the true solution set. Say so.
Request: make the default eps depend on n (or p = infinity), or state the limitation; test the reconstruction for closedness in n = 4, 5.

M3. The error indicator and the tolerance are not invariant under a change of units (Eq. 10, p.22 l.340-346; p.20 l.318-320).
Section 3.2 stresses that the point "does not depend on the units of the parameters" (p.10-11 l.160-161). Eq. (10) then divides by ||grad_x f_i||_2 in physical units, i.e. it adds squares of derivatives with respect to parameters of different units, and eta_abs is a Euclidean distance in that mixed space. In Appendix B the three axes are 1/s^2, 1/s^2 and rad/s.
Verified on the paper's own test curve (12), eta_abs = 1e-4, same settings as Table 2:
- x unchanged: 3 390 evaluations, levels 5-7;
- x multiplied by 10 (or 1000): 5 041 evaluations, levels 5-8;
- x multiplied by 0.001: 188 evaluations, levels 1-3, largest error 0.105 in the original units.
For the circle with x multiplied by 100: 4 017 instead of 2 581 evaluations, levels 6-9 instead of uniform 6.
A user with spindle speed in rpm and depth of cut in mm gets a mesh that depends on that choice.
Request: define the indicator in the local coordinate, or with user-supplied scales per axis (default: the range of the axis), or state prominently that the parameters must be made dimensionless and comparable. Report the scaling used in Appendix B.

M4. For m >= 2 the indicator ignores the conditioning of the system (Eq. 10).
eta^2 = sum_i (Delta_i / (4 ||grad f_i||))^2 is the root-sum-square of the distances to the individual zero sets. The distance to their intersection is larger by a factor of order 1/sin(angle between the gradients). A consistent form would be || G (G^T G)^{-1} Delta || in the chosen metric.
Verified: f = (s, cos(a) s + sin(a) t) with s = y - 0.2, t = x - 0.3 - 0.2 cos 3z, same solution curve for every a, eta_abs = 1e-3, neighbour check after every step:
angle 90 deg: error / eta_abs = 0.88; 30 deg: 0.95; 10 deg: 7.8; 3 deg: 46 (refinement stops at level 1 with an error of 4.6e-2).
Nearly parallel gradients occur at folds and near double roots, which are of interest in stability charts.
Request: correct the indicator or state the restriction, and add m >= 2 problems with measured errors to Table 2. At present the adaptive part is validated quantitatively on scalar problems only; Appendix B uses it for m = 2 without any error measure.

M5. The indicator is a heuristic and should be presented as such (p.22 l.346-348; p.27 l.423-426; p.24 l.373-375).
(a) The factor 1/4 is exact for a pure quadratic along one axis (I checked: Delta = a, child error a/4). For a mixed term f = xi_1 xi_2 I get Delta = 3/4 and a child model error of 1/4, so eta underestimates by 25 %. There is no reliability or efficiency statement.
(b) The achieved error exceeds the tolerance in the paper's own runs (1.25x and 1.6x), and is 0.31x for the circle. Report the effectivity index (error / eta) for all runs and say that eta_abs is not a bound.
(c) "The rule changes the path and not the result" (l.373) is generalised from one test. With grading, inherited error and parent-less boxes from the neighbour check, path independence is not obvious. Prove it or restrict the sentence to the test.
(d) Ablation is missing. Fig. 11c gives 2 883 evaluations and error 1.3e-4 with grading alone; the default (grading plus inherited error) needs 3 390 evaluations for the same error (Table 2). The inherited-error safeguard therefore costs 18 % here without measurable benefit. Give evaluations and errors for the four combinations on all test problems and justify the default.

M6. Table 2 and the claim "nothing is lost by switching it on" (p.26 l.417-419; p.27 Table 2).
Sphere, eta_abs = 1e-3: adaptive 70 623 evaluations, error 9.8e-4. Uniform with 4 steps: 16 581 evaluations, error 1.02e-3 (my run: 1.0195e-3). The adaptive run refines 22 800 of 22 856 boxes to level 5 and leaves 56 at level 4, which set the largest error. It therefore costs 4.3 times more than uniform refinement for an error that is 4 % smaller. The table's rule ("smallest r that reaches at most the same error") selects r = 5 and prints a ratio of 1.0. The sentence at l.417-419 is not supported by this row.
More generally:
(a) The ratios depend on where the tolerance falls relative to the whole steps of the uniform refinement (the paper admits this for the favourable rows, l.421-423). Replace the table by work-precision curves (error against evaluations) over many tolerances for both strategies.
(b) The error is that of the points of the n-cubes, which, by l.191-192, the reconstruction does not use. It is also one-sided: lost pieces are not penalised. For an adaptive method the relevant quantity is the two-sided (Hausdorff) distance between the reconstruction and the exact set.
(c) The abstract's "two to three times fewer evaluations" rests on two problems.

M7. Constraints: "No point with a negative constraint" (abstract; p.17 l.260; p.43 l.728-730).
The point satisfies the linear model of the constraint, not the constraint. Verified: circle x^2+y^2 = 4 with the constraint 1-(x-2)^2-(y-0.3)^2 >= 0, 5 uniform steps: one n-cube point has c = -3.4e-4. The paper itself says that for a curved boundary the result is off by the discretization error (p.19 l.292-294); the absolute statements must be qualified accordingly.
Further:
(a) Table 1: say whether "min c" is the true or the interpolated constraint; give the solution sets of rows (4,2,1), (5,3,2), (6,5,2), the cube sizes and the number of steps per row. The rows for n = 5 and 6 (442 and 98 boxes, no error measure) are not evidence of accuracy.
(b) The classification assumption (l.265-266) is the same "thin part" problem as for equations, but an infeasible box is discarded before f is evaluated; say whether the neighbour check can recover it.
(c) Describe the release criterion as the sign of the multiplier, and the termination (the code caps the iteration and then tests feasibility); say what happens for dependent constraint gradients.
(d) Eq. (10) sums over "the active constraints"; the code sums over all constraints whose sign changes in the box.

M8. Non-equidistant ticks are allowed (p.7 l.102-103; p.46 l.786-788) but never tested, and they break two parts.
Verified on the circle with ticks [-2, -1.2, -0.1, 0.7, 2]:
- Order 1, largest point error for 3...8 steps: 4.1e-3, 5.8e-3, 9.6e-4, 8.7e-4, 1.3e-5, 1.4e-4. Not monotone. The outliers are points accepted outside their n-cube across an initial tick; the implementation maps them with the width of the neighbouring initial cell. Eq. (6) evaluated with the box's own sizes gives 3.0e-3, 7.9e-4, 2.0e-4, 5.1e-5, 1.3e-5, 3.2e-6 (clean second order). So the code does not implement Eq. (6) there.
- Order 2: 1.3e-2, 6.0e-3, 1.7e-3, 7.5e-4, 6.6e-4 for 3...7 steps: worse than order 1 and far from third order, because the stencil {-3,-1,1,3} is not equidistant across an initial tick while the averages of Eq. (8) assume it.
- Eq. (15) with d = (f_-1 - f_0 - f_1 + f_2)/2 also assumes equal spacing (the code uses divided differences; the paper should give that formula).
Request: fix and test, or restrict orders 1 (outside points) and 2 to equidistant ticks.

M9. Reconstruction: unsupported generality, an undefined step for m >= 2, and an inconsistent table row (Section 7; p.29-31; p.35 Table 3).
(a) For m >= 2 the paper does not say when a lowest face "carries a point". In the code it is: Newton from the linear-fit root converges to a point inside the face (tolerance 1e-13). A multilinear system can have more than one root in a face (two for m = 2); only one is found. Newton has no safeguard. The parity argument that would guarantee closed curves (the zero set of the n-linear interpolant has an even number of end points on the boundary of the box) needs all face roots. None of this is discussed.
(b) "in any dimension and for any level difference" (p.31 l.497-499) and the abstract's "without gaps" rest on six tests with n <= 3, two of them adaptive. Give a proof sketch or restrict the claim.
(c) Table 3, row "curve sphere ∩ plane": 638 points and 660 segments with no open end. A simple closed polygon has as many vertices as edges; 22 surplus segments mean branch points or loops. Running the problem of the benchmark script (norm - 1, z - 0.3x; 5 steps) at the reviewed commit I obtain 540 n-cubes (as in the table), 572 points, 572 segments, every vertex of degree 2, one component. The printed row is stale or wrong.
(d) "Open ends" and the Euler number do not detect pinch points (Fig. 12b configuration on a surface) or doubled simplices. Add vertex-degree / manifoldness checks.
(e) p.30 l.485-487: "the corner values cannot tell the two apart". The asymptotic decider (Nielson and Hamann, 1991) makes a consistent choice from the bilinear interpolant, which the paper already uses for m = 2. Either use it or cite it and explain the choice.
For the record: I could not provoke an open end in 160 runs of sphere ∩ random plane (1-4 steps) nor on Viviani's curve (tangential intersection, double point), on a symmetric and a shifted mesh. The construction is more robust than the paper documents.

M10. Curved form and corrected points (Section 7.4; p.34 l.540-563; p.44 l.742-744).
(a) I re-derived Eq. (15): for a quadratic along an edge, f - linear interpolant = -(d/2) t(1-t) with d as defined; the completed model is exact for quadratics. For a cubic the remaining term is t(t-1/2)(t-1) times the third difference, hence third order. Correct.
(b) Evidence for "third order": one torus (function and radii not given), three mesh sizes, ratios 14.5 and 8.1. Evidence for "fourth power of h" (l.556-557): no data in the paper. My run on the quadric sphere gives 3.5e-5, 2.5e-6, 1.7e-7 for h = 0.25, 0.125, 0.0625 (orders 3.8, 3.9), which supports it; print such a table.
(c) "mean distance becomes 60, 160 and 450 times smaller": the factor grows by 2.7-2.8 per halving, not by 2 as third against second order implies. Explain.
(d) The conclusion "correct the reconstructed points from second to third order" needs its conditions: equidistant interior, examined neighbours, smooth f, no constraint boundary. On adaptive meshes and at the border the largest error stays second order (l.558-560).
(e) Missing definitions: how d_j is "interpolated between the edges"; that the model at a point is the mean over the boxes sharing it; that one-sided second differences are used when only one outer value exists; that two Newton steps with a step limit are taken; in which coordinates the projector P_a is formed (the code uses initial-cell units, so for d = 2 the control points depend on the cell aspect ratio).
(f) The result is C0 only (1.7 deg at h = 0.25). Say so next to "curved form".

M11. Relation to prior work and novelty (Section 1, p.3-4 l.33-50; reference list of 14 items).
(a) Adaptive refinement, the declared main result, is presented without any reference: a-posteriori indicators and marking (Babuska and Rheinboldt 1978; Dorfler 1996 - the "by count" and max-based rules of Eq. 11 are the fixed-fraction and maximum strategies), h-h/2 (parent-child) estimators, 2:1 balancing of quadtree/octree meshes.
(b) Isosurfaces: "marching cubes treats one scalar equation sampled on the complete grid" ignores surface-following polygonizers that evaluate only near the surface (Bloomenthal 1988), dual contouring on octrees (Ju et al. 2002), isosurfaces in any dimension (Bhaniramka, Wenger, Crawfis 2004), the asymptotic decider, adaptive crack-free extraction that works face by face (cubical marching squares, Ho et al. 2005, to my recollection), and subdivision with topological guarantees (Plantinga and Vegter 2004; Snyder 1992; Lopes, Oliveira and de Figueiredo 2002 for adaptive polygonal approximation of implicit curves - I am fairly but not fully sure of the last citation). The reconstruction of Section 7.1 (one point per cell, face, edge; simplices along chains of nested faces) is close to these constructions; the difference must be argued.
(c) Continuation: only Henderson and Allgower-Georg. The tools engineers actually use (AUTO, MATCONT, DDE-BIFTOOL, COCO, BifurcationKit), homotopy continuation, cell mapping (Hsu) and GAIO are absent. The file references.bib in the repository contains entries for most of these (Ju2002, Bhaniramka2004, Doedel1991, Dhooge2003, Engelborghs2002, Dankowicz2013, Veltz2020, Dellnitz2001, Hsu1987, Sommese2005, Breiding2018, Chabert2009, Moore2009), none of which is cited. Tracing of isomanifolds from a black box in R^d (Boissonnat, Kachanovich, Wintraecken, about 2021) may also be relevant; I am not certain of the exact reference.
(d) p.3 l.36-38: interval methods "cannot handle noisy or uncertain function values". The cited [3] is set inversion for bounded-error estimation, i.e. exactly uncertain data. Reword: they need an inclusion function.
(e) The "tabulated comparison of the related methods" is in a supplementary document in the repository (p.5 l.70-72) that is not part of the submission. A comparison that carries the novelty claim (l.47-50, l.752-755) belongs in the paper.

M12. Noisy, measured and non-smooth functions (p.3 l.36-38; p.4 l.58-61; p.9 l.140-141; Section 8.2).
The paper claims applicability to noisy or measured data and gives no experiment.
Verified: circle with bounded noise of amplitude 1e-3. Uniform refinement, order 1: the number of boxes at steps 9, 10, 11 is 5 591, 12 383, 33 606 against 5 448, 10 832, 21 664 without noise; the growth per step goes from 2.0 towards 4 once h falls below noise / |grad f|, so the cost becomes area-like and the dimension estimate of Eq. (17) is meaningless. Adaptive refinement with eta_abs = 1e-4 does not terminate: after 14 steps 6 117 of 9 438 boxes are still above the tolerance (largest level 12). The point error saturates at 1.5e-3.
Also, the flagship example uses 1 - |mu_1| (a spectral radius, i.e. a maximum, with kinks) and p.36 l.583 uses -max Re lambda, with order 1 and the adaptive indicator, although order 0 is recommended for non-smooth functions (Table 4). Behaviour at kinks (first-order error, refinement down to the tolerance) is not analysed.
Request: a stopping rule tied to the noise level and an experiment, or withdraw the claim; report the level distribution at the kinks of Fig. 15.

M13. Experiments: baseline, breadth, reporting (Section 9; Appendix C; p.40 l.655-680).
(a) The only baseline is the full grid, the method with the worst possible scaling. There is no comparison in evaluations with continuation from a seed, with a surface-following polygonizer, with an interval/subdivision code on the closed-form tests, or with the previous MDBM (time only, l.667-669).
(b) All test functions cost 3-16 ns. The one expensive function (26x26 eigenvalue problem) has no timing. The motivating claim (expensive black boxes) is therefore extrapolated from a cost model.
(c) Hardware, Julia version, number of repetitions and scatter are not given ("best of repeated runs", "a processor with six cores"; p.41 l.695 mentions 8 threads).
(d) Table C.2: the full grid was not run for 90 microseconds (l.864-865), yet l.678-680 and l.750-751 say the method "scales as the function evaluations themselves do" above 0.1 ms. The measured 4.7-4.9 (6 threads) and 5.6-6.3 (12 threads) are below the grid's 5.2-5.6 and 6.4-7.2 at lower cost. Measure or soften.
(e) The adaptive runs (selection by count, rho = 1/2) proceed in many small batches; Table C.2 shows the consequence (peak: 2.4-2.6 at 8.7 microseconds against 3.4-3.7 for the sphere). Discuss the trade-off between rho and parallel efficiency.
(f) d = 0 (isolated roots) is declared included (p.6 l.96-97) and compared in words with [10, 11], but there is no example.
(g) The defaults of the solver (selection `:minmax`, rho = 1) differ from the settings of all adaptive experiments (`:count`, rho = 1/2) and appear neither in the text nor in Table 4.

M14. Order 2 (Section 3.4, p.13).
I verified the orthogonality relations and the normalisations 5, 16, 25, and reproduced third order on the circle with equidistant ticks (orders 3.2, 2.9, 2.8, 3.0). Open points:
(a) The stencil has 4^n points (1024 for n = 5). "29-57 % more evaluations" is for n <= 3; give the figure for n = 4, 5 or restrict the statement.
(b) The halo lies outside the bracketing boxes. This contradicts the abstract ("on the corners of recursively halved n-cubes") and, as far as I can see in the code, f is evaluated at halo points without a feasibility test, against p.17 l.257-258.
(c) At the border of the domain and (presumably) next to boxes of other sizes the order-1 point is kept, so the largest error is second order as soon as the solution reaches the border. The measured 2.95-3.04 are for closed sets in the interior.
(d) The purpose is unclear. The reconstruction does not use the n-cube points (l.191-192), and Section 7.4 obtains third-order points without any additional evaluation. The two mechanisms are never compared. Either show a use case where order 2 wins or shorten the section.

M15. Reproducibility of the reviewed state.
The data-availability statement points to a repository; the package version is "1.0.0-DEV". Cite a tagged, archived release (DOI). The supplementary document should be submitted. Given the declared AI assistance in writing the software, a sentence on how the implementation was validated (what the test suite covers) is appropriate. The mismatches found above (M1c, M7d, M8, M9c) show that text, tables and code were not frozen together.

---------------------------------------------------------------------
4. MINOR COMMENTS

m1. Abstract and p.42 l.721-722: "fifteen years" - [2] is from 2012; give the basis.
m2. p.5 l.78: "it cannot diverge" holds for 1-D bisection; no analogue is claimed or true for the n-D method. Say so.
m3. p.6 Eq. (1): for m = 0 the set is a region; "bounded by c_l = 0" and the role of the border of Omega should be stated once.
m4. p.6 l.99-101: "filtered afterwards by the magnitude of the corner values" - no procedure or example is given; with order 1 the behaviour at a pole is not described.
m5. "n-cube" denotes boxes with unequal edges h_j; "box" or "cell" would be accurate. "side", "face", "facet", "lowest face", "half size" are used without definition (p.28-30).
m6. p.7 l.110-123: the algorithm has no pseudo-code and no termination rule for the adaptive loop (maximum number of steps, level limit 40).
m7. p.9 Eq. (3): non-strict inequalities count a zero as both signs; p.28 l.461 counts it as positive; p.30 l.470-472 replaces it by a tiny positive value. Use one convention. "Safe selection" should stay in quotation marks and be explained: an even number of crossings of an edge is missed.
m8. p.9 l.146-147: the design matrix is called T and the transpose is also T ("T^T T"). Rename.
m9. p.10 Eq. (5) against p.32 Eq. (14) and p.34 l.548: gradients are columns of G in one place and rows of A in the other (A = G^T). Use one symbol.
m10. p.10 Eq. (5): state the rank condition and the numerical test.
m11. p.11 l.161-164: the max-norm point is unique only if no component of g vanishes.
m12. p.11 l.166-167: corner values (+,-,-,+) also arise from two branches that do not cross.
m13. p.12 l.186-188: "as accurate as the points inside" - the extrapolated model error grows like (1+eps)^2; "of the same order". The reference to Section 3.4 for the h^2 behaviour points to a measurement (Fig. 5), not a derivation.
m14. p.13 l.201-202: the notation <.> (mean over the 4^n stencil points) is not defined.
m15. p.13 l.208-210: give the measured orders per problem in a small table.
m16. p.16 l.244-246: "about l/h sweeps" - state that this holds for the sign-change mode in which a front advances one box per sweep.
m17. p.17 l.262-264: boxes with c_l = 0 at corners are not covered by the three classes as written.
m18. p.19 Table 1: "+0.00 %" and "-0.00 %"; p.19 l.294: say to which row 1.2e-2 belongs.
m19. p.20 l.304-308: the test problem (cheap disc, expensive lobed curve) is not defined.
m20. p.20 l.321-324: give the formula of indicator (a) and of indicator (b).
m21. p.22 Eq. (10): write out the parent model in child coordinates (g^p = g_parent / 2, f-bar^p = f-bar_parent ± sum g_parent,j / 2). Explain why the maximum is taken over the box and not over the acceptance region (points up to 1.5 half sizes out are accepted).
m22. p.22 l.357: say whether eta_parent is the raw or the already inherited value (the code is recursive).
m23. p.24 Eq. (11): say that boxes without a parent (infinite indicator) are always selected and are excluded from N, min, max, mean; treat ties.
m24. p.25 l.393: name the norm of "within 1 + eps_p half sizes" (the code uses the p-norm of the minimum-2-norm point).
m25. p.25 l.395-400: list the six tests.
m26. p.26 l.413-414: |f| / ||grad f|| is a first-order estimate of the distance; exact only for the circle and sphere in the square-root form.
m27. p.27 l.424-426: the run with eta_abs = 1e-2 is not in Table 2. I confirm the value (1.6e-2).
m28. p.28 l.437-439 criticises sliver triangles of the classic connection; the quality of the new triangles is not reported. In my run of the sphere (5 steps) the triangle areas range from 3.8e-8 to 1.8e-4 (median 9.2e-5). For the curve sphere ∩ plane on the symmetric mesh the shortest segment is 4.5e-12, a product of the 1e-12 convention; downstream users should be warned.
m29. p.29 Eq. (13) and l.464-466: give the stopping rule of Newton's iteration and what happens on failure.
m30. p.30 l.470-472: the perturbation is relative to the largest magnitude over all evaluated points; with a pole in the domain it is not tiny.
m31. p.30 l.481-483: the orientation rule is for hypersurfaces (m = 1); say what "oriented" means for d = 2 in n > 3.
m32. p.32 l.515-517: give the relative errors (3.080 is -1.96 %, 3.1399 is -0.054 %).
m33. p.33 l.536-538 and p.34 l.557-558: say how the angle between neighbouring pieces is measured.
m34. p.35 Table 3: domains and initial meshes are missing. According to the benchmark script the cross xy = 0 is run on a mesh shifted off the crossing point (-1.05:0.5:1.0); this matters for the result and must be in the paper.
m35. p.35 l.576-577 (0.18 s, which I reproduce: 0.178 s) against p.40 l.668-669 ("less than 0.1 s" for "connecting the points" of the same problem): say that these are different operations.
m36. p.37 Eq. (16) and p.38 l.608-609: for this autonomous system "monodromy matrix" is the one-step transition matrix of the semi-discretization; say so, and whether its spectral radius or that of the map over the delay is used.
m37. p.38 l.620: "resonance at delta ≈ 2". With Omega = 1.3 rad/s the resonance lies on delta = Omega^2 + b cos(2 pi Omega) = 1.69 - 0.31 b; Fig. 15 shows the peak near delta ≈ 1.7.
m38. p.40 l.660-662 and Table C.1: say that the break-even excludes the contouring time of the grid and whether the MDBM time includes the reconstruction. I recomputed the overhead per evaluation (0.83-2.2 microseconds), the fractions 0.07-6 % and the grid sizes; they are consistent.
m39. p.40 l.672-673: p (threads), c (cost) and s (bookkeeping) collide with p of the p-norm, the constraints c and the side data s.
m40. p.41 l.692-693: the dimension of the Julia set of z^2 - 1 "is known [2]" - cite the primary source (I believe McMullen, Amer. J. Math. 1998). State the function that is zeroed and that N_r counts boxes with a sign change, which is not the box count of the set.
m41. p.41 l.700-703: the Mandelbrot run is not described.
m42. p.44 l.736-737 ("2.9-3.0 and 1.8") against the abstract ("two to three times").
m43. p.46-47 listings: explain the second argument of solve! in the adaptive calls (maximum number of steps); the listing says `:snap`, the text "moving".
m44. p.48 l.843-844: "six separate curves ... (the sixth only touches a corner)" - say which and how it is counted.
m45. p.49 l.855-858: the maximum goes 0.112, 0.070, 0.029, 0.015 (not halved in the first step); the statement holds for the mean.
m46. p.49 Table C.1: in three parameters the grid column contains no surface extraction, so the two columns do not deliver the same product; say so in the text as well as in the caption.
m47. Figures: the lettering inside Figs. 2, 4, 5, 9, 10, 11 and 14 is far too small at print size (the legend of Fig. 4 and the explanatory lines under Figs. 2 and 9 are unreadable). Fig. 5: tick labels such as 10^-2.5 and overlapping labels in the top right panel. Fig. 15: the white mesh lines are invisible, so the difference between (a) and (b), which is the point of the figure, cannot be seen. Fig. 14: no scale or colour meaning.
m48. Reference [4]: check version and year.
m49. p.5 l.70-72: the supplementary document is cited as a source of derivations; whatever the paper relies on must be in the paper.
m50. Table 4 (p.43): add the default selection rule and rho, and the dependence of eps on n (M2).

---------------------------------------------------------------------
5. CHECKS ACTUALLY PERFORMED

A. Re-derivations by hand (all confirmed unless noted)
- Eq. (4): orthogonal design, T^T T = 2^n I, gradient = half the difference of the face means.
- Eq. (5), (6): minimum-norm solution; scaling 2/h_j.
- p.12 l.183-185: eps >= (sqrt(n)-1)/2 for p = infinity, sharp; extension to any m (M2c).
- Eq. (8): orthogonality on {-3,-1,1,3}^n and the factors 5, 16, 25.
- Eq. (10): maximum of the model difference at a corner; factor 1/4 exact for an axis-aligned quadratic, 25 % low for a mixed term (M5a).
- Eq. (11): behaviour for rho = 1.
- p.21 l.330-332: corner values (1,0,0,-1) for the disc.
- Eq. (13), (14): interpolant; projector; agreement with the PN-triangle control point.
- Eq. (15): exact for quadratics; cubic remainder t(t-1/2)(t-1).
- Eq. (17), Eq. (B.1) from Eq. (16); resonance location (m37).
- Tables: ratios of Table 2; Euler numbers of Table 3 (V - E + F = 2 for both surfaces); inconsistency of row 3 (M9c); percentages, overheads, grid sizes and break-even values of Table C.1; speed-ups quoted from Table C.2.

B. Runs with the package at commit 00a9d3c (short scripts, each under one minute)
Reproduced exactly: Fig. 2 (48 boxes, 20 points outside); Table 2 circle (2 581; 3.1e-5), peak (1 212 / 9.2e-4; 3 390 / 1.25e-4; uniform 4 865 / 5.0e-4 and 9 721 / 1.25e-4; coarse run 1.6e-2), sphere (16 581 / 1.02e-3; 70 823 / 2.5e-4; adaptive 70 623 / 9.8e-4 with 56 boxes left at level 4); Table 3 circle (700 / 1 016 / 1 016), sphere (23 048 / 76 922 / 153 840, no open end, 0.178 s), peak (936 boxes); Section 7.4 sphere (3.5e-5 against 2.3e-2 at h = 0.25, order 3.8-3.9); disc region 596 boxes at 1e-3; order-2 convergence on equidistant ticks.
Not reproduced: Table 3 row 3 (572 / 572 instead of 638 / 660).
New findings: scaling dependence (M3); nearly parallel gradients (M4); xy = 0.05 lost by order 1, xy = 0 kept contrary to the text (M1); n = 5 cut cells not kept (M2); negative true constraint at a returned point (M7); non-equidistant ticks (M8); noise (M12); spread of triangle areas and near-zero segments (m28).
Tried and not found: open ends for two equations in three parameters (M9, last paragraph).

C. Read in the code to compare with the text
Selection and rank test, active-set iteration, indicator and inheritance, selection rules and grading, neighbour check, halo stencil, face points and Newton iteration, mixed-size treatment, cutting, second differences and Bezier construction.

D. Only suspected, not verified
- Failure of the reconstruction when a lowest face contains two roots (M9a).
- Evaluation of f at infeasible halo points with order 2 (M14b): read in the code, not run.
- Path independence of the final adaptive mesh (M5c): neither proven nor refuted.
- Several literature items are cited from memory; those I am less sure of are marked in M11 and m40.
- I did not run the long benchmarks (thread scaling, Julia set, storage comparison, previous version), did not check the torus numbers, the needle rows of Table 2, Table 1, the predictive-refinement percentages or the delayed-oscillator numbers, and did not read the supplementary document.

E. Note on the reviewed material
While I was working, the working tree of the repository was changed by someone else (source files rewritten at about 15:01; `MDBM_Problem` no longer defined; appendix.tex modified after the PDF was built). I changed nothing in the repository. All runs listed above refer to commit 00a9d3c: the earlier ones were made while the sources still equalled that commit, the last two (Section 7.4 and sphere reconstruction) on a read-only export of that commit. My scripts t1.jl to t7.jl and the export are in C:\Users\BACHAR~1\AppData\Local\Temp\claude\s\980450622855\scratchpad\referee1\ .
