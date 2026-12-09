# Review round 2 — Gemini, referee G2 (engineering user)

- Date: 2026-12-09. Reviewer: Google Gemini (web app, mode "Auto").
- Conversation: https://gemini.google.com/app/5754d52117bace13
- Input: `paper/manuscript/main.pdf` (56 pages, compiled 2026-12-09 after review round 1); the supplement was not given.
- Role asked for: independent, critical referee for *Advances in Engineering Software*; background mechanical engineering and applied dynamics (chatter, stability lobes, delay differential equations, semi-discretization, stability charts, parameter studies with expensive simulations); a potential user, not a numerical analyst.
- The report is reproduced in the referee's wording; formulas that the web page returned in garbled form are written in plain text. The referee read the text layer of the PDF, in which several mathematical symbols were missing at that time (see `round2_response.md`).

## 1. Value to an engineer and clarity of the pitch

For an engineer who studies stability charts, bifurcation boundaries or regions defined by black-box routines (eigenvalue / monodromy solvers, iterative simulations), the paper offers a derivative-free, grid-based method that evaluates the functions only at the corners of recursively halved n-cubes instead of the full grid. Two capabilities stand out:

- finding disconnected components and regions without seed points: unlike predictor–corrector continuation (AUTO, MatCont, DDE-BIFTOOL, COCO, BifurcationKit) no starting point is needed on every branch or island, provided the initial mesh resolves the feature;
- constraint handling, side data and simplex reconstruction: ordered constraints (cheap bounds before expensive stability checks) skip the expensive calls in infeasible regions, the points / reconstruction are pinned to the constraint boundaries, and auxiliary quantities (amplitude, frequency) are attached to the points.

Is this clear to an engineer? Partially. The motivation (Re D(i omega) = 0, Im D(i omega) = 0, monodromy eigenvalues without closed-form derivatives) is immediately recognizable. But the tone is heavily numerical / geometric and sometimes undersells what changes in daily practice. The abstract and Section 6.3 highlight that adaptive refinement gives no gain — and can cost up to four times more — on uniform-curvature problems, while the largest practical payoff (avoiding the growth of the full grid for n >= 2, and evaluating regions only near their boundaries or where the side data vary, Section 8) comes late (pp. 38–41) and is not framed alongside the adaptive narrative. The claim that the method returns "points, curves or surfaces" and "branches without a starting point" needs sharper qualification up front: isolated points (d = 0) can be missed if they are not separated on the initial mesh, and regions (m = 0) are full-dimensional sets, not implicitly defined manifolds in the strict sense f(x) = 0.

## 2. Understandability, trust and flow

The geometric intuition of most figures can be followed, especially where a visual example precedes the general formulas. Hard parts:

**Terms used before they are defined.**

- "n-cube" is introduced on p. 6 (line 99) as an n-fold product of intervals whose edges may differ in length, but "halving" and "cube size" are used before Section 2.2 defines the local coordinate xi in [-1,1]^n, the edge lengths h_1 … h_n and the "half size" h_j/2.
- "Bracketing n-cube" is used in the step list of Section 2.3 (line 126) before Section 3 defines the selection.
- "First-order distance" and "exact gradients" appear in Section 2.5 (p. 11) before any local linear model or gradient formula (Section 3.2).
- "2:1 balancing of quadtree meshes" and Dörfler marking are mentioned in the related-methods paragraph (p. 5), while the marking rules (rho, count against mean / min / max) appear in Section 6.2 (pp. 26–28).
- "Side data" is mentioned in Table 1 (p. 4) and Section 7.2 (p. 35, "stored values") before it is defined in Section 8.2 (p. 39).
- Section 3.4 (p. 17, line 275): "whose stencil leaves or is not equidistant" has a missing symbol in the extracted text.

**Steps, formulas and figures hard to follow.**

- Sections 3.2–3.3 (acceptance region, Eq. (8)): Eq. (5) gives the minimum-norm solution xi* = -G (G^T G)^-1 fbar, and Section 3.3 jumps to Eq. (7), ||xi*||_p <= 1 + epsilon, and Eq. (8), epsilon = max(0.5, n^(1/p) …). On p. 16 (line 253) the formula reads "= max(0.5, n^(1/p) (n + 1) - 1)" in the extracted text, and on p. 15 (line 247) |xi*_j| <= (1/2)|q_j| + (1/2)||q||_2 <= (1/2)(1 + sqrt(n)) is stated without showing how the minimum-norm point of a hyperplane through q in [-1,1]^n relates to the l_p norm. An engineer who wants to verify why p = 20 and epsilon behave as claimed has to take the bound on faith (or look into the supplement, which is not in the PDF).
- Section 3.4 (order 2): the quadratic fit on {-3, -1, 1, 3}^n is summarized in a few sentences, formulas and convergence figure are in the supplement. For mixed-size grids it is not clear from the main text when the 4^n halo stencil exists, other than the remark on the fall-back to order 1.
- Section 6.1 (indicator (c), Eqs. (10)–(11)): the step from Delta_i in the local coordinates of the child to d_i = Delta_i / ||grad_x f_i||_2 and then to Eq. (11) (which seems to contain Ghat^dagger Ghat instead of Ghat^T Ghat on p. 25, line 433) is a compact jump. Why the factor 1/4 applies to a difference of linear models is explained by "a quadratic function of one variable" and "halving … divides the error of a linear model by four", which conflates the scaling of the interpolation error with the change of the model from parent to child in a way that a careful reader will scrutinize.
- Sections 7.1–7.2 (reconstruction in higher dimensions and mixed sizes): the general rule for k-faces, nested face chains and "a coarse n-cube adopts what its finer neighbours have put on its faces" is clear in 2D / 3D (Fig. 10), but dense in general and explicitly without a proof of a gap-free result. On p. 34 (line 583) a closing parenthesis seems to be missing: "(its faces of dimension k - 1 carries one".

## 3. Support for the claims; limits; initial grid and tolerance

**Cost.** Evaluation counts and ratios against uniform refinement (Table 3, Fig. 9) and against the full grid (Section 9) are well documented. But all six work–precision problems use cheap analytic functions (3–16 ns per call, p. 43). That expensive functions (0.1 ms to seconds) behave analogously in wall time is plausible from the model n_ev (t_0 + t_f / n_thr), but it is not demonstrated on a costly engineering simulation (time-periodic delay system, finite elements, shooting). And "the full grid of the same finest cube size" is a fair baseline only if a uniformly fine resolution is wanted everywhere; for local queries or continuation from known branches the full-grid contour plot is a strawman rather than the state of the art.

**Accuracy.** For one smooth equation the largest errors follow the tolerance well (ratios 0.31–1.02 in Table 3). For two equations (D-curves) the error reaches 1.3e-3 at 1e-3 and 1.9e-4 at 1e-4 (up to 1.9 times the tolerance, up to 105 of 4 629 points above it). Where no closed-form distance exists the paper uses the first-order distance ||J^T (J J^T)^-1 f|| with exact gradients (Section 2.5); in real black-box applications exact gradients are unavailable — the premise of the method — so an engineer cannot compute this error measure in practice.

**Reliability.** The author is candid that there is no convergence proof and that the indicators and safeguards are heuristics. Reliability for m >= 2 or non-smooth regimes is tested on a narrow set of smooth shapes.

**Are the limits stated honestly and early enough?** Yes: Section 2.4 ("What the method does not guarantee", pp. 9–11) is commendable (missed components on coarse meshes, selection without sign change with order 1, even multiplicity, poles / jumps, noise floor, no interval guarantee). Some limits appear late or scattered: the growth of memory and the practical limit of 5–6 parameters (p. 5 and p. 46, without memory figures in the main text); the possible four-fold penalty on uniform-curvature problems (Table 3, p. 30) and the excess of up to two times the tolerance for two equations (p. 31) appear in Section 6.3 instead of where adaptive refinement is introduced.

**Choosing the initial grid and the tolerance.** The practical rules are fragmented: initial mesh in Section 2.4 (p. 10) and Section 5.2 (p. 22), tolerance under noise (pp. 10–11), per-parameter scaling (pp. 25–26), uniform against adaptive (p. 30), semi-discretization error (pp. 41, 51). There is no single workflow that tells an engineer how to pick the initial tick spacing, rho, the selection rule and eta_abs for a new problem.

## 4. Engineering examples and comparison with practice

Most quantitative benchmarks are synthetic geometric functions — useful for verification, but an applied-dynamics referee looks for realistic problems where multi-parameter black-box evaluation hurts. The main engineering example (the delayed oscillator, Section 8.2 and Appendix B) is a textbook system, and the conclusions (p. 47) say that an example with a time-periodic delay system (regenerative chatter, milling stability lobes) is still open. For a paper pitched partly around stability charts and machining chatter in the introduction (p. 2) this is a noticeable gap.

**Check of the delayed-oscillator chart.**

- Eq. (14): x''(t) + 2 zeta x'(t) + delta x(t) = b x(t - tau) + cos(Omega t), tau = 2 pi, zeta = 0.05, Omega = 1.3 (the extracted text shows the first term as a first derivative). The prose on p. 39 (line 704) says "in the plane (d, b)" — a typo for (delta, b). On p. 40 (line 723) the resonance is written as delta ≈ Omega^2 + b cos(2 pi Omega) ≈ 1.7; with Omega^2 = 1.69 and b cos(2 pi 1.3) near b ≈ -0.1 the referee obtains about 1.66 "or similar depending on the sign convention" and asks to show how 1.7 is obtained. The forcing affects the amplitude, not the stability, which is consistent with Eq. (B.1) without forcing. All parameters are stated to be dimensionless and the axes of Figs. 11 and B.1 carry [-].
- Semi-discretization (p. 40): zeroth order [1] with r = 24 steps of length Delta t = tau / (r + 1/2), "a 26 × 26 eigenvalue problem (0.11 ms per call)". 2 + r = 26 fits a second-order scalar equation with r delayed values; since the transition matrix is not written out and only [1] is cited, the reader has to verify the size from [1] or from the code of Appendix B.
- Eq. (B.1) and the conclusions: the real and imaginary parts are correct. The conclusions of Appendix B are insightful and well grounded: comparing the independent (delta, b, omega) computation with the semi-discretized region shows how the discretization error of the model (second order in 1/r) and the tolerance of the bisection interact, and that increasing r beyond 48 stops reducing the difference once the tolerance (1e-3 to 2e-3) dominates.

**Missing comparison.** The paper admits (p. 5, p. 46) that no comparison with continuation software or interval codes was made and that only the full grid was benchmarked. For an engineer who uses MATLAB (fsolve, contour, dde23, DDE-BIFTOOL), Python (scipy, matplotlib) or Julia (BifurcationKit.jl, IntervalRootFinding.jl), one concrete comparison — even on one stability chart — showing when MDBM beats or loses against a grid with a contour / isosurface routine or against continuation would make the practical case far stronger.

## 5. Consistency of tables and figures

- Peak at 1e-4: Fig. 8c: 3 547 evaluations, error 8.2e-5; Table 3: 993 n-cubes, levels 5–8, 3 547 evaluations, error 8.2e-5; Table 4 (peak, adaptive, 1e-4): 1 513 n-cubes and 993 points. The header is "n-cubes" in both tables — needs clarification.
- Needle at 3e-3: Table 3: 3 976 n-cubes, 13 465 evaluations, error 2.5e-3; Table 4: 3 976 n-cubes, 13 626 points, 27 248 simplices. Consistent.
- D-curves at 1e-3: Table 3, Table 4 and Appendix B agree (2 036 n-cubes, 23 784 evaluations, 2 100 points, 2 094 segments, errors 1.3e-3 and 5.2e-4).
- Circle at 1e-4: Table 3: 700 n-cubes, 2 581 evaluations, error 3.1e-5; Table 4 (6 uniform steps): 700 n-cubes; matches the text on p. 30.
- Table 2, needle: sqrt(x^2 + (4y)^2 + (4z)^2) - 1 with the note "(half axes 1, 1, 1)": the half axes are (1, 0.25, 0.25). The caption has `[-2,2]"` for [-2,2]^n.
- Table 3: several rows have shifted entries: error/eta_abs and evaluations / ratio look swapped or cramped (needle at 3.2e-4 shows 2.1 and 172 000, circle at 3.2e-5 shows 0.52 and 2 600, sphere at 1e-3 shows 0.24 and 17 300, ring at 1e-3 shows 0.53 and 2 970, D-curves at 1e-3 shows 0.80 and 19 100). The layout makes Table 3 hard to read and untrustworthy without the source script.
- Figures: Fig. 4c (p. 15) has overlapping text at the bottom right (||xi*||_2 = 2.30, ||xi*||_inf = 1.84 against the legend). The caption of Fig. 6a (p. 21) has "constraintx", and the panel title shows stray characters. Fig. 11 (p. 40): colour-bar tick labels read "-0.5, -0.0, --0.5" and the axis label reads "8 [-]" for delta. Fig. B.1 (p. 51) has label glitches in the extracted text.

## 6. Structure, length, notation, language, title, abstract

**Length.** 56 pages (47 of main text, 9 of appendices and references, plus a separate supplement) is too long for a single-method paper; many sections read like a software manual and a benchmark compendium. Concrete proposals:

- shorten Sections 2–5 (the uniform baseline): Sections 2.1–2.3 and 3.1–3.2 repeat standard bisection / least-squares concepts at length; tighten by 25–30 % and keep the formulas needed for adaptive refinement, constraints and reconstruction;
- move secondary ablations and benchmark numbers to the supplement: the text says "(table in the supplement)" repeatedly and still keeps long lists of numbers (dropped n-cubes for n = 5, 6 on p. 16; nine constraint cases on pp. 21–22; safeguard percentages on p. 26; single / double / extended precision timings on p. 44); move the sensitivity numbers and secondary options (predictive refinement, the curved form of Section 7.4) to the supplement;
- trim Appendix A to a quick-start example of 10–15 lines.

**Notation.** Generally consistent, with slips: Omega is the box in Eq. (1) and is used loosely for periodic seams; h denotes both a specific edge length and a generic refinement scale; d against delta in Appendix B (code against mathematics); several symbols are missing in the text layer of the PDF (the "element of" sign in lines 121, 219, 275, 654, 669; ^n as a quotation mark in the caption of Table 2; epsilon in lines 238, 260).

**Language.** Clear and concise, with minor slips: line 412 "the error of the first" (a missing "is"); line 583 a missing parenthesis; line 878 "version 1.0.0 the of Julia package". A copy-edit is needed.

**Title and abstract.** The title is accurate for f(x) = 0 with m < n, less so for regions (m = 0); something like "Adaptive multi-dimensional bisection for black-box curves, surfaces and feasible regions" would match Sections 7–8 better. The abstract is informative and unusually honest about the trade-offs, but dense; it reads like an executive summary of every section; tighten it and say how regions fit into the scope.

## 7. Reproducibility and usability

MIT-licensed Julia package, repository, scripts for all tables and figures. Caveats:

- thread safety is the user's burden (p. 42): for legacy executables, Python / MATLAB bridges or stateful solvers this is a real constraint and deserves a clear warning and an example;
- undefined values (p. 44): how NaN / Inf / exceptions are handled, and whether this can truncate a stability boundary, should be documented clearly;
- with key tables, figures and formulas in a separate supplement, a referee cannot verify all numbers and derivations from the PDF alone.

## 8. Major comments

1. **No comparison with existing engineering / continuation / contour tools (Section 1, p. 5; Section 9, pp. 42–43; Section 10, p. 46).** Provide at least one quantitative or qualitative comparison with a standard workflow (uniform grid with contour / isosurface extraction, or continuation such as DDE-BIFTOOL / BifurcationKit.jl) on a representative problem, saying where MDBM wins (disconnected regions without seeds, no derivatives) and where continuation or 1D / 2D sweeps are superior.
2. **No time-periodic delay / realistic applied-dynamics benchmark (Section 1, p. 2; Section 8.2; Section 10, p. 47).** Either include such an example (with cost on a genuinely expensive function) or temper the framing of the introduction so that the scope matches the demonstrations.
3. **Excessive length and split between a 56-page main text and an external supplement.** Condense substantially (e.g. 25–30 pages), move secondary tables, options and listings to the supplement, and keep every core formula and claim needed to judge the paper in the main text.
4. **Table 3 alignment and "points" against "n-cubes" (Table 3, p. 30; Table 4, p. 37).** Fix the alignment; clarify why the peak at 1e-4 has 993 n-cubes in Table 3 and 1 513 n-cubes with 993 points in Table 4.
5. **Accuracy validated with "exact gradients" although the functions are black boxes (Section 2.5, p. 11; Section 6.3, p. 31; Appendix B, p. 50).** Explain how the first-order distance is evaluated in the benchmark scripts, and what an engineer can monitor as an accuracy proxy when gradients do not exist.
6. **Incomplete justification of the acceptance tolerance and of the heuristic indicator (Sections 3.3, 6.1, 7.2).** Give the derivation of the l_p bound of Eq. (8), of the factor 1/4 and of the conditioning matrix in Eq. (11), and a concise, actionable guide for choosing the initial grid spacing, rho and eta_abs under parameter scaling and for noisy / expensive functions.
7. **Figure rendering and label errors (Fig. 4c, p. 15; Fig. 6a, p. 21; Fig. 11, p. 40; Fig. B.1, p. 51).** No overlap in Fig. 4c; no stray characters in Fig. 6a; no "--0.5" tick label and "delta" instead of "8" in Fig. 11; clean labels in Fig. B.1.

## Minor comments

1. Table 2: the needle has half axes (1, 1/4, 1/4), not (1, 1, 1); `[-2,2]"` → [-2,2]^n in the caption.
2. Section 8.2 (p. 39, line 704): "in the plane (d, b)" → (delta, b).
3. Section 8.2 (p. 40, line 723): show how delta ≈ Omega^2 + b cos(2 pi Omega) ≈ 1.7 is obtained.
4. Eq. (11) (p. 25, line 433): transpose instead of dagger, as in the text and in Eq. (5).
5. Section 3.4 (p. 17, line 275): complete the condition "whose stencil leaves … or is not equidistant".
6. Section 7.1 (p. 34, line 583): closing parenthesis.
7. Corrupted inline / display mathematics across the PDF (pp. 8, 13, 15, 16, 17, 21, 37, 38, 50): audit the source for missing symbols and make the font encoding of the PDF preserve them.
8. Code listings in Appendices A and B (pp. 48–50): fix line wrapping and missing operators in the printed snippets ("x∩2" for x^2, "r 1.5 0.3cos(phi)" on p. 49, "zeta, tau 0.05, 2pi" on p. 50) so that copied code has no syntax errors.
9. Thread safety and handling of NaN / errors (Section 9, pp. 42, 44): explain briefly how non-finite outputs or failed evaluations are handled in threaded runs, and remind the users of thread safety.
10. Proofreading (e.g. pp. 24, 34, 48): line 412 "the error of the first" → "is the error of the first"; line 878 "version 1.0.0 the of Julia package" → "version 1.0.0 of the Julia package".

## 9. Recommendation

**Major revision.** The manuscript addresses a genuine, practically relevant problem for engineers working with black-box models and multi-parameter stability / constraint boundaries, with an open-source implementation, candid reporting of failure modes and trade-offs, and a thoughtful analysis of model discretization against bisection tolerance in the delayed-oscillator example. Before it meets the standard of a D1 journal it must (i) be shortened and reorganized between article and supplement, (ii) have the table / figure formatting and symbol corruption fixed, (iii) clarify the derivations and give practical rules for grid, parameters and tolerance, and (iv) strengthen the engineering relevance and the comparison with existing tools (a time-periodic / chatter-type example, or a more measured framing).
