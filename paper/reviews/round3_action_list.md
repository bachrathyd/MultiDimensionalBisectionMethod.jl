# Review round 3: merged action list (2026-12-16)

Reviewed: manuscript at commit 8c36f5d (66 double-spaced pages), package `main` at e7da733 (v1.3.0 + six case studies).

| Reviewer | Verdict | Report |
|---|---|---|
| R1, numerical analysis (Claude agent) | major revision | `round3_referee1_numerics.md` |
| R2, engineering software (Claude agent) | major revision | `round3_referee2_engineering.md` |
| G1, numerical analysis (Gemini, "4 Neon") | major revision | `round3_gemini/referee1_numerics_raw.txt`, https://gemini.google.com/app/723f19680cba4005 |
| G2, engineering software (Gemini, "4 Neon") | major revision | `round3_gemini/referee2_engineering_raw.txt`, https://gemini.google.com/app/76a5a8d84c3a7703 |
| G3, senior programmer (Gemini, "4 Neon") | ten actions | `round3_gemini/package_review_raw.txt`, https://gemini.google.com/app/19ae842808ea96be |

The raw Gemini texts are page text: formulas are broken over lines; the chats show them properly.
"Checked" = repeated with an own script (`round3_gemini/check_referee_claims*.jl`, `rep*.jl`). "Reported" = the reviewer's result, not repeated.

## A. Paper: must be corrected

| # | Finding | Who | Status | Proposed change |
|---|---|---|---|---|
| A1 | The gain of the chosen axes depends on the alignment with the axes. Ellipse 1:0.04, tolerance 1e-4, evaluations uniform/chosen: 17.8 at 0°, 5.3 at 10°, 3.1 at 30°, 2.8 at 45° | R1 R2 G1 G2 | checked | rotated rows in Table 4; abstract: "about 3 times; more than 10 times if the curvature is aligned with an axis" |
| A2 | "At most 1.02 times the tolerance" does not generalize. 30 random smooth curves, tolerance 1e-4, largest error/tolerance: chosen axes median 0.9, max 1.45; all axes median 2.0, max 3.8. Reconstruction points: max 0.80 and 1.64 | R1 R2 G1 | checked | call the tolerance a target, give these ranges, define the error on the reconstruction |
| A3 | "No gaps" is not general. Two equations in three parameters, 60 random pairs: open ends inside the box in 3 (chosen axes), 5 (all axes), 3 (uniform) | R1 G1 | checked | correct Sections 6.4, 7.2 and the conclusions; name the cause (one point per face although a face can have two roots); see B4 |
| A4 | Two versions (1.0.0 and 1.3.0) and two algorithms in one paper | all four | agreed | recompute everything with one release; chosen axes = the method, all axes = comparison |
| A5 | Overhead "1-3 us per evaluation" does not hold for 1.3.0. One thread: peak 6.3 (chosen) / 2.2 (all), sin(1/x) 6.0 / 12.2 us | R2 G1 | checked | new timing table, corrected abstract |
| A6 | The comparison with interval codes has no table, script or data, and the supplement says that such codes were not run | all four | checked (no script in `benchmarks`) | document it or delete it in Sections 1 and 10 |
| A7 | Factor "up to 1/sin(theta)" after Eq. (12) is wrong: it is sqrt(1+abs(cos theta))/sin(theta), e.g. 2.73 instead of 2.0 at 30° | R1 G1 | checked by hand | correct the sentence |
| A8 | Factor 1/4 of the indicator holds for pure second derivatives only; for a mixed term the error is 4/3 of the indicator | R1 G1 | checked by hand | state the assumption |
| A9 | The adaptive method cannot be re-implemented from the text: parent-to-child transformation, second differences and their inheritance, several equations in Eq. (14)-(15), release rule of the constraints, neighbours of different size, "jump test" | R2 G1 G2 | agreed | two algorithm boxes and the missing formulas |
| A10 | Engineering content is one cheap oscillator with a closed-form solution | R2 G1 G2 | agreed | delayed Mathieu equation and turning lobes from the case studies; one function of 1 ms or more |
| A11 | The full grid is a weak baseline | R2 G1 G2 | agreed | one continuation code on one problem with disconnected branches; contour lines of a grid at equal error |
| A12 | Isolated points (d = 0) can be lost with default settings | R1, own study | checked | state it with the recommended settings |
| A13 | "No other tool ..." is too strong; references missing (Plantinga & Vegter 2004; Breda, Maset & Vermiglio 2009; Edelsbrunner & Mücke 1990; Schaefer, Ju & Warren 2007; ...) | R1 R2 G1 G2 | references not yet checked | soften; check every reference in Crossref before citing |
| A14 | Dörfler is cited for fixed-fraction and maximum marking but introduced bulk marking | G1 | to verify | correct the citation |
| A15 | Symbols used twice: Omega (box, frequency), k (constraints, face dimension), d (dimension, displacement) | G1 | agreed | rename |

Length: all four propose cuts of 10-21 double-spaced pages. Common to all: merge Sections 6.3 and 6.4 with Tables 3/4 and Figs. 9/10 (3.5-5), condense Section 2.1 and Fig. 1 (1.5-2), move order 2 and the curved form to the supplement (1.5-2), shorten or move Table 1 (1-2), halve the conclusions (1-2), merge Appendix B with the engineering example (1.5-2).

## B. Package

| # | Finding | Who | Status | Breaking |
|---|---|---|---|---|
| B1 | No warning if the steps run out before `abstol` is reached (circle, 1e-6, 4 steps: error 244 times the tolerance) | R2 | checked | no |
| B2 | `smooth(R, p; subdivisions = 1)` returns R unchanged, although the documentation promises the corrected points | G3 | checked | no |
| B3 | `interpolationorder = 2` silently falls back to order 1 for `Float32` (fixed threshold 1e-13) | G3 | checked | no |
| B4 | Open ends with two or more equations: one point per face | R1 G1 | checked | no; larger task |
| B5 | Region cut by a constraint at a periodic seam: spurious boundary edges on the seam (2 of 418) | G3 | checked | no |
| B6 | Non-uniform initial ticks disturb the choice of the axes: linear function, 62 evaluations instead of 11 | G3 | checked | no |
| B7 | `reconstruct` throws `InexactError` from 35 halvings on (16 initial cells) | G3 | checked | no |
| B8 | `solvelevels` with side data returns points that violate the shifted constraint (392 of 797) | G3 | checked | no |
| B9 | No input check: `axesextend!` on a periodic axis or with `Inf`, negative `abstol` or `refinementratio`; `errorhistogram(limits = (0, 1))` throws `InexactError` | G3 | checked | no |
| B10 | `mdbmplot` fails for one parameter | G3 | checked | no |
| B11 | Poles: tan x at tolerance 1e-2 returns 268 false points of 612 without a warning | R2 | checked | no |
| B12 | Defaults for as many equations as parameters: `ncubetolerance = 1, neighbourcheck = :every` | own study | checked | result changes |
| B13 | Default `selection = :count, refinementratio = 0.5` instead of `:minmax`, 1.0 | R2 G3 | agreed | result changes |
| B14 | Number of steps optional when a tolerance is given | R2 | agreed | no |
| B15 | Speed: corner values are looked up several times per n-cube, the fit runs on one thread (claimed gain 2-8 times) | G3 | not measured | no |
| B16 | Memory: duplicate `visited`/`splits`, unused `ranges` (claimed 20-40 %) | G3 | not measured | no |
| B17 | Documentation: tests reach 5, not 6 parameters; dead link to `paper/results.md`; poles; unit of `abstol` in `types.md` | G3 | first two checked | no |

Rejected: "NaN corners are accepted for order 0 and in constraints" (G3, its first point). Its two examples keep no n-cube with a NaN corner.

Tests: of the twelve test sets of G3 nine pass on the current version; three fail because of B2, B3 and B9. All twelve can be adopted.

Examples of G3, run unchanged:

| Example | Result | Use |
|---|---|---|
| 3-RPR parallel manipulator, singularity surface with leg limits | error 0.029 at tolerance 0.02 | good |
| Stirred tank reactor, fold and Hopf curves | errors 1.3e-4 and 1.5e-4 | best candidate |
| Fermi surface with three periodic axes | closed at 2 of 3 levels; 24 open edges at mu = 1.0, none if the grid is shifted | good; shows a degenerate case to be studied |
| Lamb waves | 51 backward-wave points; its cutoff check fails (3.14) | the check must be repaired first |

## C. Journal: Advances in Engineering Software

- Guide for authors (read 2026-12-16): no page or word limit; abstract up to 250 words (a rough count gives 251 now: shorten); 1-7 keywords, multi-word keywords with "and"/"of" to be avoided; 3-5 highlights of up to 85 characters; research data must be deposited in a repository and linked; a declaration on generative AI is required.
- Length: 11 open-access papers of 2024-2026 have 4 900-20 400 words of body text, median 8 600; only one is above 12 000. The manuscript has about 17 000 including appendices: twice the median. Laid out in two columns it has 18 pages.
- 50 and more manuscript pages: among recent papers with a page count on arXiv 23, 29, 32, 37 and 58 pages (small sample, different layouts). Possible, not typical.
- Topics: 523 papers since December 2023, classified by words of the title (a paper can count more than once): optimization 27 %, machine learning and surrogates 26 %, software/frameworks/parallel computing 25 %, finite elements and related 23 %, dynamics and stability 21 %, geometry/mesh/BIM 14 %, flow and heat 12 %, reliability 7 %.
- Fit: the scope names numerical algorithms, control of accuracy and efficiency, and mesh generation, and open-source codes are published regularly. No title since December 2023 is about solution sets of nonlinear equations or stability charts, and the manuscript cites no paper of the journal. The method fits, the present emphasis on geometry test problems does not.

## D. Status after the revision (2026-12-16; nothing committed yet)

| # | Done | Where / what is left |
|---|---|---|
| A1 | yes | problems turned by 10°-45° in Table 3 and Fig. 8; abstract: 3 to more than 200 times along an axis, 2-6 times for oblique features, none for uniform curvature |
| A2 | yes | Section 6.3 "How well the tolerance is met": 60 random curves, 20 random surfaces; the tolerance is called a target; the error is that of the reconstruction |
| A3 | yes | Section 7.4 and conclusions; `benchmarks/gaps.jl`: 6 of 99 pairs of equations have an open end; one equation: 60 curves without, 31 of 100 surfaces with small holes |
| A4 | yes | everything with the working copy (named 1.3.1 in the text) and the chosen axes |
| A5 | yes | Section 9 and supplement: 1.0-2.9 us per evaluation (after the fit and the indicators were made faster) |
| A6 | deleted | no statement on measured interval codes is left |
| A7, A8 | yes | Eq. (14) and the sentence after it; factor 4/3 derived in the supplement |
| A9 | yes | Algorithms 1 and 2, release rule of the constraints, neighbours of different size |
| A10 | yes | Appendix B: turning, delayed Mathieu equation (2 ms per call), shimmy, linkage |
| A11 | yes | brute force at equal error (Table 5); continuation as a reference, with the remark that it needs starting points |
| A12 | yes | declared out of scope in Section 1 (decision of the author) |
| A13 | yes | Breda et al. 2009 (own code run) and Min 2003 (own implementation) read and compared (supplement, Section 2.1); the wording is softened |
| A14, A15 | yes | citation and symbols |
| B1-B3, B5-B11, B17 | yes | with tests (`test/review.jl`) |
| B4 | no | several points per face: a larger task, listed as open |
| B12 | yes | order 0 and `neighbourcheck = :every` for as many equations as parameters (from two); documentation only |
| B13 | no | default of `selection` unchanged |
| B14 | yes | steps optional with a tolerance; memory limit (half of the memory) with a message; no silent time limit |
| B15 | yes | fits, indicators and the search of missing points run on threads from about 1 000 n-cubes on, automatically |
| B16 | no | memory saving not measured |
| C | partly | 4 papers of the journal cited; two-column layout, 22 pages; not shortened |

Also found during the revision: the jump test (on by default since version 1.1.0) takes a very steep continuous place for a jump and then does not start the neighbour check there (supplement, Fig. 11; documented in "Non-smooth and fractal sets"; `solve!` warns).
