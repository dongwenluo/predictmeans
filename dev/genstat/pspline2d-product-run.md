# Genstat run to do: cubic tensor spline (product interaction), 2026-11-29

Purpose: an outside check of the default `s(col, row, bs = "pspline2d")` (cubic B-splines, second differences,
product interaction, one variance per component), the one built-in basis without a Genstat reference
(`test-genstat-grid.R` checks lvis and the sum interaction only). Genstat's TENSORSPLINE builds the basis itself,
so the run checks the construction, not only the REML fit.

Run `pspline2d-product.gen` (data inline; written by `make-pspline2d-product.R` from the test fixture) in a new,
writable working directory, and keep the complete Output window. It writes `pspline2d_a_means.csv`,
`pspline2d_a_plots.csv` and the same for b.

- Fit a: TENSORSPLINE as semireg builds it, from the KB page (Welham & Eilers): 14 x 9 segments (knots at every
  grid value), degree 3, DIFFORDER 2, PENALTYMETHOD unconstrained (2d + 3 = 5 components),
  `ORTHOGONALIZATION=none` (semireg's random parts B U D^-1/2 are not projected off the polynomials; SCALING only
  rescales each component, which an unconstrained fit ignores; the linear terms are centred at the grid mean, as
  semireg's at the grid midpoint). Expected: the same REML log-likelihood, Trt differences, SEDs and fitted values
  as `semireg(y ~ trt + block + col * row + s(col, row, bs = "pspline2d"))`.
- Fit b: Genstat's defaults (`ORTHOGONALIZATION=fixed`). This projects the random parts off the fixed polynomials,
  which changes the interaction term's covariance, so b is a slightly different model. It shows how much the
  choice matters.

The script was written from the KB page without Genstat at hand; small syntax fixes may be needed on the first run.
Reference values come only from the output Genstat writes.

## Result (Genstat 24.2, run by the maintainer 2026-11-29)

Output: `spatial-grid-2026-11-29/pspline2d-product-output.txt` (the working directory removed). It ran as written.
- Fits a (`ORTHOGONALIZATION=none`) and b (defaults) agree: deviance 54.0005 / 54.0006, SEDs to 1e-6.
- TENSORSPLINE's linear-by-spline terms use the **raw** coordinates (X1**1, only rescaled), not centred ones, so
  `spl(X1).X2` = Z1 * row mixes with `spl(X1).1`; the fit depends on where the coordinates start. semireg's
  `pspline2d` centres them at the grid midpoint (shift-invariant), so the two are different models: at Genstat's
  estimates semireg's REML criterion is 298.70 against its optimum 296.63.
- With raw linear terms (and everything else as semireg: B U S^-1 margins as Genstat's PSPLINE, the product of
  marginal bases, trace scaling to 150 rows), R reproduces Genstat's fit: optimum -2 log L 296.5864, Genstat's
  estimates 296.5959 (printed 296.60; Genstat stopped at cycle 12, its deviance still falling by 1e-4 a cycle);
  started from Genstat's estimates R reaches the same optimum with the same components (0.228, 0.0042, 0.323,
  0.066; sigma^2 0.310). So the basis, knots, penalty and product interaction match TENSORSPLINE; only the
  centring of the linear terms differs.
- Now `s(col, row, bs = "pspline2d", xt = list(center = FALSE))` (reference test in `test-genstat-grid.R`).
  Genstat's printed SEDs agree with semireg's optimum to 3e-4; recomputed at Genstat's printed variance
  parameters they would be 0.4% larger (the REML surface is flat along sigma^2), so they and the printed
  components do not seem to be from the same iterate.
