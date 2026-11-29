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
