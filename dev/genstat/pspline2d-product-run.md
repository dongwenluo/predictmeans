# Genstat run to do: cubic tensor spline (product interaction), 2026-11-29

Purpose: an outside check of the default `s(col, row, bs = "pspline2d")` (cubic B-splines, second differences,
product interaction, one variance per component). It is the one built-in basis without a Genstat reference
(`R/semireg-spatial.R`; `test-genstat-grid.R` checks lvis and the sum interaction only). This run uses Genstat's
own construction (TENSORSPLINE), not matrices from R, so it checks how the basis is built.

Data: the simulated 15 x 10 trial of the regression kit (150 plots, 3 missing: plot IDs 7, 51, 92), the same as
`04_convergence_rerun_output.txt` (Col 1-15, Row 1-10, Block 1-3, Trt T01-T10, Y).

Model (through the spatial-analysis menu of REML, or the commands it generates):
- fixed: Trt + Block, plus the linear plane Col + Row + Col.Row;
- spatial: cubic tensor-product spline in Col and Row, second-order differences, **14 segments for Col and 9 for
  Row** (one per grid step, knots on the grid), the full grid of 150 positions;
- variances: one per spline component (no common/isotropic variance);
- REML, residual variance estimated.

Please save the complete Output window (it lists the commands the menu wrote). If the menu has no setting for the
number of segments, or uses a different default, keep its default and note which. Ask for:
1. the REML deviance (or log-likelihood) and the variance components;
2. predicted means of Trt with their SEs and the SEDs of all pairs (VPREDICT; the differences do not depend on
   where the spline is evaluated);
3. the fitted values and residuals of the 147 observed plots;
4. if possible, the design matrices TENSORSPLINE saves for each component (EXPORT to CSV).

What predictmeans fits for the comparison (once the output is back):
`semireg(y ~ trt + block + col * row + s(col, row, bs = "pspline2d", xt = list(grid = list(col = 1:15, row = 1:10))))`.
Differences of Trt means, SEDs, fitted values and the REML log-likelihood should agree if the bases span the same
spaces with the same penalties; the variances only up to each component's scaling.
