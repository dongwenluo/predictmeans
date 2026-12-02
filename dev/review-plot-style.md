# Plot style block (2026-12-02): design note

Aim: one look for every predictmeans plot (colour, contrast, transparency, sizes), every plotted class reachable by
both `autoplot()` and `plot()`, and bar charts whose intervals stop at the bar's baseline. No number changes; plots
only.

## Audit (state on `local-dev` at 615718b)

All plots are ggplot2 with `theme_bw()` except `pm_permglmm()` (`R/permglmm.R:123`, base graphics, `permlmer(plot =
TRUE)`) and the plotly 3-D surfaces. Colours are set in each file:

| plot | file | colours today | reference line |
|---|---|---|---|
| means / bar | `autoplot.R:328-409` | bars `#9ECAE1` or blue ramp; points `red`; intervals and LSD bar `blue`; groups default hues | none |
| ci | `autoplot.R:414` | `red` intervals, `blue` observations | none |
| pairs | `autoplot.R:586` | `red` | `grey40`, dashed, default width |
| p-value tiles | `PMplot.R:90-154` | blue bands `#0D0DFF`.. | none |
| curves, differences | `autoplot-curves.R`, `covariatemeans.R:654` | `pm_curve_style_defaults` (`plot-style.R`) | `#CB181D`, dashed, default width |
| residplot | `residplot.R:361-520` | `steelblue`, smooth `firebrick` | `grey40`, dashed |
| survival diagnostics | `diag-survival.R:48-90` | black points, `red` smooth | `grey40`, dashed |
| CookD | `CookD.R:103` | `steelblue` | none |
| Bayesian means/pairs/draws/trace | `bayes.R:1584-1865` | `red`, `grey75`, default hues | `grey40`, dashed |
| survmeans | `survmeans.R:194` | default hues, ribbon alpha 0.15 | `grey50`, dashed at 0.5 |
| variogram | `variogram.R:471` | curve style; gradient to `st$line` | `grey50`, dashed at 1 |
| permlmer density | `permglmm.R:123` | base `blue`, `red` | solid red |

Plot methods: `autoplot` for predictmeans, pm_curves, pm_bayesmeans, pm_survmeans, pm_variogram; `plot` only for
predictmeans and pm_curves.

## Decisions (maintainer, 2026-12-02)

1. **One style list** in `R/plot-style.R`: `pm_curve_style_defaults` grows into `pm_style_defaults` (its present
   names kept, so `plot_args`/`style` of existing calls still work) with the tokens every plot reads: estimate
   colour, interval colour, observation colour and alpha, group palette (Okabe-Ito, 8; more: `hcl.colors("Dark
   3")`), sequential fill (blues), band alpha, line widths, point size, reference line. No hex colour outside this
   file.
2. **`pm_theme(base_size = 11)`**: `theme_bw()` with light major grid, no minor grid, plain strip background,
   legend at the top when shown. Every plot ends with it; the bar chart keeps its open look (axis lines, no grid).
3. **Reference line**: the 1.x dashed red line stays, one token `ref` (`#CB181D`), linetype 2, linewidth 0.8 (was
   0.5); used by every 0/1/0.5 reference line (pairs, differences, residuals, Bayesian pairs, survmeans,
   variogram). Residual and QQ lines stay grey (they are guides, not tests): token `guide = "grey40"`.
4. **Transparency**: bands 0.30; observations 0.6 as open circles (clean-plot rule of 2026-11-24); many points
   (n > 200) keep residplot's `max(0.15, 20/sqrt(n))`, moved into one helper `pm_point_alpha(n)`.
5. **Base graphics** (`permlmer(plot = TRUE)`): same colours and widths from the list via `pm_base_par()`.
6. **Contrast check** (test, not runtime): every colour token against white has WCAG contrast >= 3:1 for lines
   and points (`colorspace::contrast_ratio`), and the group palette stays distinguishable under deutan/protan
   simulation. `colorspace` and `vdiffr` go to Suggests. Step 1 found orange, sky blue and yellow of Okabe-Ito
   below 3:1 (3.06 down to 1.32 against white); black moved to fifth place, so groups 1-5 pass and the three weak
   colours come only with six or more groups.
7. **plot() = autoplot()**: add `plot.pm_bayesmeans`, `plot.pm_survmeans`, `plot.pm_variogram` (variogram objects of
   `residvariogram()`), all through one helper `pm_plot_via_autoplot(x, ...)` (print, return the ggplot
   invisibly); `plot.predictmeans` and `plot.pm_curves` use it too. `pm_residplot` gets `plot()` = its print.
8. **Intervals cut at the baseline** (bar charts only, `type = "bar"` with `interval = "ci"`/`"comparison"`):
   a bar of a positive mean shows `[max(lo, 0), hi]`, of a negative mean `[lo, min(hi, 0)]`. One helper
   `pm_clip_interval(y, lo, hi)`; the cut end has no cap so the cut is visible; the means table keeps the full
   limits. A caption says so, only when an interval was cut (or left whole across signs); the wording is in
   `pm_plot_cut_text()` (`R/advice.R`): a ggplot carries no `advice()` attribute, so no advice id. Point plots (`type = "means"`, "ci", Bayesian means) are not cut: they have
   no baseline.

## Why the cut is safe for reading comparison intervals (corrected 2026-12-02, step 1)

Two means differ at 5% when their comparison intervals do not overlap. Two bars on the same side of 0 both
contain the stretch from 0 to the smaller mean once cut, so the cut removes only parts no other same-side bar can
need: overlap is unchanged (test-plot-style.R, 2000 simulated pairs).

**Not so for bars of opposite sign** (first version of this note was wrong): mean 2 with [-1, 5] and mean -3 with
[-5, -0.5] overlap on [-1, -0.5]; cut, [0, 5] and [-5, -0.5] do not, and the plot would show a difference that is
not there (1656 of 10000 simulated opposite-sign pairs). **Maintainer's choice (2026-12-02): (a)** cut only when
all bars of a panel have the same sign; else draw the full intervals, with advice `plot_interval_not_cut`.
Rule 1 review (finding 2): "panel" means the bars a reader compares: each `atvar` level when the panels are its
levels (comparisons are within them), else the whole plot (fixed scales invite comparison across panels).
Review finding 1: the LSD bar has its own colour `lsd` (grey20), not the red of the line of no difference.
Other options were: (b) cut only `interval = "ci"`, never comparison
intervals; (c) cut always with advice naming the pairs whose overlap changed.

## Order of work (one step per message, related tests only)

1. `R/plot-style.R`: `pm_style_defaults`, `pm_theme()`, `pm_point_alpha()`, `pm_clip_interval()`,
   `pm_base_par()`; tests of the helpers and of the contrast check.
2. `autoplot.R` + `PMplot.R` (means, bar with the cut, ci, pairs, p-value tiles).
3. `residplot.R`, `diag-survival.R`, `CookD.R`.
4. `autoplot-curves.R`, `covariatemeans.R`, `variogram.R`, `survmeans.R`.
5. `bayes.R`, `permglmm.R` (base graphics).
6. plot methods (decision 7).
7. Docs (roxygen, NEWS.md, dev log, O16), precomputed vignettes, site; Rule 1 review, R CMD check,
   `pkgdown::check_pkgdown()`, one commit.

Tests: layer data of each plot (`helper-plots.R`, `pm_layer()`), not images; `vdiffr` snapshots only in new tests
with `skip_on_cran()`.

## Questions for an outside check

1. Check: for two positive means, does cutting both comparison intervals at 0 leave their overlap unchanged?
2. Check: does the Okabe-Ito palette stay distinguishable for deuteranopes and protanopes?
3. Check: does WCAG 2.1 ask for 3:1 contrast of graphical objects against their background (SC 1.4.11)?
4. Check: is a red dashed line at 0.8 mm-equivalent ggplot linewidth readable when printed in greyscale?
