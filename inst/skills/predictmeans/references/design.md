# Choosing the model from the design

The means and tests of predictmeans are only as right as the model. Most wrong answers come from a model that
ignores how the treatments were applied. Before fitting, answer three questions from the description and the
data:

1. **What is the experimental unit of each treatment factor?** The smallest unit to which that factor was
   applied independently (a plot, a pen, a pasture, an animal, a tray). Each factor is tested against the
   variation between its own units.
2. **What is measured more than once on one unit?** Subsamples, several animals per pen, repeated weighings,
   several periods per subject. These measurements are not independent replicates.
3. **What else differs between the groups?** Blocks, sites, a baseline measurement, unequal numbers per cell.
   Means must be adjusted for these, not taken raw.

Look at the data: `str(d)`, `table(d$A, d$B)`, `table(table(d$unit))`, `xtabs(~ unit + trt, d)` (does each unit
get one treatment or several?).

## Units and strata

| Structure | Model | Wrong but common |
|---|---|---|
| Treatments in blocks | `lm(y ~ block + trt)` or `lmer(y ~ trt + (1 | block))` | ignoring blocks |
| Split plot: A on main plots in blocks, B on sub-plots | `lmer(y ~ A * B + (1 | block) + (1 | block:A))` | one residual error: SEs of A far too small |
| Split-split plot | add one random term per stratum, e.g. `(1 | block:A) + (1 | block:A:B)` | fewer strata than the design has |
| Several animals, plants or samples per treated unit | `lmer(y ~ trt + (1 | unit))`, or analyse unit means | samples as replicates (pseudoreplication) |
| Repeated measures on one animal or plot | `lmer(y ~ trt * time + (1 | animal))`; for a correlation over time, `nlme::lme`/`gls` with `correlation =` | the weighings as independent |
| Crossover: each subject gets several treatments in periods | `lmer(y ~ trt + period + (1 | subject))` (or subject fixed) | a paired t test without period, or a two-sample test |
| Incomplete blocks (each block holds some treatments) | `lm(y ~ block + trt)` or `lmer(y ~ trt + (1 | block))`; report predicted means | raw treatment averages |

- The unit of a factor that varies between units has its error at that level: a test of A in a split plot uses
  the main-plot variation, and its df come from the number of main plots (Kenward-Roger gives them; check
  `pm$pairs$df`). df near the residual df for a main-plot factor mean the stratum is missing.
- With unbalanced or lost plots keep the mixed model and Kenward-Roger df (the default for REML lmer); do not
  fall back to `aov` with `Error()`.
- If a random term is estimated at zero (advice `singular_fit`), keep it in the report; do not remove strata the
  design has in order to get a non-singular fit.

## Covariates and unequal numbers

- **Baseline or start measurement that differs between groups** (start weight, pre-treatment count): analysis of
  covariance, `lm(y ~ trt + x0)`. predictmeans gives means at the mean of `x0`. Check `trt:x0` if slopes may
  differ. Raw group means of `y` are confounded with the baseline.
- **Unequal numbers of plots per treatment across sites, blocks or years**: include the site in the model
  (`lm(y ~ site + trt)`) and report predicted means (equal weights over sites, the default). Raw means are
  confounded with where each treatment was grown. Say which weighting you used if not the default
  (`weights` in results.md).
- **Missing combinations** (a cell never observed): see "Empty cells" in scales.md; say so in the report.

## Counts and proportions

- Fit a GLM or GLMM on the counts, not a linear model on raw proportions: `glm(cbind(succ, n - succ) ~ trt,
  family = binomial)`, `glm(count ~ trt, family = poisson)`.
- **Check overdispersion before trusting p-values** (`pm_check(model)`, or residual deviance / residual df well
  above 1). Unit-to-unit variation beyond binomial or Poisson makes plain GLM p-values far too small. Allow for
  it: `family = quasibinomial`/`quasipoisson`, `MASS::glm.nb`, a random effect per unit
  (`glmer(... + (1 | unit))`), or glmmTMB with a negative binomial or beta-binomial family. Report which.
- **More zeros than the count distribution allows**: a zero-inflated or hurdle model
  (`glmmTMB(..., ziformula = ~ trt)`); the expected count including the zeros is `mean_type = "overall"`.
- **A group with all 0 or all 1 outcomes**: complete separation; see scales.md.
- In a GLMM, decide whether the question is about a typical cluster (the default) or the population
  (`bias_adjust = TRUE`), and say which.

## Several responses measured on the same units

- `lm(cbind(y1, y2) ~ block + trt, data = d)`: the responses become the levels of a factor `trait`.
  `predictmeans(fit, "trt", adj = "tukey")` gives means, tests and letters for each response, never averaged over
  them; `"trait:trt"` also compares the responses, which makes sense only in the same unit (years, sites, methods).
- `lm()` drops a row when one of its responses is missing: with many gaps fit each response alone, or say so.
- One family of tests per response: an adjustment does not cover the number of responses. Say so in the report.
- Permutation tests, `varcomp()`, `residplot()` and `CookD()` take one response at a time.

## Field layouts and several sites (dwreml)

- `dwreml::dwreml()` fits any variance structure in ASReml-R syntax: a trend along rows and columns
  (`residual = ~ ar1(Row):ar1(Column)`, with `random = ~ units` for plot error), one variance per site, factor analytic
  models (`rr(Site, 2):Geno + diag(Site):Geno`), relationship matrices (`vm(Geno, K)`). Means have Kenward-Roger df.
- Check the spatial model with `residvariogram(fit, row = "Row", col = "Column", data = d)`: values near 1.
- Genotypes as random: `se_ranef(fit, vcov_adjust = TRUE)` (limits that allow for the estimated variances),
  `heritability(fit, "Geno")`; a factor analytic fit: `pm_fa(fit)`.
- `permmodels()`, `bootmodels()` and `CookD()` stop for these fits.

## Skewed positive responses

- Analyse `log(y)` when the spread grows with the mean; back-transformed means are geometric means (medians), and
  pairs become ratios (found from `log(y)` in the formula; `trans = exp` if the response was logged
  beforehand). Say "geometric mean". If the
  question asks for the arithmetic mean, use `bias_adjust = TRUE` or a GLM with a log link (e.g. Gamma) and say
  which.

## Curves and slopes

- Growth rate per group: a model with the interaction (`y ~ g * x`), then `pm_slopes()`; the test of equal
  slopes is the interaction.
- Non-linear curves and "over which range do they differ": smooths per group (`gam` or `semireg`) and a
  simultaneous band (curves.md), not a linear model and not a pointwise band.

## Many comparisons

- All pairs of many treatments: `adj = "tukey"` (or `"mvt"`). Treatments against a control: a Dunnett family
  (`contrast_family(Kmatrix(fm, "trt"), "trt.vs.ctrl")` with `adj = "mvt"`, contrasts.md). Comparisons within
  each level of another factor: `atvar`, adjusted within each level.
- Report the pairs with their adjusted p-values (`p.adj`), say which differ, and name the adjustment.

## What to write in the report

The model in words (each treatment factor and its experimental unit, the random terms, covariates, family and
link), why it suits the design, the means on a named scale with SEs, the comparisons with the adjustment and df
method, and every `advice()` caution with its remedy.
