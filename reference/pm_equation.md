# Model Equations for a Paper

`pm_equation()` writes the statistical model of a fit as equations for
the methods section of a paper: the model in symbols with its
assumptions and what each index runs over (`type = "model"`), or the
fitted equation with the estimates (`type = "fitted"`). Everything is
read from the fit (its formula, family, link, offset, weights and
coefficients); nothing is estimated again.

[`print()`](https://rdrr.io/r/base/print.html) gives plain text,
`format(x, "latex")` an `align*` environment and `format(x, "markdown")`
pandoc math (Word gets native equations); in R Markdown or Quarto a
chunk that returns the equation gives LaTeX for a PDF and pandoc math
otherwise.

## Usage

``` r
# S3 method for class 'pm_equation'
format(x, format = c("text", "latex", "markdown"), ...)

# S3 method for class 'pm_equation'
print(x, ...)

# S3 method for class 'pm_equation'
knit_print(x, options = NULL, ...)

pm_equation(
  model,
  type = c("model", "fitted", "by"),
  notation = c("effects", "regression"),
  symbols = NULL,
  digits = 4,
  by = NULL,
  covariate = NULL,
  at = NULL,
  weights = c("equal", "proportional", "outer", "cells", "flat"),
  conf_level = 0.95,
  df_method = "auto",
  vcov_adjust = TRUE,
  max_lines = 20,
  ...
)
```

## Arguments

- x:

  A `pm_equation` object.

- format:

  `"text"` (the console; Unicode Greek letters where the console has
  UTF-8), `"latex"` (an `align*` environment and the notes as text) or
  `"markdown"` (pandoc `$$` math, which pandoc turns into native
  equations in Word).

- ...:

  Not used.

- options:

  Chunk options (from knitr; not used).

- model:

  A fitted model: `lm`, `aov` (also with `Error()` strata), `glm`,
  `lmer`, `glmer`, `glmmTMB`, `lme`, `gls`, `polr`, `clm`, `clmm`,
  `multinom`, `betareg`, `survreg`, `coxph`, `coxme`, `mmrm`, `gam`,
  `semireg`, `dwreml`, `brmsfit`, `stanreg` or `MCMCglmm` (more classes
  follow).

- type:

  `"model"` (the model in symbols), `"fitted"` (the estimates,
  regression notation) or `"by"` (one fitted equation per level of the
  factors `by`, in the covariates `covariate`).

- notation:

  For `type = "model"`: `"effects"` (the default, as in design textbooks
  and Genstat: \\y\_{ij} = \mu + \alpha_i + \beta x\_{ij} +
  \epsilon\_{ij}\\, one symbol per model term and an index per factor)
  or `"regression"` (one coefficient per column of the model matrix,
  factor levels as indicators \\\[f = b\]\\, the form of the coefficient
  table).

- symbols:

  Optional symbols for the effects of factors, by factor name, e.g.
  `c(nitro = "N")`; Greek letters by name (`"tau"`). Symbols reserved
  for other parts (`mu`, `beta`, `epsilon`, `sigma`, ...) cannot be
  used.

- digits:

  Significant digits of the estimates in `type = "fitted"` and `"by"` (4
  by default): significant, not decimal, digits, so a coefficient of a
  covariate measured in thousands keeps its precision. When the rounded
  equation would not give the fitted values (a covariate far from 0,
  such as a year with its square, whose terms cancel), more digits are
  used and a note says so; centring the covariate shortens them. The
  fit's advice (separation, singular fits) is stored in the result
  ([`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md))
  and printed.

- by:

  For `type = "by"`: the factors whose levels get an equation each
  (default: the factors that interact with a covariate of the equation;
  none gives one equation, the factors averaged).

- covariate:

  For `type = "by"`: the covariates the equations are written in
  (default: every numeric variable of the fixed terms; at most 3).

- at:

  For `type = "by"`: a named list of one value for each covariate not in
  the equation (default: their means, as
  [`Kmatrix`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)).

- weights:

  For `type = "by"`: how factors not in `by` are averaged, as in
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  (equal weights by default).

- conf_level, df_method, vcov_adjust:

  For `type = "fitted"` and `"by"`: the level of the limits and the
  degrees of freedom and covariance of the coefficient table, as in
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  (Kenward-Roger for REML `lmer` fits by default).

- max_lines:

  For `type = "by"`: the most equations printed (the table of
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  has all).

## Value

An object of class `pm_equation`: a list with `lines` (the equations as
nodes), `where` (what the indices and symbols are), `notes`, `type`,
`notation`, `digits` and `parts` (what was read from the fit); for
`type = "fitted"` and `"by"` also `coefficients` (a data frame: `term`,
`estimate`, `std.error`, `df`, `statistic`, `p.value`, `conf.low`,
`conf.high`, `estimable`; for `"by"` first the levels of `by`) and
`settings`.
[`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
makes it a table.

## Notation

Effects notation: a factor main effect gets a Greek letter and the
factor's index (\\\alpha_i\\); an interaction the bracketed product of
its factors' symbols (\\(\alpha\gamma)\_{ij}\\); a factor whose main
effect is not in the model is nested in the others (\\\tau\_{j(i)}\\); a
covariate a slope \\\beta\\ (\\\beta_1, \beta_2\\ when there are
several), and a factor-by-covariate term a slope for each level
(\\(\alpha\beta)\_i x\_{ij}\\). The effects are identified by the
contrasts of the fit (a note names them).

Random terms get Latin letters (\\u_k\\, \\v\_{jk}\\; random slopes
\\u\_{0k} + u\_{1k} x\_{ijk}\\) with their distribution: independent
normal, or jointly normal with an unstructured covariance \\\Sigma\\
when the fit estimates correlations.

## Model classes

- `lm`, `aov`, `glm`:

  Generalised linear models are written as the link of the mean and the
  distribution of the response. The strata of an `aov` with `Error()`
  are written as random terms.

- `lmer`, `glmer`, `lme`, `gls`:

  The residual structures of `lme` and `gls` are written from the fit:
  variance functions (`varIdent`, `varPower`, `varExp`, `varFixed`) in
  the error variance, correlations (`corAR1`, `corCAR1`, `corCompSymm`,
  `corSymm`) in the notes. Random terms over the levels of a factor,
  `(0 + time | id)` and the
  [`diag()`](https://rdrr.io/r/base/diag.html), `cs()` and `ar1()` terms
  of lme4 2.0, are written as a direct product: independent between the
  levels of `id`, with one covariance matrix over those of `time`.

- `dwreml`:

  Any variance structure of the random terms and the residual, as a
  direct product of one matrix per factor, e.g. \\\epsilon \sim N(0,
  \sigma^2 \Sigma\_{Row}(\rho\_{Row}) \otimes
  \Sigma\_{Col}(\rho\_{Col}))\\ for `ar1(Row):ar1(Col)`, with a sentence
  on each matrix: `ar1`, `sar`, `ear`, `cor`, `corg` and their `v` and
  `h` forms, `diag`, `us`, `chol`, `ante`, `rr`, `vm`, `at`,
  [`str()`](https://rdrr.io/r/utils/str.html) of intercepts and slopes,
  and the sections of `dsum()`. The fitted form gives the variances and
  correlations of
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  (those of more than 5 levels, and loadings, are left to
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  and
  [`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md)).
  Other models (`pol`, `lin`, `own`, ...) stop.

- `glmmTMB`:

  Families gaussian, poisson, binomial, Gamma, nbinom1, nbinom2, beta
  and tweedie; covariance structures us, diag, homdiag, cs, homcs, and
  for the levels of a factor also ar1, hetar1, toep and homtoep. The
  zero-inflation model (logit of the probability of a structural zero)
  and the dispersion model (log of the dispersion parameter as
  [`sigma()`](https://rdrr.io/r/stats/sigma.html) of the fit gives it:
  theta for nbinom2) are linear predictors with coefficients
  \\\beta^{zi}\\, \\\beta^{disp}\\.

- `polr`, `clm`, `clmm`, `multinom`:

  Ordinal fits (`clm` without nominal or scale effects) as \\g\\P(y \le
  c)\\ = \theta_c - \eta\\, the sign convention of MASS and ordinal (a
  positive effect raises the chance of a higher class), with the
  thresholds \\\theta_c\\ in the fitted form; `multinom` as
  \\\log(\pi_c/\pi_1) = \eta_c\\, one set of effects per class against
  the first. Their coefficient tables use the fit's own
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) (z tests); a `polr` fit
  needs `Hess = TRUE`.

- `betareg`, `mmrm`:

  `betareg` fits add the precision model. `mmrm` fits have normal errors
  correlated within subject (covariance us, toep, ar1, ad, cs and their
  heterogeneous forms; spatial ones not yet), with the estimated
  variances and correlations in the fitted form.

- `survreg`, `coxph`, `coxme`:

  `survreg` as \\\log T = \eta + \sigma W\\ with the error distribution
  of `dist` (extreme value for Weibull); `coxph` as \\\log h(t) = \log
  h_0(t) + \eta\\ (without `strata()`, `frailty()` or `tt()`); `coxme`
  adds its normal random effects (intercepts and slopes; the fitted form
  gives the variances and correlations of
  [`coxme::VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html)). With
  `type = "by"` the Cox constant of each level is relative to the
  average linear predictor, the reference of the means of
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).

- `gam`:

  One linear predictor, glm families: each smooth is a function \\f_j\\
  with a sentence on its basis (by-factor smooths indexed by the level,
  a numeric `by` as a varying coefficient, `bs = "re"` random intercepts
  as random terms); the fitted form gives the effective df, its
  coefficient table the parametric part. With `type = "by"` covariates
  that are only in smooths are held at their means (or `at`).

- `semireg`:

  Each smooth's penalised part is \\f_j\\ with its basis coefficients as
  random effects (variance \\\sigma^2\_{f_j}\\; the unpenalised part is
  among the fixed terms); the coefficient table uses semireg's
  covariance and df.

- brms, rstanarm, MCMCglmm:

  Fits with one linear predictor of a gaussian, poisson, binomial,
  negative binomial or Gamma response (MCMCglmm with the data stored as
  `fit$data`) are written as the same model; the priors are not written.
  MCMCglmm poisson and two-class categorical fits add their latent
  residual `units` inside the link (\\\epsilon \sim N(0, \sigma^2_e)\\,
  its variance fixed when the prior fixes it; the fitted equation is
  that of a typical observation, \\\epsilon = 0\\). The numbers are
  posterior medians (of the variances and correlations too); the table
  gives posterior medians, SDs, equal-tailed credible intervals and the
  probability of direction, also for `type = "by"` (from the draws).

## The fitted equation

It uses the coefficients of the model matrix: a factor level enters as
an indicator \\\[f = b\]\\ (1 at that level, else 0) when the fit uses
treatment contrasts; other contrasts are named by their columns, with a
note. Aliased (NA) coefficients are left out, with a note. The fitted
equation of a mixed model is its fixed part (a typical unit, random
effects 0; for a GLMM not the population average), followed by the
estimated variance components, correlations and residual parameters.

## Equations by level

With `type = "by"` the linear predictor at a level \\c\\ is \\K_c(x)
b\\, with \\K_c\\ from
[`Kmatrix`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)
(other factors averaged, other covariates held, as for the means),
written in the functions of the covariates in the model's terms: powers
for `poly(x, d)` (orthogonal or raw) and `I(x^2)`, `log(x)` as `log(x)`,
products for interactions. Each coefficient is an exact linear function
of the model's coefficients (found by least squares at points over the
covariate's range and checked to be exact), so its SE, df and limits are
those of any contrast.

A spline basis (`ns()`, `bs()`) is not a closed-form equation: it stops
(use
[`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
for the curves). A generalised linear model's equations are on the link
scale, and the response-scale form (\\\hat\lambda = \exp(\hat\eta)\\) is
exact; a mixed model's are those of a typical unit (random effects 0). A
level whose coefficients cannot be estimated (a covariate with one value
there) is "not estimable".

## See also

[`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
(tables),
[`pm_figure`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
(figures)

## Examples

``` r
library(predictmeans)
Oats$nitro <- factor(Oats$nitro)
fl <- lm(yield ~ nitro * Variety + Block, data = Oats)
pm_equation(fl)
#> yield_ijk = μ + α_i + γ_j + τ_k + (αγ)_ij + ε_ijk
#> ε_ijk ~ N(0, σ²)
#> 
#> i = 1, ..., 4: the levels of nitro (0, 0.2, 0.4, 0.6).
#> j = 1, ..., 3: the levels of Variety (Golden Rain, Marvellous, Victory).
#> k = 1, ..., 6: the levels of Block (VI, V, III, IV, II, I).
#> μ: the overall constant; α_i: the effect of nitro; γ_j: the effect of Variety; τ_k: the effect of Block; (αγ)_ij: the interaction of nitro and Variety.
#> ε_ijk: independent errors.
#> 
#> The effects are identified by the contrasts of the fit: nitro, Variety: contr.treatment (the first level's effects are 0); Block: contr.poly.
pm_equation(fl, notation = "regression")
#> yield_i = β_0 + β_1 [nitro_i = 0.2] + β_2 [nitro_i = 0.4]
#>           + β_3 [nitro_i = 0.6] + β_4 [Variety_i = Marvellous]
#>           + β_5 [Variety_i = Victory] + β_6 Block.L_i + β_7 Block.Q_i
#>           + β_8 Block.C_i + β_9 Block_i^4 + β_10 Block_i^5
#>           + β_11 [nitro_i = 0.2] [Variety_i = Marvellous]
#>           + β_12 [nitro_i = 0.4] [Variety_i = Marvellous]
#>           + β_13 [nitro_i = 0.6] [Variety_i = Marvellous]
#>           + β_14 [nitro_i = 0.2] [Variety_i = Victory]
#>           + β_15 [nitro_i = 0.4] [Variety_i = Victory]
#>           + β_16 [nitro_i = 0.6] [Variety_i = Victory] + ε_i
#> ε_i ~ N(0, σ²)
#> 
#> i = 1, ..., 72: the observations; β_0, ..., β_16: the coefficients of the columns of the model matrix; [f_i = b] is 1 when observation i has level b of factor f, else 0.
#> ε_i: independent errors.
#> 
#> Columns named for Block are those of its contrasts (not indicators of levels): see the fit's contrasts.
format(pm_equation(lm(yield ~ nitro, data = Oats), type = "fitted"), "latex")
#> [1] "\\begin{align*}"                                                                                                                                           
#> [2] "\\widehat{\\text{yield}} &= 79.39 + 19.5\\,[\\text{nitro} = \\text{0.2}] + 34.83\\,[\\text{nitro} = \\text{0.4}] + 44\\,[\\text{nitro} = \\text{0.6}] \\\\"
#> [3] "\\hat{\\sigma} &= 21.68"                                                                                                                                   
#> [4] "\\end{align*}"                                                                                                                                             
#> [5] ""                                                                                                                                                          
#> [6] "Indicators $[f = \\text{b}]$ are 1 at level b of factor f, else 0."                                                                                        
#> [7] ""                                                                                                                                                          
#> [8] "Estimates rounded to 4 significant digits."                                                                                                                
pm_equation(glm(count ~ spray, family = poisson, data = InsectSprays))
#> log(λ_ij) = μ + α_i
#> count_ij ~ Poisson(λ_ij)
#> 
#> i = 1, ..., 6: the levels of spray (A, B, C, D, E, F).
#> j: the replicates of each level.
#> μ: the overall constant; α_i: the effect of spray.
#> The responses are independent.
#> 
#> The effects are identified by the contrasts of the fit: spray: contr.treatment (the first level's effects are 0).
fm <- lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = Oats)
pm_equation(fm)
#> yield_ijk = μ + α_i + γ_j + (αγ)_ij + u_k + v_jk + ε_ijk
#> u_k ~ N(0, σ_{Block}²)
#> v_jk ~ N(0, σ_{Variety:Block}²)
#> ε_ijk ~ N(0, σ²)
#> 
#> i = 1, ..., 4: the levels of nitro (0, 0.2, 0.4, 0.6).
#> j = 1, ..., 3: the levels of Variety (Golden Rain, Marvellous, Victory).
#> k = 1, ..., 6: the levels of Block (VI, V, III, IV, II, I).
#> μ: the overall constant; α_i: the effect of nitro; γ_j: the effect of Variety; (αγ)_ij: the interaction of nitro and Variety.
#> u_k: the random effects of Block, independent between levels.
#> v_jk: the random effects of Variety:Block, independent between levels.
#> ε_ijk: independent errors; random effects and errors are independent.
#> 
#> The effects are identified by the contrasts of the fit: nitro, Variety: contr.treatment (the first level's effects are 0).
pm_equation(fm, type = "fitted")
#> fitted yield = 80 + 18.5 [nitro = 0.2] + 34.67 [nitro = 0.4]
#>                + 44.83 [nitro = 0.6] + 6.667 [Variety = Marvellous]
#>                - 8.5 [Variety = Victory]
#>                + 3.333 [nitro = 0.2] [Variety = Marvellous]
#>                - 4.167 [nitro = 0.4] [Variety = Marvellous]
#>                - 4.667 [nitro = 0.6] [Variety = Marvellous]
#>                - 0.3333 [nitro = 0.2] [Variety = Victory]
#>                + 4.667 [nitro = 0.4] [Variety = Victory]
#>                + 2.167 [nitro = 0.6] [Variety = Victory]
#> σ̂_{Block}² = 214.5
#> σ̂_{Variety:Block}² = 106.1
#> σ̂² = 177.1
#> 
#> Indicators [f = b] are 1 at level b of factor f, else 0.
#> 
#> Estimates rounded to 4 significant digits.
#> The equation is the fixed part: the mean of a typical unit (random effects 0).
oats <- transform(Oats, nitro = as.numeric(as.character(nitro)))
fv <- lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = oats)
eq <- pm_equation(fv, type = "by")     # one line per Variety in nitro
eq
#> Variety = Golden Rain:  fitted yield = 81.9 + 75.33 nitro
#> Variety = Marvellous:   fitted yield = 90.42 + 64.58 nitro
#> Variety = Victory:      fitted yield = 73.3 + 81.08 nitro
#> 
#> Estimates rounded to 4 significant digits; their SEs, df and limits: pm_publish() of the result.
#> Equations of a typical unit (random effects 0).
pm_publish(eq)                         # the coefficients with SEs, Kenward-Roger df and limits
#> ─────────────────────────────────────────────────────────────────────────────
#> Variety      Coefficient  Estimate     SE    df  Lower 95%  Upper 95%       p
#> ─────────────────────────────────────────────────────────────────────────────
#> Golden Rain  Intercept       81.90   8.57  12.8      63.36     100.44  <0.001
#>              nitro           75.33  11.86  51.0      51.53      99.14  <0.001
#> Marvellous   Intercept       90.42   8.57  12.8      71.88     108.95  <0.001
#>              nitro           64.58  11.86  51.0      40.78      88.39  <0.001
#> Victory      Intercept       73.30   8.57  12.8      54.76      91.84  <0.001
#>              nitro           81.08  11.86  51.0      57.28     104.89  <0.001
#> ─────────────────────────────────────────────────────────────────────────────
#> Coefficients of the equations of yield for each level of Variety in nitro.
#> Degrees of freedom: Kenward-Roger.
#> Equations of a typical unit (random effects 0).
```
