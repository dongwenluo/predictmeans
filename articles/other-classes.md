# Other model classes: emmeans and marginaleffects

``` r

library(predictmeans)
library(ggplot2)
```

predictmeans has its own code for `lm`, `aov`, `glm`, `gls`, `lme`,
`lmer`, `glmer`, `glmmTMB`, `gam`,
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
fits and the ordinal and categorical models. For any other class, the
means functions
([`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
[`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
[`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
[`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md))
take the linear basis from another package, chosen once in this order:

| source | when | what predictmeans takes from it |
|----|----|----|
| **emmeans** | emmeans supports the class (`betareg`, `rq`, `survreg`, `coxph`, `mmrm`, `gee`, …) | the design rows for predictmeans’ grid, coefficients, covariance, the df of each mean, contrast and joint test, the link |
| the default methods | [`coef()`](https://rdrr.io/r/stats/coef.html) and [`vcov()`](https://rdrr.io/r/stats/vcov.html) work and agree | as for any new class ([`?pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)) |
| **marginaleffects** | it can set the coefficients and predict on the link scale | the derivatives of those predictions, used only when they are exactly linear in the coefficients |

The grid, weights, empty cells, pairs, adjustments, letters and plots
are predictmeans’ own, so the means equal emmeans’ for the same grid and
weights. Every result says where its basis came from: `settings$source`
and the advice line `foreign_basis`.

## Proportions: betareg

Gasoline yield, a proportion, for 10 batches of crude oil and the
temperature at which all gasoline has vaporised
([`betareg::GasolineYield`](https://rdrr.io/pkg/betareg/man/GasolineYield.html)).

``` r

library(betareg)
data("GasolineYield", package = "betareg")
fit_beta <- betareg(yield ~ batch + temp, data = GasolineYield)
pm_beta <- predictmeans(fit_beta, "batch", adj = "tukey")
pm_beta$means[, c("batch", "estimate", "std.error", "response", "response.conf.low", "response.conf.high")]
```

    ##    batch   estimate  std.error   response response.conf.low response.conf.high
    ## 1      1 -0.7898118 0.05592246 0.31220908        0.28917015         0.33621537
    ## 2      2 -1.1949438 0.07771652 0.23237591        0.20631781         0.26064436
    ## 3      3 -0.9452308 0.07395256 0.27984496        0.25158530         0.30996425
    ## 4      4 -1.4578266 0.06175279 0.18879997        0.17095702         0.20803789
    ## 5      5 -1.3837889 0.06528241 0.20040118        0.18068106         0.22169124
    ## 6      6 -1.4773789 0.06888910 0.18582365        0.16625581         0.20712244
    ## 7      7 -1.9738484 0.07313270 0.12197613        0.10743763         0.13817741
    ## 8      8 -2.0216400 0.07775523 0.11694952        0.10210628         0.13362939
    ## 9      9 -2.1317477 0.09130198 0.10604919        0.09024096         0.12424846
    ## 10    10 -2.5175407 0.08457907 0.07463763        0.06396525         0.08692529

``` r

pm_beta$settings[c("source", "df_method")]
```

    ## $source
    ## [1] "emmeans"
    ## 
    ## $df_method
    ## [1] "asymptotic (z)"

``` r

advice(pm_beta)$text
```

    ## [1] "Class 'betareg' has no adapter in predictmeans: the means and SEs use emmeans' linear basis (mode = \"link\"); df: asymptotic (z)."

The means are on the logit scale of the mean model (emmeans’
`mode = "link"`), with the proportions (`response`) back-transformed by
the inverse link. The tests are z tests: the model has no residual df.
They equal emmeans’:

``` r

library(emmeans)
em <- emmeans(fit_beta, ~ batch, mode = "link")
all.equal(pm_beta$means$estimate, summary(em)$emmean)
```

    ## [1] TRUE

``` r

all.equal(pm_beta$means$response, summary(em, type = "response")$response)
```

    ## [1] TRUE

``` r

autoplot(pm_beta, scale = "response")
```

![](other-classes_files/figure-html/unnamed-chunk-4-1.png)

## Repeated measures: mmrm

FEV1 of patients in two arms over four visits, with an unstructured
covariance of the visits within a patient
([`mmrm::fev_data`](https://openpharma.github.io/mmrm/latest-tag/reference/fev_data.html)).
mmrm gives Satterthwaite (default) or Kenward-Roger df; predictmeans
uses them for every mean, pair and joint test.

``` r

library(mmrm)
fit_mmrm <- mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev_data)
pm_mmrm <- predictmeans(fit_mmrm, "ARMCD:AVISIT", atvar = "AVISIT")
subset(pm_mmrm$pairs, !is.na(by), c(by, level1, level2, estimate, std.error, df, p.value))   # within each visit
```

    ##     by   level1   level2  estimate std.error       df      p.value
    ## 1 VIS1 PBO:VIS1 TRT:VIS1 -3.775557 1.0762774 146.2690 6.001485e-04
    ## 2 VIS2 PBO:VIS2 TRT:VIS2 -3.758183 0.8530774 148.3047 2.011686e-05
    ## 3 VIS3 PBO:VIS3 TRT:VIS3 -3.108025 0.6893227 131.6525 1.426107e-05
    ## 4 VIS4 PBO:VIS4 TRT:VIS4 -4.406501 1.6808180 133.3393 9.767860e-03

``` r

pm_mmrm$settings$df_method
```

    ## [1] "Satterthwaite (mmrm, through emmeans)"

The treatment differences at all four visits in one joint F test, with
mmrm’s df for several contrasts
([`mmrm::df_md()`](https://openpharma.github.io/mmrm/latest-tag/reference/df_md.html)):

``` r

L <- t(sapply(1:4, function(i) replace(numeric(8), c(2 * i - 1, 2 * i), c(-1, 1))))
contrastmeans(fit_mmrm, "ARMCD:AVISIT", ctrmatrix = L, joint = TRUE)$joint
```

    ##   df1      df2  F.ratio     p.value
    ## 1   4 143.6541 28.23314 2.62429e-17

With `method = "Kenward-Roger"` the covariance is mmrm’s adjusted one
and the df are Kenward-Roger’s:

``` r

fit_kr <- mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev_data, method = "Kenward-Roger")
pm_kr <- predictmeans(fit_kr, "ARMCD")
pm_kr$means[, c("ARMCD", "estimate", "std.error", "df")]
```

    ##   ARMCD estimate std.error       df
    ## 1   PBO 40.89386 0.4646352 178.9068
    ## 2   TRT 44.65593 0.4686525 158.0614

``` r

pm_kr$settings$df_method
```

    ## [1] "Kenward-Roger (mmrm, through emmeans)"

## Survival: what the back-transformed values are

For a Weibull `survreg` fit the means are of the linear predictor (log
time); back-transformed they are the scale of the time distribution, not
its mean. For `coxph` there is no intercept, so the back-transformed
values are hazards relative to the baseline (all covariates at 0, first
factor levels). predictmeans names them so and never calls them means.

``` r

library(survival)
lung2 <- na.omit(lung[, c("time", "status", "ph.ecog", "age")])
lung2$ecog <- factor(lung2$ph.ecog)
lung2$age_c <- lung2$age - 60                    # the baseline: a patient of 60
pm_cox <- predictmeans(coxph(Surv(time, status) ~ ecog + age_c, data = lung2), "ecog")
pm_cox$means[, c("ecog", "estimate", "response")]
```

    ##   ecog   estimate response
    ## 1    0 0.02652468 1.026880
    ## 2    1 0.38524714 1.469978
    ## 3    2 0.88332556 2.418931
    ## 4    3 2.13385581 8.447376

``` r

pm_cox$settings$back_transform$estimate
```

    ## [1] "hazard relative to the baseline (covariates at 0, first levels)"

``` r

predictmeans(survreg(Surv(time, status) ~ ecog + age_c, data = lung2), "ecog")$settings$back_transform$estimate
```

    ## [1] "inverse link of the linear predictor (the class's own quantity, not always a mean)"

## What stops, and why

predictmeans stops with a message when it cannot give a right answer:

- emmeans gives a basis that is not linear in the coefficients (its
  response-scale modes, e.g. for `zeroinfl`), or one with more rows than
  the grid (`rq` with several `tau`): fit one model per quantile.
- Bayesian fits (`brmsfit`, `MCMCglmm`): their means come from posterior
  draws; use emmeans.
- `bias_adjust = TRUE` without `sigma`: predictmeans cannot know whether
  the model is normal on its scale.
- marginaleffects’ link predictions that are not exactly linear, or hold
  an offset.

``` r

library(quantreg)
predictmeans(rq(yield ~ batch + temp, data = GasolineYield, tau = c(0.25, 0.75)), "batch")
```

    ## Error:
    ## ! For class 'rqs', emmeans' basis has 64 rows for 32 grid rows (a multivariate fit, e.g. several quantiles or responses): fit one model per response.

An offset is left out (set to 0), as for every class, where emmeans adds
its mean; the advice line says so. Permutation tests, the bootstrap,
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md),
[`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
and [`anova()`](https://rdrr.io/r/stats/anova.html) still need code for
the class and say which classes they handle.

## A class neither package supports

Write methods for the adapter generics
[`pm_coef()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md),
[`pm_vcov()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
and
[`pm_basis()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
(and
[`pm_df()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
for df of your own); see
[`?pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
for a worked example. A class with its own methods always uses them,
never the packages above.
