# Other model classes: mmrm, betareg, and the emmeans / marginaleffects fallback

``` r

library(predictmeans)
library(ggplot2)
```

predictmeans has its own code for `lm`, `aov`, `glm` (with
[`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html)), `gls`,
`lme`, `lmer`, `glmer`, `glmmTMB`, `gam`,
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
fits, the ordinal and categorical models, `mmrm`, `betareg` and the
survival models `coxph`, `coxme` and `survreg`. For any other class, the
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
| **emmeans** | emmeans supports the class (`rq`, `gee`, `geeglm`, …) | the design rows for predictmeans’ grid, coefficients, covariance, the df of each mean, contrast and joint test, the link |
| the default methods | [`coef()`](https://rdrr.io/r/stats/coef.html) and [`vcov()`](https://rdrr.io/r/stats/vcov.html) work and agree | as for any new class ([`?pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)) |
| **marginaleffects** | it can set the coefficients and predict on the link scale | the derivatives of those predictions, used only when they are exactly linear in the coefficients |

The grid, weights, empty cells, pairs, adjustments, letters and plots
are always predictmeans’ own. Every result says where its basis came
from: `settings$source` (`"model"`, `"emmeans"` or `"marginaleffects"`)
and, for the last two, the advice line `foreign_basis`.

## Repeated measures: mmrm

FEV1 of patients in two arms over four visits, with an unstructured
covariance of the visits within a patient
([`mmrm::fev_data`](https://openpharma.github.io/mmrm/latest-tag/reference/fev_data.html)).
The df method is chosen when the model is fitted (`mmrm(method = )`);
predictmeans uses mmrm’s df for every mean and pair
([`mmrm::df_1d()`](https://openpharma.github.io/mmrm/latest-tag/reference/df_1d.html))
and for joint tests
([`mmrm::df_md()`](https://openpharma.github.io/mmrm/latest-tag/reference/df_md.html)).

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

    ## [1] "Satterthwaite (mmrm)"

The treatment differences at all four visits in one joint F test:

``` r

L <- t(sapply(1:4, function(i) replace(numeric(8), c(2 * i - 1, 2 * i), c(-1, 1))))
contrastmeans(fit_mmrm, "ARMCD:AVISIT", ctrmatrix = L, joint = TRUE)$joint
```

    ##   df1      df2  F.ratio     p.value
    ## 1   4 143.6541 28.23314 2.62429e-17

These numbers were checked against SAS PROC MIXED
(`tests/testthat/test-mmrm-betareg.R`): an unstructured covariance and
an AR(1) covariance with 5 of 48 values missing give the same means,
SEs, df and F tests as `DDFM=SATTERTHWAITE`, all 77 and 118 printed
values.

**Kenward-Roger.** Fit with
`method = "Kenward-Roger", vcov = "Kenward-Roger-Linear"`: that equals
SAS `DDFM=KR` (and `KR(FIRSTORDER)` for AR(1) and other covariances that
are not linear in their parameters), the same rule as predictmeans’ own
Kenward-Roger for `lmer`, `lme` and `gls`. mmrm’s default Kenward-Roger
covariance depends on how mmrm parametrises the covariance (in the SAS
check of an unstructured covariance its SEs were smaller than the
unadjusted ones), and predictmeans says so.

``` r

fit_kr <- mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev_data,
               method = "Kenward-Roger", vcov = "Kenward-Roger-Linear")
pm_kr <- predictmeans(fit_kr, "ARMCD")
pm_kr$means[, c("ARMCD", "estimate", "std.error", "df")]
```

    ##   ARMCD estimate std.error       df
    ## 1   PBO 40.89386 0.4696595 178.9068
    ## 2   TRT 44.65593 0.4735666 158.0614

``` r

pm_kr$settings$df_method
```

    ## [1] "Kenward-Roger (mmrm, vcov = \"Kenward-Roger-Linear\")"

``` r

fit_kr_default <- mmrm(FEV1 ~ RACE + ARMCD * AVISIT + us(AVISIT | USUBJID), data = fev_data, method = "Kenward-Roger")
advice(predictmeans(fit_kr_default, "ARMCD"))$text
```

    ## [1] "The SEs use mmrm's default Kenward-Roger covariance, which differs from SAS DDFM=KR; refit with vcov = \"Kenward-Roger-Linear\" for the standard adjustment."

## Proportions: betareg

Gasoline yield, a proportion, for 10 batches of crude oil and the
temperature at which all gasoline has vaporised
([`betareg::GasolineYield`](https://rdrr.io/pkg/betareg/man/GasolineYield.html)).
The means are of the mean model, on its logit scale, with the mean
proportions (`response`) back-transformed by the inverse link; a
precision model (`| temp`) does not enter the means. The tests are z
tests (an ML fit with no residual variance), as betareg’s summary and
emmeans.

``` r

library(betareg)
data("GasolineYield", package = "betareg")
fit_beta <- betareg(yield ~ batch + temp | temp, data = GasolineYield)
pm_beta <- predictmeans(fit_beta, "batch", adj = "tukey")
pm_beta$means[, c("batch", "estimate", "std.error", "response", "response.conf.low", "response.conf.high")]
```

    ##    batch   estimate  std.error   response response.conf.low response.conf.high
    ## 1      1 -0.8809293 0.04815599 0.29298525        0.27382272         0.31291095
    ## 2      2 -1.1856508 0.08091871 0.23403770        0.20681226         0.26365584
    ## 3      3 -0.9175787 0.08027454 0.28545150        0.25446971         0.31859340
    ## 4      4 -1.4528450 0.04913602 0.18956410        0.17520909         0.20480318
    ## 5      5 -1.3287540 0.04925376 0.20936555        0.19383368         0.22579339
    ## 6      6 -1.4634724 0.05221534 0.18793681        0.17281417         0.20405635
    ## 7      7 -1.8606580 0.05443315 0.13462638        0.12267435         0.14754704
    ## 8      8 -1.9183340 0.05620417 0.12804746        0.11624373         0.14085873
    ## 9      9 -2.1234780 0.06008033 0.10683574        0.09610835         0.11860338
    ## 10    10 -2.4829170 0.05629735 0.07706447        0.06957360         0.08528794

``` r

pm_beta$settings[c("source", "df_method")]
```

    ## $source
    ## [1] "model"
    ## 
    ## $df_method
    ## [1] "asymptotic (z)"

They equal emmeans’ (`mode = "link"`):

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

![](other-classes_files/figure-html/unnamed-chunk-7-1.png)

## Through emmeans: quantile regression

The median yield of each batch
([`quantreg::rq`](https://rdrr.io/pkg/quantreg/man/rq.html),
`tau = 0.5`). rq has no adapter in predictmeans, so the basis and the df
(here one df for all rows, n - p) come from emmeans.

``` r

library(quantreg)
fit_rq <- rq(yield ~ batch + temp, data = GasolineYield, tau = 0.5)
pm_rq <- predictmeans(fit_rq, "batch")
head(pm_rq$means[, c("batch", "estimate", "std.error", "df")], 4)
```

    ##   batch  estimate   std.error df
    ## 1     1 0.3262578 0.007807313 21
    ## 2     2 0.2420435 0.017534644 21
    ## 3     3 0.2785792 0.009962022 21
    ## 4     4 0.2071150 0.007946153 21

``` r

pm_rq$settings[c("source", "df_method")]
```

    ## $source
    ## [1] "emmeans"
    ## 
    ## $df_method
    ## [1] "emmeans (one df for all rows)"

``` r

advice(pm_rq)$text
```

    ## [1] "Class 'rq' has no adapter in predictmeans: the means and SEs use emmeans' linear basis; df: emmeans (one df for all rows)."

## Survival models: what the numbers are

`coxph` (with strata, `cluster =` and
[`frailty()`](https://rdrr.io/pkg/survival/man/frailty.html) terms),
`coxme` and `survreg` have their own code, with Wald z tests as SAS PROC
PHREG and LIFEREG; the results equal SAS on the same data
(`tests/testthat/test-survival.R`).

- A Cox model has no intercept, so its means are log hazards relative to
  the data’s average linear predictor (the same whatever the coding of
  the factors); their differences are log hazard ratios.
  Back-transformed they are relative hazards. With a frailty
  ([`frailty()`](https://rdrr.io/pkg/survival/man/frailty.html)) or a
  random effect (`coxme`), the hazard ratios are conditional on it (a
  typical cluster); with `cluster =`, the SEs are robust and the hazard
  ratios population-averaged. The advice line says which.
- Terms that give no mean (`tt()`,
  [`pspline()`](https://rdrr.io/pkg/survival/man/pspline.html),
  [`ridge()`](https://rdrr.io/pkg/survival/man/ridge.html), an
  interaction with
  [`strata()`](https://rdrr.io/pkg/survival/man/strata.html),
  `frailty(sparse = FALSE)`) stop with a message that names their
  coefficients.
- A `survreg` fit’s means are on the log-time scale; back-transformed
  they are the median survival time (log-normal, log-logistic), the mean
  survival time (exponential) or the characteristic time at which 63%
  have had the event (Weibull). Their differences are log time ratios.

``` r

library(survival)
lung2 <- na.omit(lung[, c("time", "status", "ph.ecog", "sex", "age", "inst")])
lung2$ecog <- factor(lung2$ph.ecog)
lung2$sex <- factor(lung2$sex)
lung2$age_c <- lung2$age - 60                    # age in years from 60
pm_cox <- predictmeans(coxph(Surv(time, status) ~ ecog + age_c, data = lung2), "ecog", pairwise = TRUE)
pm_cox$pairs[, c("level1", "level2", "estimate", "std.error", "p.value")]   # log hazard ratios
```

    ##   level1 level2   estimate std.error      p.value
    ## 1      0      1 -0.3579785 0.1988484 0.0718198379
    ## 2      0      2 -0.8607155 0.2313546 0.0001989626
    ## 3      1      2 -0.5027370 0.1934471 0.0093540666
    ## 4      0      3 -2.0996013 1.0292446 0.0413558943
    ## 5      1      3 -1.7416229 1.0201821 0.0877907112
    ## 6      2      3 -1.2388859 1.0219774 0.2254190352

``` r

pm_cox$settings$back_transform$estimate
```

    ## [1] "hazard relative to the data's average linear predictor"

``` r

pm_rob <- predictmeans(coxph(Surv(time, status) ~ ecog + age_c, data = lung2, cluster = inst), "ecog")
advice(pm_rob)$text
```

    ## [1] "SEs are robust (sandwich) by inst: hazard ratios are population-averaged; the model-based SEs would ignore the clustering."

``` r

pm_aft <- predictmeans(survreg(Surv(time, status) ~ ecog + age_c, data = lung2, dist = "lognormal"), "ecog")
pm_aft$means[, c("ecog", "estimate", "response", "response.conf.low", "response.conf.high")]
```

    ##   ecog estimate response response.conf.low response.conf.high
    ## 1    0 5.934764 377.9508         283.16775           504.4599
    ## 2    1 5.735281 309.6000         251.83139           380.6204
    ## 3    2 5.220521 185.0305         136.33065           251.1269
    ## 4    3 4.932399 138.7119          17.70219          1086.9273

``` r

pm_aft$settings$back_transform$estimate
```

    ## [1] "median survival time"

The hazard ratios of all pairs, with Tukey-adjusted simultaneous limits
(filled points: significant after the adjustment):

``` r

pm_hr <- predictmeans(coxph(Surv(time, status) ~ ecog + sex + age_c, data = lung2), "ecog", pairwise = TRUE,
                      adj = "tukey")
autoplot(pm_hr, type = "pairs")
```

![](other-classes_files/figure-html/unnamed-chunk-10-1.png)

Survival curves of the ecog levels for women of average age
([`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md);
a curve averaged over sexes would have no exact limits, so the pattern
is stated), with their median survival times. In a stratified Cox model
each curve uses the baseline hazard of its stratum; the curves stop at
the last follow-up time.

``` r

sm <- survmeans(coxph(Surv(time, status) ~ ecog + sex + age_c, data = lung2), "ecog", at = list(sex = "2"))
sm$medians
```

    ##   ecog median conf.low conf.high
    ## 1    0    567      433       814
    ## 2    1    426      340       567
    ## 3    2    286      212       394
    ## 4    3    147       60        NA

``` r

autoplot(sm)
```

![](other-classes_files/figure-html/unnamed-chunk-11-1.png)

Checks of the model:
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
tests proportional hazards
([`cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html)), and
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
draws the deviance residuals and the scaled Schoenfeld residuals against
time (a flat line: a hazard ratio constant in time):

``` r

fit_cox <- coxph(Surv(time, status) ~ ecog + sex + age_c, data = lung2)
pm_check(fit_cox)
```

    ## Checks of a coxph model (226 observations)
    ## 
    ## Fit
    ##   OK Fit                                 no warnings                           
    ## 
    ## Residuals
    ##   !  Outliers (|deviance residual| > 3)  1 of 226: 57 (3.2)                    
    ## 
    ## Proportional hazards
    ##   OK Proportional hazards: ecog          3 df, km time                     0.11
    ##   OK Proportional hazards: sex           1 df, km time                     0.11
    ##   OK Proportional hazards: age_c         1 df, km time                     0.64
    ##   OK Proportional hazards: all terms     5 df, km time                     0.13
    ## 
    ## Notes
    ## ! Outliers (|deviance residual| > 3): Check these observations (times,
    ##     censoring, covariates) before anything else.
    ## 
    ## 1 worth a look: Outliers (|deviance residual| > 3).
    ## (! worth a look, i information, OK no concern.) Checks inform, they do not decide; see residplot().

``` r

residplot(fit_cox)
```

![](other-classes_files/figure-html/unnamed-chunk-12-1.png)

## What stops, and why

predictmeans stops with a message when it cannot give a right answer:

- emmeans gives a basis that is not linear in the coefficients (its
  response-scale modes, e.g. for `zeroinfl`), or one with more rows than
  the grid (`rq` with several `tau`): fit one model per quantile.
- Bayesian fits (`brmsfit`, `MCMCglmm`): their means come from posterior
  draws; use emmeans.
- `bias_adjust = TRUE` without `sigma` for a class without an adapter:
  predictmeans cannot know whether the model is normal on its scale.
- marginaleffects’ link predictions that are not exactly linear, or hold
  an offset.

``` r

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
