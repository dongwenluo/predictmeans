# Other model classes: mmrm, betareg, and the emmeans / marginaleffects fallback

``` r

library(predictmeans)
library(ggplot2)
```

predictmeans has its own code for `lm`, `aov`, `glm` (with
[`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html)), `gls`,
`lme`, `lmer`, `glmer`, `glmmTMB`, `gam`,
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
fits, the ordinal and categorical models, `mmrm`, `betareg`, the
survival models `coxph`, `coxme` and `survreg`,
[`MASS::glmmPQL`](https://rdrr.io/pkg/MASS/man/glmmPQL.html) and
[`MASS::rlm`](https://rdrr.io/pkg/MASS/man/rlm.html), shape-constrained
`scam` fits, single-trait gaussian `sommer` fits (`mmes()`, `mmer()`)
and `dwreml` fits, several responses in one fit
(`lm(cbind(y1, y2) ~ ...)`,
[`VGAM::vglm`](https://rdrr.io/pkg/VGAM/man/vglm.html)), and Bayesian
`brms`, `rstanarm` and `MCMCglmm` fits. For any other class, the means
functions
([`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
[`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
[`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
[`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md))
take the linear basis from another package, chosen once in this order:

| source | when | what predictmeans takes from it |
|----|----|----|
| **emmeans** | emmeans supports the class (`rq`, …) | the design rows for predictmeans’ grid, coefficients, covariance, the df of each mean, contrast and joint test, the link |
| the default methods | [`coef()`](https://rdrr.io/r/stats/coef.html) and [`vcov()`](https://rdrr.io/r/stats/vcov.html) work and agree | as for any new class ([`?pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)) |
| **marginaleffects** | it can set the coefficients and predict on the link scale | the derivatives of those predictions, used only when they are exactly linear in the coefficients |

The grid, weights, empty cells, pairs, adjustments, letters and plots
are always predictmeans’ own. Every result says where its basis came
from: `settings$source` (`"model"`, `"emmeans"` or `"marginaleffects"`)
and, for the last two, the advice line `foreign_basis`.

GEE and survey fits are not foreign:
[`geepack::geeglm()`](https://rdrr.io/pkg/geepack/man/geeglm.html) and
[`survey::svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html) are
`glm` fits whose [`vcov()`](https://rdrr.io/r/stats/vcov.html) is the
sandwich and the design-based covariance, and
[`gee::gee()`](https://rdrr.io/pkg/gee/man/gee.html) fits use their
`robust.variance` with z tests. The means, SEs and df equal emmeans’
(`tests/testthat/test-gee-survey.R`), except that binomial and Poisson
`geeglm` fits get z tests where emmeans uses the residual df. For a
`svyglm` fit, `weights = "proportional"` and `"cells"` weight the factor
cells by their survey-weighted shares, with covariates held at one value
(advice `survey_covariates_fixed`); `weights = "rows"` averages over the
rows, so the means are population means (the predictive margins of
[`survey::svypredmeans()`](https://rdrr.io/pkg/survey/man/svypredmeans.html)).
The SEs include the sampling error of the shares or of the covariate mix
(see
[`?Kmatrix`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)).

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
summary(pm_mmrm)
```

    ## Predicted means for 'ARMCD:AVISIT' (mmrm model; df: Satterthwaite (mmrm))
    ## Confidence limits: 95%
    ## Each mean: averaged over RACE with equal weights.
    ## 
    ##  AVISIT ARMCD estimate std.error    df conf.low conf.high group
    ##    VIS1   PBO    33.34    0.7567 148.6    31.85     34.84    a 
    ##    VIS1   TRT    37.12    0.7640 143.9    35.61     38.63     b
    ##    VIS2   PBO    38.17    0.6080 150.5    36.97     39.37    a 
    ##    VIS2   TRT    41.93    0.5977 146.2    40.75     43.11     b
    ##    VIS3   PBO    43.67    0.4625 131.1    42.76     44.59    a 
    ##    VIS3   TRT    46.78    0.5073 130.2    45.78     47.79     b
    ##    VIS4   PBO    48.39    1.1888 134.1    46.04     50.74    a 
    ##    VIS4   TRT    52.80    1.1878 132.5    50.45     55.15     b
    ## 
    ## 4 pairwise comparisons within each level of AVISIT; 4 with p < 0.05.
    ##    by  contrast estimate std.error    df conf.low conf.high statistic   p.value
    ##  VIS1 PBO - TRT   -3.776    1.0763 146.3   -5.903    -1.648    -3.508 0.0006001
    ##  VIS2 PBO - TRT   -3.758    0.8531 148.3   -5.444    -2.072    -4.405   < 1e-04
    ##  VIS3 PBO - TRT   -3.108    0.6893 131.7   -4.472    -1.744    -4.509   < 1e-04
    ##  VIS4 PBO - TRT   -4.407    1.6808 133.3   -7.731    -1.082    -2.622  0.009768
    ## 
    ## SED: min 0.6893, mean 1.075, max 1.681
    ## LSD (5%): min 1.364, mean 2.125, max 3.325 (they differ: use each pair's p-value or LSD)
    ## p-values: t tests, not adjusted.
    ## Means sharing a letter: no difference detected at the 5% level within each level of AVISIT (not evidence that they are equal).

``` r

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

| Term         | Num df | Den df |     F |       p |
|:-------------|-------:|-------:|------:|--------:|
| ARMCD:AVISIT |      4 |  143.7 | 28.23 | \<0.001 |

Joint test of the contrasts given over the means of ARMCD:AVISIT.  
Denominator df: Satterthwaite (mmrm).

These numbers were checked against SAS PROC MIXED in the package tests:
an unstructured covariance and an AR(1) covariance with 5 of 48 values
missing give the same means, SEs, df and F tests as
`DDFM=SATTERTHWAITE`, all 77 and 118 printed values.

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
summary(pm_kr)
```

    ## Predicted means for 'ARMCD' (mmrm model; df: Kenward-Roger (mmrm, vcov = "Kenward-Roger-Linear"))
    ## Confidence limits: 95%
    ## Each mean: averaged over RACE, AVISIT with equal weights.
    ## 
    ##  ARMCD estimate std.error    df conf.low conf.high
    ##    PBO    40.89    0.4697 178.9    39.97     41.82
    ##    TRT    44.66    0.4736 158.1    43.72     45.59
    ## 
    ## SED: 0.6687 (equal for all pairs)
    ## LSD (5%): 1.32 (equal for all pairs)
    ## No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the two means.

``` r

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

**The covariance of the visits.**
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
gives the variances and covariances (other structures: variances and
correlations) with standard errors and intervals, which
[`mmrm::VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html) does not
have;
[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
the share of the variance that the fixed effects explain.

``` r

varcomp(fit_mmrm)
```

| Component                | Estimate |    SE | 2.5 % | 97.5 % |
|:-------------------------|---------:|------:|------:|-------:|
| USUBJID: VIS1            |    40.73 |  4.94 | 32.55 |  52.46 |
| USUBJID: cov(VIS1, VIS2) |    14.27 |  3.23 |  8.85 |  18.87 |
| USUBJID: cov(VIS1, VIS3) |     5.14 |  2.55 |  0.23 |   9.66 |
| USUBJID: cov(VIS1, VIS4) |    13.53 |  7.46 | -1.01 |  26.68 |
| USUBJID: VIS2            |    26.22 |  3.15 | 21.00 |  33.68 |
| USUBJID: cov(VIS2, VIS3) |     2.64 |  2.02 | -1.30 |   6.37 |
| USUBJID: cov(VIS2, VIS4) |     7.32 |  4.65 | -1.70 |  15.88 |
| USUBJID: VIS3            |    14.95 |  1.88 | 11.86 |  19.44 |
| USUBJID: cov(VIS3, VIS4) |     1.03 |  4.07 | -6.85 |   8.83 |
| USUBJID: VIS4            |    95.60 | 11.88 | 76.00 | 123.95 |

Limits of the variances by the Satterthwaite method.

``` r

fit_ar1h <- mmrm(FEV1 ~ RACE + ARMCD * AVISIT + ar1h(AVISIT | ARMCD / USUBJID), data = fev_data)
varcomp(fit_ar1h)                      # a covariance for each arm
```

| Component                | Estimate |    SE | 2.5 % | 97.5 % |
|:-------------------------|---------:|------:|------:|-------:|
| PBO:USUBJID.VIS1         |    34.15 |  5.83 | 25.09 |  49.23 |
| PBO:USUBJID.VIS2         |    22.74 |  3.88 | 16.71 |  32.76 |
| PBO:USUBJID.VIS3         |    15.60 |  2.69 | 11.43 |  22.57 |
| PBO:USUBJID.VIS4         |    85.09 | 14.99 | 61.94 | 124.23 |
| Correlation: PBO:USUBJID |     0.18 |  0.08 |  0.02 |   0.33 |
| TRT:USUBJID.VIS1         |    45.17 |  7.73 | 33.16 |  65.17 |
| TRT:USUBJID.VIS2         |    28.43 |  4.70 | 21.08 |  40.45 |
| TRT:USUBJID.VIS3         |    16.06 |  3.14 | 11.33 |  24.53 |
| TRT:USUBJID.VIS4         |   110.65 | 19.41 | 80.65 | 161.24 |
| Correlation: TRT:USUBJID |     0.27 |  0.08 |  0.10 |   0.43 |

Limits of the variances by the Satterthwaite method.

``` r

R2_model(fit_mmrm)
```

| Component | R2 (%) |
|:----------|-------:|
| Total     |  49.05 |
| Fixed     |  49.05 |
| Random    |   0.00 |

Adjusted R2 (Piepho). The percentage of the total variance explained by
the model and by each part of it.

**Checks.**
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
and
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
use the normalized residuals (`residuals(fit, type = "normalized")`: the
correlation within a patient removed).
[`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
with `group` deletes whole patients, the usual question for repeated
measures:

``` r

residplot(fit_mmrm)
```

![](other-classes_files/figure-html/unnamed-chunk-6-1.png)

``` r

cd <- CookD(fit_mmrm, group = "USUBJID", plot = FALSE)
head(sort(cd, decreasing = TRUE), 3)
```

    ##      PT138       PT86      PT139 
    ## 0.02988310 0.02684727 0.02077335

**Resampling tests.**
[`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
(new responses from the null model) and
[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
(Freedman-Lane) refit the model with mmrm’s own optimiser, about 20
refits a second for these data. Their results go to
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
and
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
as `permlist`. Use `nsim = 999` or more for a report.

``` r

bt <- bootmodels(fit_mmrm, nsim = 99, type = "III", seed = 1)
bt$ANOVA
```

    ##              Df      Chisq Pr(>Chisq) Boot_p_value
    ## (Intercept)   1 16698.4796     0.0000           NA
    ## RACE          2    73.5567     0.0000         0.01
    ## ARMCD         1    31.9713     0.0000         0.01
    ## AVISIT        3   426.6996     0.0000         0.01
    ## ARMCD:AVISIT  3     0.7519     0.8609         0.84

``` r

predictmeans(fit_mmrm, "ARMCD:AVISIT", atvar = "AVISIT", permlist = bt)$pairs[1:4, c("by", "contrast", "p.value")]
```

    ##     by  contrast p.value
    ## 1 VIS1 PBO - TRT    0.01
    ## 2 VIS2 PBO - TRT    0.01
    ## 3 VIS3 PBO - TRT    0.01
    ## 4 VIS4 PBO - TRT    0.02

**Few patients.** With an unstructured covariance the *joint* F tests
with mmrm’s default Satterthwaite df reject too often. In a simulation
without any effect (14 patients, 4 visits, some visits missing; test of
the interaction at 5%) they rejected 15%, Kenward-Roger-Linear 6.5%,
[`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
6.5%,
[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
5%.
[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
and `contrastmeans(joint = TRUE)` say so when it matters (advice
`mmrm_few_subjects`). Tests of single differences are little affected.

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
summary(pm_beta)
```

    ## Predicted means for 'batch' (betareg model; df: asymptotic (z))
    ## Confidence limits: 95%
    ## Each mean: covariates at their mean.
    ## 
    ##  batch estimate std.error  df conf.low conf.high response response.std.error
    ##      1  -0.8809   0.04816 Inf  -0.9753   -0.7865  0.29298           0.009975
    ##      2  -1.1857   0.08092 Inf  -1.3442   -1.0271  0.23404           0.014506
    ##      3  -0.9176   0.08027 Inf  -1.0749   -0.7602  0.28545           0.016373
    ##      4  -1.4528   0.04914 Inf  -1.5492   -1.3565  0.18956           0.007549
    ##      5  -1.3288   0.04925 Inf  -1.4253   -1.2322  0.20937           0.008153
    ##      6  -1.4635   0.05222 Inf  -1.5658   -1.3611  0.18794           0.007969
    ##      7  -1.8607   0.05443 Inf  -1.9673   -1.7540  0.13463           0.006342
    ##      8  -1.9183   0.05620 Inf  -2.0285   -1.8082  0.12805           0.006275
    ##      9  -2.1235   0.06008 Inf  -2.2412   -2.0057  0.10684           0.005733
    ##     10  -2.4829   0.05630 Inf  -2.5933   -2.3726  0.07706           0.004004
    ##  response.conf.low response.conf.high  group
    ##            0.27382            0.31291 a     
    ##            0.20681            0.26366  bc   
    ##            0.25447            0.31859 ab    
    ##            0.17521            0.20480   c   
    ##            0.19383            0.22579   c   
    ##            0.17281            0.20406   c   
    ##            0.12267            0.14755    d  
    ##            0.11624            0.14086    d  
    ##            0.09611            0.11860     e 
    ##            0.06957            0.08529      f
    ## 
    ## 45 pairwise comparisons; 36 with adjusted p < 0.05.
    ##  contrast estimate std.error  df adj.conf.low adj.conf.high statistic   p.value
    ##     1 - 2  0.30472   0.09451 Inf     0.005728       0.60372    3.2243  0.001263
    ##     1 - 3  0.03665   0.09475 Inf    -0.263125       0.33642    0.3868    0.6989
    ##     2 - 3 -0.26807   0.11387 Inf    -0.628313       0.09217   -2.3542   0.01856
    ##     1 - 4  0.57192   0.06086 Inf     0.379361       0.76447    9.3966   < 1e-04
    ##     2 - 4  0.26719   0.09506 Inf    -0.033530       0.56792    2.8109   0.00494
    ##     3 - 4  0.53527   0.09539 Inf     0.233470       0.83706    5.6111   < 1e-04
    ##     1 - 5  0.44782   0.06250 Inf     0.250081       0.64557    7.1647   < 1e-04
    ##     2 - 5  0.14310   0.09505 Inf    -0.157606       0.44381    1.5056    0.1322
    ##     3 - 5  0.41118   0.09523 Inf     0.109912       0.71244    4.3179   < 1e-04
    ##     4 - 5 -0.12409   0.06247 Inf    -0.321731       0.07355   -1.9864   0.04699
    ##     1 - 6  0.58254   0.06381 Inf     0.380657       0.78443    9.1288   < 1e-04
    ##     2 - 6  0.27782   0.09667 Inf    -0.027999       0.58364    2.8740  0.004053
    ##     3 - 6  0.54589   0.09695 Inf     0.239167       0.85262    5.6305   < 1e-04
    ##     4 - 6  0.01063   0.06366 Inf    -0.190761       0.21202    0.1669    0.8674
    ##     5 - 6  0.13472   0.06531 Inf    -0.071900       0.34134    2.0628   0.03913
    ##     1 - 7  0.97973   0.06397 Inf     0.777344       1.18211   15.3151   < 1e-04
    ##     2 - 7  0.67501   0.09795 Inf     0.365115       0.98490    6.8911   < 1e-04
    ##     3 - 7  0.94308   0.09842 Inf     0.631723       1.25444    9.5826   < 1e-04
    ##     4 - 7  0.40781   0.06361 Inf     0.206558       0.60907    6.4107   < 1e-04
    ##     5 - 7  0.53190   0.06561 Inf     0.324329       0.73948    8.1069   < 1e-04
    ##     6 - 7  0.39719   0.06656 Inf     0.186599       0.60777    5.9670   < 1e-04
    ##     1 - 8  1.03740   0.06095 Inf     0.844587       1.23022   17.0214   < 1e-04
    ##     2 - 8  0.73268   0.09918 Inf     0.418923       1.04644    7.3877   < 1e-04
    ##     3 - 8  1.00076   0.10010 Inf     0.684063       1.31745    9.9973   < 1e-04
    ##     4 - 8  0.46549   0.06001 Inf     0.275646       0.65533    7.7573   < 1e-04
    ##     5 - 8  0.58958   0.06307 Inf     0.390055       0.78911    9.3484   < 1e-04
    ##     6 - 8  0.45486   0.06340 Inf     0.254292       0.65543    7.1748   < 1e-04
    ##     7 - 8  0.05768   0.06198 Inf    -0.138410       0.25376    0.9306    0.3521
    ##     1 - 9  1.24255   0.06670 Inf     1.031528       1.45357   18.6286   < 1e-04
    ##     2 - 9  0.93783   0.10132 Inf     0.617276       1.25838    9.2559   < 1e-04
    ##     3 - 9  1.20590   0.10200 Inf     0.883196       1.52860   11.8223   < 1e-04
    ##     4 - 9  0.67063   0.06610 Inf     0.461523       0.87974   10.1462   < 1e-04
    ##     5 - 9  0.79472   0.06846 Inf     0.578141       1.01131   11.6087   < 1e-04
    ##     6 - 9  0.66001   0.06907 Inf     0.441504       0.87851    9.5562   < 1e-04
    ##     7 - 9  0.26282   0.06826 Inf     0.046875       0.47876    3.8504 0.0001179
    ##     8 - 9  0.20514   0.06269 Inf     0.006798       0.40349    3.2721  0.001067
    ##    1 - 10  1.60199   0.06386 Inf     1.399967       1.80401   25.0875   < 1e-04
    ##    2 - 10  1.29727   0.09910 Inf     0.983745       1.61079   13.0905   < 1e-04
    ##    3 - 10  1.56534   0.09974 Inf     1.249795       1.88088   15.6943   < 1e-04
    ##    4 - 10  1.03007   0.06329 Inf     0.829848       1.23030   16.2759   < 1e-04
    ##    5 - 10  1.15416   0.06564 Inf     0.946490       1.36184   17.5825   < 1e-04
    ##    6 - 10  1.01944   0.06635 Inf     0.809531       1.22936   15.3644   < 1e-04
    ##    7 - 10  0.62226   0.06563 Inf     0.414619       0.82990    9.4810   < 1e-04
    ##    8 - 10  0.56458   0.06018 Inf     0.374178       0.75499    9.3808   < 1e-04
    ##    9 - 10  0.35944   0.06714 Inf     0.147027       0.57185    5.3535   < 1e-04
    ##      p.adj  response
    ##    0.04155  0.058948
    ##          1  0.007534
    ##     0.3539 -0.051414
    ##    < 1e-04  0.103421
    ##     0.1326  0.044474
    ##    < 1e-04  0.095887
    ##    < 1e-04  0.083620
    ##     0.8904  0.024672
    ##  0.0006626  0.076086
    ##     0.6087 -0.019801
    ##    < 1e-04  0.105048
    ##     0.1128  0.046101
    ##    < 1e-04  0.097515
    ##          1  0.001627
    ##     0.5541  0.021429
    ##    < 1e-04  0.158359
    ##    < 1e-04  0.099411
    ##    < 1e-04  0.150825
    ##    < 1e-04  0.054938
    ##    < 1e-04  0.074739
    ##    < 1e-04  0.053310
    ##    < 1e-04  0.164938
    ##    < 1e-04  0.105990
    ##    < 1e-04  0.157404
    ##    < 1e-04  0.061517
    ##    < 1e-04  0.081318
    ##    < 1e-04  0.059889
    ##     0.9955  0.006579
    ##    < 1e-04  0.186150
    ##    < 1e-04  0.127202
    ##    < 1e-04  0.178616
    ##    < 1e-04  0.082728
    ##    < 1e-04  0.102530
    ##    < 1e-04  0.081101
    ##   0.004634  0.027791
    ##    0.03577  0.021212
    ##    < 1e-04  0.215921
    ##    < 1e-04  0.156973
    ##    < 1e-04  0.208387
    ##    < 1e-04  0.112500
    ##    < 1e-04  0.132301
    ##    < 1e-04  0.110872
    ##    < 1e-04  0.057562
    ##    < 1e-04  0.050983
    ##    < 1e-04  0.029771
    ## 
    ## SED: min 0.06001, mean 0.07725, max 0.1139
    ## LSD (5%, tukey): min 0.1898, mean 0.2444, max 0.3602 (they differ: use each pair's p-value or LSD)
    ## p-values: z tests, adjusted by 'tukey'.
    ## Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
    ## Back-transformed by the inverse link: 'response' is the mean.
    ## Covariates fixed at: temp = 332.1
    ## 
    ## Advice:
    ## i 4 of 45 pairs are judged differently by the average LSD than by their own
    ##   test (LSDs 0.19 to 0.36): use the p-values or pairs$lsd.

``` r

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

![](other-classes_files/figure-html/unnamed-chunk-10-1.png)

## Through emmeans: quantile regression

The median yield of each batch
([`quantreg::rq`](https://rdrr.io/pkg/quantreg/man/rq.html),
`tau = 0.5`). rq has no adapter in predictmeans, so the basis and the df
(here one df for all rows, n - p) come from emmeans.

``` r

library(quantreg)
fit_rq <- rq(yield ~ batch + temp, data = GasolineYield, tau = 0.5)
pm_rq <- predictmeans(fit_rq, "batch")
summary(pm_rq)
```

    ## Predicted means for 'batch' (rq model; df: emmeans (one df for all rows))
    ## Confidence limits: 95%
    ## Each mean: covariates at their mean.
    ## 
    ##  batch estimate std.error df conf.low conf.high
    ##      1  0.32626  0.007807 21  0.31002   0.34249
    ##      2  0.24204  0.017535 21  0.20558   0.27851
    ##      3  0.27858  0.009962 21  0.25786   0.29930
    ##      4  0.20711  0.007946 21  0.19059   0.22364
    ##      5  0.21190  0.028728 21  0.15216   0.27165
    ##      6  0.20461  0.002467 21  0.19948   0.20975
    ##      7  0.15576  0.027154 21  0.09929   0.21223
    ##      8  0.12569  0.008738 21  0.10751   0.14386
    ##      9  0.08429  0.016075 21  0.05086   0.11772
    ##     10  0.03211  0.022782 21 -0.01526   0.07949
    ## 
    ## SED: min 0.008174, mean 0.02283, max 0.03952
    ## LSD (5%): min 0.017, mean 0.04748, max 0.08219
    ## No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 45 pairs.
    ## Covariates fixed at: temp = 332.1
    ## 
    ## Advice:
    ## i Class 'rq' has no adapter in predictmeans: the means and SEs use emmeans'
    ##   linear basis; df: emmeans (one df for all rows).

``` r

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

## Survival models

`coxph` (with strata, `cluster =` and frailty terms), `coxme` and
`survreg` have their own code, with Wald z tests as SAS PROC PHREG and
LIFEREG; the results equal SAS on the same data. Cox means are log
hazards relative to the data’s average linear predictor and their
differences log hazard ratios; `survreg` means are on the log-time scale
and their differences log time ratios. The [survival
article](https://dongwenluo.github.io/predictmeans/articles/survival.md)
works through these models on one study: their checks
([`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md),
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)),
hazard ratios, survival curves
([`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)),
random effects and the comparison with SAS.

## Shape-constrained smooths (scam) and sommer

`scam` fits (monotone or convex smooths) take mgcv’s route: the basis is
scam’s own `predict(type = "lpmatrix")`, the coefficients its
constrained ones (`coefficients.t`) and the covariance `vcov(fit)`, so
every mean, curve and contrast equals `predict(fit, se.fit = TRUE)`; the
df are the residual df, or Satterthwaite df with random effects as
`s(g, bs = "re")`, as for `gam`. The SEs are conditional on the
smoothing parameters (scam has no correction for them).

`sommer` fits (`mmes()`, and the deprecated `mmer()`), single-trait and
gaussian: the fixed effects of the fit and their covariance from
sommer’s own [`predict()`](https://rdrr.io/r/stats/predict.html), so the
means equal sommer’s; sommer gives no df, so predictmeans uses
containment df from the factors of the random terms (as SAS without
`DDFM=`), which equal
[`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)’s containment df for
the same model. There is no Kenward-Roger adjustment; the advice says
when that matters (unbalanced groups, few df) and when a random term is
not made of factors (z tests). Multi-trait and non-gaussian fits stop.

Both classes give means, contrasts, curves, slopes and joint tests; the
functions that refit the model or use its residuals
([`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
…) stop and name what to use. Slopes of a scam smooth next to a flat
stretch (the edge of its constraint) have normal limits that cover
poorly (74% for 95% in a simulation); the advice `scam_constraint` says
when. Their tests are in `test-unsupported-smooths.R` and
`test-sommer.R`, not in the table below.

## Several responses in one fit: lm(cbind()), VGAM and dwreml

[`lm()`](https://rdrr.io/r/stats/lm.html) and
[`aov()`](https://rdrr.io/r/stats/aov.html) fit several responses at
once with [`cbind()`](https://rdrr.io/r/base/cbind.html);
[`VGAM::vglm()`](https://rdrr.io/pkg/VGAM/man/vglm.html) does so for
many distributions. The responses become the levels of a factor `trait`,
as in ASReml-R. A term given without it is taken for each response: the
means, pairs and letters are those of a fit of that response alone, and
nothing is averaged over responses.

``` r

fm <- lm(cbind(Sepal.Length, Petal.Length) ~ Species, data = iris)
predictmeans(fm, "Species", adj = "tukey")
```

| trait        | Species    |     Mean |   SE | Lower 95% | Upper 95% |
|:-------------|:-----------|---------:|-----:|----------:|----------:|
| Sepal.Length | setosa     | 5.01^(a) | 0.07 |      4.86 |      5.15 |
|              | versicolor | 5.94^(b) | 0.07 |      5.79 |      6.08 |
|              | virginica  | 6.59^(c) | 0.07 |      6.44 |      6.73 |
| Petal.Length | setosa     | 1.46^(a) | 0.06 |      1.34 |      1.58 |
|              | versicolor | 4.26^(b) | 0.06 |      4.14 |      4.38 |
|              | virginica  | 5.55^(c) | 0.06 |      5.43 |      5.67 |

Degrees of freedom of the means (residual): 147.  
Means sharing a letter: no difference detected at the 5% level, p
adjusted by ‘tukey’ within each level of trait (not evidence that they
are equal).  
Sepal.Length: SED 0.103; LSD (5%, tukey) 0.244. Petal.Length: SED
0.0861; LSD (5%, tukey) 0.204.

`"trait:Species"` also compares the responses, with their estimated
covariance (here lengths, in one unit). The same contrast of two
responses is the exact t test of `lm(y1 - y2 ~ ...)`; other pairs have
Satterthwaite df. One contrast tested jointly over the responses is
Hotelling’s T²:

``` r

contrastmeans(fm, "trait:Species", ctrmatrix = list("Sepal - Petal, setosa" = c(1, 0, 0, -1, 0, 0)))
```

| Contrast              | Estimate |   SE |    df | Lower 95% | Upper 95% |       p |
|:----------------------|---------:|-----:|------:|----------:|----------:|--------:|
| Sepal - Petal, setosa |     3.54 | 0.05 | 147.0 |      3.45 |      3.64 | \<0.001 |

Degrees of freedom: residual.  
Note: Some comparisons are between different responses (Sepal.Length,
Petal.Length): they mean something only for responses in the same unit.
Give the term without ‘trait’ to compare within each response.

``` r

pm_joint(fm, "trait:Species", ctrmatrix = rbind(c(0, 1, -1, 0, 0, 0), c(0, 0, 0, 0, 1, -1)))
```

| Term          | Num df | Den df |      F |       p |
|:--------------|-------:|-------:|-------:|--------:|
| trait:Species |      2 |    146 | 141.11 | \<0.001 |

Joint test of the contrasts given over the means of trait:Species.  
Denominator df: residual.

A `vglm()` fit works when the mean of each response has a linear
predictor of its own: `poissonff`, `binomialff`, `negbinomial`,
`uninormal`, `binormal`, `betaff`, `gamma2` and others, also with
constraints (`parallel =`). The tests are z tests. For normal responses
[`lm()`](https://rdrr.io/r/stats/lm.html) is better: its t tests are
exact, while `vglm()` uses the maximum-likelihood standard deviation
(the advice says how much too narrow its limits are). Families whose
mean is computed from several parameters (`zipoisson`, `weibullR`) stop
with a message, and the categorical families have their [own
article](https://dongwenluo.github.io/predictmeans/articles/ordinal.md).

With random effects or spatial correlation, stack the responses in one
column with a factor `trait` and fit the mixed model with `dwreml` (next
section; [`cbind()`](https://rdrr.io/r/base/cbind.html) does not work in
dwreml 1.0.95). The same rule applies, with Kenward-Roger df:
`"Variety"` means the varieties for each trait, `"trait:Variety"` also
compares the traits.

``` r

fit <- dwreml(y ~ trait + trait:Variety, random = ~ us(trait):Block, residual = ~ id(plot):us(trait), data = d)
predictmeans(fit, "Variety", adj = "tukey")
```

The other functions
([`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
…) take `lm` fits of one response and no `vglm` fits; those that handle
`dwreml` fits also take stacked responses, except
[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md).
Tests: `test-multi-response.R`.

## dwreml (ASReml-R syntax): field trials, multi-site trials, any variance structure

`dwreml` (Butler, Welham and others; not on CRAN) fits gaussian mixed
models written as in ASReml-R: AR1 x AR1 fields, `us()`, `corgh()`,
factor analytic, `dsum()` over sites, relationship matrices. How to
choose and use these structures is shown on real trials in [Variance
structures with
dwreml](https://dongwenluo.github.io/predictmeans/articles/variance-structures.md);
this section says how predictmeans computes with them. dwreml gives no
predicted means yet, no denominator df, and its
[`vcov()`](https://rdrr.io/r/stats/vcov.html) can hold only part of the
covariance. predictmeans takes any of these structures the same way: it
asks dwreml for the mixed model equations at the fitted variance
parameters and at slightly moved ones, and computes means, SEs and df
from them.

- SEs and df are **Kenward-Roger** (first order, observed information),
  as for `gls`, `lme` and `lmer` fits: = `lmer` for variance components,
  = `gls` for AR(1), AR1 x AR1 and unstructured residuals, = SAS
  `DDFM=KR(FIRSTORDER)` for an AR(1) model with missing values, = a
  calculation by hand for a multi-site trial (`test-dwreml.R`). SAS’s
  default `DDFM=KR` has other SEs for AR(1); in simulated field trials
  the first-order ones were the right size, SAS’s up to 6% too large and
  unadjusted ones up to 11% too small.
- Missing plots kept in the data (`na.method(y = "include")`) are not
  counted in `n`.
- The first call evaluates the fit 4 times per variance parameter (0.5 s
  for one field, 10 to 60 s for 4 to 8 sites with their own parameters),
  later calls reuse it. `df_method = "residual"` skips this in a very
  large trial: unadjusted SEs and liberal tests, and the advice says so.

The Slate Hall Farm trial (25 varieties, 10 x 15 plots; output of dwreml
1.0.95):

``` r

library(dwreml)
data(shf)
shf <- shf[order(shf$Row, shf$Column), ]          # dwreml wants the rows in the order of the residual formula
fit <- dwreml(yield ~ Variety, residual = ~ ar1(Row):ar1(Column), data = shf)
pm_joint(fit, "Variety")
#>   df1   df2 statistic   p.value
#> 1  24 76.95     12.78 4.258e-18
predictmeans(fit, "Variety", adj = "none")        # pairs: df 70 to 95, SEs 1.0 to 1.7% above the unadjusted ones
varcomp(fit)
#>                          vcov        SE     2.5 %    97.5 %
#> cor.residual.Row    4.583e-01    0.0904 2.645e-01 6.166e-01
#> cor.residual.Column 6.838e-01    0.0649 5.352e-01 7.913e-01
#> residual            3.875e+04 7908.3081 2.695e+04 6.047e+04
```

[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
gives the variances and correlations of any of these structures with SEs
and limits: = SAS `PROC MIXED COVTEST CL` for variance components,
random slopes, AR(1) and unstructured residuals, = a calculation by hand
for field and multi-site trials (`test-dwreml-varcomp.R`). The SEs are
from the observed information, as SAS’s; those of dwreml’s
[`summary()`](https://rdrr.io/r/base/summary.html) are from the average
information (`information = "average"`; here 0.083 for the row
correlation). `us()`,
[`chol()`](https://rdrr.io/pkg/SparseM/man/SparseM.solve.html), `ante()`
and `rr()` are shown as the variances and covariances they imply.

With random varieties,
[`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
gives their effects (BLUPs) with prediction-error SEs and t limits that
allow for the estimated variance parameters, `predict = TRUE` their
predicted values, and
[`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md)
the line-mean heritabilities with SEs:

``` r

ran <- dwreml(yield ~ 1, random = ~ Variety, residual = ~ ar1(Row):ar1(Column), data = shf)
se_ranef(ran, "Variety", predict = TRUE)          # variety 1: effect -180.3 (SE 48.3), predicted value 1277 (63.2)
heritability(ran, "Variety", method = "all", seed = 1)
#>       method estimate std.error conf.low conf.high
#>       cullis   0.9060   0.03041   0.8272    0.9510
#>       piepho   0.9053   0.03084   0.8253    0.9508
#>        oakey   0.9060   0.03041   0.8272    0.9510
#>  reliability   0.8698   0.02919   0.8012    0.9172
#>    simulated   0.9030        NA       NA        NA
```

Both take any structure: = `lmer` for variance components, = SAS’s
`Std Err Pred` for a split plot (`vcov_adjust = FALSE`), = a calculation
by hand for `us()`, `rr() + diag()`, a relationship matrix and AR1 x AR1
fields (`test-dwreml-ranef.R`). For `rr(Site, k):Geno` the effects by
site are shown, not the scores. With a relationship matrix,
`vm(Geno, K)`, the heritabilities compare differences between the
related lines (see
[`?heritability`](https://dongwenluo.github.io/predictmeans/reference/heritability.md)).

[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
gives Piepho’s adjusted R2 (fixed, random and each random term) or
Nakagawa’s for these fits: = `lmer`, `lme` and `gls` for the models
those can fit, = the formulas written out for the others
(`test-dwreml-r2.R`). A `units` term, the nugget beside AR1 x AR1
residuals, is plot error and counts as residual; so does the AR1 x AR1
trend itself. Written as a random term, `ar1v(Row):ar1(Column)`, the
trend would be in the random part: compare R2 only between fits that
write it alike (the output says so).

``` r

R2_model(ran)
#>   Total   Fixed  Random Variety
#>  31.27%      0%  31.27%  31.27%
```

[`anova()`](https://rdrr.io/r/stats/anova.html) tests the fixed terms
(types I, II, III) with these SEs and df, =
[`anova()`](https://rdrr.io/r/stats/anova.html) of the `lmer` fit where
that can fit the model (`test-dwreml-anova.R`); dwreml’s `Wald()` has
the same statistics as chi-square tests, without denominator df.
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
and
[`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
use normalized residuals, as for `gls` and `lme` (`test-dwreml-diag.R`):
what is left of a pattern over the field is not described by the model.
A `units` term counts as error of the plots.

``` r

anova(fit)
#>                  F Df Df.res   Pr(>F)
#> (Intercept) 851.02  1  11.86 2.06e-12 ***
#> Variety      12.78 24  76.95  < 2e-16 ***
residplot(ran)
pm_check(fit, row = "Row", col = "Column")
```

A trial at many sites with a factor analytic model:
[`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md)
summarises `rr(Site, k):Geno + diag(Site):Geno`. Six counties, 64 maize
hybrids (`agridat::besag.met`):

``` r

data(besag.met, package = "agridat")
d <- transform(besag.met, Row = factor(row), Col = factor(col))
d <- d[order(d$county, d$Row, d$Col), ]
fit <- dwreml(yield ~ county * rep, random = ~ rr(county, 2):gen + diag(county):gen,
              residual = ~ dsum(~ ar1v(Row):ar1(Col) | county), na.action = na.method(y = "include"), data = d)
for (i in 1:2) fit <- update(fit)                 # until the parameters have converged: the advice says so
fa <- pm_fa(fit)
print(fa, n = 5)
#> Factor analytic summary of rr(county, 2):gen with county:gen
#> 6 levels of county, 64 of gen; explained: FA1 62.5%, FA2 11.4%, together 73.9%
#>
#> Loadings (principal axes), specific and genetic variance, % explained:
#>  county   FA1     FA2 specific variance percent.FA1 percent.FA2 percent
#>      C1 9.086  0.9125   11.476    94.87       87.03      0.8777   87.90
#>      C2 3.525  1.9350    8.874    25.04       49.61     14.9524   64.56
#>      C3 6.298 -2.0419   38.387    82.22       48.24      5.0714   53.31
#>      C4 5.047  0.6952   24.749    50.71       50.24      0.9532   51.19
#>      C5 9.382 -2.4482    5.741    99.76       88.24      6.0080   94.24
#>      C6 3.046  5.6486   18.243    59.43       15.62     53.6877   69.30
#> ...
#> Overall performance (estimate: OP, with prediction error SE and 95% limits) and stability (rmsd), the 5 highest:
#>  gen estimate std.error    df conf.low conf.high   rmsd   FA1     FA2
#>  G05   10.344     3.535 35.97   3.1738     17.51 1.1531 1.706 -0.4114
#>  G30    9.063     3.186 26.40   2.5197     15.61 1.8816 1.495 -0.6714
#>  G08    8.061     2.746 13.69   2.1591     13.96 0.7056 1.329  0.2518
#>  G45    7.391     3.157 22.20   0.8472     13.93 2.8844 1.219 -1.0292
#>  G20    7.040     2.688 11.31   1.1438     12.94 1.7959 1.161 -0.6408
ggplot2::autoplot(fa)                             # also "pve", "stability", "performance"
ggplot2::autoplot(fa, "pve")
```

![Biplot of 64 hybrids and 6 counties on two
factors](figures/dwreml-fa-biplot.png)![Genetic variance of each county
explained by the two factors](figures/dwreml-fa-pve.png)

The loadings are on their principal axes, so they do not depend on how
the fit was rotated. `fa$effects` has the total effect of each hybrid in
each county (factors and specific), `fa$correlation` the genetic
correlations. The numbers are those of a calculation by hand from the
fitted parameters (`test-dwreml-fa.R`). The SEs and t limits allow for
the estimated loadings and variances (`vcov_adjust = FALSE` takes them
as known): in simulated trials the 95% limits covered 94 to 96%, against
85 to 93% with the loadings taken as known.

In a multi-site trial the df matter most for what is tested between
sites or blocks:

``` r

fit <- dwreml(y ~ Site + Geno, random = ~ diag(Site):Geno + at(Site):Rep,
              residual = ~ dsum(~ ar1(Row):ar1(Col) | Site), data = d)
predictmeans(fit, "Site", adj = "none")           # df from the blocks and genotypes, not the hundreds of plots
```

In simulated trials of 4 sites the 95% limits covered 95 to 96% with
these df, and 92 to 94% with the residual df and unadjusted SEs.

dwreml takes `weights`,
[`offset()`](https://rdrr.io/r/stats/offset.html) and `family` without a
word and ignores them, so predictmeans stops for such fits. It also
stops when a fixed term cannot be rebuilt in R (`pol()` crossed with a
factor: write [`poly()`](https://rdrr.io/r/stats/poly.html)). Several
responses are stacked in one column, as in the section before. A
transformed response must be a column of the data: give `trans =` for
back-transformed means. The functions that refit the model many times
([`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
[`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
[`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md))
stop, as for `scam` and `sommer`.

## predictmeans’ spline bases in other classes

The bases of
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
(`bs = "os"`, `"ztps"`, `"lvis"`, `"pspline2d"`, `"user"`) are mgcv
smooth classes, so any fitter that builds smooths with mgcv takes them
in [`s()`](https://rdrr.io/pkg/mgcv/man/s.html). Outside
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
they carry mgcv’s constraint, so the fit is
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)’s
model: `gam(method = "REML")` and `gamm4()` give
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)’s
REML fit (to 1e-6), and brms or
[`stan_gamm4()`](https://mc-stan.org/rstanarm/reference/stan_gamm4.html)
the same model with priors.
[`gamm()`](https://rdrr.io/pkg/mgcv/man/gamm.html) and
[`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) fit them too, but with
several variances (2-D `lvis`, `pspline2d`) they can stop well below the
REML optimum: use [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) or
`gamm4()` for those.

``` r

library(mgcv)
fo <- y ~ trt + s(col, row, bs = "pspline2d", xt = list(grid = list(col = 1:12, row = 1:10)))
predictmeans(gam(fo, data = d, method = "REML"), "trt", covariate = c(col = 6.5, row = 5.5))
predictmeans(semireg(fo, data = d), "trt", covariate = c(col = 6.5, row = 5.5))   # the same means (to 2e-5)
```

A spline can also be given as a random-effect matrix Z (sommer
`vsm(ism(Z))`, lme `pdIdent(~ Z - 1)`, lmer or glmmTMB `(0 + Z | g)`).
Then predictmeans sees only the fixed part:

| what | [`s()`](https://rdrr.io/pkg/mgcv/man/s.html) in semireg, gam, gamm4 | Z in a random term (sommer, lme, lmer, glmmTMB) |
|----|----|----|
| treatment differences | right | right (= semireg’s to 1e-6) |
| means | the fitted surface at `covariate` | the fixed part, spline at 0 |
| curves and slopes of x | the smooth | the straight-line part only |

So for curves use [`s()`](https://rdrr.io/pkg/mgcv/man/s.html) in
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
[`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) or `gamm4()`; for
spatially adjusted treatment differences either route works. The advice
`random_matrix` says when a fit has such a term.

## What works for which class

Each main function on each class (`yes`), or a stop with a message that
names the classes it handles (`-`). The table is checked by the
package’s tests on one data set with every kind of response
([helper-conformance.R](https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/helper-conformance.R),
written by
[conformance-matrix.R](https://github.com/dongwenluo/predictmeans/blob/main/dev/conformance-matrix.R));
[`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
and
[`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)
go with
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
with
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md).
For every class emmeans supports, the means and differences equal
emmeans’ (to 1e-6, mixed models to 2%; Cox means differ from emmeans’ by
a constant, since predictmeans centres them at the data’s average).
[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
of a `clmm` needs a treatment applied to whole clusters, which these
test data lack.

| class | predictmeans | covariatemeans | contrastmeans | pm_joint | pm_slopes | varcomp | R2_model | residplot | CookD | permmodels | bootmodels |
|----|----|----|----|----|----|----|----|----|----|----|----|
| lm | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| aov | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| aovlist | yes | yes | yes | yes | yes | yes | yes | yes | \- | \- | \- |
| glm_pois | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| glm_bin | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| glm_nb | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| gls | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| lme | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| lmer | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| glmer_pois | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| glmer_bin | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| tmb_pois | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| tmb_nb | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| gam | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | \- |
| semireg | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| polr | yes | yes | yes | yes | yes | \- | \- | \- | \- | \- | \- |
| clm | yes | yes | yes | yes | yes | \- | \- | \- | \- | \- | \- |
| clmm | yes | yes | yes | yes | yes | \- | \- | \- | \- | \- | yes |
| multinom | yes | \- | \- | \- | \- | \- | \- | \- | \- | \- | \- |
| vglm | yes | yes | yes | yes | yes | \- | \- | \- | \- | \- | \- |
| mmrm | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| betareg | yes | yes | yes | yes | yes | \- | \- | yes | \- | \- | \- |
| coxph | yes | yes | yes | yes | yes | \- | \- | yes | \- | \- | \- |
| coxph_frailty | yes | yes | yes | yes | yes | \- | \- | yes | \- | \- | \- |
| coxme | yes | yes | yes | yes | yes | \- | \- | \- | \- | \- | \- |
| survreg | yes | yes | yes | yes | yes | \- | \- | yes | \- | \- | \- |
| rq | yes | yes | yes | yes | yes | \- | \- | yes | \- | \- | \- |

## What stops, and why

predictmeans stops with a message when it cannot give a right answer:

- emmeans gives a basis that is not linear in the coefficients (its
  response-scale modes, e.g. for `zeroinfl`), or one with more rows than
  the grid (`rq` with several `tau`): fit one model per quantile.
- Bayesian fits of classes other than `brmsfit`, `stanreg` and
  `MCMCglmm` (which have their own code: the [Bayesian
  article](https://dongwenluo.github.io/predictmeans/articles/bayesian.md)):
  their means come from posterior draws; write a
  [`pm_draws()`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md)
  method
  ([`?pm_draws`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md))
  or use emmeans.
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
