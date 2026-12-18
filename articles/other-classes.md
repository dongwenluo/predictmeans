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
survival models `coxph`, `coxme` and `survreg`, and Bayesian `brms`,
`rstanarm` and `MCMCglmm` fits. For any other class, the means functions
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
summary(pm_mmrm)
```

    ## Predicted means for 'ARMCD:AVISIT' (mmrm model; df: Satterthwaite (mmrm))
    ## Confidence limits: 95%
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
    ##    by  contrast estimate std.error    df statistic   p.value conf.low conf.high
    ##  VIS1 PBO - TRT   -3.776    1.0763 146.3    -3.508 0.0006001   -5.903    -1.648
    ##  VIS2 PBO - TRT   -3.758    0.8531 148.3    -4.405   < 1e-04   -5.444    -2.072
    ##  VIS3 PBO - TRT   -3.108    0.6893 131.7    -4.509   < 1e-04   -4.472    -1.744
    ##  VIS4 PBO - TRT   -4.407    1.6808 133.3    -2.622  0.009768   -7.731    -1.082
    ## 
    ## SED: min 0.6893, mean 1.075, max 1.681
    ## LSD (5%): min 1.364, mean 2.125, max 3.325 (they differ: use each pair's p-value or LSD)
    ## p-values: t tests, not adjusted.
    ## Means sharing a letter: no difference detected at the 5% level within each level of AVISIT (not evidence that they are equal).
    ## Comparison intervals: mean +/- 1.4 SE (83.6% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: approximate, but every pair here agrees with its test). The 95% confidence limits are not for comparing means.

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

    ##   df1   df2 statistic   p.value
    ## 1   4 143.7     28.23 2.624e-17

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
    ## 
    ##  ARMCD estimate std.error    df conf.low conf.high
    ##    PBO    40.89    0.4697 178.9    39.97     41.82
    ##    TRT    44.66    0.4736 158.1    43.72     45.59
    ## 
    ## 1 pairwise comparisons; 1 with p < 0.05.
    ##   contrast estimate std.error    df statistic p.value conf.low conf.high
    ##  PBO - TRT   -3.762    0.6687 168.6    -5.626 < 1e-04   -5.082    -2.442
    ## 
    ## SED: 0.6687 (equal for all pairs)
    ## LSD (5%): 1.32 (equal for all pairs)
    ## p-values: t tests, not adjusted.
    ## Comparison intervals: mean +/- 1.4 SE (83.7% intervals); means differ at the 5% level when these do not overlap. The 95% confidence limits are not for comparing means.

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
    ## 
    ##  batch  temp estimate std.error  df conf.low conf.high response
    ##      1 332.1  -0.8809   0.04816 Inf  -0.9753   -0.7865  0.29298
    ##      2 332.1  -1.1857   0.08092 Inf  -1.3442   -1.0271  0.23404
    ##      3 332.1  -0.9176   0.08027 Inf  -1.0749   -0.7602  0.28545
    ##      4 332.1  -1.4528   0.04914 Inf  -1.5492   -1.3565  0.18956
    ##      5 332.1  -1.3288   0.04925 Inf  -1.4253   -1.2322  0.20937
    ##      6 332.1  -1.4635   0.05222 Inf  -1.5658   -1.3611  0.18794
    ##      7 332.1  -1.8607   0.05443 Inf  -1.9673   -1.7540  0.13463
    ##      8 332.1  -1.9183   0.05620 Inf  -2.0285   -1.8082  0.12805
    ##      9 332.1  -2.1235   0.06008 Inf  -2.2412   -2.0057  0.10684
    ##     10 332.1  -2.4829   0.05630 Inf  -2.5933   -2.3726  0.07706
    ##  response.std.error response.conf.low response.conf.high  group
    ##            0.009975           0.27382            0.31291 a     
    ##            0.014506           0.20681            0.26366  bc   
    ##            0.016373           0.25447            0.31859 ab    
    ##            0.007549           0.17521            0.20480   c   
    ##            0.008153           0.19383            0.22579   c   
    ##            0.007969           0.17281            0.20406   c   
    ##            0.006342           0.12267            0.14755    d  
    ##            0.006275           0.11624            0.14086    d  
    ##            0.005733           0.09611            0.11860     e 
    ##            0.004004           0.06957            0.08529      f
    ## 
    ## 45 pairwise comparisons; 36 with adjusted p < 0.05.
    ##  contrast estimate std.error  df statistic   p.value     p.adj adj.conf.low
    ##     1 - 2  0.30472   0.09451 Inf    3.2243  0.001263   0.04155     0.005728
    ##     1 - 3  0.03665   0.09475 Inf    0.3868    0.6989         1    -0.263125
    ##     2 - 3 -0.26807   0.11387 Inf   -2.3542   0.01856    0.3539    -0.628313
    ##     1 - 4  0.57192   0.06086 Inf    9.3966   < 1e-04   < 1e-04     0.379361
    ##     2 - 4  0.26719   0.09506 Inf    2.8109   0.00494    0.1326    -0.033530
    ##     3 - 4  0.53527   0.09539 Inf    5.6111   < 1e-04   < 1e-04     0.233470
    ##     1 - 5  0.44782   0.06250 Inf    7.1647   < 1e-04   < 1e-04     0.250081
    ##     2 - 5  0.14310   0.09505 Inf    1.5056    0.1322    0.8904    -0.157606
    ##     3 - 5  0.41118   0.09523 Inf    4.3179   < 1e-04 0.0006626     0.109912
    ##     4 - 5 -0.12409   0.06247 Inf   -1.9864   0.04699    0.6087    -0.321731
    ##     1 - 6  0.58254   0.06381 Inf    9.1288   < 1e-04   < 1e-04     0.380657
    ##     2 - 6  0.27782   0.09667 Inf    2.8740  0.004053    0.1128    -0.027999
    ##     3 - 6  0.54589   0.09695 Inf    5.6305   < 1e-04   < 1e-04     0.239167
    ##     4 - 6  0.01063   0.06366 Inf    0.1669    0.8674         1    -0.190761
    ##     5 - 6  0.13472   0.06531 Inf    2.0628   0.03913    0.5541    -0.071900
    ##     1 - 7  0.97973   0.06397 Inf   15.3151   < 1e-04   < 1e-04     0.777344
    ##     2 - 7  0.67501   0.09795 Inf    6.8911   < 1e-04   < 1e-04     0.365115
    ##     3 - 7  0.94308   0.09842 Inf    9.5826   < 1e-04   < 1e-04     0.631723
    ##     4 - 7  0.40781   0.06361 Inf    6.4107   < 1e-04   < 1e-04     0.206558
    ##     5 - 7  0.53190   0.06561 Inf    8.1069   < 1e-04   < 1e-04     0.324329
    ##     6 - 7  0.39719   0.06656 Inf    5.9670   < 1e-04   < 1e-04     0.186599
    ##     1 - 8  1.03740   0.06095 Inf   17.0214   < 1e-04   < 1e-04     0.844587
    ##     2 - 8  0.73268   0.09918 Inf    7.3877   < 1e-04   < 1e-04     0.418923
    ##     3 - 8  1.00076   0.10010 Inf    9.9973   < 1e-04   < 1e-04     0.684063
    ##     4 - 8  0.46549   0.06001 Inf    7.7573   < 1e-04   < 1e-04     0.275646
    ##     5 - 8  0.58958   0.06307 Inf    9.3484   < 1e-04   < 1e-04     0.390055
    ##     6 - 8  0.45486   0.06340 Inf    7.1748   < 1e-04   < 1e-04     0.254292
    ##     7 - 8  0.05768   0.06198 Inf    0.9306    0.3521    0.9955    -0.138410
    ##     1 - 9  1.24255   0.06670 Inf   18.6286   < 1e-04   < 1e-04     1.031528
    ##     2 - 9  0.93783   0.10132 Inf    9.2559   < 1e-04   < 1e-04     0.617276
    ##     3 - 9  1.20590   0.10200 Inf   11.8223   < 1e-04   < 1e-04     0.883196
    ##     4 - 9  0.67063   0.06610 Inf   10.1462   < 1e-04   < 1e-04     0.461523
    ##     5 - 9  0.79472   0.06846 Inf   11.6087   < 1e-04   < 1e-04     0.578141
    ##     6 - 9  0.66001   0.06907 Inf    9.5562   < 1e-04   < 1e-04     0.441504
    ##     7 - 9  0.26282   0.06826 Inf    3.8504 0.0001179  0.004634     0.046875
    ##     8 - 9  0.20514   0.06269 Inf    3.2721  0.001067   0.03577     0.006798
    ##    1 - 10  1.60199   0.06386 Inf   25.0875   < 1e-04   < 1e-04     1.399967
    ##    2 - 10  1.29727   0.09910 Inf   13.0905   < 1e-04   < 1e-04     0.983745
    ##    3 - 10  1.56534   0.09974 Inf   15.6943   < 1e-04   < 1e-04     1.249795
    ##    4 - 10  1.03007   0.06329 Inf   16.2759   < 1e-04   < 1e-04     0.829848
    ##    5 - 10  1.15416   0.06564 Inf   17.5825   < 1e-04   < 1e-04     0.946490
    ##    6 - 10  1.01944   0.06635 Inf   15.3644   < 1e-04   < 1e-04     0.809531
    ##    7 - 10  0.62226   0.06563 Inf    9.4810   < 1e-04   < 1e-04     0.414619
    ##    8 - 10  0.56458   0.06018 Inf    9.3808   < 1e-04   < 1e-04     0.374178
    ##    9 - 10  0.35944   0.06714 Inf    5.3535   < 1e-04   < 1e-04     0.147027
    ##  adj.conf.high
    ##        0.60372
    ##        0.33642
    ##        0.09217
    ##        0.76447
    ##        0.56792
    ##        0.83706
    ##        0.64557
    ##        0.44381
    ##        0.71244
    ##        0.07355
    ##        0.78443
    ##        0.58364
    ##        0.85262
    ##        0.21202
    ##        0.34134
    ##        1.18211
    ##        0.98490
    ##        1.25444
    ##        0.60907
    ##        0.73948
    ##        0.60777
    ##        1.23022
    ##        1.04644
    ##        1.31745
    ##        0.65533
    ##        0.78911
    ##        0.65543
    ##        0.25376
    ##        1.45357
    ##        1.25838
    ##        1.52860
    ##        0.87974
    ##        1.01131
    ##        0.87851
    ##        0.47876
    ##        0.40349
    ##        1.80401
    ##        1.61079
    ##        1.88088
    ##        1.23030
    ##        1.36184
    ##        1.22936
    ##        0.82990
    ##        0.75499
    ##        0.57185
    ## 
    ## SED: min 0.06001, mean 0.07725, max 0.1139
    ## LSD (5%, tukey): min 0.1898, mean 0.2444, max 0.3602 (they differ: use each pair's p-value or LSD)
    ## p-values: z tests, adjusted by 'tukey'.
    ## Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
    ## Comparison intervals: mean +/- 2.062 SE (96.1% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: 2 of 45 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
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
summary(pm_rq)
```

    ## Predicted means for 'batch' (rq model; df: emmeans (one df for all rows))
    ## Confidence limits: 95%
    ## 
    ##  batch  temp estimate std.error df conf.low conf.high
    ##      1 332.1  0.32626  0.007807 21  0.31002   0.34249
    ##      2 332.1  0.24204  0.017535 21  0.20558   0.27851
    ##      3 332.1  0.27858  0.009962 21  0.25786   0.29930
    ##      4 332.1  0.20711  0.007946 21  0.19059   0.22364
    ##      5 332.1  0.21190  0.028728 21  0.15216   0.27165
    ##      6 332.1  0.20461  0.002467 21  0.19948   0.20975
    ##      7 332.1  0.15576  0.027154 21  0.09929   0.21223
    ##      8 332.1  0.12569  0.008738 21  0.10751   0.14386
    ##      9 332.1  0.08429  0.016075 21  0.05086   0.11772
    ##     10 332.1  0.03211  0.022782 21 -0.01526   0.07949
    ## 
    ## 45 pairwise comparisons; 34 with p < 0.05.
    ##  contrast  estimate std.error df statistic   p.value   conf.low conf.high
    ##     1 - 2  0.084214  0.019241 21    4.3768 0.0002639  0.0442007  0.124228
    ##     1 - 3  0.047679  0.012729 21    3.7457  0.001191  0.0212075  0.074150
    ##     2 - 3 -0.036536  0.019878 21   -1.8380   0.08025 -0.0778739  0.004803
    ##     1 - 4  0.119143  0.011154 21   10.6813   < 1e-04  0.0959461  0.142340
    ##     2 - 4  0.034929  0.019381 21    1.8022   0.08588 -0.0053758  0.075233
    ##     3 - 4  0.071464  0.012945 21    5.5206   < 1e-04  0.0445438  0.098385
    ##     1 - 5  0.114357  0.029761 21    3.8426  0.000946  0.0524665  0.176248
    ##     2 - 5  0.030143  0.033773 21    0.8925    0.3822 -0.0400928  0.100379
    ##     3 - 5  0.066679  0.030541 21    2.1833   0.04051  0.0031653  0.130192
    ##     4 - 5 -0.004786  0.029758 21   -0.1608    0.8738 -0.0666710  0.057100
    ##     1 - 6  0.121643  0.008174 21   14.8825   < 1e-04  0.1046450  0.138641
    ##     2 - 6  0.037429  0.017742 21    2.1096   0.04706  0.0005324  0.074325
    ##     3 - 6  0.073964  0.010325 21    7.1636   < 1e-04  0.0524921  0.095436
    ##     4 - 6  0.002500  0.008285 21    0.3017    0.7658 -0.0147298  0.019730
    ##     5 - 6  0.007286  0.028819 21    0.2528    0.8029 -0.0526462  0.067218
    ##     1 - 7  0.170500  0.028269 21    6.0314   < 1e-04  0.1117121  0.229288
    ##     2 - 7  0.086286  0.032351 21    2.6672   0.01442  0.0190091  0.153562
    ##     3 - 7  0.122821  0.028955 21    4.2419 0.0003644  0.0626069  0.183036
    ##     4 - 7  0.051357  0.028296 21    1.8150   0.08384 -0.0074885  0.110203
    ##     5 - 7  0.056143  0.039522 21    1.4205    0.1701 -0.0260481  0.138334
    ##     6 - 7  0.048857  0.027261 21    1.7922   0.08752 -0.0078357  0.105550
    ##     1 - 8  0.200571  0.011683 21   17.1681   < 1e-04  0.1762757  0.224867
    ##     2 - 8  0.116357  0.019979 21    5.8241   < 1e-04  0.0748094  0.157905
    ##     3 - 8  0.152893  0.013840 21   11.0473   < 1e-04  0.1241112  0.181674
    ##     4 - 8  0.081429  0.011579 21    7.0323   < 1e-04  0.0573481  0.105509
    ##     5 - 8  0.086214  0.029862 21    2.8871  0.008818  0.0241134  0.148315
    ##     6 - 8  0.078929  0.008983 21    8.7864   < 1e-04  0.0602474  0.097610
    ##     7 - 8  0.030071  0.028508 21    1.0548    0.3035 -0.0292148  0.089358
    ##     1 - 9  0.241964  0.017828 21   13.5722   < 1e-04  0.2048891  0.279040
    ##     2 - 9  0.157750  0.024137 21    6.5357   < 1e-04  0.1075553  0.207945
    ##     3 - 9  0.194286  0.019366 21   10.0322   < 1e-04  0.1540114  0.234560
    ##     4 - 9  0.122821  0.017750 21    6.9193   < 1e-04  0.0859072  0.159736
    ##     5 - 9  0.127607  0.032750 21    3.8964  0.000832  0.0595000  0.195714
    ##     6 - 9  0.120321  0.016206 21    7.4245   < 1e-04  0.0866192  0.154024
    ##     7 - 9  0.071464  0.031530 21    2.2666    0.0341  0.0058948  0.137034
    ##     8 - 9  0.041393  0.017698 21    2.3388   0.02931  0.0045869  0.078199
    ##    1 - 10  0.294143  0.024048 21   12.2314   < 1e-04  0.2441317  0.344154
    ##    2 - 10  0.209929  0.029036 21    7.2298   < 1e-04  0.1495440  0.270313
    ##    3 - 10  0.246464  0.025211 21    9.7761   < 1e-04  0.1940352  0.298893
    ##    4 - 10  0.175000  0.023991 21    7.2943   < 1e-04  0.1251069  0.224893
    ##    5 - 10  0.179786  0.036512 21    4.9240   < 1e-04  0.1038549  0.255717
    ##    6 - 10  0.172500  0.022875 21    7.5411   < 1e-04  0.1249298  0.220070
    ##    7 - 10  0.123643  0.035421 21    3.4907   0.00218  0.0499818  0.197304
    ##    8 - 10  0.093571  0.023953 21    3.9065 0.0008123  0.0437583  0.143385
    ##    9 - 10  0.052179  0.027448 21    1.9010   0.07111 -0.0049018  0.109259
    ## 
    ## SED: min 0.008174, mean 0.02283, max 0.03952
    ## LSD (5%): min 0.017, mean 0.04748, max 0.08219 (they differ: use each pair's p-value or LSD)
    ## p-values: t tests, not adjusted.
    ## Comparison intervals: mean +/- 1.601 SE (87.6% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: 1 of 45 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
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
| mmrm | yes | yes | yes | yes | yes | \- | \- | yes | \- | \- | \- |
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
