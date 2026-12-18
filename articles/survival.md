# Survival analysis of a clinical study

``` r

library(predictmeans)
library(survival)
library(ggplot2)
```

Patients treated at one institution are often more alike than patients
from different institutions, and a survival model that ignores this can
give the wrong standard errors, or hazard ratios that answer a different
question from the one asked. This article works through one study:

1.  fit a Cox model and check it: proportional hazards and outliers
    ([`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md),
    [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md));
2.  compare the performance scores: hazard ratios with simultaneous
    limits, a forest plot and survival curves
    ([`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
    [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
    [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md));
3.  see how the hazard ratios change with the handling of ties, a
    baseline per sex and robust SEs by institution;
4.  model the institutions as random effects (frailty models and
    [`coxme()`](https://rdrr.io/pkg/coxme/man/coxme.html)): conditional
    against marginal (population-averaged) hazard ratios;
5.  fit accelerated failure time models, choose the distribution with a
    Cox-Snell plot, and read time ratios and median survival times;
6.  fit a Bayesian Weibull model with a random institution effect
    (brms): ratios per posterior draw, and the survival of a typical
    institution against that of all institutions.

The numbers that SAS can also give were checked against PROC PHREG and
PROC LIFEREG (Checks).

The data are the lung cancer study of the North Central Cancer Treatment
Group (Loprinzi et al. 1994), in the survival package: survival time in
days of patients with advanced lung cancer at 18 institutions, with the
ECOG performance score (0 fully active to 3 in bed most of the day), sex
and age; `status` is 1 for a censored time and 2 for a death. The 226
patients with all these variables are used:

``` r

lung2 <- lung[complete.cases(lung[, c("time", "status", "ph.ecog", "sex", "age", "inst")]), ]
lung2$ecog <- factor(lung2$ph.ecog)
lung2$sex <- factor(lung2$sex, labels = c("male", "female"))
lung2$inst <- factor(lung2$inst)
table(ecog = lung2$ecog, status = lung2$status)
```

    ##     status
    ## ecog  1  2
    ##    0 26 37
    ##    1 31 82
    ##    2  6 43
    ##    3  0  1

One patient has ecog 3. The comparisons with that level are estimated,
but with SEs five times the others, and the output flags them.

## 1. A Cox model and its checks

``` r

cox <- coxph(Surv(time, status) ~ ecog + sex + age, data = lung2)
```

A Cox model assumes that the hazard ratios do not change in time.
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
gives the test of Grambsch and Therneau (1994) for each term
([`cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html)) and
counts the deviance residuals beyond 3;
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
draws the deviance residuals against the linear predictor and the scaled
Schoenfeld residuals against time, one panel per coefficient:

``` r

pm_check(cox)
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
    ##   OK Proportional hazards: ecog          3 df, km time                   0.1053
    ##   OK Proportional hazards: sex           1 df, km time                   0.1062
    ##   OK Proportional hazards: age           1 df, km time                   0.6417
    ##   OK Proportional hazards: all terms     5 df, km time                   0.1329
    ## 
    ## Notes
    ## ! Outliers (|deviance residual| > 3): Check these observations (times,
    ##     censoring, covariates) before anything else.
    ## 
    ## 1 worth a look: Outliers (|deviance residual| > 3).
    ## (! worth a look, i information, OK no concern.) Checks inform, they do not decide; see residplot().

``` r

residplot(cox)
```

![plot of chunk unnamed-chunk-4](figures/survival-unnamed-chunk-4-1.png)

plot of chunk unnamed-chunk-4

No term departs from proportional hazards (p = 0.11, 0.11 and 0.64; 0.13
for all terms together), and the Schoenfeld residuals are flat in time.
One patient (row 57) has a deviance residual of 3.2, a death much
earlier than the model expects; it is worth a look, not a reason to drop
it.

## 2. Hazard ratios and survival curves

A Cox model has no intercept, so its means are log hazards relative to
the data’s average linear predictor, the same whatever the coding of the
factors; their differences are the log hazard ratios. With
`adj = "tukey"` the p-values and limits are simultaneous over the six
pairs of scores:

``` r

pm_cox <- predictmeans(cox, "ecog", adj = "tukey")
summary(pm_cox)
```

    ## Predicted means for 'ecog' (coxph model; df: asymptotic (z))
    ## Confidence limits: 95%
    ## 
    ##  ecog   age estimate std.error  df conf.low conf.high response
    ##     0 62.43 -0.46735   0.13911 Inf  -0.7400  -0.19471   0.6267
    ##     1 62.43 -0.05826   0.08047 Inf  -0.2160   0.09945   0.9434
    ##     2 62.43  0.44703   0.14262 Inf   0.1675   0.72656   1.5637
    ##     3 62.43  1.47805   1.01423 Inf  -0.5098   3.46591   4.3844
    ##  response.std.error response.conf.low response.conf.high group
    ##             0.08717            0.4771             0.8231    a 
    ##             0.07591            0.8058             1.1046    a 
    ##             0.22301            1.1823             2.0680     b
    ##             4.44680            0.6006            32.0056    ab
    ## 
    ## 6 pairwise comparisons; 2 with adjusted p < 0.05.
    ##  contrast estimate std.error  df statistic  p.value     p.adj adj.conf.low
    ##     0 - 1  -0.4091    0.1996 Inf    -2.050  0.04041      0.17      -0.9219
    ##     0 - 2  -0.9144    0.2292 Inf    -3.990  < 1e-04 0.0003848      -1.5031
    ##     1 - 2  -0.5053    0.1909 Inf    -2.646 0.008139    0.0406      -0.9958
    ##     0 - 3  -1.9454    1.0297 Inf    -1.889  0.05885    0.2326      -4.5907
    ##     1 - 3  -1.5363    1.0210 Inf    -1.505   0.1324    0.4346      -4.1592
    ##     2 - 3  -1.0310    1.0238 Inf    -1.007   0.3139    0.7453      -3.6613
    ##  adj.conf.high hazard.ratio
    ##        0.10369       0.6643
    ##       -0.32561       0.4008
    ##       -0.01475       0.6033
    ##        0.69989       0.1429
    ##        1.08657       0.2152
    ##        1.59921       0.3566
    ## 
    ## SED: min 0.1909, mean 0.6157, max 1.03
    ## LSD (5%, tukey): min 0.4905, mean 1.582, max 2.645 (they differ: use each pair's p-value or LSD)
    ## p-values: z tests, adjusted by 'tukey'.
    ## Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
    ## Comparison intervals: mean +/- 2.265 SE (97.6% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: approximate, but every pair here agrees with its test). The 95% confidence limits are not for comparing means.
    ## Back-transformed by the inverse link: 'response' is the hazard relative to the data's average linear predictor.
    ## Covariates fixed at: age = 62.43
    ## 
    ## Advice:
    ## ! Mean(s) with SE over 3 times the median: 3. Few data or extrapolation
    ##   (empty cells, covariate far from its data); check the counts (n) before
    ##   comparing them.
    ## i 3 of 6 pairs are judged differently by the average LSD than by their own
    ##   test (LSDs 0.491 to 2.65): use the p-values or pairs$lsd.

``` r

pm_cox$pairs[, c("level1", "level2", "estimate", "std.error", "p.adj", "hazard.ratio", "adj.conf.low",
                 "adj.conf.high")]
```

    ##   level1 level2   estimate std.error        p.adj hazard.ratio adj.conf.low
    ## 1      0      1 -0.4090879 0.1995986 0.1699948346    0.6642559   -0.9218630
    ## 2      0      2 -0.9143787 0.2291802 0.0003847745    0.4007655   -1.5031498
    ## 3      1      2 -0.5052908 0.1909457 0.0405955000    0.6033301   -0.9958363
    ## 4      0      3 -1.9454057 1.0296870 0.2325679102    0.1429292   -4.5907042
    ## 5      1      3 -1.5363178 1.0209624 0.4345647311    0.2151719   -4.1592027
    ## 6      2      3 -1.0310270 1.0238243 0.7453042452    0.3566405   -3.6612642
    ##   adj.conf.high
    ## 1    0.10368723
    ## 2   -0.32560759
    ## 3   -0.01474537
    ## 4    0.69989283
    ## 5    1.08656705
    ## 6    1.59921028

``` r

advice(pm_cox)$text
```

    ## [1] "Mean(s) with SE over 3 times the median: 3. Few data or extrapolation (empty cells, covariate far from its data); check the counts (n) before comparing them."
    ## [2] "3 of 6 pairs are judged differently by the average LSD than by their own test (LSDs 0.491 to 2.65): use the p-values or pairs$lsd."

The rows are level1 against level2, so a hazard ratio below 1 is a lower
hazard for the better score. Against ecog 0, a patient with ecog 1 has
1.51 times the hazard (1/0.664) and one with ecog 2 has 2.5 times
(adjusted p = 0.0004); ecog 1 and 2 also differ (p = 0.04). The advice
says what to make of ecog 3 and that the average LSD misleads here: read
each pair’s own test.

The forest plot of the hazard ratios, on a log axis with the
simultaneous limits (filled points: significant after the adjustment):

``` r

autoplot(pm_cox, type = "pairs")
```

![plot of chunk unnamed-chunk-6](figures/survival-unnamed-chunk-6-1.png)

plot of chunk unnamed-chunk-6

[`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
gives the survival curve of each score for one covariate pattern, here
women of average age, from
[`survfit()`](https://rdrr.io/pkg/survival/man/survfit.html) of the
fitted model, with pointwise limits and the median survival time. (A
curve averaged over the sexes would have no exact limits, so the pattern
is stated rather than averaged over.)

``` r

sm_cox <- survmeans(cox, "ecog", at = list(sex = "female"))
sm_cox$medians
```

    ##   ecog median conf.low conf.high
    ## 1    0    567      433       814
    ## 2    1    426      340       567
    ## 3    2    286      212       394
    ## 4    3    147       60        NA

``` r

autoplot(sm_cox)
```

![plot of chunk unnamed-chunk-7](figures/survival-unnamed-chunk-7-1.png)

plot of chunk unnamed-chunk-7

The median survival falls from 567 days for ecog 0 to 426 and 286 days
for ecog 1 and 2.

## 3. Ties, strata and robust SEs

The same hazard ratios under three variations of the model: Breslow’s
approximation for tied times (Efron’s is coxph’s default and SAS’s
choice here), a baseline hazard of its own for each sex (`strata(sex)`),
and robust (sandwich) SEs by institution, which allow for patients of
one institution being alike without modelling it:

``` r

hr <- function(fit) {
  p <- predictmeans(fit, "ecog", adj = "none")$pairs
  p <- p[p$level1 != "3" & p$level2 != "3", ]
  setNames(round(p$hazard.ratio, 3), paste(p$level1, p$level2, sep = "/"))
}
rob <- coxph(Surv(time, status) ~ ecog + sex + age, data = lung2, cluster = inst)
rbind(Efron = hr(cox),
      Breslow = hr(coxph(Surv(time, status) ~ ecog + sex + age, data = lung2, ties = "breslow")),
      `strata(sex)` = hr(coxph(Surv(time, status) ~ ecog + age + strata(sex), data = lung2)),
      `robust by inst` = hr(rob))
```

    ##                  0/1   0/2   1/2
    ## Efron          0.664 0.401 0.603
    ## Breslow        0.664 0.401 0.604
    ## strata(sex)    0.696 0.401 0.577
    ## robust by inst 0.664 0.401 0.603

``` r

predictmeans(rob, "ecog", adj = "none")$pairs[1:3, c("level1", "level2", "estimate", "std.error")]
```

    ##   level1 level2   estimate std.error
    ## 1      0      1 -0.4090879 0.1048509
    ## 2      0      2 -0.9143787 0.2345056
    ## 3      1      2 -0.5052908 0.2109276

``` r

advice(predictmeans(rob, "ecog"))$text
```

    ## [1] "SEs are robust (sandwich) by inst: the hazard ratios are marginal (working independence, no frailty); the sandwich changes only their SEs (the model-based ones would ignore the clustering)."

The ties hardly matter (there are few), and stratifying by sex moves the
0/1 ratio from 0.664 to 0.696. The robust SEs leave the hazard ratios as
they are and change their SEs: smaller for ecog 0 against 1 (0.105
against 0.200), larger for 1 against 2. The advice line says that they
are marginal (working independence) and that the sandwich changes only
their SEs.

## 4. Institutions as random effects

A shared frailty puts the institutions in the model: each has a random
effect on the log hazard, gamma
([`frailty()`](https://rdrr.io/pkg/survival/man/frailty.html)),
log-normal
([`frailty.gaussian()`](https://rdrr.io/pkg/survival/man/frailty.html))
or normal on the log hazard in
[`coxme()`](https://rdrr.io/pkg/coxme/man/coxme.html) (Therneau and
Grambsch 2000). The hazard ratios are then conditional on the
institution, those of a typical institution, and predictmeans says so:

``` r

library(coxme)
fr_gamma <- coxph(Surv(time, status) ~ ecog + sex + age + frailty(inst), data = lung2)
fr_lnorm <- coxph(Surv(time, status) ~ ecog + sex + age + frailty.gaussian(inst), data = lung2)
fr_coxme <- coxme(Surv(time, status) ~ ecog + sex + age + (1 | inst), data = lung2)
pm_fr <- predictmeans(fr_coxme, "ecog", adj = "none")
summary(pm_fr)
```

    ## Predicted means for 'ecog' (coxme model; df: asymptotic (z))
    ## Confidence limits: 95%
    ## 
    ##  ecog   age estimate std.error  df conf.low conf.high response
    ##     0 62.43 -0.48336   0.14061 Inf  -0.7590  -0.20776   0.6167
    ##     1 62.43 -0.06547   0.08173 Inf  -0.2257   0.09472   0.9366
    ##     2 62.43  0.48297   0.14626 Inf   0.1963   0.76964   1.6209
    ##     3 62.43  1.54697   1.02253 Inf  -0.4572   3.55110   4.6972
    ##  response.std.error response.conf.low response.conf.high group
    ##             0.08672            0.4682             0.8124   a  
    ##             0.07655            0.7980             1.0994    b 
    ##             0.23708            1.2169             2.1590     c
    ##             4.80306            0.6331            34.8516   abc
    ## 
    ## 6 pairwise comparisons; 3 with p < 0.05.
    ##  contrast estimate std.error  df statistic  p.value conf.low conf.high
    ##     0 - 1  -0.4179    0.2018 Inf    -2.071   0.0384  -0.8135 -0.022318
    ##     0 - 2  -0.9663    0.2337 Inf    -4.136  < 1e-04  -1.4243 -0.508381
    ##     1 - 2  -0.5484    0.1956 Inf    -2.804 0.005045  -0.9318 -0.165107
    ##     0 - 3  -2.0303    1.0380 Inf    -1.956  0.05046  -4.0647  0.004064
    ##     1 - 3  -1.6124    1.0297 Inf    -1.566   0.1173  -3.6305  0.405643
    ##     2 - 3  -1.0640    1.0324 Inf    -1.031   0.3027  -3.0874  0.959380
    ##  hazard.ratio
    ##        0.6584
    ##        0.3805
    ##        0.5779
    ##        0.1313
    ##        0.1994
    ##        0.3451
    ## 
    ## SED: min 0.1956, mean 0.6218, max 1.038
    ## LSD (5%): min 0.3833, mean 1.219, max 2.034 (they differ: use each pair's p-value or LSD)
    ## p-values: z tests, not adjusted.
    ## Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
    ## Comparison intervals: mean +/- 1.727 SE (91.6% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: 1 of 6 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
    ## Back-transformed by the inverse link: 'response' is the hazard relative to the data's average linear predictor, for a typical inst.
    ## Covariates fixed at: age = 62.43
    ## 
    ## Advice:
    ## ! Mean(s) with SE over 3 times the median: 3. Few data or extrapolation
    ##   (empty cells, covariate far from its data); check the counts (n) before
    ##   comparing them.
    ## i 5 of 6 pairs are judged differently by the average LSD than by their own
    ##   test (LSDs 0.383 to 2.03): use the p-values or pairs$lsd.
    ## i Hazard ratios are conditional on the inst effect (a typical cluster), not
    ##   marginal; a model without it, coxph(..., cluster = inst), gives marginal
    ##   ones (working independence) with robust SEs.
    ## i 6 pairs tested without adjustment: some will be significant by chance. If
    ##   they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all
    ##   pairs).

``` r

pm_fr$settings$back_transform$estimate
```

    ## [1] "hazard relative to the data's average linear predictor, for a typical inst"

``` r

advice(pm_fr)$text[grepl("conditional", advice(pm_fr)$text)]
```

    ## [1] "Hazard ratios are conditional on the inst effect (a typical cluster), not marginal; a model without it, coxph(..., cluster = inst), gives marginal ones (working independence) with robust SEs."

``` r

rbind(`no frailty` = hr(cox), `gamma frailty` = hr(fr_gamma), `log-normal frailty` = hr(fr_lnorm),
      coxme = hr(fr_coxme))
```

    ##                      0/1   0/2   1/2
    ## no frailty         0.664 0.401 0.603
    ## gamma frailty      0.661 0.389 0.589
    ## log-normal frailty 0.658 0.379 0.576
    ## coxme              0.658 0.380 0.578

The institution variance is small (gamma 0.012, log-normal 0.024, coxme
0.022), so the conditional hazard ratios are only a little further from
1 than those of the model without it. With a larger variance they move
further away, while the marginal ratios of section 3 do not: a
conditional ratio compares two patients of the same institution, a
marginal one two patients drawn from all of them. The checks work for
frailty fits too; the proportional-hazards test is then by term:

``` r

pm_check(fr_gamma)[, c("check", "result", "p.value")]
```

    ##                                check             result   p.value
    ## 1                                Fit        no warnings        NA
    ## 2 Outliers (|deviance residual| > 3) 1 of 226: 57 (3.2)        NA
    ## 3         Proportional hazards: ecog      3 df, km time 0.1124209
    ## 4          Proportional hazards: sex      1 df, km time 0.1089430
    ## 5          Proportional hazards: age   0.99 df, km time 0.6255444
    ## 6    Proportional hazards: all terms    6.3 df, km time 0.2520915

## 5. Accelerated failure time models

[`survreg()`](https://rdrr.io/pkg/survival/man/survreg.html) models log
time, so a positive difference is a longer survival and its exponential
a time ratio. Back-transformed, a mean is the median survival time
(log-normal), the mean time (exponential) or the time by which 63% have
died (Weibull), and the output names it. Which distribution? The
Cox-Snell plot of
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
(Cox and Snell 1968): the cumulative hazard of the residuals follows the
45-degree line when the distribution fits.

``` r

wb <- survreg(Surv(time, status) ~ ecog + sex + age, data = lung2, dist = "weibull")
aft <- survreg(Surv(time, status) ~ ecog + sex + age, data = lung2, dist = "lognormal")
residplot(wb)
```

![plot of chunk
unnamed-chunk-11](figures/survival-unnamed-chunk-11-1.png)

plot of chunk unnamed-chunk-11

``` r

residplot(aft)
```

![plot of chunk
unnamed-chunk-11](figures/survival-unnamed-chunk-11-2.png)

plot of chunk unnamed-chunk-11

The Weibull curve stays on the line up to its last few steps, where few
deaths remain; the log-normal one lies below the line for small
residuals and above it beyond about 1.3. The Weibull distribution fits
better. The log-normal model is shown as well, for its medians:

``` r

pm_aft <- predictmeans(aft, "ecog", adj = "none")
summary(pm_aft)
```

    ## Predicted means for 'ecog' (survreg model; df: asymptotic (z))
    ## Confidence limits: 95%
    ## 
    ##  ecog   age estimate std.error  df conf.low conf.high response
    ##     0 62.43    6.001    0.1475 Inf    5.712     6.290    403.7
    ##     1 62.43    5.809    0.1059 Inf    5.601     6.016    333.2
    ##     2 62.43    5.254    0.1531 Inf    4.954     5.554    191.4
    ##     3 62.43    5.174    1.0290 Inf    3.157     7.191    176.6
    ##  response.std.error response.conf.low response.conf.high group
    ##               59.54            302.38              539.0    a 
    ##               35.30            270.74              410.1    a 
    ##               29.31            141.77              258.4     b
    ##              181.76             23.51             1327.3    ab
    ## 
    ## 6 pairwise comparisons; 2 with p < 0.05.
    ##  contrast estimate std.error  df statistic   p.value conf.low conf.high
    ##     0 - 1  0.19192    0.1766 Inf   1.08644    0.2773  -0.1543    0.5381
    ##     0 - 2  0.74639    0.2106 Inf   3.54403 0.0003941   0.3336    1.1592
    ##     1 - 2  0.55447    0.1853 Inf   2.99171  0.002774   0.1912    0.9177
    ##     0 - 3  0.82664    1.0378 Inf   0.79652    0.4257  -1.2074    2.8607
    ##     1 - 3  0.63472    1.0332 Inf   0.61433     0.539  -1.3903    2.6598
    ##     2 - 3  0.08025    1.0378 Inf   0.07733    0.9384  -1.9537    2.1143
    ##  time.ratio
    ##       1.212
    ##       2.109
    ##       1.741
    ##       2.286
    ##       1.887
    ##       1.084
    ## 
    ## SED: min 0.1766, mean 0.6136, max 1.038
    ## LSD (5%): min 0.3462, mean 1.203, max 2.034 (they differ: use each pair's p-value or LSD)
    ## p-values: z tests, not adjusted.
    ## Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
    ## Comparison intervals: mean +/- 1.563 SE (88.2% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: approximate, but every pair here agrees with its test). The 95% confidence limits are not for comparing means.
    ## Back-transformed by the inverse link: 'response' is the median survival time.
    ## Covariates fixed at: age = 62.43
    ## 
    ## Advice:
    ## ! Mean(s) with SE over 3 times the median: 3. Few data or extrapolation
    ##   (empty cells, covariate far from its data); check the counts (n) before
    ##   comparing them.
    ## i 2 of 6 pairs are judged differently by the average LSD than by their own
    ##   test (LSDs 0.346 to 2.03): use the p-values or pairs$lsd.
    ## i 6 pairs tested without adjustment: some will be significant by chance. If
    ##   they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all
    ##   pairs).

``` r

pm_aft$means[, c("ecog", "estimate", "std.error", "response", "response.conf.low", "response.conf.high")]
```

    ##   ecog estimate std.error response response.conf.low response.conf.high
    ## 1    0 6.000726 0.1474788 403.7218         302.37646           539.0343
    ## 2    1 5.808808 0.1059430 333.2218         270.74139           410.1213
    ## 3    2 5.254338 0.1531425 191.3947         141.76687           258.3955
    ## 4    3 5.174084 1.0290101 176.6347          23.50613          1327.3057

``` r

pm_aft$settings$back_transform$estimate
```

    ## [1] "median survival time"

``` r

pm_aft$pairs[1:3, c("level1", "level2", "time.ratio", "time.ratio.conf.low", "time.ratio.conf.high", "p.value")]
```

    ##   level1 level2 time.ratio time.ratio.conf.low time.ratio.conf.high     p.value
    ## 1      0      1   1.211571           0.8570101             1.712819 0.277283361
    ## 2      0      2   2.109368           1.3959996             3.187273 0.000394067
    ## 3      1      2   1.741019           1.2107255             2.503580 0.002774168

Patients with ecog 0 live 2.1 times as long as those with ecog 2 (median
404 against 191 days, averaged over the sexes on the log-time scale, at
the average age). For a Weibull model the hazard ratio of a difference d
of log times is exp(-d / scale), so its hazard ratios can be set beside
the Cox model’s:

``` r

pw <- predictmeans(wb, "ecog", adj = "none")$pairs
pw <- pw[pw$level1 != "3" & pw$level2 != "3", ]
rbind(`Weibull, exp(-d / scale)` = round(exp(-pw$estimate / wb$scale), 3), Cox = hr(cox))
```

    ##                            0/1   0/2   1/2
    ## Weibull, exp(-d / scale) 0.672 0.400 0.594
    ## Cox                      0.664 0.401 0.603

The two agree to about 0.01. The survival curves of the log-normal
model, with delta-method limits:

``` r

autoplot(survmeans(aft, "ecog", at = list(sex = "female")))
```

![plot of chunk
unnamed-chunk-14](figures/survival-unnamed-chunk-14-1.png)

plot of chunk unnamed-chunk-14

## 6. A Bayesian Weibull model with a random institution effect

With 18 institutions and a variance near zero, the frequentist frailty
variance is poorly determined. A Bayesian model carries the uncertainty
of that variance, and of the Weibull shape, into every result. brms
(Bürkner 2017) codes right censoring the other way round from
[`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) (1 = censored),
and compiles the model before sampling:

``` r

library(brms)
# cmdstanr compiles where rstan's toolchain does not (e.g. Windows); brms uses rstan otherwise
if (requireNamespace("cmdstanr", quietly = TRUE)) options(brms.backend = "cmdstanr")
lung2$censored <- as.integer(lung2$status == 1)
bw <- brm(time | cens(censored) ~ ecog + sex + age + (1 | inst), data = lung2, family = weibull(),
          chains = 2, iter = 2000, refresh = 0, seed = 1)
```

The same calls give posterior medians, equal-tailed credible intervals
and the probability of direction (`pd`); the time ratios and the hazard
ratios exp(-k d) are computed for each draw, with that draw’s shape k:

``` r

pm_check(bw)[, c("check", "result")]
```

    ##                   check
    ## 1    Convergence (Rhat)
    ## 2 Effective sample size
    ## 3 Divergent transitions
    ## 4          Model checks
    ##                                                        result
    ## 1                               largest 1.008 (age), 2 chains
    ## 2                 smallest bulk 1466, tail 1304 of 2000 draws
    ## 3                                                   0 of 2000
    ## 4 posterior predictive checks: pp_check() of brms or rstanarm

``` r

pb <- predictmeans(bw, "ecog", adj = "none")
summary(pb)
```

    ## Posterior summaries of the means of 'ecog' (brmsfit model, 2000 draws)
    ## Estimate: posterior median; limits: 95% equal-tailed credible interval; no df
    ## Response scale: posterior median of the mean survival time, exp of each draw (random effects at zero: a typical cluster); bias_adjust = TRUE gives the mean
    ## 
    ##  ecog   age estimate posterior.sd conf.low conf.high response
    ##     0 62.43    6.321      0.13410    6.070     6.593    556.3
    ##     1 62.43    6.023      0.09762    5.851     6.233    412.6
    ##     2 62.43    5.605      0.13100    5.335     5.865    271.9
    ##     3 62.43    5.163      0.96020    3.857     7.615    174.6
    ##  response.posterior.sd response.conf.low response.conf.high   n
    ##                  76.70             432.7              729.8  63
    ##                  41.15             347.6              509.2 113
    ##                  35.97             207.6              352.6  49
    ##                2566.00              47.3             2028.0   1
    ## 
    ## Pairwise differences (pd: probability of direction):
    ##  contrast level1 level2 estimate posterior.sd conf.low conf.high     pd
    ##     0 - 1      0      1   0.2905       0.1474  0.01622    0.5974 0.9790
    ##     0 - 2      0      2   0.7193       0.1758  0.38110    1.0820 1.0000
    ##     1 - 2      1      2   0.4209       0.1544  0.12310    0.7445 0.9950
    ##     0 - 3      0      3   1.1430       0.9692 -1.26000    2.4880 0.8620
    ##     1 - 3      1      3   0.8674       0.9605 -1.57900    2.1580 0.7985
    ##     2 - 3      2      3   0.4257       0.9579 -1.99300    1.7350 0.6745
    ##  hazard.ratio hazard.ratio.conf.low hazard.ratio.conf.high time.ratio
    ##        0.6755               0.45320                 0.9763      1.337
    ##        0.3821               0.24390                 0.6007      2.053
    ##        0.5672               0.37160                 0.8519      1.523
    ##        0.2165               0.03556                 5.4790      3.138
    ##        0.3136               0.05403                 8.4500      2.381
    ##        0.5711               0.09580                13.6300      1.531
    ##  time.ratio.conf.low time.ratio.conf.high
    ##               1.0160                1.817
    ##               1.4640                2.949
    ##               1.1310                2.105
    ##               0.2836               12.030
    ##               0.2061                8.658
    ##               0.1363                5.670

``` r

pb$pairs[1:3, c("level1", "level2", "time.ratio", "hazard.ratio", "hazard.ratio.conf.low",
                "hazard.ratio.conf.high", "pd")]
```

    ##   level1 level2 time.ratio hazard.ratio hazard.ratio.conf.low
    ## 1      0      1   1.337032    0.6755420             0.4532221
    ## 2      0      2   2.053090    0.3820773             0.2438825
    ## 3      1      2   1.523393    0.5671881             0.3716303
    ##   hazard.ratio.conf.high    pd
    ## 1              0.9762748 0.979
    ## 2              0.6007140 1.000
    ## 3              0.8519034 0.995

``` r

varcomp(bw)
```

    ##                        vcov posterior.sd        2.5 %    97.5 %
    ## inst.(Intercept) 0.01304559   0.03086048 3.826283e-05 0.1003245

The chains have converged (largest Rhat 1.003). The hazard ratios are
close to the frequentist ones (0.68, 0.38, 0.57), with the institution
variance estimated at 0.015 but anywhere from about 0 to 0.11. The
survival of a typical institution and the survival of all institutions
(`marginal = TRUE`, S(t) averaged over the institution effect for each
draw) differ by only a few days here, as the institutions differ little:

``` r

sb <- survmeans(bw, "ecog", at = list(sex = "female"))
sbm <- survmeans(bw, "ecog", at = list(sex = "female"), marginal = TRUE)
cbind(sb$medians[, c("ecog", "median")], marginal = sbm$medians$median)
```

    ##   ecog   median marginal
    ## 1    0 562.1679 559.3392
    ## 2    1 417.5816 416.2013
    ## 3    2 274.4280 272.7089
    ## 4    3 178.1324 177.6892

``` r

autoplot(sbm)
```

![plot of chunk
unnamed-chunk-17](figures/survival-unnamed-chunk-17-1.png)

plot of chunk unnamed-chunk-17

The [article on Bayesian
fits](https://dongwenluo.github.io/predictmeans/articles/bayesian.md)
covers the rest: convergence checks, R², joint regions and limits.

## Checked against SAS

The SAS program
[survival.sas](https://github.com/dongwenluo/predictmeans/blob/main/dev/sas/survival.sas)
fits the models of sections 1-5 to the same 226 patients with PROC PHREG
and PROC LIFEREG ([SAS
output](https://github.com/dongwenluo/predictmeans/blob/main/dev/sas/survival-results-2026-11-30.pdf)).
predictmeans gives the same log hazard ratios, log time ratios and SEs:

| SAS run | hazard ratio 1 vs 0 (SE of log) | largest difference over the six pairs: estimate, SE |
|----|----|----|
| PHREG, Efron ties | 1.505 (0.1996) | 2e-5, 5e-5 |
| PHREG, Breslow ties | 1.505 (0.1996) | 5e-5, 4e-5 |
| PHREG, `strata sex` | 1.438 (0.2011) | 4e-5, 4e-5 |
| PHREG, `covs(aggregate)` by institution | 1.505 (0.1049) | 2e-5, 5e-5 |
| PHREG, `random inst / dist = gamma` | 1.514 (0.2009) | 1e-5, 2e-5 |
| PHREG, `random inst / dist = lognormal` | 1.520 (0.2022) | 5e-5, 2e-4 |
| LIFEREG, Weibull, log-normal, exponential: four means and six pairs each |  | 5e-5, 5e-5 |

The SAS values are printed to four decimals, so a difference below 5e-5
is agreement to every printed digit. The table leaves out the three
pairs with ecog 3 (one patient): there the likelihood is flat, SAS stops
at its convergence criterion (GCONV = 1e-8) before coxph does, and they
differ by up to 3e-4. The frailty variances are estimated differently
(SAS 0.0123 gamma, 0.0264 log-normal; coxph 0.0116 and 0.0243), so the
frailty rows compare coxph fitted at SAS’s variances
(`frailty(inst, theta = 0.01229)`); the log-normal SEs then agree within
0.1%, the rounding of the printed variance. The test is
[test-survival.R](https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-survival.R).

The survival curves and medians of
[`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
equal [`survfit()`](https://rdrr.io/pkg/survival/man/survfit.html) (Cox)
and [`predict()`](https://rdrr.io/r/stats/predict.html) /
[`psurvreg()`](https://rdrr.io/pkg/survival/man/dsurvreg.html) (AFT) to
1e-10. The brms results are summaries of the draws, checked in
[test-bayes.R](https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-bayes.R):
the hazard ratio of each draw and the closed-form S(t) by hand, the
marginal curves against
[`integrate()`](https://rdrr.io/r/stats/integrate.html), and a
flat-prior Weibull fit against
[`survreg()`](https://rdrr.io/pkg/survival/man/survreg.html).

## What is not supported

- A Cox mean is relative to the data’s average linear predictor; only
  the differences between means, the log hazard ratios, answer a
  question. Terms that give no mean (`tt()`,
  [`pspline()`](https://rdrr.io/pkg/survival/man/pspline.html),
  [`ridge()`](https://rdrr.io/pkg/survival/man/ridge.html), an
  interaction with
  [`strata()`](https://rdrr.io/pkg/survival/man/strata.html),
  `frailty(sparse = FALSE)`) stop with a message that names their
  coefficients.
- The tests are Wald z tests, as SAS’s. With very few events in a level
  (ecog 3: one patient) they are unreliable, and the advice says so; a
  likelihood-ratio test of the model is then better.
- A frailty model’s hazard ratios use the fitted frailty variance as if
  it were known; with few clusters that understates their uncertainty.
  The Bayesian model of section 6 carries it.
- Population-averaged hazard ratios come only from robust SEs
  (`cluster =`); survival curves averaged over the random effects only
  from brms fits (`survmeans(marginal = TRUE)`, random intercepts).
- [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
  gives curves at one stated covariate pattern, with pointwise limits
  (not a band for the whole curve). Cox curves stop at the last
  follow-up time; [`coxme()`](https://rdrr.io/pkg/coxme/man/coxme.html)
  fits and stratified
  [`survreg()`](https://rdrr.io/pkg/survival/man/survreg.html) fits have
  none.
- brms `cox()` models give hazard ratios and survival curves from their
  spline baseline hazard, up to the spline’s upper boundary; a Weibull
  shape or log-normal sigma modelled by predictors gives no curves. The
  proportional-hazards checks are for
  [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) fits; brms
  fits are checked with `pp_check()`.
- The SAS comparison covers the frequentist models. The brms results are
  checked against their closed forms per draw,
  [`integrate()`](https://rdrr.io/r/stats/integrate.html), and
  [`survreg()`](https://rdrr.io/pkg/survival/man/survreg.html) within 5%
  with flat priors, and against SAS’s own Bayesian fits
  ([survival-bayes.sas](https://github.com/dongwenluo/predictmeans/blob/main/dev/sas/survival-bayes.sas):
  LIFEREG and PHREG with a `BAYES` statement, and a PROC MCMC Weibull
  model with a random institution effect): time ratios within 0.5%,
  hazard ratios within 1.1%, survival probabilities and medians of the
  frailty model within 4.5%.

## References

- Bürkner, P.-C. (2017). brms: An R package for Bayesian multilevel
  models using Stan. *Journal of Statistical Software*, 80(1), 1-28.
- Cox, D. R. and Snell, E. J. (1968). A general definition of residuals.
  *Journal of the Royal Statistical Society, Series B*, 30, 248-275.
- Grambsch, P. M. and Therneau, T. M. (1994). Proportional hazards tests
  and diagnostics based on weighted residuals. *Biometrika*, 81,
  515-526.
- Loprinzi, C. L., Laurie, J. A., Wieand, H. S., et al. (1994).
  Prospective evaluation of prognostic variables from patient-completed
  questionnaires. *Journal of Clinical Oncology*, 12, 601-607.
- Therneau, T. M. and Grambsch, P. M. (2000). *Modeling Survival Data:
  Extending the Cox Model*. Springer, New York.
