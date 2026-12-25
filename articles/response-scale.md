# Link and response scale

For generalized linear (mixed) models, and for models of a transformed
response such as `log(y)`, the means are estimated on the scale of the
model, the *link scale*, and then back-transformed to the scale of the
data, the *response scale*. predictmeans does the tests on the link
scale, where the model is linear, and reports both scales:

- `means`: `estimate`, `std.error`, `conf.low`, `conf.high` on the link
  scale, and `response`, `response.std.error`, `response.conf.low`,
  `response.conf.high` on the response scale;
- `pairs`: differences on the link scale and, for a log link (or
  `trans = exp`), the **ratio** of the two means with its confidence
  limits; for a logit link, the **odds ratio**.

The response-scale standard error comes from the delta method, as
emmeans gives with `type = "response"`. The confidence limits are the
back-transformed link-scale limits, so they are not symmetric around the
mean; they are clipped to the values the response can take (a square
root’s lower limit is at least 0), and are `NA`, with a message, when
the link-scale interval lies outside those values or, for `1/y`,
contains 0. Report the link-scale limits in that case.
`settings$back_transform` says what the back-transformed numbers are
(the inverse link or `trans`, and whether a median, a typical unit’s
mean or a bias-adjusted mean).

``` r

library(predictmeans)
```

## Binomial GLM: probabilities and odds ratios

The `Drug` data give the number of mice responding (`R`) out of `N` for
four drugs at several doses.

``` r

data(Drug)
fm_drug <- glm(cbind(R, N - R) ~ Drug + log10Dose, family = binomial, data = Drug)
pm_drug <- predictmeans(fm_drug, "Drug", adj = "none")
summary(pm_drug)
#> Predicted means for 'Drug' (glm model; df: asymptotic (z))
#> Confidence limits: 95%
#> Each mean: covariates at their mean.
#> 
#>         Drug estimate std.error  df conf.low conf.high response
#>     Morphine   0.1740    0.1223 Inf -0.06572    0.4137   0.5434
#>      Amidone   0.5661    0.1371 Inf  0.29742    0.8347   0.6379
#>  Phenadoxone   2.4186    0.2046 Inf  2.01756    2.8196   0.9182
#>    Pethidine  -1.7575    0.1694 Inf -2.08948   -1.4255   0.1471
#>  response.std.error response.conf.low response.conf.high group
#>             0.03035            0.4836             0.6020  a   
#>             0.03166            0.5738             0.6974   b  
#>             0.01536            0.8826             0.9437    c 
#>             0.02125            0.1101             0.1938     d
#> 
#> 6 pairwise comparisons; 6 with p < 0.05.
#>                 contrast estimate std.error  df conf.low conf.high statistic
#>       Morphine - Amidone  -0.3921    0.1801 Inf  -0.7452  -0.03901    -2.176
#>   Morphine - Phenadoxone  -2.2446    0.2234 Inf  -2.6824  -1.80677   -10.049
#>    Amidone - Phenadoxone  -1.8525    0.2294 Inf  -2.3022  -1.40279    -8.074
#>     Morphine - Pethidine   1.9315    0.2226 Inf   1.4952   2.36774     8.677
#>      Amidone - Pethidine   2.3235    0.2330 Inf   1.8668   2.78028     9.971
#>  Phenadoxone - Pethidine   4.1760    0.3271 Inf   3.5348   4.81722    12.765
#>  p.value odds.ratio response
#>  0.02952     0.6756 -0.09447
#>  < 1e-04     0.1060 -0.37484
#>  < 1e-04     0.1568 -0.28037
#>  < 1e-04     6.8995  0.39628
#>  < 1e-04    10.2118  0.49075
#>  < 1e-04    65.1061  0.77112
#> 
#> SED: min 0.1801, mean 0.236, max 0.3271
#> LSD (5%): min 0.3531, mean 0.4625, max 0.6412 (they differ: use each pair's p-value or LSD)
#> p-values: z tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Back-transformed by the inverse link: 'response' is the mean.
#> Covariates fixed at: log10Dose = 0.603
#> 
#> Advice:
#> i 1 of 6 pairs are judged differently by the average LSD than by their own
#>   test (LSDs 0.353 to 0.641): use the p-values or pairs$lsd.
#> i 6 pairs tested without adjustment: some will be significant by chance. If
#>   they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all
#>   pairs).
pm_drug$means[, c("Drug", "estimate", "response", "response.std.error",
                  "response.conf.low", "response.conf.high")]
#>          Drug   estimate  response response.std.error response.conf.low
#> 1    Morphine  0.1739917 0.5433885         0.03034579         0.4835759
#> 2     Amidone  0.5660805 0.6378583         0.03166332         0.5738120
#> 3 Phenadoxone  2.4185555 0.9182314         0.01536127         0.8826288
#> 4   Pethidine -1.7574624 0.1471084         0.02125403         0.1101238
#>   response.conf.high
#> 1          0.6019756
#> 2          0.6973562
#> 3          0.9437231
#> 4          0.1938091
```

`estimate` is the log odds of a response at the mean log dose;
`response` is the probability. The comparisons are tested on the
log-odds scale, and each difference is the log of an odds ratio:

``` r

pm_drug$pairs[, c("level1", "level2", "estimate", "p.value",
                  "odds.ratio", "odds.ratio.conf.low", "odds.ratio.conf.high")]
#>        level1      level2   estimate      p.value odds.ratio
#> 1    Morphine     Amidone -0.3920888 2.951890e-02  0.6756441
#> 2    Morphine Phenadoxone -2.2445638 9.302021e-24  0.1059738
#> 3     Amidone Phenadoxone -1.8524750 6.799382e-16  0.1568485
#> 4    Morphine   Pethidine  1.9314541 4.069093e-18  6.8995356
#> 5     Amidone   Pethidine  2.3235429 2.042589e-23 10.2117898
#> 6 Phenadoxone   Pethidine  4.1760179 2.573901e-37 65.1060753
#>   odds.ratio.conf.low odds.ratio.conf.high
#> 1          0.47465285            0.9617449
#> 2          0.06840188            0.1641832
#> 3          0.10004256            0.2459098
#> 4          4.46008846           10.6732394
#> 5          6.46763307           16.1234642
#> 6         34.28884136          123.6204222
```

``` r

ggplot2::autoplot(pm_drug, type = "ci")
```

![](response-scale_files/figure-html/unnamed-chunk-5-1.png)

## Poisson GLMM: counts and rate ratios

Egg counts of individual females, in containers within populations; the
innermost random effect (one level per female) models overdispersion.

``` r

data(Poisson_ind)
fm_egg <- glmer(Egg ~ Treatment + Habitat + (1 | Population/Container/individual),
                family = poisson, data = Poisson_ind)
pm_egg <- predictmeans(fm_egg, "Treatment", adj = "none")
summary(pm_egg)
#> Predicted means for 'Treatment' (glmerMod model; df: inner-outer)
#> Confidence limits: 95%
#> Each mean: for a typical individual:Container:Population and Container:Population and Population (random effects at 0); averaged over Habitat with equal weights.
#> 
#>  Treatment estimate std.error  df conf.low conf.high response
#>        Exp    1.791    0.1641 418   1.4683     2.113    5.994
#>       Cont    1.282    0.1655 418   0.9571     1.608    3.605
#>  response.std.error response.conf.low response.conf.high group
#>              0.9835             4.342              8.276    a 
#>              0.5965             2.604              4.991     b
#> 
#> 1 pairwise comparisons; 1 with p < 0.05.
#>    contrast estimate std.error  df conf.low conf.high statistic p.value ratio
#>  Exp - Cont   0.5084   0.05046 418   0.4093    0.6076     10.08 < 1e-04 1.663
#>  response
#>     2.389
#> 
#> SED: 0.05046 (equal for all pairs)
#> LSD (5%): 0.09918 (equal for all pairs)
#> p-values: t tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Back-transformed by the inverse link: 'response' is the typical cluster (random effects at zero; bias_adjust = TRUE gives the mean over the clusters). Over Habitat: the cells are averaged on the link scale, then back-transformed (average = "response" averages the back-transformed cells).
#> 
#> Advice:
#> i 'response' is the response of a typical cluster (random effects at zero),
#>   not the mean. If the mean on the original scale is wanted (totals,
#>   averages to report), use bias_adjust = TRUE.
pm_egg$means[, c("Treatment", "estimate", "response", "response.std.error",
                 "response.conf.low", "response.conf.high")]
#>   Treatment estimate response response.std.error response.conf.low
#> 1       Exp 1.790814 5.994327          0.9834967          4.341874
#> 2      Cont 1.282368 3.605166          0.5965005          2.604227
#>   response.conf.high
#> 1           8.275680
#> 2           4.990817
pm_egg$pairs[, c("level1", "level2", "p.value", "ratio", "ratio.conf.low", "ratio.conf.high")]
#>   level1 level2      p.value    ratio ratio.conf.low ratio.conf.high
#> 1    Exp   Cont 1.594058e-21 1.662705        1.50571        1.836069
```

The `ratio` is the expected count under `Exp` divided by that under
`Cont`: females in the `Exp` treatment laid 1.66 times as many eggs (95%
limits 1.51 to 1.84).

For a GLMM the back-transformed mean is the response of a *typical*
unit, one whose random effects are all zero. With a log link this is
smaller than the average count over all units, which is
`exp(estimate + v/2)`, `v` being the total variance of the random
effects. Ratios are the same on both definitions, which is one reason to
report them.

`bias_adjust = TRUE` gives that population mean instead (exactly, by
quadrature over the normal random effects; `bias_adjust = "taylor"`
gives the second-order value of emmeans’ `bias.adjust`), with the
random-effect variance as default `sigma` (its SD is stored in
`settings$bias_adjust`); `average = "response"` averages the
back-transformed cells over the other factors (here Habitat), rather
than back-transforming the average on the link scale:

``` r

pm_pop <- predictmeans(fm_egg, "Treatment", bias_adjust = TRUE, average = "response")
summary(pm_pop)
#> Predicted means for 'Treatment' (glmerMod model; df: inner-outer)
#> Confidence limits: 95%
#> Each mean: averaged over the random effects of individual:Container:Population and Container:Population and Population; averaged over Habitat with equal weights.
#> 
#>  Treatment estimate std.error  df conf.low conf.high response
#>        Exp    1.791    0.1641 418   1.4683     2.113    7.429
#>       Cont    1.282    0.1655 418   0.9571     1.608    4.468
#>  response.std.error response.conf.low response.conf.high
#>              1.2189             5.381             10.256
#>              0.7393             3.228              6.185
#> 
#> SED: 0.05046 (equal for all pairs)
#> LSD (5%): 0.09918 (equal for all pairs)
#> No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the two means.
#> Back-transformed by the inverse link: 'response' is the mean (bias adjusted). Over Habitat: the back-transformed cells are averaged.
pm_pop$means[, c("Treatment", "response", "response.std.error")]
#>   Treatment response response.std.error
#> 1       Exp 7.428952          1.2188688
#> 2      Cont 4.467991          0.7392514
pm_pop$settings[c("bias_adjust", "average")]
#> $bias_adjust
#> [1] 0.6532427
#> 
#> $average
#> [1] "response"
```

## A transformed response: `trans = exp`

When the response is transformed in the formula, give the
back-transformation with `trans` (for an offset, put it in the function:
`log(y + 1)` needs `trans = function(x) exp(x) - 1`). Differences of log
means are logs of ratios of geometric means:

``` r

data(Body_length)
fm_len <- lmer(log(BodyL) ~ Treatment + Habitat + Sex + (1 | Population/Container),
               data = Body_length)
pm_len <- predictmeans(fm_len, "Treatment", adj = "none", trans = exp)
summary(pm_len)
#> Predicted means for 'Treatment' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> Each mean: for a typical Container:Population and Population (random effects at 0); averaged over Habitat, Sex with equal weights.
#> 
#>  Treatment estimate std.error    df conf.low conf.high response
#>       Cont    2.621   0.02658 11.22    2.563     2.680    13.75
#>        Exp    2.645   0.02658 11.22    2.586     2.703    14.08
#>  response.std.error response.conf.low response.conf.high group
#>              0.3655             12.97              14.58    a 
#>              0.3741             13.28              14.92     b
#> 
#> 1 pairwise comparisons; 1 with p < 0.05.
#>    contrast estimate std.error  df conf.low conf.high statistic p.value ratio
#>  Cont - Exp -0.02324  0.005229 838 -0.03351  -0.01298    -4.445 < 1e-04 0.977
#>  response
#>   -0.3234
#> 
#> SED: 0.005229 (equal for all pairs)
#> LSD (5%): 0.01026 (equal for all pairs)
#> p-values: t tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Back-transformed by trans: 'response' is the median of BodyL for one observation (also the geometric mean); bias_adjust = TRUE gives the mean. Over Habitat, Sex: the cells are averaged on the log(BodyL) scale, then back-transformed (average = "response" averages the back-transformed cells).
#> 
#> Advice:
#> i 'response' is the median of the response for one observation (also the
#>   geometric mean for a log), not the mean. If the mean on the original
#>   scale is wanted (totals, averages to report), use bias_adjust = TRUE.
pm_len$means[, c("Treatment", "estimate", "response", "response.std.error")]
#>   Treatment estimate response response.std.error
#> 1      Cont 2.621319 13.75386          0.3655397
#> 2       Exp 2.644563 14.07730          0.3741359
pm_len$pairs[, c("level1", "level2", "p.value", "ratio", "ratio.conf.low", "ratio.conf.high")]
#>   level1 level2      p.value    ratio ratio.conf.low ratio.conf.high
#> 1   Cont    Exp 9.949753e-06 0.977024      0.9670482       0.9871028
```

The geometric mean body length under `Cont` is 0.977 times that under
`Exp`: a small difference (about 2%) that the large data set measures
precisely.

## Binomial GLMM: odds ratio and R²

The `Clinical` data give the number of favourable responses out of the
patients in each treatment group at each of eight clinics.

``` r

data(Clinical)
fm_clin <- glmer(cbind(Favorable, Total - Favorable) ~ Treatment + (1 | Clinic),
                 family = binomial, data = Clinical)
pm_clin <- predictmeans(fm_clin, "Treatment", adj = "none")
summary(pm_clin)
#> Predicted means for 'Treatment' (glmerMod model; df: inner-outer)
#> Confidence limits: 95%
#> Each mean: for a typical Clinic (random effects at 0).
#> 
#>  Treatment estimate std.error  df conf.low conf.high response
#>    control  -1.1965    0.5529 264   -2.285   -0.1079   0.2321
#>       drug  -0.4583    0.5472 264   -1.536    0.6192   0.3874
#>  response.std.error response.conf.low response.conf.high group
#>             0.09854           0.09237             0.4731    a 
#>             0.12987           0.17715             0.6500     b
#> 
#> 1 pairwise comparisons; 1 with p < 0.05.
#>        contrast estimate std.error  df conf.low conf.high statistic p.value
#>  control - drug  -0.7382    0.3004 264    -1.33   -0.1468    -2.458 0.01463
#>  odds.ratio response
#>       0.478  -0.1553
#> 
#> SED: 0.3004 (equal for all pairs)
#> LSD (5%): 0.5915 (equal for all pairs)
#> p-values: t tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Back-transformed by the inverse link: 'response' is the typical cluster (random effects at zero; bias_adjust = TRUE gives the mean over the clusters).
#> 
#> Advice:
#> i 'response' is the response of a typical cluster (random effects at zero),
#>   not the mean. If the mean on the original scale is wanted (totals,
#>   averages to report), use bias_adjust = TRUE.
pm_clin$means[, c("Treatment", "response", "response.conf.low", "response.conf.high")]
#>   Treatment  response response.conf.low response.conf.high
#> 1   control 0.2321034        0.09236569          0.4730616
#> 2      drug 0.3873968        0.17715025          0.6500456
pm_clin$pairs[, c("level1", "level2", "p.value", "odds.ratio",
                  "odds.ratio.conf.low", "odds.ratio.conf.high")]
#>    level1 level2    p.value odds.ratio odds.ratio.conf.low odds.ratio.conf.high
#> 1 control   drug 0.01463252  0.4779715           0.2645683            0.8635078
```

The change in probability itself is in the `response` columns of the
pairs and contrasts: the difference of the two back-transformed means,
here for a typical clinic. Its limits are not `response` ± 1.96
`response.std.error`: a difference of probabilities or counts is not
symmetric around its estimate. They are profile limits: the smallest and
the largest difference over the confidence region of the two means on
the link scale. So they agree with the test and the odds ratio: they
leave out 0 exactly when the odds ratio’s limits leave out 1. (Three
exceptions: averages of back-transformed cells, `average = "response"`,
are another quantity than the back-transformed averages that the odds
ratio compares; in some mixed models the difference has df of its own,
shown as `response.df`; and a back-transformation that rises and falls,
such as some `trans` of your own, can give two different means the same
value.) In simulations each side misses close to 2.5% of the time, where
the symmetric (delta-method) limits of other software miss up to 6 to 8%
on one side with small samples.

Margins can be given on that scale too, and are tested by the same
limits. Does the control do almost as well as the drug, at most 10
percentage points below it?

``` r

pm_clin$pairs[, c("contrast", "response", "response.conf.low", "response.conf.high")]
#>         contrast   response response.conf.low response.conf.high
#> 1 control - drug -0.1552934         -0.297023        -0.03060285
ni <- contrastmeans(pm_clin, "pairwise", equivalence = c(-0.1, Inf), equivalence_scale = "response")
ni$contrasts[, c("contrast", "response", "p.equiv")]
#>         contrast   response   p.equiv
#> 1 control - drug -0.1552934 0.7973571
```

The large `p.equiv` says that this is not shown.
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
gives the same columns for any contrast of the means (each level against
the control, a difference of differences), from the model or, as here,
from a saved result.

[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
gives the share of the variance explained, as numbers: Piepho’s R² (the
default) or Nakagawa and Schielzeth’s marginal and conditional R².

``` r

R2_model(fm_clin)
```

| Component | R2 (%) |
|:----------|-------:|
| Total     |  75.71 |
| Fixed     |   4.77 |
| Random    |  70.94 |
| Clinic    |  70.94 |

Adjusted R2 for mixed models (Piepho). The percentage of the total
variance explained by the model and by each part of it.  
Note: For a non-gaussian model the R2 is on the link (latent) scale: not
comparable with an lm R2 or across families and links; use it to compare
models of the same family.

``` r

R2_model(fm_clin, method = "nakagawa")
```

| Type        | R2 (%) |
|:------------|-------:|
| Marginal    |   2.71 |
| Conditional |  38.70 |

R2 for mixed models (Nakagawa and Schielzeth). Marginal: explained by
the fixed effects; conditional: by the fixed and random effects.  
Note: For a non-gaussian model the R2 is on the link (latent) scale: not
comparable with an lm R2 or across families and links; use it to compare
models of the same family.

The two need not agree (here 76% against 39% conditional). For counts
out of totals, as here, Piepho’s R² takes the residual variance from the
model’s working weights: with up to 37 patients per group a proportion
is measured precisely, so the random clinic effects explain most of the
rest. Nakagawa’s R² uses the variance of the latent scale of a single
yes/no response, π²/3 for the logit link, whatever the group sizes. For
binary (0/1) data both use the same latent variance. Either way, as the
advice says, an R² on the link scale compares models of the same family,
not with an `lm` R².

## Comparing two lines along a covariate

`covariatemeans(contr = )` gives the difference between two levels of a
factor along a covariate. Three points decide how it is reported.

**The test is on the model scale.** On the link (or transformed) scale
the model is additive, the estimates are closest to normal and the
standard error does not depend on the mean. With a log the difference
back-transforms exactly to a ratio, with a logit to an odds ratio: the
limits leave out 1 exactly when those of the difference leave out 0.
This is what is plotted by default.

**Back-transforming is for reading the size, not for testing.** The
difference in the units of the response (`contr_scale = "response"`) is
another quantity, with a profile band: it depends on the values of the
other variables, and lines that are parallel on the model scale are not
parallel on the response scale. The values where the lines differ are
still taken from the model scale, and marked.

**“Significant at 0.05” has three meanings.**

| Question | Answer |
|----|----|
| Do the lines differ at one covariate value chosen beforehand? | the pointwise band (`band = "pointwise"`) |
| Over which range of the covariate do they differ? | the simultaneous band (`band = "simultaneous"`, Scheffé; for straight lines the Working–Hotelling band) |
| Do they differ anywhere? | the joint F test (`settings$test` in the result) |

``` r

set.seed(1)
dose <- data.frame(trt = gl(2, 40, labels = c("control", "treated")), x = runif(80, 0, 2))
dose$count <- rpois(80, exp(1 + 0.2*dose$x + 0.6*dose$x*(dose$trt == "treated")))
fm_dose <- glm(count ~ trt*x, family = poisson, data = dose)
cmp <- covariatemeans(fm_dose, "trt", covariate = "x", contr = c("treated", "control"),
                      band = "simultaneous")
cmp
#> Difference treated - control of 'trt' along x
#> 95% limits; adj.conf.*: 95% simultaneous band; asymptotic (z) df
#> Curves equal: F(2, Inf) = 28.353, p = 4.86e-13
#> They differ (simultaneous band) for x: 0.5859 to 1.984 (>)
#> response: back-transformed by the inverse link; mean
#>           contrast       x estimate std.error  df conf.low conf.high
#>  treated - control 0.02678  0.05425    0.2532 Inf  -0.4421    0.5506
#>  treated - control 0.04666  0.06624    0.2496 Inf  -0.4230    0.5555
#>  treated - control 0.06672  0.07834    0.2460 Inf  -0.4037    0.5604
#>  treated - control 0.10666  0.10242    0.2387 Inf  -0.3655    0.5703
#>  treated - control 0.12357  0.11262    0.2357 Inf  -0.3493    0.5746
#>  treated - control 0.14136  0.12335    0.2325 Inf  -0.3323    0.5790
#>  treated - control 0.14660  0.12651    0.2316 Inf  -0.3273    0.5804
#>  treated - control 0.16849  0.13971    0.2277 Inf  -0.3065    0.5859
#>  treated - control 0.18654  0.15059    0.2245 Inf  -0.2893    0.5905
#>  treated - control 0.19893  0.15807    0.2223 Inf  -0.2776    0.5937
#>  adj.conf.low adj.conf.high statistic p.value  p.adj response
#>       -0.5656        0.6741    0.2142  0.8304 0.9773   0.1462
#>       -0.5447        0.6772    0.2654  0.7907 0.9654   0.1804
#>       -0.5237        0.6804    0.3185  0.7501 0.9505   0.2155
#>       -0.4819        0.6868    0.4290  0.6679 0.9121   0.2877
#>       -0.4643        0.6895    0.4778  0.6328 0.8921   0.3192
#>       -0.4458        0.6925    0.5305  0.5957 0.8687   0.3528
#>       -0.4403        0.6933    0.5463  0.5848 0.8614   0.3628
#>       -0.4175        0.6970    0.6137  0.5394 0.8284   0.4053
#>       -0.3988        0.7000    0.6709  0.5023 0.7985   0.4410
#>       -0.3860        0.7021    0.7112  0.4770 0.7765   0.4659
#>  response.std.error response.conf.low response.conf.high response.adj.conf.low
#>              0.6803           -1.2725              1.502                -1.673
#>              0.6772           -1.2268              1.532                -1.622
#>              0.6740           -1.1801              1.563                -1.570
#>              0.6676           -1.0850              1.626                -1.465
#>              0.6648           -1.0439              1.653                -1.420
#>              0.6619           -1.0002              1.683                -1.372
#>              0.6610           -0.9872              1.691                -1.357
#>              0.6573           -0.9325              1.728                -1.297
#>              0.6542           -0.8867              1.759                -1.247
#>              0.6520           -0.8549              1.780                -1.213
#>  response.adj.conf.high ratio ratio.std.error ratio.conf.low ratio.conf.high
#>                   1.866 1.056          0.2674         0.6427           1.734
#>                   1.895 1.068          0.2667         0.6551           1.743
#>                   1.925 1.081          0.2660         0.6678           1.751
#>                   1.985 1.108          0.2645         0.6939           1.769
#>                   2.011 1.119          0.2638         0.7052           1.776
#>                   2.039 1.131          0.2630         0.7172           1.784
#>                   2.048 1.135          0.2628         0.7208           1.787
#>                   2.083 1.150          0.2618         0.7360           1.797
#>                   2.112 1.163          0.2609         0.7488           1.805
#>                   2.133 1.171          0.2603         0.7576           1.811
#>  ratio.adj.conf.low ratio.adj.conf.high
#>              0.5680               1.962
#>              0.5800               1.968
#>              0.5923               1.975
#>              0.6176               1.987
#>              0.6286               1.993
#>              0.6403               1.999
#>              0.6438               2.000
#>              0.6587               2.008
#>              0.6711               2.014
#>              0.6798               2.018
#> ... 118 more rows: as.data.frame(x) gives the table.
#> autoplot(x) draws the plot (layouts: ?autoplot.pm_curves).
ggplot2::autoplot(cmp)
```

![](response-scale_files/figure-html/unnamed-chunk-12-1.png)

The table has the columns of `predictmeans()$pairs`: `estimate` (the log
ratio), `conf.low`/`conf.high` (pointwise), `p.adj` with
`adj.conf.low`/`adj.conf.high` (the simultaneous band), `ratio` with its
limits, and the response-scale difference (`response`, …);
`as.data.frame(cmp)` returns it.

The pointwise band is narrower and would call a longer range
significant; it is right only for a single value of the covariate chosen
before seeing the data.

## Further reading

- [`vignette("R2_glmm", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/R2_glmm.md):
  adjusted R² for mixed models.
- [`vignette("contrasts", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/contrasts.md):
  contrasts, joint tests and slopes; they are on the link scale too.
- [`vignette("smooth", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md):
  curves of GLMMs along a covariate.
- Article [Ordinal and categorical
  responses](https://dongwenluo.github.io/predictmeans/articles/ordinal.html):
  class probabilities and mean classes.
- [`?predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  (arguments `trans`, `bias_adjust`, `average`, `mean_type`),
  [`?R2_model`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md),
  [`?covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  (section “Comparing two lines”).
