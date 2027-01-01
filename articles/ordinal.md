# Ordinal and categorical responses

``` r

library(predictmeans)
library(ggplot2)
```

A response that is a class (a rating 1 to 5, low/medium/high
satisfaction, a colour) has no single mean.
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
gives means on the scale each model has, and the class probabilities on
request.

| model | fitted by | means (default) | other `mean_type` |
|----|----|----|----|
| cumulative link, parallel slopes | [`MASS::polr`](https://rdrr.io/pkg/MASS/man/polr.html), [`ordinal::clm`](https://rdrr.io/pkg/ordinal/man/clm.html), [`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html), `glmmTMB` with `ordinal()`, `VGAM::vglm(cumulative / propodds / acat / cratio / sratio, parallel = TRUE)` | the latent scale: one mean per level | `"prob"` and `"mean_class"` add a table of class probabilities or the mean class |
| multinomial, slopes that are not parallel, or scale effects | [`nnet::multinom`](https://rdrr.io/pkg/nnet/man/multinom.html), `VGAM::vglm(multinomial)`, `vglm(..., parallel = FALSE)`, `clm(..., nominal = , scale = )` | `"prob"`: each class probability, compared within its class | `"prob_diff"`, `"link"`, `"mean_class"` (ordinal families) |

All tests are z tests (these models have no dispersion to estimate),
except `clmm` and `glmmTMB`, which use the inner-outer df of other mixed
models.

## Parallel slopes: one latent scale

The wine data (`ordinal`): bitterness rated 1 to 5 by 9 judges, at two
temperatures and with or without contact.

``` r

data(wine, package = "ordinal")
m <- ordinal::clm(rating ~ temp + contact, data = wine)
pm <- predictmeans(m, "temp:contact", adj = "none")
summary(pm)
```

    ## Predicted means for 'temp:contact' (clm model; df: asymptotic (z))
    ## Confidence limits: 95%
    ## Scale: latent mean of rating (logit); differences are log odds ratios of a higher class, the same at every cut point; class probabilities: mean_type = "prob"
    ## 
    ##  temp contact estimate std.error  df conf.low conf.high group
    ##  cold      no  -2.0949    0.4682 Inf  -3.0125   -1.1773   a  
    ##  cold     yes  -0.5671    0.3974 Inf  -1.3460    0.2117    b 
    ##  warm      no   0.4082    0.3983 Inf  -0.3724    1.1888    b 
    ##  warm     yes   1.9360    0.4400 Inf   1.0735    2.7984     c
    ## 
    ## 6 pairwise comparisons; 5 with p < 0.05.
    ##             contrast estimate std.error  df conf.low conf.high statistic
    ##   cold:no - cold:yes  -1.5278    0.4766 Inf   -2.462   -0.5936    -3.205
    ##    cold:no - warm:no  -2.5031    0.5287 Inf   -3.539   -1.4669    -4.735
    ##   cold:yes - warm:no  -0.9753    0.6406 Inf   -2.231    0.2803    -1.522
    ##   cold:no - warm:yes  -4.0309    0.7765 Inf   -5.553   -2.5090    -5.191
    ##  cold:yes - warm:yes  -2.5031    0.5287 Inf   -3.539   -1.4669    -4.735
    ##   warm:no - warm:yes  -1.5278    0.4766 Inf   -2.462   -0.5936    -3.205
    ##   p.value
    ##  0.001348
    ##   < 1e-04
    ##    0.1279
    ##   < 1e-04
    ##   < 1e-04
    ##  0.001348
    ## 
    ## SED: min 0.4766, mean 0.5713, max 0.7765
    ## LSD (5%): min 0.9342, mean 1.12, max 1.522 (they differ: use each pair's p-value or LSD)
    ## p-values: z tests, not adjusted.
    ## Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
    ## 
    ## Advice:
    ## i 6 pairs tested without adjustment: some will be significant by chance. If
    ##   they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all
    ##   pairs).

The means are on the latent scale, x’b minus the mean cut point
(emmeans’ `mode = "latent"`). A difference of 2.5 between warm and cold
(here 0.41 - (-2.09) without contact) is a log odds ratio: at every cut
point the odds of a higher rating are exp(2.5) = 12 times larger when
warm. The same model by `polr()` or `vglm(propodds)` gives the same
means.

The class probabilities of each mean:

``` r

pp <- predictmeans(m, "temp:contact", mean_type = "prob")
summary(pp)
```

    ## Predicted means for 'temp:contact' (clm model; df: asymptotic (z))
    ## Confidence limits: 95%
    ## Scale: latent mean of rating (logit); differences are log odds ratios of a higher class, the same at every cut point; class probabilities: mean_type = "prob"
    ## 
    ##  temp contact estimate std.error  df conf.low conf.high
    ##  cold      no  -2.0949    0.4682 Inf  -3.0125   -1.1773
    ##  cold     yes  -0.5671    0.3974 Inf  -1.3460    0.2117
    ##  warm      no   0.4082    0.3983 Inf  -0.3724    1.1888
    ##  warm     yes   1.9360    0.4400 Inf   1.0735    2.7984
    ## 
    ## Class probabilities at each mean (delta-method SEs):
    ##  temp contact class estimate std.error conf.low conf.high
    ##  cold      no     1 0.206790  0.084819 0.086441   0.41803
    ##  cold      no     2 0.570650  0.086839 0.398871   0.72694
    ##  cold      no     3 0.192291  0.063887 0.096094   0.34774
    ##  cold      no     4 0.023619  0.013803 0.007429   0.07251
    ##  cold      no     5 0.006650  0.004829 0.001596   0.02728
    ##  cold     yes     1 0.053546  0.029763 0.017580   0.15173
    ##  cold     yes     2 0.377646  0.088514 0.224838   0.55937
    ##  cold     yes     3 0.443060  0.079398 0.297465   0.59914
    ##  cold     yes     4 0.095821  0.042576 0.038877   0.21731
    ##  cold     yes     5 0.029927  0.017344 0.009476   0.09049
    ##  warm      no     1 0.020888  0.013191 0.005990   0.07022
    ##  warm      no     2 0.201416  0.072332 0.094589   0.37846
    ##  warm      no     3 0.501576  0.074984 0.358572   0.64432
    ##  warm      no     4 0.200494  0.067610 0.098866   0.36435
    ##  warm      no     5 0.075627  0.037778 0.027586   0.19091
    ##  warm     yes     1 0.004608  0.003523 0.001027   0.02043
    ##  warm     yes     2 0.053801  0.026684 0.019948   0.13707
    ##  warm     yes     3 0.304210  0.078059 0.175067   0.47389
    ##  warm     yes     4 0.363596  0.086716 0.215127   0.54357
    ##  warm     yes     5 0.273785  0.091328 0.132874   0.48120
    ## 
    ## SED: min 0.4766, mean 0.5713, max 0.7765
    ## LSD (5%): min 0.9342, mean 1.12, max 1.522
    ## No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 6 pairs.

``` r

head(pp$probs, 5)
```

    ##   temp contact class   estimate  std.error    conf.low  conf.high
    ## 1 cold      no     1 0.20679013 0.08481920 0.086441084 0.41802603
    ## 2 cold      no     2 0.57064970 0.08683884 0.398871093 0.72694468
    ## 3 cold      no     3 0.19229094 0.06388672 0.096094192 0.34773992
    ## 4 cold      no     4 0.02361882 0.01380264 0.007429029 0.07251284
    ## 5 cold      no     5 0.00665041 0.00482850 0.001595527 0.02728234

``` r

predictmeans(m, "temp:contact", mean_type = "mean_class")$probs
```

    ##   temp contact estimate std.error conf.low conf.high
    ## 1 cold      no 2.052690 0.1499310 1.785946  2.371337
    ## 2 cold     yes 2.670937 0.1660160 2.357106  3.002357
    ## 3 warm      no 3.108557 0.1809520 2.754205  3.456202
    ## 4 warm     yes 3.848147 0.1849167 3.455278  4.174685

The mean class scores the classes 1, 2, 3, … as equally spaced; the
advice says so.

### Judges as random effects

``` r

mm <- ordinal::clmm(rating ~ temp + contact + (1 | judge), data = wine)
pmm <- predictmeans(mm, "temp", mean_type = "prob")
summary(pmm)
```

    ## Predicted means for 'temp' (clmm model; df: inner-outer)
    ## Confidence limits: 95%
    ## Each mean: averaged over contact with equal weights.
    ## Scale: latent mean of rating (logit); differences are log odds ratios of a higher class, the same at every cut point, within a subject (random effects at 0); class probabilities: mean_type = "prob"
    ## 
    ##  temp estimate std.error df conf.low conf.high
    ##  cold   -1.634    0.5471 58  -2.7294   -0.5392
    ##  warm    1.429    0.5315 58   0.3647    2.4927
    ## 
    ## Class probabilities at each mean (delta-method SEs):
    ##  temp class estimate std.error  conf.low conf.high
    ##  cold     1 0.097607  0.056258 0.0300043   0.27443
    ##  cold     2 0.522325  0.091019 0.3484986   0.69091
    ##  cold     3 0.331056  0.086171 0.1875434   0.51480
    ##  cold     4 0.040875  0.025504 0.0117678   0.13234
    ##  cold     5 0.008136  0.006559 0.0016651   0.03878
    ##  warm     1 0.005301  0.004609 0.0009599   0.02871
    ##  warm     2 0.098660  0.050731 0.0345448   0.25085
    ##  warm     3 0.446528  0.083627 0.2936093   0.61028
    ##  warm     4 0.309824  0.082368 0.1742339   0.48851
    ##  warm     5 0.139687  0.068380 0.0505405   0.33122
    ## 
    ## SED: 0.5954 (equal for all pairs)
    ## LSD (5%): 1.192 (equal for all pairs)
    ## No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the two means.
    ## 
    ## Advice:
    ## i The class probabilities are averages over the cells of contact (or at
    ##   their fixed values). Include contact in 'modelterm' for each cell.
    ## i The class probabilities are for a typical subject (random effects at 0;
    ##   random-effect SD 1.1 on the latent scale): averaged over subjects they
    ##   are less extreme (bias_adjust = TRUE). The comparisons on the latent
    ##   scale (the pairs) hold for every subject.

``` r

pmm$means[, c("temp", "estimate", "std.error", "df")]
```

    ##   temp  estimate std.error df
    ## 1 cold -1.634307 0.5470780 58
    ## 2 warm  1.428690 0.5315319 58

``` r

advice(pmm)$text
```

    ## [1] "The class probabilities are averages over the cells of contact (or at their fixed values). Include contact in 'modelterm' for each cell."                                                                                                                     
    ## [2] "The class probabilities are for a typical subject (random effects at 0; random-effect SD 1.1 on the latent scale): averaged over subjects they are less extreme (bias_adjust = TRUE). The comparisons on the latent scale (the pairs) hold for every subject."

The means are for a typical judge (random effects at 0), and so are the
class probabilities: averaged over judges they are less extreme.
`bias_adjust = TRUE` gives those averages (the population-average
probabilities, integrated over the random effects), with SEs that
include the uncertainty of the judges’ variance:

``` r

predictmeans(mm, "temp", mean_type = "prob", bias_adjust = TRUE)$probs
```

    ##    temp class    estimate   std.error    conf.low  conf.high
    ## 1  cold     1 0.131695776 0.061958698 0.049830941 0.30489586
    ## 2  cold     2 0.472523313 0.080689392 0.322015023 0.62819749
    ## 3  cold     3 0.321668724 0.069369293 0.202745329 0.46928781
    ## 4  cold     4 0.059564032 0.031209971 0.020809726 0.15878745
    ## 5  cold     5 0.014548155 0.010892466 0.003319022 0.06142697
    ## 6  warm     1 0.009652525 0.007827705 0.001954316 0.04626880
    ## 7  warm     2 0.128986366 0.053357684 0.055159162 0.27306877
    ## 8  warm     3 0.405176087 0.071050083 0.276528445 0.54831384
    ## 9  warm     4 0.280182679 0.072322005 0.161597011 0.44010940
    ## 10 warm     5 0.176002343 0.069400805 0.077158516 0.35303038

The pairs stay on the latent scale: comparisons for a judge, the same
for every judge. The df are inner-outer: with few judges, z tests reject
a true null too often (11% at the 5% level with 6 clusters in a
simulation).

## Multinomial and non-parallel fits: class probabilities

Satisfaction with housing
([`MASS::housing`](https://rdrr.io/pkg/MASS/man/housing.html), counts in
`Freq`):

``` r

data(housing, package = "MASS")
mh <- nnet::multinom(Sat ~ Infl + Type + Cont, weights = Freq, data = housing, trace = FALSE)
ph <- predictmeans(mh, "Infl", adj = "none")
summary(ph)
```

    ## Predicted means for 'Infl' (multinom model; df: asymptotic (z))
    ## Confidence limits: 95%
    ## Each mean: averaged over Type, Cont with equal weights.
    ## Scale: logit of the probability of each class of Sat (column 'Sat'), back-transformed in 'response'; pairs within a class: log odds ratios of that class against all the others (not the model's coefficients, which compare classes with the reference class); differences of the probabilities in 'response'
    ## 
    ##     Sat   Infl estimate std.error  df conf.low conf.high response
    ##     Low    Low  -0.1866   0.08182 Inf -0.34693  -0.02619   0.4535
    ##     Low Medium  -0.7533   0.08622 Inf -0.92226  -0.58430   0.3201
    ##     Low   High  -1.3542   0.12664 Inf -1.60240  -1.10597   0.2052
    ##  Medium    Low  -0.9686   0.09327 Inf -1.15145  -0.78582   0.2752
    ##  Medium Medium  -0.8658   0.09064 Inf -1.04345  -0.68813   0.2961
    ##  Medium   High  -1.2082   0.12529 Inf -1.45370  -0.96259   0.2300
    ##    High    Low  -0.9878   0.09008 Inf -1.16431  -0.81122   0.2714
    ##    High Medium  -0.4736   0.08192 Inf -0.63417  -0.31305   0.3838
    ##    High   High   0.2606   0.10373 Inf  0.05729   0.46392   0.5648
    ##  response.std.error response.conf.low response.conf.high group
    ##             0.02028            0.4141             0.4935   a  
    ##             0.01876            0.2845             0.3579    b 
    ##             0.02065            0.1676             0.2486     c
    ##             0.01860            0.2402             0.3131   ab 
    ##             0.01889            0.2605             0.3344   a  
    ##             0.02219            0.1894             0.2764    b 
    ##             0.01781            0.2379             0.3076   a  
    ##             0.01937            0.3466             0.4224    b 
    ##             0.02550            0.5143             0.6139     c
    ## 
    ## 9 pairwise comparisons within each level of Sat; 7 with p < 0.05.
    ##      by      contrast estimate std.error  df conf.low conf.high statistic
    ##     Low  Low - Medium   0.5667    0.1131 Inf  0.34498    0.7885    5.0093
    ##     Low    Low - High   1.1676    0.1467 Inf  0.88007    1.4552    7.9584
    ##     Low Medium - High   0.6009    0.1478 Inf  0.31118    0.8906    4.0651
    ##  Medium  Low - Medium  -0.1028    0.1243 Inf -0.34647    0.1408   -0.8273
    ##  Medium    Low - High   0.2395    0.1521 Inf -0.05864    0.5377    1.5745
    ##  Medium Medium - High   0.3424    0.1491 Inf  0.05014    0.6346    2.2963
    ##    High  Low - Medium  -0.5142    0.1170 Inf -0.74344   -0.2849   -4.3952
    ##    High    Low - High  -1.2484    0.1335 Inf -1.51000   -0.9867   -9.3518
    ##    High Medium - High  -0.7342    0.1267 Inf -0.98260   -0.4858   -5.7932
    ##  p.value odds.ratio response
    ##  < 1e-04     1.7625  0.13339
    ##  < 1e-04     3.2143  0.24831
    ##  < 1e-04     1.8238  0.11492
    ##    0.408     0.9023 -0.02098
    ##   0.1154     1.2706  0.04512
    ##  0.02166     1.4083  0.06610
    ##  < 1e-04     0.5980 -0.11241
    ##  < 1e-04     0.2870 -0.29343
    ##  < 1e-04     0.4799 -0.18102
    ## 
    ## SED: min 0.1131, mean 0.1345, max 0.1521
    ## LSD (5%): min 0.2217, mean 0.2636, max 0.2982 (they differ: use each pair's p-value or LSD)
    ## p-values: z tests, not adjusted.
    ## Means sharing a letter: no difference detected at the 5% level within each level of Sat (not evidence that they are equal).
    ## Back-transformed by the inverse link: 'response' is the probability of the class. The back-transformed cells are averaged over the other factors.
    ## 
    ## Advice:
    ## i 9 pairs tested without adjustment: some will be significant by chance. If
    ##   they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all
    ##   pairs).
    ## i The class probabilities average those of each cell over Type, Cont on the
    ##   probability scale (as emmeans' mode = "prob"; equal weights), not the
    ##   probabilities at an average linear predictor.

Each class probability is a mean; the class (`Sat`) is a factor of the
means, and the pairs are within each class. By default the probabilities
are compared on the logit scale, as a binomial glm: the limits stay
inside 0 to 1, and a pair is the odds ratio of that class against all
the others (not the model’s coefficients, which compare classes with the
reference class). With two classes the results are those of the binomial
glm.

``` r

autoplot(ph, scale = "response")
```

![](ordinal_files/figure-html/unnamed-chunk-7-1.png)

Differences of probabilities, as emmeans’ `mode = "prob"`:

``` r

pd <- predictmeans(mh, "Infl", mean_type = "prob_diff")
summary(pd)
```

    ## Predicted means for 'Infl' (multinom model; df: asymptotic (z))
    ## Confidence limits: 95%
    ## Each mean: averaged over Type, Cont with equal weights.
    ## Scale: probability of each class of Sat (column 'Sat'); pairs within a class: differences of probabilities (for two means they sum to 0 over the classes)
    ## 
    ##     Sat   Infl estimate std.error  df conf.low conf.high
    ##     Low    Low   0.4535   0.02028 Inf   0.4137    0.4932
    ##     Low Medium   0.3201   0.01876 Inf   0.2833    0.3569
    ##     Low   High   0.2052   0.02065 Inf   0.1647    0.2457
    ##  Medium    Low   0.2752   0.01860 Inf   0.2387    0.3116
    ##  Medium Medium   0.2961   0.01889 Inf   0.2591    0.3332
    ##  Medium   High   0.2300   0.02219 Inf   0.1865    0.2735
    ##    High    Low   0.2714   0.01781 Inf   0.2364    0.3063
    ##    High Medium   0.3838   0.01937 Inf   0.3458    0.4217
    ##    High   High   0.5648   0.02550 Inf   0.5148    0.6148
    ## 
    ## SED: min 0.02528, mean 0.02768, max 0.03072
    ## LSD (5%): min 0.04955, mean 0.05424, max 0.0602
    ## No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 9 pairs.
    ## 
    ## Advice:
    ## i The class probabilities average those of each cell over Type, Cont on the
    ##   probability scale (as emmeans' mode = "prob"; equal weights), not the
    ##   probabilities at an average linear predictor.

``` r

head(pd$pairs[, c("level1", "level2", "by", "estimate", "std.error", "p.value")], 3)
```

    ##       level1     level2  by  estimate  std.error      p.value
    ## 1    Low:Low Medium:Low Low 0.1333877 0.02629866 3.935871e-07
    ## 2    Low:Low   High:Low Low 0.2483074 0.02808884 9.565552e-19
    ## 3 Medium:Low   High:Low Low 0.1149197 0.02685399 1.873753e-05

For two means these differences sum to zero over the classes. Near 0 or
1 these Wald tests are less exact than the logit-scale ones; the advice
says so when it applies. The default `mean_type = "prob"` gives the same
differences in the `response` columns of its pairs, with limits that
hold better there (see
[`vignette("response-scale")`](https://dongwenluo.github.io/predictmeans/articles/response-scale.md)):

``` r

head(ph$pairs[, c("level1", "level2", "by", "response", "response.conf.low", "response.conf.high")], 3)
```

    ##       level1     level2  by  response response.conf.low response.conf.high
    ## 1    Low:Low Medium:Low Low 0.1333877        0.08155456          0.1845949
    ## 2    Low:Low   High:Low Low 0.2483074        0.19189319          0.3021429
    ## 3 Medium:Low   High:Low Low 0.1149197        0.06108058          0.1666322

The model’s own linear predictors (`mean_type = "link"`) give exact Wald
tests on the model scale, but for a multinomial model each depends on
the reference class.

A non-parallel cumulative fit (the effect of influence differs between
cut points) gives the same tables, and also the mean class:

``` r

vh <- VGAM::vglm(Sat ~ Infl + Type + Cont, VGAM::cumulative(parallel = FALSE ~ Infl), weights = Freq,
                 data = housing)
predictmeans(vh, "Infl", mean_type = "mean_class")$means
```

    ##     Infl estimate  std.error  df conf.low conf.high comparison.low
    ## 1    Low 1.814062 0.03353481 Inf 1.748335  1.879789       1.769153
    ## 2 Medium 2.063884 0.03365839 Inf 1.997915  2.129853       2.018809
    ## 3   High 2.361506 0.04105265 Inf 2.281044  2.441968       2.306528
    ##   comparison.high  n estimable
    ## 1        1.858972 24      TRUE
    ## 2        2.108959 24      TRUE
    ## 3        2.416483 24      TRUE

`clm()` fits the same non-parallel model with `nominal =`, and with
`scale =` a spread of the latent variable for each level of a factor
(then the latent means of two levels are not on one scale, and the class
probabilities are the means):

``` r

ch <- ordinal::clm(Sat ~ Type + Cont, nominal = ~ Infl, scale = ~ Type, weights = Freq, data = housing)
predictmeans(ch, "Infl")$means[, c("Infl", "Sat", "response", "response.conf.low", "response.conf.high")]
```

    ##     Infl    Sat  response response.conf.low response.conf.high
    ## 1    Low    Low 0.4591141         0.4190546          0.4997091
    ## 2 Medium    Low 0.3213548         0.2850393          0.3599675
    ## 3   High    Low 0.2077252         0.1685379          0.2532488
    ## 4    Low Medium 0.2723893         0.2380739          0.3096407
    ## 5 Medium Medium 0.2900147         0.2548405          0.3279075
    ## 6   High Medium 0.2233721         0.1839585          0.2684522
    ## 7    Low   High 0.2684966         0.2352591          0.3045598
    ## 8 Medium   High 0.3886305         0.3509261          0.4277165
    ## 9   High   High 0.5689027         0.5184875          0.6179291

## What predictmeans guards against

- **Averaging over other factors.** Class probabilities are averaged
  over the other factors on the probability scale (the share of each
  class over their levels), as emmeans, for every model; the latent
  means of parallel models are averaged on the latent scale.
- **Separation.** A class with no observations at some level puts its
  probability at 0, where the standard errors are not usable; a caution
  names the classes and levels.
- **Crossing curves.** In non-parallel cumulative fits the cumulative
  curves can cross, giving negative probabilities at some levels or
  covariate values. Means that use such a point are NA, with a caution;
  the other means are kept.
- **Aggregated counts.** With `weights = "proportional"` the factor
  combinations are weighted by their number of cases (the sums of `Freq`
  here), so aggregated data and one row per case agree.
- **Not available.** `trans` and `vcov` stop for these models;
  `bias_adjust` works only for the class probabilities of `clmm`
  (population averages, random intercepts) and `permlist` only for
  `clmm`, from
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  (bootstrap p-values of the latent pairs); and
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  and others stop for multinomial and non-parallel fits and for `clm`
  with nominal or scale effects.

## How the numbers were checked

- Latent means, pairs and class probabilities equal emmeans to 1e-6
  (`polr`, `clm`, `clmm`). Population-average `clmm` probabilities are
  computed by adaptive numerical integration, accurate to about 1e-10
  for any random-effect SD and link (tested at SD 1.1 and 5 with logit
  and cloglog); for a probit link they equal the closed form
  Phi((theta - x’b) / sqrt(1 + s^2)); their SEs equal a numerical delta
  method.
- `glmmTMB` fits with `ordinal()` equal `clmm` and `clm` fits of the
  same model to 1e-3 (estimates, SEs, df, class probabilities). `clmm`
  with one random term can fit `"cloglog"` as `"loglog"` and the other
  way round (ordinal 2026.7.26): the results are those of the link it
  fitted, and the advice says so.
- `clm` and `vglm` against SAS PROC LOGISTIC and GLIMMIX (logit, probit,
  cloglog, adjacent-category; class probabilities to 4e-7).
- `multinom` class probabilities, SEs and both kinds of pairs equal
  emmeans to 1e-8; `vglm(multinomial)` equals `multinom`; non-parallel
  `cumulative`, `cratio` and `sratio` equal
  [`predict()`](https://rdrr.io/r/stats/predict.html) with SEs by a
  numerical delta method. `clm` with nominal or scale effects (logit,
  probit; flexible or equidistant cut points) equals
  `predict.clm(type = "prob", se.fit = TRUE)` to 1e-8, and its nominal
  fits equal `vglm(cumulative(parallel = FALSE ~ z))` (SEs within 2%:
  vglm uses the expected information).

The tests are in the package’s
[tests](https://github.com/dongwenluo/predictmeans/tree/main/tests/testthat):
`test-ordinal.R`, `test-ordinal-sas.R` and `test-categorical.R`. For
tables of these results for a paper, `pm_publish(pp, table = "probs")`
gives the class probabilities.
