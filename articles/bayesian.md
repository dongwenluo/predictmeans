# Bayesian fits: brms and rstanarm

``` r

library(predictmeans)
library(ggplot2)
library(rstanarm)
```

A Bayesian fit gives posterior draws of the coefficients, β_1, …, β_S,
in place of an estimate with a covariance and df. predictmeans keeps its
own grid, weights, empty-cell rules and contrasts, the K matrix of every
mean, and works through the draws: each draw gives K β_s, a draw of
every mean, and so of every difference, contrast and back-transformed
mean. This is the same idea as a `permlist`, which gives many copies of
a test statistic. But permutations are copies under the null hypothesis,
used only for p-values; posterior draws are copies of the quantity
itself, so they give its estimate and interval directly:

|  | frequentist fit | Bayesian fit |
|----|----|----|
| estimate | K b | posterior median of K β_s |
| spread | SE, sqrt(diag(K V K’)) | posterior SD (`posterior.sd`, never called a standard error) |
| interval | t limits with df | equal-tailed credible interval (quantiles of the draws); no df |
| test | p-value, `adj` | probability of direction `pd`; with `adj`, a simultaneous band |
| `equivalence` | two one-sided tests | `p.rope`, the posterior probability within the margins |
| back-transformation | inverse link of the mean, delta-method SE | inverse link of each draw (exact) |
| `bias_adjust` | the variance estimate | the integral over the random effects, for each draw |

`brmsfit` (brms) and `stanreg` (rstanarm) fits work this way in
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md),
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md),
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
and (brms survival families)
[`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md);
the other functions stop and say so. Other Bayesian classes need a
[`pm_draws()`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md)
method
([`?pm_draws`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md)).

## Means and pairs

Contagious bovine pleuropneumonia in 15 herds over four periods
([`lme4::cbpp`](https://rdrr.io/pkg/lme4/man/cbpp.html)), a binomial
GLMM with a random herd effect. rstanarm’s models are compiled already,
so the fit takes seconds (brms compiles each model first, then the calls
are the same):

``` r

fit <- stan_glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), data = lme4::cbpp,
                  family = binomial, chains = 4, iter = 2000, refresh = 0, seed = 1)
pm <- predictmeans(fit, "period", pairwise = TRUE)
pm
```

    ## Posterior summaries of the means of 'period' (stanreg model, 4000 draws)
    ## Estimate: posterior median; limits: 95% equal-tailed credible interval; no df
    ## Response scale: posterior median of the inverse link of each draw (random effects at zero: a typical cluster); bias_adjust = TRUE gives the mean
    ## 
    ##  period estimate posterior.sd conf.low conf.high response response.posterior.sd
    ##       1   -1.385       0.2556   -1.917   -0.9048  0.20020               0.04058
    ##       2   -2.380       0.3214   -3.023   -1.7770  0.08470               0.02546
    ##       3   -2.519       0.3426   -3.228   -1.8930  0.07453               0.02416
    ##       4   -2.984       0.4436   -3.923   -2.1870  0.04815               0.02115
    ##  response.conf.low response.conf.high  n
    ##            0.12820             0.2881 15
    ##            0.04640             0.1447 14
    ##            0.03814             0.1309 14
    ##            0.01939             0.1009 13
    ## 
    ## Pairwise differences (pd: probability of direction):
    ##  level1 level2 estimate posterior.sd conf.low conf.high     pd odds.ratio
    ##       1      2   0.9885       0.3012   0.4349    1.6070 0.9998      2.687
    ##       1      3   1.1250       0.3208   0.5446    1.7860 0.9998      3.079
    ##       2      3   0.1305       0.3765  -0.5964    0.8545 0.6315      1.139
    ##       1      4   1.5960       0.4286   0.8327    2.5020 1.0000      4.935
    ##       2      4   0.5996       0.4697  -0.2721    1.5750 0.9078      1.821
    ##       3      4   0.4713       0.4858  -0.4196    1.4350 0.8352      1.602
    ##  odds.ratio.conf.low odds.ratio.conf.high
    ##               1.5450                4.989
    ##               1.7240                5.968
    ##               0.5508                2.350
    ##               2.3000               12.210
    ##               0.7617                4.832
    ##               0.6573                4.199

The means are on the logit scale; `response` is the inverse link of each
draw, the incidence of a typical herd (random effect zero). The pairs
are differences of log odds, with their odds ratios. `pd` is the
posterior probability that a difference has the sign of its median: 0.5
means no evidence of direction, 1 certainty.

The frequentist fit of the same model, for comparison:

``` r

fq <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), data = lme4::cbpp, family = binomial)
cbind(bayes = pm$means$estimate, glmer = predictmeans(fq, "period")$means$estimate)
```

    ##          bayes     glmer
    ## [1,] -1.385064 -1.398532
    ## [2,] -2.380131 -2.390848
    ## [3,] -2.519078 -2.527196
    ## [4,] -2.984156 -2.978848

## The mean over the herds

`bias_adjust = TRUE` gives the mean incidence over the herds: for each
draw, the inverse link averaged over the herd effect with that draw’s
variance (an exact integral), then summarised. It is higher than that of
a typical herd, as the logistic curve is skewed at these low incidences:

``` r

pa <- predictmeans(fit, "period", bias_adjust = TRUE)
cbind(typical_herd = pm$means$response, all_herds = pa$means$response)
```

    ##      typical_herd  all_herds
    ## [1,]   0.20019686 0.22185459
    ## [2,]   0.08470043 0.10057213
    ## [3,]   0.07453152 0.09027386
    ## [4,]   0.04814679 0.05991162

``` r

pa$settings$back_transform$estimate
```

    ## [1] "posterior median of the population mean: the inverse link averaged over the random effects of each draw"

## Simultaneous bands, letters and equivalence

With `adj` (any value), the pairs get a simultaneous band (Besag et
al. 1995): the smallest set of equal-tailed intervals that hold for all
pairs together in 95% of the draws. Letters come from these bands only
(pointwise intervals would not make letters that hold jointly).
`equivalence = 0.5` adds the posterior probability that a difference
lies within ±0.5 on the logit scale:

``` r

pb <- predictmeans(fit, "period", pairwise = TRUE, adj = "tukey", equivalence = 0.5)
pb$pairs[, c("level1", "level2", "estimate", "conf.low", "conf.high", "adj.conf.low", "adj.conf.high", "pd", "p.rope")]
```

    ##   level1 level2  estimate   conf.low conf.high adj.conf.low adj.conf.high
    ## 1      1      2 0.9885023  0.4349129 1.6072095    0.2619776      1.799375
    ## 2      1      3 1.1245251  0.5446421 1.7864656    0.3528891      2.022972
    ## 3      2      3 0.1305329 -0.5963766 0.8545142   -0.8234192      1.111832
    ## 4      1      4 1.5962958  0.8327356 2.5024395    0.6304090      2.789608
    ## 5      2      4 0.5995906 -0.2721389 1.5753493   -0.5189358      1.842471
    ## 6      3      4 0.4712896 -0.4195722 1.4347594   -0.6776729      1.726301
    ##        pd  p.rope
    ## 1 0.99975 0.04225
    ## 2 0.99975 0.01875
    ## 3 0.63150 0.78500
    ## 4 1.00000 0.00200
    ## 5 0.90775 0.40275
    ## 6 0.83525 0.50425

``` r

pb$means[, c("period", "response", "group")]
```

    ##   period   response group
    ## 1      1 0.20019686    A 
    ## 2      2 0.08470043     B
    ## 3      3 0.07453152     B
    ## 4      4 0.04814679     B

## Plots

The means with their credible intervals, the pairs (odds ratios on a log
axis, with the simultaneous bands), and the posterior distribution of
each mean or difference (`type = "draws"`):

``` r

autoplot(pb)
```

![](bayesian_files/figure-html/unnamed-chunk-6-1.png)

``` r

autoplot(pb, type = "pairs")
```

![](bayesian_files/figure-html/unnamed-chunk-6-2.png)

``` r

autoplot(pb, type = "draws")
```

![](bayesian_files/figure-html/unnamed-chunk-7-1.png)

``` r

autoplot(pb, type = "draws", what = "pairs")
```

![](bayesian_files/figure-html/unnamed-chunk-7-2.png)

## Contrasts

Period 1 against the mean of the later periods, from the same draws:

``` r

contrastmeans(fit, "period", ctrmatrix = rbind(`1 vs later` = c(1, -1/3, -1/3, -1/3)))
```

    ## Posterior summaries of contrasts of 'period' (stanreg model, 4000 draws)
    ## Estimate: posterior median; limits: 95% equal-tailed credible interval; pd: probability of direction
    ## 
    ##    contrast estimate posterior.sd conf.low conf.high pd
    ##  1 vs later    1.241       0.2435   0.7786     1.732  1

## Curves and slopes

[`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
and
[`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
work the same way: each point of a curve, or each slope, is a row of the
K matrix, so the draws give it. Incidence against herd size, by period,
from a model with that covariate:

``` r

fit_s <- stan_glmer(cbind(incidence, size - incidence) ~ period + size + (1 | herd), data = lme4::cbpp,
                    family = binomial, chains = 4, iter = 2000, refresh = 0, seed = 1)
autoplot(covariatemeans(fit_s, "period", covariate = "size"))
```

![](bayesian_files/figure-html/unnamed-chunk-9-1.png)

``` r

pm_slopes(fit_s, "size", "period")
```

    ## Posterior summaries of the slopes of 'size' by 'period' (stanreg model, 4000 draws; at size = 15.04)
    ## Estimate: posterior median; limits: 95% equal-tailed credible interval
    ## 
    ##  period estimate posterior.sd conf.low conf.high     pd
    ##       1 0.005654      0.02816 -0.04625   0.06441 0.5863
    ##       2 0.005654      0.02816 -0.04625   0.06441 0.5863
    ##       3 0.005654      0.02816 -0.04625   0.06441 0.5863
    ##       4 0.005654      0.02816 -0.04625   0.06441 0.5863

## Variance components and R²

The herd variance (posterior median and interval), and Nakagawa’s
marginal and conditional R² of each draw:

``` r

varcomp(fit)
```

    ##                      vcov posterior.sd     2.5 %   97.5 %
    ## herd.(Intercept) 0.488291    0.3491996 0.1367632 1.461777

``` r

R2_model(fit)
```

    ## Nakagawa R2 of each posterior draw (4000 draws): median, posterior SD and 95% equal-tailed interval
    ##           R2 estimate posterior.sd conf.low conf.high
    ##     Marginal   0.0928       0.0371   0.0387     0.184
    ##  Conditional   0.2180       0.0628   0.1230     0.370

## Are the draws good enough?

The summaries are only as good as the draws.
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
reports the largest Rhat, the smallest bulk and tail effective sample
sizes and divergent transitions;
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
draws the trace and the density of each coefficient by chain. Checks of
the model itself (does it reproduce the data?) are posterior predictive
checks,
[`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html) of
brms and rstanarm.

``` r

pm_check(fit)
```

    ## Checks of a stanreg model (56 observations)
    ## 
    ## Fit
    ##   OK Convergence (Rhat)     largest 1.001 (period2), 4 chains                  
    ##   OK Effective sample size  smallest bulk 2440, tail 2496 of 4000 draws        
    ##   OK Divergent transitions  0 of 4000                                          
    ##   i  Model checks           posterior predictive checks: pp_check() ...        
    ## 
    ## Notes
    ## i Model checks: posterior predictive checks: pp_check() of brms or
    ##     rstanarm.
    ## 
    ## Nothing flagged.
    ## (! worth a look, i information, OK no concern.) Checks inform, they do not decide; see residplot().

``` r

residplot(fit)
```

![](bayesian_files/figure-html/unnamed-chunk-11-1.png)

An advice line says when the draws have not converged (Rhat above 1.01,
effective sample size below 400) or are too few for the tail quantiles
of the limits (fewer than 1,000).

## Survival models (brms)

brms fits accelerated failure time models with
[`weibull()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
[`lognormal()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
or
[`exponential()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
and right censoring in `cens()`, which codes censored rows as 1 (the
opposite of [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)’s
status). The means are on the log-time scale; back-transformed they are
the mean survival time (Weibull, exponential) or the median
(log-normal). Pairs are time ratios and, for Weibull and exponential
models, hazard ratios exp(-k d), computed per draw with that draw’s
shape k, so the uncertainty of the shape is carried. brms compiles each
model first (about a minute):

``` r

library(brms)
lung2 <- subset(survival::lung, !is.na(ph.ecog) & ph.ecog < 3 & !is.na(inst))
lung2$ecog <- factor(lung2$ph.ecog)
lung2$sex <- factor(lung2$sex)
lung2$inst <- factor(lung2$inst)
lung2$censored <- as.integer(lung2$status == 1)
wfit <- brm(time | cens(censored) ~ ecog + sex + age + (1 | inst), data = lung2, family = weibull(),
            chains = 2, iter = 2000, refresh = 0, seed = 1)
```

``` r

pw <- predictmeans(wfit, "ecog", pairwise = TRUE)
pw$pairs[, c("level1", "level2", "time.ratio", "time.ratio.conf.low", "time.ratio.conf.high", "hazard.ratio",
             "hazard.ratio.conf.low", "hazard.ratio.conf.high", "pd")]
```

    ##   level1 level2 time.ratio time.ratio.conf.low time.ratio.conf.high
    ## 1      0      1   1.355950            1.021044             1.834880
    ## 2      0      2   2.053793            1.473603             2.954224
    ## 3      1      2   1.519399            1.109732             2.071431
    ##   hazard.ratio hazard.ratio.conf.low hazard.ratio.conf.high     pd
    ## 1    0.6620861             0.4480725              0.9697466 0.9835
    ## 2    0.3814061             0.2362482              0.5940774 1.0000
    ## 3    0.5709757             0.3769697              0.8719118 0.9975

Survival curves of the ecog levels for women of average age: of a
typical institution (random effect zero), and averaged over the
institutions (`marginal = TRUE`, the integral over the random effect for
each draw):

``` r

sw <- survmeans(wfit, "ecog", at = list(sex = "2"))
sw$medians
```

    ##   ecog   median conf.low conf.high
    ## 1    0 566.4674 419.2163  795.4035
    ## 2    1 418.6686 327.6978  543.2172
    ## 3    2 275.7535 201.7534  378.3975

``` r

autoplot(sw)
```

![](bayesian_files/figure-html/unnamed-chunk-14-1.png)

``` r

swm <- survmeans(wfit, "ecog", at = list(sex = "2"), marginal = TRUE)
swm$medians
```

    ##   ecog   median conf.low conf.high
    ## 1    0 563.4018 416.9704  788.7694
    ## 2    1 416.6793 325.7899  539.6293
    ## 3    2 274.5074 201.0622  376.5402

## Limits

The help page
[`?pm_draws`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md)
lists what is and is not available for Bayesian fits. In short:

- The permutation and bootstrap functions,
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
  [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md),
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md),
  [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md)
  and
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
  stop for Bayesian fits.
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  gives the posterior region through 0, not an F test.
- brms: the families whose mean parameter is the mean of the response,
  the survival families and
  [`cox()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  (with survival curves from its spline baseline), the ordinal
  [`cumulative()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
  [`sratio()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
  [`cratio()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  and
  [`acat()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  (class probabilities with `mean_type = "prob"`), and the zero-inflated
  and hurdle families (overall means with `mean_type = "overall"`, also
  when zi or hu has predictors); no categorical or mixture models, no
  multivariate or non-linear formulas, no smooths or special terms.
  rstanarm:
  [`stan_glm()`](https://mc-stan.org/rstanarm/reference/stan_glm.html),
  [`stan_glmer()`](https://mc-stan.org/rstanarm/reference/stan_glmer.html),
  [`stan_lmer()`](https://mc-stan.org/rstanarm/reference/stan_glmer.html),
  [`stan_lm()`](https://mc-stan.org/rstanarm/reference/stan_lm.html),
  the `.nb` versions and
  [`stan_aov()`](https://mc-stan.org/rstanarm/reference/stan_lm.html).
  MCMCglmm: gaussian, poisson and binary models with random intercepts
  (give the data: `fit$data <- d`).
- The summaries are exact for the draws, with the Monte Carlo error of
  the draws; the advice says when there are too few or they have not
  converged. The brms survival quantities agree with SAS’s own Bayesian
  fits of the same data (LIFEREG and PHREG with a `BAYES` statement,
  PROC MCMC; `dev/sas/survival-bayes.sas`) within the Monte Carlo error
  and the effect of the different priors.

## Checks of the numbers

`tests/testthat/test-bayes.R` checks that the medians, SDs and quantiles
of the means and pairs equal those of emmeans’ draws of the same fits;
that `pd`, the intervals and `p.rope` equal those of bayestestR; that
the population means and the marginal survival curves equal
[`integrate()`](https://rdrr.io/r/stats/integrate.html) for every draw;
that the variance components equal brms’
[`VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html); that the
overall means of zero-inflated and hurdle models and the class
probabilities of cumulative ones equal brms’
[`posterior_epred()`](https://mc-stan.org/rstantools/reference/posterior_epred.html);
that each draw’s R² equals
[`performance::r2_nakagawa()`](https://easystats.github.io/performance/reference/r2_nakagawa.html)
of a glmmTMB fit held at that draw’s parameters; and that flat-prior
fits agree with [`lm()`](https://rdrr.io/r/stats/lm.html),
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) and
[`survreg()`](https://rdrr.io/pkg/survival/man/survreg.html).
