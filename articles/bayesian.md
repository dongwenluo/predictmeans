# Bayesian fits: brms, rstanarm and MCMCglmm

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

`brmsfit` (brms), `stanreg` (rstanarm) and `MCMCglmm` fits work this way
in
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
pm <- predictmeans(fit, "period", adj = "none")
summary(pm)
```

    ## Posterior summaries of the means of 'period' (stanreg model, 4000 draws)
    ## Estimate: posterior median; limits: 95% equal-tailed credible interval; no df
    ## Response scale: posterior median of the inverse link of each draw (random effects at zero: a typical cluster); bias_adjust = TRUE gives the mean
    ## 
    ##  period estimate posterior.sd conf.low conf.high response response.posterior.sd
    ##       1   -1.379       0.2484   -1.906   -0.9253  0.20120               0.03947
    ##       2   -2.396       0.3218   -3.060   -1.7890  0.08347               0.02525
    ##       3   -2.519       0.3446   -3.248   -1.8880  0.07454               0.02414
    ##       4   -2.990       0.4557   -3.951   -2.1850  0.04788               0.02118
    ##  response.conf.low response.conf.high  n
    ##            0.12940             0.2839 15
    ##            0.04478             0.1432 14
    ##            0.03741             0.1314 14
    ##            0.01887             0.1011 13
    ## 
    ## Pairwise differences (pd: probability of direction):
    ##  contrast level1 level2 estimate posterior.sd conf.low conf.high     pd
    ##     1 - 2      1      2   1.0070       0.3067   0.4210    1.6230 1.0000
    ##     1 - 3      1      3   1.1360       0.3333   0.5229    1.8410 1.0000
    ##     2 - 3      2      3   0.1332       0.3820  -0.6118    0.9234 0.6388
    ##     1 - 4      1      4   1.5990       0.4538   0.8018    2.5850 1.0000
    ##     2 - 4      2      4   0.6048       0.4832  -0.2859    1.5860 0.9058
    ##     3 - 4      3      4   0.4793       0.5074  -0.4824    1.4990 0.8245
    ##  odds.ratio odds.ratio.conf.low odds.ratio.conf.high
    ##       2.737              1.5230                5.066
    ##       3.114              1.6870                6.302
    ##       1.143              0.5424                2.518
    ##       4.948              2.2300               13.270
    ##       1.831              0.7513                4.884
    ##       1.615              0.6173                4.475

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
    ## [1,] -1.378985 -1.398532
    ## [2,] -2.396075 -2.390848
    ## [3,] -2.519019 -2.527196
    ## [4,] -2.990044 -2.978848

## The mean over the herds

`bias_adjust = TRUE` gives the mean incidence over the herds: for each
draw, the inverse link averaged over the herd effect with that draw’s
variance (an exact integral), then summarised. It is higher than that of
a typical herd, as the logistic curve is skewed at these low incidences:

``` r

pa <- predictmeans(fit, "period", bias_adjust = TRUE)
summary(pa)
```

    ## Posterior summaries of the means of 'period' (stanreg model, 4000 draws)
    ## Estimate: posterior median; limits: 95% equal-tailed credible interval; no df
    ## Response scale: posterior median of the population mean: the inverse link averaged over the random effects of each draw
    ## 
    ##  period estimate posterior.sd conf.low conf.high response response.posterior.sd
    ##       1   -1.379       0.2484   -1.906   -0.9253  0.22190               0.03954
    ##       2   -2.396       0.3218   -3.060   -1.7890  0.09954               0.02976
    ##       3   -2.519       0.3446   -3.248   -1.8880  0.08935               0.02916
    ##       4   -2.990       0.4557   -3.951   -2.1850  0.05910               0.02611
    ##  response.conf.low response.conf.high  n
    ##            0.15410             0.3098 15
    ##            0.05663             0.1705 14
    ##            0.04567             0.1622 14
    ##            0.02317             0.1259 13

``` r

cbind(typical_herd = pm$means$response, all_herds = pa$means$response)
```

    ##      typical_herd  all_herds
    ## [1,]   0.20117213 0.22188398
    ## [2,]   0.08347246 0.09953792
    ## [3,]   0.07453561 0.08935463
    ## [4,]   0.04787770 0.05910289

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

pb <- predictmeans(fit, "period", adj = "tukey", equivalence = 0.5)
summary(pb)
```

    ## Posterior summaries of the means of 'period' (stanreg model, 4000 draws)
    ## Estimate: posterior median; limits: 95% equal-tailed credible interval; no df
    ## Response scale: posterior median of the inverse link of each draw (random effects at zero: a typical cluster); bias_adjust = TRUE gives the mean
    ## 
    ##  period estimate posterior.sd conf.low conf.high response response.posterior.sd
    ##       1   -1.379       0.2484   -1.906   -0.9253  0.20120               0.03947
    ##       2   -2.396       0.3218   -3.060   -1.7890  0.08347               0.02525
    ##       3   -2.519       0.3446   -3.248   -1.8880  0.07454               0.02414
    ##       4   -2.990       0.4557   -3.951   -2.1850  0.04788               0.02118
    ##  response.conf.low response.conf.high group  n
    ##            0.12940             0.2839    a  15
    ##            0.04478             0.1432     b 14
    ##            0.03741             0.1314     b 14
    ##            0.01887             0.1011     b 13
    ## 
    ## Pairwise differences (pd: probability of direction; p.rope: posterior probability within (-0.5,  0.5); adj.conf: simultaneous band):
    ##  contrast level1 level2 estimate posterior.sd conf.low conf.high adj.conf.low
    ##     1 - 2      1      2   1.0070       0.3067   0.4210    1.6230       0.2335
    ##     1 - 3      1      3   1.1360       0.3333   0.5229    1.8410       0.3355
    ##     2 - 3      2      3   0.1332       0.3820  -0.6118    0.9234      -0.8234
    ##     1 - 4      1      4   1.5990       0.4538   0.8018    2.5850       0.6131
    ##     2 - 4      2      4   0.6048       0.4832  -0.2859    1.5860      -0.5752
    ##     3 - 4      3      4   0.4793       0.5074  -0.4824    1.4990      -0.7556
    ##  adj.conf.high     pd  p.rope odds.ratio odds.ratio.conf.low
    ##          1.819 1.0000 0.04425      2.737              1.5230
    ##          2.027 1.0000 0.02150      3.114              1.6870
    ##          1.143 0.6388 0.78300      1.143              0.5424
    ##          2.905 1.0000 0.00275      4.948              2.2300
    ##          1.922 0.9058 0.40700      1.831              0.7513
    ##          1.853 0.8245 0.49920      1.615              0.6173
    ##  odds.ratio.conf.high odds.ratio.adj.conf.low odds.ratio.adj.conf.high
    ##                 5.066                  1.2630                    6.168
    ##                 6.302                  1.3990                    7.595
    ##                 2.518                  0.4389                    3.135
    ##                13.270                  1.8460                   18.260
    ##                 4.884                  0.5626                    6.837
    ##                 4.475                  0.4697                    6.377
    ## Means sharing a letter: the simultaneous band of their difference holds 0 (not evidence that they are equal).

``` r

pb$pairs[, c("level1", "level2", "estimate", "conf.low", "conf.high", "adj.conf.low", "adj.conf.high", "pd", "p.rope")]
```

    ##   level1 level2  estimate   conf.low conf.high adj.conf.low adj.conf.high
    ## 1      1      2 1.0068933  0.4209980 1.6226401    0.2334682      1.819441
    ## 2      1      3 1.1360156  0.5229241 1.8408179    0.3354688      2.027450
    ## 3      2      3 0.1332224 -0.6117639 0.9233766   -0.8233745      1.142513
    ## 4      1      4 1.5989105  0.8018003 2.5853829    0.6130752      2.904817
    ## 5      2      4 0.6047847 -0.2859273 1.5859406   -0.5751692      1.922323
    ## 6      3      4 0.4793206 -0.4823831 1.4985577   -0.7556450      1.852770
    ##        pd  p.rope
    ## 1 1.00000 0.04425
    ## 2 1.00000 0.02150
    ## 3 0.63875 0.78300
    ## 4 1.00000 0.00275
    ## 5 0.90575 0.40700
    ## 6 0.82450 0.49925

``` r

pb$means[, c("period", "response", "group")]
```

    ##   period   response group
    ## 1      1 0.20117213     a
    ## 2      2 0.08347246     b
    ## 3      3 0.07453561     b
    ## 4      4 0.04787770     b

## Plots

The means with their credible intervals, the pairs (odds ratios on a log
axis, with the simultaneous bands), and the posterior distribution of
each mean or difference (`type = "draws"`):

``` r

autoplot(pb)
```

![plot of chunk unnamed-chunk-6](figures/bayesian-unnamed-chunk-6-1.png)

plot of chunk unnamed-chunk-6

``` r

autoplot(pb, type = "pairs")
```

![plot of chunk unnamed-chunk-6](figures/bayesian-unnamed-chunk-6-2.png)

plot of chunk unnamed-chunk-6

``` r

autoplot(pb, type = "draws")
```

![plot of chunk unnamed-chunk-7](figures/bayesian-unnamed-chunk-7-1.png)

plot of chunk unnamed-chunk-7

``` r

autoplot(pb, type = "draws", what = "pairs")
```

![plot of chunk unnamed-chunk-7](figures/bayesian-unnamed-chunk-7-2.png)

plot of chunk unnamed-chunk-7

## Contrasts

Period 1 against the mean of the later periods, from the same draws:

``` r

contrastmeans(fit, "period", ctrmatrix = rbind(`1 vs later` = c(1, -1/3, -1/3, -1/3)))
```

    ## Posterior summaries of contrasts of 'period' (stanreg model, 4000 draws)
    ## Estimate: posterior median; limits: 95% equal-tailed credible interval; pd: probability of direction
    ## 
    ##    contrast estimate posterior.sd conf.low conf.high pd
    ##  1 vs later    1.251       0.2574   0.7753     1.773  1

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

![plot of chunk unnamed-chunk-9](figures/bayesian-unnamed-chunk-9-1.png)

plot of chunk unnamed-chunk-9

``` r

pm_slopes(fit_s, "size", "period")
```

| period | Slope | Posterior SD | Lower 95% | Upper 95% |    pd |
|:-------|------:|-------------:|----------:|----------:|------:|
| 1      |  0.01 |         0.03 |     -0.05 |      0.07 | 0.592 |
| 2      |  0.01 |         0.03 |     -0.05 |      0.07 | 0.592 |
| 3      |  0.01 |         0.03 |     -0.05 |      0.07 | 0.592 |
| 4      |  0.01 |         0.03 |     -0.05 |      0.07 | 0.592 |

Slopes of logit(probability of incidence) per unit of size, at size =
15.04.  
Posterior medians, SDs and equal-tailed 95% credible intervals of 4000
draws; pd: the probability of direction.

## Variance components and R²

The herd variance (posterior median and interval), and Nakagawa’s
marginal and conditional R² of each draw:

``` r

varcomp(fit)
```

    ##                       vcov posterior.sd     2.5 %   97.5 %
    ## herd.(Intercept) 0.4754383    0.3338238 0.1362983 1.368378

``` r

R2_model(fit)
```

    ## Nakagawa R2 of each posterior draw (4000 draws): median, posterior SD and 95% equal-tailed interval
    ##           R2 estimate posterior.sd conf.low conf.high
    ##     Marginal  0.09439      0.03984  0.03768    0.1918
    ##  Conditional  0.21710      0.06197  0.12300    0.3614

## Are the draws good enough?

The summaries are only as good as the draws.
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
reports the largest Rhat, the smallest bulk and tail effective sample
sizes and divergent transitions;
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
draws the trace and the density of each coefficient by chain. Checks of
the model itself (does it reproduce the data?) are posterior predictive
checks, `pp_check()` of brms and rstanarm.

``` r

pm_check(fit)
```

    ## Checks of a stanreg model (56 observations)
    ## 
    ## Fit
    ##   OK Convergence (Rhat)     largest 1.002 (period3), 4 chains                  
    ##   OK Effective sample size  smallest bulk 1944, tail 2008 of 4000 draws        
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

![plot of chunk
unnamed-chunk-11](figures/bayesian-unnamed-chunk-11-1.png)

plot of chunk unnamed-chunk-11

An advice line says when the draws have not converged (Rhat above 1.01,
effective sample size below 400) or are too few for the tail quantiles
of the limits (fewer than 1,000).

## Survival models (brms)

brms survival families (`weibull()`, `lognormal()`, `exponential()` with
`cens()`, and `cox()`) give means on the log-time scale, time ratios
and, for Weibull and exponential models, hazard ratios exp(-k d)
computed per draw with that draw’s shape k.
[`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
gives survival curves of a typical cluster or, with `marginal = TRUE`,
averaged over the random effects. The worked example, a Weibull model of
the lung cancer data with a random institution effect beside its
frequentist versions, is section 6 of the [survival
article](https://dongwenluo.github.io/predictmeans/articles/survival.html#a-bayesian-weibull-model-with-a-random-institution-effect).

## What is not supported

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
  the survival families and `cox()` (with survival curves from its
  spline baseline), the ordinal `cumulative()`, `sratio()`, `cratio()`
  and `acat()` (class probabilities with `mean_type = "prob"`), and the
  zero-inflated and hurdle families (overall means with
  `mean_type = "overall"`, also when zi or hu has predictors),
  `categorical()` (class probabilities) and `mixture()` (the overall
  mean); no multivariate or non-linear formulas, no smooths or special
  terms. rstanarm: `stan_glm()`, `stan_glmer()`, `stan_lmer()`,
  `stan_lm()`, the `.nb` versions and `stan_aov()`. MCMCglmm: gaussian,
  poisson, binary and ordinal models with random intercepts, `us()` and
  `idh()` structures, one response (give the data: `fit$data <- d`).
- The summaries are exact for the draws, with the Monte Carlo error of
  the draws; the advice says when there are too few or they have not
  converged. The brms survival quantities agree with SAS’s own Bayesian
  fits of the same data (LIFEREG and PHREG with a `BAYES` statement,
  PROC MCMC;
  [survival-bayes.sas](https://github.com/dongwenluo/predictmeans/blob/main/dev/sas/survival-bayes.sas))
  within the Monte Carlo error and the effect of the different priors.

## How the numbers were checked

The package test
[test-bayes.R](https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-bayes.R)
checks that the medians, SDs and quantiles of the means and pairs equal
those of emmeans’ draws of the same fits; that `pd`, the intervals and
`p.rope` equal those of bayestestR; that the population means and the
marginal survival curves equal
[`integrate()`](https://rdrr.io/r/stats/integrate.html) for every draw;
that the variance components equal brms’
[`VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html); that the
overall means of zero-inflated and hurdle models and the class
probabilities of cumulative ones equal brms’ `posterior_epred()`; that
each draw’s R² equals
[`performance::r2_nakagawa()`](https://easystats.github.io/performance/reference/r2_nakagawa.html)
of a glmmTMB fit held at that draw’s parameters; and that flat-prior
fits agree with [`lm()`](https://rdrr.io/r/stats/lm.html),
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) and
[`survreg()`](https://rdrr.io/pkg/survival/man/survreg.html).
