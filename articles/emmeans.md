# predictmeans for emmeans users

``` r

library(predictmeans)
library(emmeans)
library(lme4)
```

emmeans builds results in steps: a reference grid, then means
([`emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html)),
then comparisons ([`pairs()`](https://rdrr.io/r/graphics/pairs.html),
[`contrast()`](https://rvlenth.github.io/emmeans/reference/contrast.html)),
then summaries ([`summary()`](https://rdrr.io/r/base/summary.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`test()`](https://rvlenth.github.io/emmeans/reference/summary.emmGrid.html)).
predictmeans gives the means and all their pairs from one call,
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
and other contrasts from
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md).
Both use the same reference grid and the same weights, so in most models
the numbers are the same. This article maps the common emmeans calls to
predictmeans, shows the numbers side by side, and lists where the two
packages differ on purpose.

## The calls

| emmeans | predictmeans |
|----|----|
| `emmeans(fit, ~ A)` | `predictmeans(fit, "A")$means` |
| `emmeans(fit, ~ A * B)` | `predictmeans(fit, "A:B")` |
| `pairs(emmeans(fit, ~ A), adjust = "tukey")` | `predictmeans(fit, "A", adj = "tukey")$pairs` |
| `pairs(emmeans(fit, ~ A \| B))` | `predictmeans(fit, "A:B", atvar = "B", adj = ...)` |
| `contrast(emm, "trt.vs.ctrl")`, `"poly"`, `"consec"`, `"eff"` | `contrastmeans(fit, "A", ctrmatrix = contrast_family(K, "trt.vs.ctrl"))` |
| `contrast(emm, list(c1 = c(1, -1, 0)))` | `contrastmeans(fit, "A", ctrmatrix = specify_contrast(K, c1 = ...))` |
| `contrast(emm, interaction = c("poly", "pairwise"))` | `contrast_family(K, interaction = c("poly", "pairwise"))` |
| `contrast(emm, "trt.vs.ctrl", by = "B")` (families by `B`) | `contrast_family(K, "trt.vs.ctrl", by = "B")` |
| `contrast(emm_saved, ...)` (a saved grid) | `contrastmeans(pm, ...)` (a saved result; the same df) |
| `contrast(regrid(emm), ...)` (differences of probabilities) | `contrastmeans(fit, "A", ...)`: the `response` columns (other limits, see below) |
| `adjust = "mvt"` (Dunnett with `trt.vs.ctrl`) | `adj = "mvt"` |
| `confint(emm, level = 0.9)` | `conf_level = 0.9` |
| `test(pairs(emm), delta = d)` (equivalence) | `equivalence = d` (two one-sided tests) |
| `joint_tests(fit)` | `anova(fit)` (`lmer`: F tests with Kenward-Roger df), [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md) |
| `emmeans(fit, ~ A, type = "response")` | automatic: the response columns of `$means` |
| `regrid(emm)` | `average = "response"` |
| `bias.adjust = TRUE, sigma = s` | `bias_adjust = "taylor"` (the same formula) or `TRUE` (exact, see below) |
| `weights = "proportional"`, `"outer"`, `"cells"`, `"flat"` | `weights =` the same names |
| `weights = c(...)` (numeric) | `weights = c(L = 2, M = 1, H = 1)` (named) or a data frame with `weight` |
| `ref_grid(fit, counterfactuals = "A")` | `weights = "rows"` (with `average = "response"`: the same numbers) |
| `at = list(x = 5)`, `cov.reduce = median` | `covariate = list(x = 5)`, `cov_reduce = median` |
| `lmer.df = "satterthwaite"` | `df_method = "Satterthwaite"` |
| `component = "response"` (zero-inflated glmmTMB) | `mean_type = "overall"` |
| `emtrends(fit, ~ A, var = "x")` | `pm_slopes(fit, "x", "A")` |
| `emmip(fit, A ~ x, cov.reduce = range)` | `covariatemeans(fit, "A", covariate = "x")`, then [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html) |
| `plot(emm)`, [`pwpp()`](https://rvlenth.github.io/emmeans/reference/pwpp.html) | `autoplot(pm)`, `autoplot(pm, type = "pairs")`, `autoplot(pm, type = "pvalue")` |
| `multcomp::cld(emm)` | letters are in `$means` (`group` column) and the printed table |
| `as.data.frame(emm)`, `vcov(emm)` | `tidy(pm)`, `vcov(pm)` |

`K` above is `Kmatrix(fit, "A")` or a predictmeans result for the same
term.

## A split plot (lmer)

The oats trial: Variety on whole plots, nitrogen on subplots, blocks
random.

``` r

Oats <- as.data.frame(nlme::Oats)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = Oats)

pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
emm <- emmeans(fm, ~ nitro | Variety)
```

The means, standard errors and Kenward-Roger df:

``` r

em <- as.data.frame(summary(emm))
both <- merge(pm$means[, c("nitro", "Variety", "estimate", "std.error", "df")],
              em[, c("nitro", "Variety", "emmean", "SE", "df")], by = c("nitro", "Variety"),
              suffixes = c(".pm", ".emm"))
head(both, 4)
```

    ##   nitro     Variety estimate std.error    df.pm   emmean      SE   df.emm
    ## 1     0 Golden Rain 80.00000   9.10701 16.08144 80.00000 9.10701 16.08186
    ## 2     0  Marvellous 86.66667   9.10701 16.08144 86.66667 9.10701 16.08186
    ## 3     0     Victory 71.50000   9.10701 16.08144 71.50000 9.10701 16.08186
    ## 4   0.2 Golden Rain 98.50000   9.10701 16.08144 98.50000 9.10701 16.08186

``` r

with(both, c(mean = max(abs(estimate - emmean)), SE = max(abs(std.error - SE)),
             df = max(abs(df.pm - df.emm))))
```

    ##         mean           SE           df 
    ## 1.421085e-14 1.243450e-14 4.230444e-04

The means and SEs are equal; the df differ in the fifth digit.
predictmeans computes Kenward-Roger with the observed information of the
variance parameters (as SAS), emmeans with the expected information;
`df_method = "KR-expected"` gives emmeans’ df:

``` r

all.equal(predictmeans(fm, "nitro:Variety", df_method = "KR-expected")$means$df, both$df.emm)
```

    ## [1] TRUE

The Tukey-adjusted pairs within each variety:

``` r

ep <- as.data.frame(summary(pairs(emm, adjust = "tukey")))
pp <- pm$pairs
ep$key <- paste(ep$Variety, gsub("nitro", "", ep$contrast))
pp$key <- paste(pp$by, pp$contrast)   # the atvar groups are column 'by'
k <- match(pp$key, ep$key)
c(estimate = max(abs(pp$estimate - ep$estimate[k])), p.adj = max(abs(pp$p.adj - ep$p.value[k])))
```

    ##     estimate        p.adj 
    ## 0.000000e+00 4.606866e-08

## Counts on the response scale (glm)

``` r

fp <- glm(breaks ~ wool * tension, family = poisson, data = warpbreaks)
pw <- predictmeans(fp, "tension", adj = "tukey")
ew <- emmeans(fp, ~ tension, type = "response")
pw$means[, c("tension", "response", "response.std.error")]
```

    ##   tension response response.std.error
    ## 1       L 35.46064           1.421830
    ## 2       M 26.28054           1.210805
    ## 3       H 21.47321           1.097133

``` r

summary(ew)[, c("tension", "rate", "SE")]
```

    ##   tension     rate       SE
    ## 1       L 35.46064 1.421830
    ## 2       M 26.28054 1.210805
    ## 3       H 21.47321 1.097133

emmeans’ [`pairs()`](https://rdrr.io/r/graphics/pairs.html) of these
means gives ratios; predictmeans has them next to the differences on the
log scale (`ratio.adj.conf.*` are the Tukey limits, `ratio.conf.*` the
unadjusted ones):

``` r

pw$pairs[, c("contrast", "estimate", "ratio", "ratio.adj.conf.low", "ratio.adj.conf.high", "p.adj")]
```

    ##   contrast  estimate    ratio ratio.adj.conf.low ratio.adj.conf.high
    ## 1    L - M 0.2995946 1.349312           1.169352            1.556967
    ## 2    L - H 0.5016171 1.651390           1.418215            1.922901
    ## 3    M - H 0.2020225 1.223876           1.041624            1.438016
    ##          p.adj
    ## 1 2.789963e-06
    ## 2 5.206946e-14
    ## 3 9.306836e-03

``` r

confint(pairs(ew, adjust = "tukey"))
```

    ##  contrast ratio     SE  df asymp.LCL asymp.UCL
    ##  L / M     1.35 0.0824 Inf      1.17      1.56
    ##  L / H     1.65 0.1070 Inf      1.42      1.92
    ##  M / H     1.22 0.0842 Inf      1.04      1.44
    ## 
    ## Results are averaged over the levels of: wool 
    ## Confidence level used: 0.95 
    ## Conf-level adjustment: tukey method for comparing a family of 3 estimates 
    ## Intervals are back-transformed from the log scale

## Comparisons with a control, and trends

``` r

K <- Kmatrix(fm, "nitro")
cf <- contrast_family(K, "trt.vs.ctrl")
cm <- contrastmeans(fm, "nitro", ctrmatrix = cf, adj = "mvt")
cm
```

| Contrast | Estimate |   SE |   df | Lower 95% | Upper 95% | Adjusted p |
|:---------|---------:|-----:|-----:|----------:|----------:|-----------:|
| 0.2 - 0  |    19.50 | 4.44 | 45.0 |      8.72 |     30.28 |    \<0.001 |
| 0.4 - 0  |    34.83 | 4.44 | 45.0 |     24.05 |     45.62 |    \<0.001 |
| 0.6 - 0  |    44.00 | 4.44 | 45.0 |     33.22 |     54.78 |    \<0.001 |

Degrees of freedom: Kenward-Roger.  
p-values adjusted by ‘mvt’; the limits are simultaneous (they agree with
the adjusted p-values).

``` r

contrast(emmeans(fm, ~ nitro), "trt.vs.ctrl", adjust = "mvt")
```

    ##  contrast          estimate   SE df t.ratio p.value
    ##  nitro0.2 - nitro0     19.5 4.44 45   4.396  0.0002
    ##  nitro0.4 - nitro0     34.8 4.44 45   7.853 <0.0001
    ##  nitro0.6 - nitro0     44.0 4.44 45   9.919 <0.0001
    ## 
    ## Results are averaged over the levels of: Variety 
    ## Degrees-of-freedom method: kenward-roger 
    ## P value adjustment: mvt method for 3 tests

The `mvt` (Dunnett) p-values come from a multivariate t integral
computed with random numbers in both packages; they agree to the
integral’s accuracy (about 1e-4). Polynomial trends within each variety:

``` r

K2 <- Kmatrix(fm, "nitro:Variety")
contrastmeans(fm, "nitro:Variety", ctrmatrix = contrast_family(K2, "poly", by = "Variety", max_degree = 2))
```

| Contrast               | Estimate |    SE |   df | Lower 95% | Upper 95% |       p |
|:-----------------------|---------:|------:|-----:|----------:|----------:|--------:|
| Golden Rain: linear    |   150.67 | 24.30 | 45.0 |    101.73 |    199.60 | \<0.001 |
| Golden Rain: quadratic |    -8.33 | 10.87 | 45.0 |    -30.22 |     13.55 |   0.447 |
| Marvellous: linear     |   129.17 | 24.30 | 45.0 |     80.23 |    178.10 | \<0.001 |
| Marvellous: quadratic  |   -12.17 | 10.87 | 45.0 |    -34.05 |      9.72 |   0.269 |
| Victory: linear        |   162.17 | 24.30 | 45.0 |    113.23 |    211.10 | \<0.001 |
| Victory: quadratic     |   -10.50 | 10.87 | 45.0 |    -32.38 |     11.38 |   0.339 |

Degrees of freedom: Kenward-Roger.  
Note: 6 contrasts tested without adjustment: some will be significant by
chance. If they are a family, use adj = “holm” (any design) or
“tukey”/“mvt” (all pairs).

``` r

contrast(emm, "poly", max.degree = 2)
```

    ## Variety = Golden Rain:
    ##  contrast  estimate   SE df t.ratio p.value
    ##  linear      150.67 24.3 45   6.201 <0.0001
    ##  quadratic    -8.33 10.9 45  -0.767  0.4471
    ## 
    ## Variety = Marvellous:
    ##  contrast  estimate   SE df t.ratio p.value
    ##  linear      129.17 24.3 45   5.316 <0.0001
    ##  quadratic   -12.17 10.9 45  -1.120  0.2688
    ## 
    ## Variety = Victory:
    ##  contrast  estimate   SE df t.ratio p.value
    ##  linear      162.17 24.3 45   6.675 <0.0001
    ##  quadratic   -10.50 10.9 45  -0.966  0.3390
    ## 
    ## Degrees-of-freedom method: kenward-roger

The estimates and SEs agree. The p-values here are unadjusted in both.
With an adjustment both adjust within each variety: a
`contrast_family(by = )` matrix marks each row’s variety, and
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
makes one family per variety, as emmeans’ `by` (and
`predictmeans(atvar = )` for pairs).

Does the linear trend in nitrogen differ between two varieties? An
interaction contrast (a comparison of comparisons), from a saved result,
without the model:

``` r

ic <- contrast_family(K2, interaction = c("poly", "pairwise"), max_degree = 1)
pm_all <- predictmeans(fm, "nitro:Variety")
ci <- contrastmeans(pm_all, ctrmatrix = ic)$contrasts
ei <- as.data.frame(contrast(emmeans(fm, ~ nitro * Variety), interaction = c("poly", "pairwise"), max.degree = 1))
cbind(ci[, c("contrast", "estimate", "std.error", "df")], emmeans.SE = ei$SE, emmeans.df = ei$df)
```

    ##                             contrast estimate std.error       df emmeans.SE
    ## 1 linear by Golden Rain - Marvellous     21.5  34.35919 45.00014   34.35919
    ## 2    linear by Golden Rain - Victory    -11.5  34.35919 45.00014   34.35919
    ## 3     linear by Marvellous - Victory    -33.0  34.35919 45.00014   34.35919
    ##   emmeans.df
    ## 1         45
    ## 2         45
    ## 3         45

The estimates and SEs are emmeans’; the df are Kenward-Roger’s with the
observed information, as above, computed from what the result keeps (the
same df as `contrastmeans(fm, "nitro:Variety", ...)`).

## Slopes

``` r

fs <- lm(mpg ~ factor(cyl) * wt, data = mtcars)
pm_slopes(fs, "wt", "cyl")$slopes[, c("cyl", "estimate", "std.error", "df")]
```

    ##   cyl  estimate std.error df
    ## 1   4 -5.647025 1.3594977 26
    ## 2   6 -2.780106 2.8052646 26
    ## 3   8 -2.192438 0.8942847 26

``` r

summary(emtrends(fs, ~ cyl, var = "wt"))[, c("cyl", "wt.trend", "SE", "df")]
```

    ##   cyl  wt.trend        SE df
    ## 1   4 -5.647025 1.3594977 26
    ## 2   6 -2.780106 2.8052646 26
    ## 3   8 -2.192438 0.8942847 26

## Where the two packages differ on purpose

**Empty cells.** Where a combination of the factors has no data, emmeans
calls every mean that involves it non-estimable (`nonEst`). predictmeans
keeps the rule of version 1: the mean averages over the combinations
that were observed, with a warning that says so.

``` r

Oats_miss <- Oats[!(Oats$Variety == "Victory" & Oats$nitro == "0.6"), ]
fm_miss <- lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = Oats_miss)
predictmeans(fm_miss, "Variety")$means[, c("Variety", "estimate", "std.error")]
```

    ## Warning: No data for nitro:Variety 0.6:Victory. The mean of Variety = Victory
    ## averages only its observed cells; its pairs use the cells both means have
    ## (column 'over'). See vignette("missing-cells").

    ##       Variety  estimate std.error
    ## 1 Golden Rain 104.50000  7.415353
    ## 2  Marvellous 109.79167  7.415353
    ## 3     Victory  90.66667  7.581864

``` r

emmeans(fm_miss, ~ Variety)
```

    ##  Variety     emmean   SE   df lower.CL upper.CL
    ##  Golden Rain    104 7.42 8.33     87.5      121
    ##  Marvellous     110 7.42 8.33     92.8      127
    ##  Victory     nonEst   NA   NA       NA       NA
    ## 
    ## Results are averaged over the levels of: nitro 
    ## Degrees-of-freedom method: kenward-roger 
    ## Confidence level used: 0.95

When such a mean is not what you want, compare the cell means instead,
or say which weights to use (`weights = "cells"`); see
[`vignette("missing-cells")`](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md).
For nested treatment structures emmeans weights by the nesting,
predictmeans equally over the combinations that exist (the
tree-improvement article).

**Kenward-Roger with unbalanced data.** predictmeans computes
Kenward-Roger with the observed information of the variance parameters,
as SAS does; emmeans (through pbkrtest) uses the expected information.
In balanced designs they differ only in the fifth digit, as above. With
missing data the df can differ more (8.35 against 9.25 for a split plot
with one whole plot missing), and the observed information kept the 5%
level in simulations
([`vignette("sas")`](https://dongwenluo.github.io/predictmeans/articles/sas.md);
`df_method = "KR-expected"` gives emmeans’ value). Variance components
estimated at zero are left out of the adjustment, as in SAS.
predictmeans also gives Kenward-Roger and Satterthwaite df for `lme` and
`gls` fits, where emmeans uses containment df by default:

``` r

fo <- nlme::lme(distance ~ Sex * factor(age), random = ~ 1 | Subject, data = nlme::Orthodont)
cbind(predictmeans = predictmeans(fo, "Sex")$means$df, emmeans = summary(emmeans(fo, ~ Sex))$df)
```

    ##      predictmeans emmeans
    ## [1,]           25      26
    ## [2,]           25      25

**Limits of differences on the response scale.** For a difference of two
probabilities or counts,
[`regrid()`](https://rvlenth.github.io/emmeans/reference/regrid.html)
gives estimate ± t SE. Such a difference is not symmetric around its
estimate, so with small samples these limits miss too often on one side
(up to 6 to 8% of data sets in simulations, instead of 2.5%) and can
disagree with the odds ratio about whether there is a difference.
predictmeans gives profile limits: the smallest and the largest
difference over the confidence region of the two means on the link
scale. Estimates and SEs are the same; see
[`vignette("response-scale")`](https://dongwenluo.github.io/predictmeans/articles/response-scale.md).

``` r

d2 <- data.frame(g = c("a", "b"), y = c(1, 7), n = 20)
f2 <- glm(cbind(y, n - y) ~ g, family = binomial, data = d2)
predictmeans(f2, "g", adj = "none")$pairs[, c("p.value", "odds.ratio.conf.low", "odds.ratio.conf.high", "response",
                                              "response.std.error", "response.conf.low", "response.conf.high")]
```

    ##     p.value odds.ratio.conf.low odds.ratio.conf.high response
    ## 1 0.0392551          0.01071337             0.891779     -0.3
    ##   response.std.error response.conf.low response.conf.high
    ## 1          0.1172604        -0.5363985        -0.02180958

``` r

confint(pairs(regrid(emmeans(f2, ~ g))))
```

    ##  contrast estimate    SE  df asymp.LCL asymp.UCL
    ##  a - b        -0.3 0.117 Inf     -0.53   -0.0702
    ## 
    ## Confidence level used: 0.95

**Means of a GLMM over the random effects.** Back-transformed GLMM means
are those of a typical cluster (random effects at zero) in both
packages. For the average over clusters, emmeans’ `bias.adjust = TRUE`
uses a second-order approximation; predictmeans’ `bias_adjust = TRUE`
computes the mean exactly (by quadrature), and `bias_adjust = "taylor"`
gives emmeans’ value. With a large random-effect variance the
approximation is too low:

``` r

set.seed(1)
d <- data.frame(herd = factor(rep(1:30, each = 8)), trt = factor(rep(c("a", "b"), 120)))
d$y <- rpois(240, exp(1 + 0.4 * (d$trt == "b") + rnorm(30, sd = 1.2)[d$herd]))
fg <- glmer(y ~ trt + (1 | herd), family = poisson, data = d)
s <- sqrt(VarCorr(fg)$herd[1])
exact <- predictmeans(fg, "trt", bias_adjust = TRUE)$means
taylor <- predictmeans(fg, "trt", bias_adjust = "taylor")$means
emm_b <- summary(emmeans(fg, ~ trt, type = "response", bias.adjust = TRUE, sigma = s))
data.frame(trt = exact$trt, exact = exact$response, taylor = taylor$response, emmeans = emm_b$rate,
           lognormal_mean = exp(exact$estimate + s^2 / 2))
```

    ##   trt    exact   taylor  emmeans lognormal_mean
    ## 1   a 5.222145 4.815145 4.815145       5.222145
    ## 2   b 7.411490 6.833858 6.833858       7.411490

For a log link the exact mean is `exp(eta + sigma^2/2)`, which
`bias_adjust = TRUE` reproduces.

**Weights of a weighted fit.** With `weights = "proportional"`, emmeans
counts the fit’s prior weights as frequencies; predictmeans counts rows
(or trials and case weights, where a row stands for several), because
precision weights say how precise a row is, not how many units it stands
for:

``` r

set.seed(2)
dw <- data.frame(a = factor(rep(1:2, c(10, 30))), b = factor(rep(1:2, 20)), w = runif(40, 0.2, 5))
dw$y <- rnorm(40) + as.integer(dw$a)
fw <- lm(y ~ a + b, data = dw, weights = w)
cbind(predictmeans = predictmeans(fw, "b", weights = "proportional")$means$estimate,
      emmeans = summary(emmeans(fw, ~ b, weights = "proportional"))$emmean)
```

    ##      predictmeans  emmeans
    ## [1,]     1.688558 1.660019
    ## [2,]     1.450915 1.422376

## Only in one of them

predictmeans: permutation p-values and simultaneous limits (`permlist`,
[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)),
the SED and LSD tables and letter groups of version 1, `aov` fits with
`Error()` analysed by strata as Genstat, smooths fitted by REML in
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
advice on the fit and data
([`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md)),
tables for papers
([`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)).

emmeans: many more model classes (predictmeans uses emmeans’ basis for
classes it has no code for, see the other-classes article), chains of
steps on saved grids
([`regrid()`](https://rvlenth.github.io/emmeans/reference/regrid.html),
[`update()`](https://rdrr.io/r/stats/update.html),
[`rbind()`](https://rdrr.io/r/base/cbind.html),
[`add_grouping()`](https://rvlenth.github.io/emmeans/reference/manip-factors.html))
and effect sizes
([`eff_size()`](https://rvlenth.github.io/emmeans/reference/eff_size.html)).
