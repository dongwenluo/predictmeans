# Plots by question

Every result of predictmeans has an
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
method ([`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
the same). Start from the question; each section gives the call, the
figure and how to read it.

| Question | Section |
|----|----|
| What are the means, and which differ? | [Means with letters](#means-with-letters), [Interaction](#an-interaction) |
| How large are the differences, and how well are they known? | [Differences](#differences-with-their-limits) |
| Which of many pairs differ? | [All p-values](#all-p-values-at-once) |
| What are the means as counts, probabilities or ratios? | [Response scale](#means-on-the-response-scale) |
| What do my planned contrasts say? | [Contrasts](#planned-contrasts) |
| How does the response change along a covariate, and where do two groups differ? | [Curves](#curves-along-a-covariate), [Difference of two curves](#where-two-curves-differ), [Slopes](#slopes-by-group) |
| Is the curve not a straight line? | [Smooth curves](#smooth-curves) |
| Where does the variation come from? Which subjects are unusual? | [Variance components](#variance-components), [Random effects](#random-effects) |
| Does the model fit? Is there a trend over the field? | [Residuals](#residuals), [Variogram](#spatial-correlation) |
| Is the p-value valid without normality? | [Permutations](#a-permutation-test) |
| How long do they survive? | [Survival](#survival-curves) |

``` r

library(predictmeans)
library(ggplot2)
Oats <- as.data.frame(nlme::Oats)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats)
```

## Means with letters

``` r

pm <- predictmeans(fm, "nitro", adj = "tukey")
autoplot(pm, type = "bar", letters = TRUE)
```

![](plot-gallery_files/figure-html/unnamed-chunk-3-1.png)

Means that share a letter were not found to differ; that is not evidence
that they are equal. The one bar is the average LSD.

## An interaction

``` r

pmi <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
autoplot(pmi, group = "Variety")
```

![](plot-gallery_files/figure-html/unnamed-chunk-4-1.png)

Lines that run parallel mean no interaction. `panel = "Variety"` gives
each variety its own panel.

## Differences with their limits

``` r

autoplot(pm, type = "pairs")
```

![](plot-gallery_files/figure-html/unnamed-chunk-5-1.png)

A row per pair: the distance from the dashed line is the size of the
difference, the limits say how well it is known. Filled points have an
adjusted p-value below 0.05. This plot says more than letters do.

## All p-values at once

``` r

autoplot(pmi, type = "pvalue")
```

![](plot-gallery_files/figure-html/unnamed-chunk-6-1.png)

For many means, when a table of pairs is too long to read.

## Means on the response scale

``` r

fg <- glm(count ~ spray, family = quasipoisson, data = InsectSprays)
pg <- predictmeans(fg, "spray", adj = "tukey")
autoplot(pg, type = "ci")
```

![](plot-gallery_files/figure-html/unnamed-chunk-7-1.png)

The model works on the log scale; the plot shows counts, with limits
that cannot be negative. For the same fit `autoplot(pg, type = "pairs")`
shows ratios of means on a log axis:

``` r

autoplot(pg, type = "pairs")
```

![](plot-gallery_files/figure-html/unnamed-chunk-8-1.png)

## Planned contrasts

``` r

ct <- contrastmeans(pm, ctrmatrix = contrast_family(Kmatrix(fm, "nitro"), "trt.vs.ctrl"), adj = "mvt")
autoplot(ct)
```

![](plot-gallery_files/figure-html/unnamed-chunk-9-1.png)

Each nitrogen rate against no nitrogen, with simultaneous limits.

## Curves along a covariate

``` r

data(sleepstudy, package = "lme4")
Dial <- as.data.frame(nlme::Dialyzer)
fd <- lmer(rate ~ poly(pressure, 3) * QB + (pressure | Subject), data = Dial)
cv <- covariatemeans(fd, "QB", covariate = "pressure")
autoplot(cv)
```

![](plot-gallery_files/figure-html/unnamed-chunk-10-1.png)

The ultrafiltration rate of 20 dialyzers over pressure, for two blood
flow rates: fitted curves with 95% bands and the data.

## Where two curves differ

``` r

autoplot(covariatemeans(fd, "QB", covariate = "pressure", contr = c("300", "200")))
```

![](plot-gallery_files/figure-html/unnamed-chunk-11-1.png)

The difference of the two curves. Where its band leaves out zero (marked
in red) the curves differ. For a statement about the whole range use
`band = "simultaneous"`.

## Slopes by group

``` r

ov <- transform(as.data.frame(nlme::Oats), nitro = as.numeric(nitro))
fv <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = ov)
autoplot(pm_slopes(fv, "nitro", "Variety"))
```

![](plot-gallery_files/figure-html/unnamed-chunk-12-1.png)

The change of yield per unit of nitrogen in each variety.
`what = "pairs"` shows the differences between the slopes.

## Smooth curves

``` r

fs <- semireg(rate ~ s(pressure, by = QB, bs = "os", k = 4) + (pressure | Subject), data = Dial)
sp <- semipred(fs, "QB", "pressure")
autoplot(sp)
```

![](plot-gallery_files/figure-html/unnamed-chunk-13-1.png)

The data choose the shape. `semipred(deriv = 1)` gives the slope of the
curve and `contr` the difference of two curves; see [Smooth
curves](https://dongwenluo.github.io/predictmeans/articles/smooth.md).

## Variance components

``` r

autoplot(varcomp(fm))
```

![](plot-gallery_files/figure-html/unnamed-chunk-14-1.png)

## Random effects

``` r

fl <- lmer(Reaction ~ Days + (Days | Subject), data = sleepstudy)
autoplot(se_ranef(fl))
```

![](plot-gallery_files/figure-html/unnamed-chunk-15-1.png)

One row per subject, ordered: subjects whose limits leave out zero are
unlike the average subject.

## Residuals

``` r

residplot(fm, group = "nitro")
```

![](plot-gallery_files/figure-html/unnamed-chunk-16-1.png)

What to look for is in [Checking the
model](https://dongwenluo.github.io/predictmeans/articles/checking.md).

## Spatial correlation

``` r

d <- read.csv(system.file("extdata", "slatehall.csv", package = "predictmeans"))
d[c("variety", "rep")] <- lapply(d[c("variety", "replicates")], factor)
m0 <- lm(yield ~ rep + variety, data = d)
residvariogram(m0, row = "fieldrow", col = "fieldcolumn", data = d)
```

![](plot-gallery_files/figure-html/unnamed-chunk-17-1.png)

    ## Sample variogram of standardized residuals on the row x column grid
    ## Semivariance relative to the residual variance: about 1 without spatial pattern.
    ## Global envelope test (95%, 99 simulations from the model): p = 0.01
    ## 
    ## Lags along rows and columns (all 47 lags: as.data.frame(x); the surface: autoplot(x, type = "surface")):
    ##  lag_row lag_col n_pairs  gamma  lower upper outside
    ##        1       0     135 0.6562 0.7363 1.327    TRUE
    ##        2       0     120 0.9095 0.7208 1.284   FALSE
    ##        3       0     105 0.8713 0.6854 1.338   FALSE
    ##        4       0      90 0.8338 0.6822 1.315   FALSE
    ##        5       0      75 0.8321 0.6036 1.363   FALSE
    ##        0       1     140 0.4703 0.6786 1.369    TRUE
    ##        0       2     130 0.7530 0.6880 1.320   FALSE
    ##        0       3     120 1.0128 0.7360 1.300   FALSE
    ##        0       4     110 1.1530 0.7528 1.280   FALSE
    ##        0       5     100 1.2719 0.6400 1.367   FALSE
    ##        0       6      90 1.1383 0.6858 1.331   FALSE
    ##        0       7      80 0.9670 0.6637 1.332   FALSE
    ## 
    ## Advice:
    ## ! Plots next to each other in rows and columns are more alike than the
    ##   model allows (the variogram is below the envelope at the shortest lag):
    ##   the standard errors of the means ignore it. Fit a spatial covariance
    ##   (gls() or lme() with corAR1xAR1(form = ~ row + col)) or a smooth surface
    ##   t2(row, col) in semireg(), and check its variogram.

Points below the band at short lags: neighbouring plots are more alike
than the model allows. The remedy is in [Spatial
analysis](https://dongwenluo.github.io/predictmeans/articles/spatial.md).

## A permutation test

``` r

set.seed(1)
fa <- lm(weight ~ group, data = PlantGrowth)
pt <- permmodels(fa, nperm = 999, type = "I")
autoplot(pt, which = "group")
```

![](plot-gallery_files/figure-html/unnamed-chunk-18-1.png)

The histogram is what the statistic does when the groups do not matter;
the red line is the observed one. The p-value is the share of the
histogram at least as far out.

## Survival curves

``` r

library(survival)
lung <- transform(survival::lung, sex = factor(sex, labels = c("male", "female")))
fc <- coxph(Surv(time, status) ~ sex + age, data = lung)
autoplot(survmeans(fc, "sex"))
```

![](plot-gallery_files/figure-html/unnamed-chunk-19-1.png)

Curves for each sex at the same age; see [Survival
analysis](https://dongwenluo.github.io/predictmeans/articles/survival.md).

## For the paper

Each plot is a ggplot, so labels and themes are added as usual.
[`pm_figure()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
gives it one text size and a journal’s column width, and
[`pm_save()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
writes the file:

``` r

fig <- autoplot(pm, type = "bar", letters = TRUE) + labs(x = "Nitrogen (cwt/acre)", y = "Yield (bushels/acre)")
fig <- pm_figure(fig, width = "single")
fig
```

![](plot-gallery_files/figure-html/unnamed-chunk-20-1.png)

``` r

pm_save(fig, "figure1.tiff")
```

Bayesian fits have two more plots, the posterior of each mean and the
chains: see [Bayesian
fits](https://dongwenluo.github.io/predictmeans/articles/bayesian.md).
