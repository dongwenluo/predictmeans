# Spatial analysis of a field trial

``` r

library(predictmeans)
library(nlme)
library(ggplot2)
```

Neighbouring plots in a field are usually more alike than plots far
apart. A model that ignores this gives wrong standard errors and less
precise variety comparisons. This article works through one trial:

1.  check the block analysis for spatial correlation with a residual
    variogram
    ([`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md));
2.  fit an AR1 x AR1 correlation over the field
    ([`corAR1xAR1()`](https://dongwenluo.github.io/predictmeans/reference/corAR1xAR1.md));
3.  compare, by AIC, models that fit the blocking of the design first
    and then a spatial term (AR1 x AR1 or a smooth surface: SpATS, LVIS,
    a thin-plate spline in
    [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)),
    and look at the best one;
4.  on a simulated trial with a known truth, compare these models with
    one that has both a smooth trend and an AR1 x AR1 correlation
    ([`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
    with a `propto()` term).

The data are the Slate Hall Farm trial (Genstat’s REML Guide, chapter
3): 25 wheat varieties in 6 replicates, 150 plots on a grid of 10 field
rows by 15 field columns.

``` r

d <- read.csv(system.file("extdata", "slatehall.csv", package = "predictmeans"))
d$variety <- factor(d$variety)
d$rep <- factor(d$replicates)
d$rowf <- factor(d$fieldrow)
d$colf <- factor(d$fieldcolumn)
```

## 1. The block analysis and its residual variogram

The design is a randomized complete block design, so the first model has
the replicates and the varieties.
[`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
draws the variogram of its residuals against the lag, with an envelope
from data simulated under the fitted model:

``` r

m0 <- lm(yield ~ rep + variety, data = d)
v0 <- residvariogram(m0, row = "fieldrow", col = "fieldcolumn", data = d)
```

![](spatial_files/figure-html/unnamed-chunk-3-1.png)

``` r

advice(v0)$text
```

    ## [1] "Plots next to each other in rows and columns are more alike than the model allows (the variogram is below the envelope at the shortest lag): the standard errors of the means ignore it. Fit a spatial covariance (gls() or lme() with corAR1xAR1(form = ~ row + col)) or a smooth surface t2(row, col) in semireg(), and check its variogram."

At the shortest lags the variogram is below its envelope: neighbouring
plots are more alike than the block model allows, and the advice says
what to fit. (`v0` keeps the variogram: `print(v0)` gives the test and
the short lags, `autoplot(v0)` draws it again,
`autoplot(v0, type = "surface")` as a surface over the row and column
lags.)

## 2. AR1 x AR1 over the field

``` r

fA <- gls(yield ~ variety, data = d, correlation = corAR1xAR1(form = ~ fieldrow + fieldcolumn))
coef(fA$modelStruct$corStruct, unconstrained = FALSE)
```

    ##   phi_row   phi_col 
    ## 0.4586104 0.6837671

``` r

fB <- gls(yield ~ variety, data = d,
          correlation = corAR1xAR1(form = ~ fieldrow + fieldcolumn, nugget = TRUE))
coef(fB$modelStruct$corStruct, unconstrained = FALSE)
```

    ##    phi_row    phi_col     nugget 
    ## 0.68269678 0.84379858 0.09596553

``` r

anova(fA, fB)
```

    ##    Model df      AIC      BIC    logLik   Test  L.Ratio p-value
    ## fA     1 28 535.0870 614.2798 -239.5435                        
    ## fB     2 29 530.0874 612.1085 -236.0437 1 vs 2 6.999567  0.0082

Both correlations are high (0.68 between rows, 0.84 between columns,
with the nugget). The nugget, an independent plot error beside the AR1 x
AR1 part, improves the fit: the REML deviance is 7.0 lower for one more
parameter. The residual variogram of this model stays inside its
envelope:

``` r

vB <- residvariogram(fB, row = "fieldrow", col = "fieldcolumn", data = d, nsim = 39)
```

![](spatial_files/figure-html/unnamed-chunk-5-1.png)

``` r

advice(vB)$text            # empty: nothing is flagged
```

    ## character(0)

The variety means and their comparisons, with Kenward-Roger df:

``` r

pB <- predictmeans(fB, "variety")
summary(pB)
```

    ## Predicted means for 'variety' (gls model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
    ## Confidence limits: 95%
    ## 
    ##  variety estimate std.error    df conf.low conf.high
    ##        1    12.46    0.9960 4.602    9.827     15.08
    ##        2    15.16    0.9955 4.629   12.540     17.78
    ##        3    14.04    1.0004 4.607   11.401     16.68
    ##        4    14.05    0.9974 4.633   11.423     16.68
    ##        5    14.72    1.0011 4.662   12.086     17.35
    ##        6    15.22    0.9976 4.571   12.581     17.86
    ##        7    13.73    0.9987 4.562   11.085     16.37
    ##        8    14.53    1.0044 4.645   11.888     17.17
    ##        9    12.62    0.9970 4.563    9.985     15.26
    ##       10    11.96    1.0028 4.598    9.309     14.60
    ##       11    13.29    1.0006 4.608   10.650     15.93
    ##       12    14.42    1.0027 4.595   11.770     17.06
    ##       13    16.24    1.0005 4.548   13.591     18.89
    ##       14    12.99    0.9996 4.644   10.363     15.62
    ##       15    14.70    1.0006 4.581   12.052     17.34
    ##       16    12.88    0.9950 4.582   10.246     15.50
    ##       17    14.93    0.9978 4.496   12.275     17.58
    ##       18    15.27    0.9971 4.525   12.629     17.92
    ##       19    16.49    0.9978 4.572   13.853     19.13
    ##       20    16.46    0.9988 4.555   13.816     19.11
    ##       21    15.15    0.9995 4.596   12.509     17.79
    ##       22    16.09    1.0000 4.586   13.447     18.73
    ##       23    13.17    0.9986 4.577   10.529     15.81
    ##       24    15.58    0.9992 4.585   12.935     18.22
    ##       25    15.74    0.9976 4.526   13.092     18.39
    ## 
    ## 300 pairwise comparisons; 163 with p < 0.05.
    ##  contrast  estimate std.error    df statistic   p.value conf.low conf.high
    ##     1 - 2 -2.706519    0.6342 91.89  -4.26744   < 1e-04 -3.96616  -1.44687
    ##     1 - 3 -1.584027    0.6313 90.59  -2.50921   0.01388 -2.83807  -0.32998
    ##     2 - 3  1.122492    0.6488 93.07   1.73024    0.0869 -0.16578   2.41077
    ##     1 - 4 -1.593366    0.6384 90.47  -2.49572   0.01438 -2.86165  -0.32509
    ##     2 - 4  1.113153    0.6167 89.03   1.80508   0.07444 -0.11217   2.33847
    ##     3 - 4 -0.009339    0.6286 93.62  -0.01486    0.9882 -1.25742   1.23874
    ##     1 - 5 -2.260302    0.6395 92.37  -3.53457 0.0006403 -3.53030  -0.99030
    ##     2 - 5  0.446217    0.6460 94.01   0.69070    0.4915 -0.83650   1.72893
    ##     3 - 5 -0.676275    0.6206 90.45  -1.08963    0.2788 -1.90922   0.55667
    ##     4 - 5 -0.666936    0.6185 88.87  -1.07835    0.2838 -1.89587   0.56199
    ##     1 - 6 -2.763556    0.6115 87.18  -4.51951   < 1e-04 -3.97889  -1.54823
    ##     2 - 6 -0.057037    0.6326 90.42  -0.09016    0.9284 -1.31379   1.19971
    ##     3 - 6 -1.179529    0.6249 89.45  -1.88766   0.06231 -2.42103   0.06198
    ##     4 - 6 -1.170190    0.6285 89.65  -1.86194   0.06589 -2.41884   0.07846
    ##     5 - 6 -0.503254    0.6288 91.23  -0.80040    0.4256 -1.75215   0.74564
    ##     1 - 7 -1.272381    0.6288 89.51  -2.02365   0.04599 -2.52161  -0.02315
    ##     2 - 7  1.434138    0.6226 85.08   2.30356   0.02369  0.19631   2.67197
    ##     3 - 7  0.311646    0.6029 78.35   0.51695    0.6066 -0.88846   1.51176
    ##     4 - 7  0.320986    0.5998 79.77   0.53511    0.5941 -0.87281   1.51478
    ##     5 - 7  0.987921    0.6121 83.50   1.61400    0.1103 -0.22941   2.20525
    ##     6 - 7  1.491175    0.5938 79.21   2.51140   0.01406  0.30937   2.67298
    ##     1 - 8 -2.074348    0.6278 81.04  -3.30441  0.001419 -3.32337  -0.82533
    ##     2 - 8  0.632170    0.6388 85.91   0.98960    0.3252 -0.63777   1.90211
    ##     3 - 8 -0.490322    0.6277 87.58  -0.78111    0.4368 -1.73787   0.75723
    ##     4 - 8 -0.480982    0.6455 93.22  -0.74509    0.4581 -1.76286   0.80089
    ##     5 - 8  0.185954    0.6517 95.46   0.28534     0.776 -1.10772   1.47963
    ##     6 - 8  0.689208    0.6158 79.91   1.11928    0.2664 -0.53621   1.91463
    ##     7 - 8 -0.801968    0.6336 86.60  -1.26574     0.209 -2.06139   0.45746
    ##     1 - 9 -0.167495    0.6095 78.17  -0.27481    0.7842 -1.38088   1.04589
    ##     2 - 9  2.539024    0.6338 91.75   4.00576 0.0001255  1.28011   3.79794
    ##     3 - 9  1.416532    0.6309 89.84   2.24531    0.0272  0.16314   2.66992
    ##     4 - 9  1.425872    0.6195 84.94   2.30150   0.02381  0.19405   2.65769
    ##     5 - 9  2.092807    0.6260 88.17   3.34294  0.001218  0.84872   3.33689
    ##     6 - 9  2.596061    0.6125 84.51   4.23822   < 1e-04  1.37807   3.81405
    ##     7 - 9  1.104886    0.6000 80.49   1.84134   0.06926 -0.08913   2.29890
    ##     8 - 9  1.906854    0.6179 86.86   3.08605  0.002721  0.67869   3.13502
    ##    1 - 10  0.499471    0.6086 75.18   0.82066    0.4144 -0.71291   1.71185
    ##    2 - 10  3.205989    0.6238 82.54   5.13946   < 1e-04  1.96517   4.44680
    ##    3 - 10  2.083497    0.6249 86.10   3.33388  0.001264  0.84116   3.32583
    ##    4 - 10  2.092837    0.6181 83.78   3.38597  0.001082  0.86365   3.32202
    ##    5 - 10  2.759773    0.6272 86.71   4.40010   < 1e-04  1.51307   4.00647
    ##    6 - 10  3.263027    0.6121 77.99   5.33045   < 1e-04  2.04433   4.48172
    ##    7 - 10  1.771851    0.6139 78.31   2.88641  0.005034  0.54983   2.99387
    ##    8 - 10  2.573819    0.5981 77.07   4.30323   < 1e-04  1.38284   3.76480
    ##    9 - 10  0.666965    0.6229 88.04   1.07073    0.2872 -0.57092   1.90485
    ##    1 - 11 -0.833327    0.6404 91.46  -1.30116    0.1965 -2.10541   0.43876
    ##    2 - 11  1.873192    0.6273 88.02   2.98605  0.003659  0.62654   3.11984
    ##    3 - 11  0.750700    0.6219 88.03   1.20720    0.2306 -0.48509   1.98649
    ##    4 - 11  0.760040    0.6336 89.77   1.19952    0.2335 -0.49880   2.01888
    ##    5 - 11  1.426975    0.6465 94.98   2.20721   0.02971  0.14349   2.71046
    ## ... 250 more rows: the pairs element (tidy(x, "pairs")) has them all.
    ## 
    ## SED: min 0.5791, mean 0.6169, max 0.6517
    ## LSD (5%): min 1.153, mean 1.227, max 1.294 (they differ: use each pair's p-value or LSD)
    ## p-values: t tests, not adjusted.
    ## Comparison intervals: mean +/- 0.614 SE (43.2% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: 2 of 300 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
    ## 
    ## Advice:
    ## i Few degrees of freedom (4.5): intervals are wide and p-values depend on
    ##   the df method; report it (df_method) and interpret with care.

``` r

head(pB$means[, c("variety", "estimate", "std.error", "df")])
```

    ##   variety estimate std.error       df
    ## 1       1 12.45582 0.9959761 4.601645
    ## 2       2 15.16234 0.9955372 4.629201
    ## 3       3 14.03984 1.0004145 4.607442
    ## 4       4 14.04918 0.9974440 4.633306
    ## 5       5 14.71612 1.0010578 4.661920
    ## 6       6 15.21937 0.9976044 4.570890

``` r

summary(pB$pairs$std.error)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.5791  0.6071  0.6180  0.6169  0.6250  0.6517

A single mean has a large SE on few df (about 1.0 on 4.6 df here): with
correlation this strong, the overall level of the field is poorly known.
Comparisons between varieties do not depend on that level, and their
SEDs (mean 0.62) are much smaller than those of the block analysis
(1.08, section 3).

Replicates can be added as random effects. In
[`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) a correlation acts only
within the groups of the innermost random effect, so for an AR1 x AR1
over the whole field the replicate effects go in one group:

``` r

d$all <- factor(1)
fD <- lme(yield ~ variety, random = list(all = pdIdent(~ rep - 1)), data = d,
          correlation = corAR1xAR1(form = ~ fieldrow + fieldcolumn | all, nugget = TRUE))
VarCorr(fD)[1:2, ]
```

    ##      Variance       StdDev        
    ## rep1 "2.398791e-08" "0.0001548803"
    ## rep2 "2.398791e-08" "0.0001548803"

The replicate variance is estimated as 0 (Genstat, which allows negative
components, gives -0.078), so this model is the same as `fB`.

Several trials are analysed together with `form = ~ row + col | trial`
(the same phi in every trial), or with `by_group = TRUE` a phi pair for
each trial and, through
[`varIdent()`](https://rdrr.io/pkg/nlme/man/varIdent.html), a residual
variance for each:

``` r

gls(yield ~ trial / variety, data = trials, weights = varIdent(form = ~ 1 | trial),
    correlation = corAR1xAR1(form = ~ row + col | trial, by_group = TRUE))
```

This gives each trial the estimates and SEDs of its own fit (checked in
the tests), with the means of all trials in one table.

## 3. Blocking first, then a spatial surface: choosing the model by AIC

Williams (2026) recommends fitting the blocking of the design first and
adding a spatial term only as an enhancement (Piepho et al. 2015):
without the blocks, the field trend appears as a spatial correlation
close to 1. He compares by AIC a model with the blocks only, AR1 x AR1,
the P-spline ANOVA of SpATS (`bs = "pspline2d"`; second differences,
Rodríguez-Álvarez et al. 2018), the linear variance plus interaction
splines of LVIS (`bs = "lvis"`; first differences, Piepho et al. 2022)
and a thin-plate spline, each with and without the blocks.

Each Slate Hall replicate is a 5 x 5 square, so the blocks are the
replicates (fixed) and the rows and columns within them (random). REML
likelihoods are comparable only between models with the same fixed
effects, so every model has the same fixed part: the varieties, the
replicates (with blocking), and the plane `fieldrow * fieldcolumn` (the
null space of the splines, written in the formula for the others).

``` r

d$reprow <- interaction(d$rep, d$rowf, drop = TRUE)      # rows within replicates
d$repcol <- interaction(d$rep, d$colf, drop = TRUE)      # columns within replicates
plane <- "fieldrow * fieldcolumn"
fx <- function(blocks) paste("yield ~ variety +", if (blocks) "rep +", plane)
re <- "+ (1 | reprow) + (1 | repcol)"
fits <- list()
for (b in c(TRUE, FALSE)) {
  k <- if (b) "with blocking" else "no blocking"
  fits[[k]]$`no spatial term` <- gls(as.formula(fx(b)), data = d)
  if (b) fits[[k]]$`+ rows, columns in replicates` <- lme4::lmer(as.formula(paste(fx(b), re)), data = d)
  # (with the blocks: lme, the within-replicate rows and columns as random effects of one field-wide group)
  fits[[k]]$`AR1 x AR1 + nugget` <- if (b) {
    lme(as.formula(fx(b)), data = d,
        random = list(all = pdBlocked(list(pdIdent(~ reprow - 1), pdIdent(~ repcol - 1)))),
        correlation = corAR1xAR1(form = ~ fieldrow + fieldcolumn | all, nugget = TRUE))
  } else gls(as.formula(fx(b)), data = d, correlation = corAR1xAR1(form = ~ fieldrow + fieldcolumn, nugget = TRUE))
  sm <- function(s) semireg(as.formula(paste(fx(b), "+", s, if (b) re)), data = d)
  fits[[k]]$SpATS <- sm('s(fieldcolumn, fieldrow, bs = "pspline2d")')
  fits[[k]]$LVIS <- sm('s(fieldcolumn, fieldrow, bs = "lvis")')
  fits[[k]]$`thin plate` <- sm("s(fieldcolumn, fieldrow, k = 30)")
}
aic <- function(f) { ll <- logLik(if (inherits(f, "semireg")) f$semer else f); -2 * as.numeric(ll) + 2 * attr(ll, "df") }
sed <- function(f) mean(predictmeans(f, "variety")$pairs$std.error)
tab <- do.call(rbind, lapply(names(fits), function(k) data.frame(
  blocking = k, model = names(fits[[k]]), AIC = round(vapply(fits[[k]], aic, 0), 1),
  mean_SED = round(vapply(fits[[k]], sed, 0), 3), row.names = NULL)))
tab
```

    ##         blocking                         model   AIC mean_SED
    ## 1  with blocking               no spatial term 623.9    1.084
    ## 2  with blocking + rows, columns in replicates 557.4    0.628
    ## 3  with blocking            AR1 x AR1 + nugget 539.0    0.607
    ## 4  with blocking                         SpATS 544.4    0.627
    ## 5  with blocking                          LVIS 537.1    0.602
    ## 6  with blocking                    thin plate 536.0    0.619
    ## 7    no blocking               no spatial term 629.3    1.093
    ## 8    no blocking            AR1 x AR1 + nugget 543.5    0.617
    ## 9    no blocking                         SpATS 562.0    0.640
    ## 10   no blocking                          LVIS 541.9    0.611
    ## 11   no blocking                    thin plate 566.9    0.738

As in Williams’ trials, the rows and columns within replicates take out
most of the trend: the AIC falls by about 66 and the mean SED from 1.08
to 0.63. A spatial term on top of them improves the fit by a further
13-21 units, with SEDs a little smaller (0.60-0.62; SpATS 0.63). With
the blocks, the thin-plate spline, LVIS and AR1 x AR1 are within three
AIC units: they fit about equally well here, and SpATS is behind.
Without the blocks every spatial model fits worse: AR1 x AR1 and LVIS by
about 5 units, SpATS and the thin-plate spline by 18 and 31. There is no
single best spatial model for every trial; the comparison is made on
each one.

The model with the lowest AIC is the thin-plate spline with the blocks.
Its residual variogram stays inside the envelope:

``` r

best <- fits$`with blocking`$`thin plate`
vBest <- residvariogram(best, row = "fieldrow", col = "fieldcolumn", data = d, nsim = 39)
```

![](spatial_files/figure-html/unnamed-chunk-9-1.png)

[`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
gives its fitted trend over the field (the varieties averaged).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (or
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html))
draws it as filled contours with the plots marked, and
`autoplot(type = "3d")` as a 3-D surface (a plotly widget that can be
turned with the mouse):

``` r

sBest <- semipred(best, covariate = c("fieldcolumn", "fieldrow"))
plot(sBest)
```

![](spatial_files/figure-html/unnamed-chunk-10-1.png)

``` r

autoplot(sBest, type = "3d")
```

Genstat gives the same deviances and SEDs for these models (see Checks
below).

## 4. A smooth trend plus AR1 x AR1: a simulated trial

A field can have both a smooth trend and local correlation between
neighbouring plots. The model is then

``` math
y = X\beta + \textstyle\sum_k Z_k b_k + u + \varepsilon, \qquad
\mathrm{cov}(u_i, u_j) = \sigma^2_{sp}\, \phi_{row}^{|r_i - r_j|}\, \phi_{col}^{|c_i - c_j|},
```

with the varieties in $`X\beta`$, the spline in $`Z_k b_k`$, an AR1 x
AR1 plot effect $`u`$ and a nugget $`\varepsilon`$. On real data the
true variety effects are unknown, so to see how well each model does,
the yields below are simulated on the Slate Hall layout from this model:
a trend $`0.8\sin(col/3) + 0.6\cos(row/2)`$, strong correlations
$`\phi_{row} = 0.84`$ and $`\phi_{col} = 0.9`$, $`\sigma_{sp} = 0.7`$
and a nugget SD of 0.25.

``` r

ar1ar1 <- function(phi_row, phi_col)
  phi_row^abs(outer(d$fieldrow, d$fieldrow, "-")) * phi_col^abs(outer(d$fieldcolumn, d$fieldcolumn, "-"))
set.seed(2026)
eff <- setNames(rnorm(25, sd = 0.6), levels(d$variety))        # the true variety effects
d$ysim <- 12 + eff[as.character(d$variety)] + 0.8 * sin(d$fieldcolumn / 3) + 0.6 * cos(d$fieldrow / 2) +
  0.7 * drop(t(chol(ar1ar1(0.84, 0.9))) %*% rnorm(150)) + rnorm(150, sd = 0.25)
```

[`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
fits the spline together with an AR1 x AR1 plot effect through glmmTMB’s
`propto()` term: one effect per plot, with covariance
$`\sigma^2_{sp} C`$ for a given matrix $`C`$. Only the scale
$`\sigma^2_{sp}`$ is estimated; the two correlations are supplied, here
those of the [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html) fit of
section 2 on the simulated yields. $`C`$ is built from the plots’ own
row and column numbers, so a missing plot still leaves the right
distances between the others. Two separate `ar1()` terms would not do:
their covariances add, so two plots one row and one column apart would
get none, where AR1 x AR1 gives $`\phi_{row}\phi_{col}`$.

``` r

fB_sim <- gls(ysim ~ variety, data = d, correlation = corAR1xAR1(form = ~ fieldrow + fieldcolumn, nugget = TRUE))
phi <- coef(fB_sim$modelStruct$corStruct, unconstrained = FALSE)
round(phi, 3)
```

    ## phi_row phi_col  nugget 
    ##   0.913   0.942   0.028

``` r

d$plot <- factor(seq_len(nrow(d)))
d$field <- factor(1)
C <- ar1ar1(phi[["phi_row"]], phi[["phi_col"]])
dimnames(C) <- list(levels(d$plot), levels(d$plot))      # in the order of the plot effects
fS_sim <- semireg_tmb(ysim ~ variety + s(fieldcolumn, fieldrow, bs = "pspline2d", xt = list(nseg = c(6, 4))) +
                        propto(0 + plot | field, C), data = d)
```

(The spline basis is smaller than the default, `nseg = c(6, 4)`, because
[`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
needs fewer spline columns than plots. The residual variance of this fit
is the nugget; `dispformula = ~ 0` would leave it out.)

Four models are scored against the truth on the 300 differences between
varieties: the error of the estimated differences (root mean square),
the SED the model claims, and the share of 95% limits that contain the
true difference:

``` r

fP_sim <- semireg(ysim ~ variety + s(fieldcolumn, fieldrow, bs = "pspline2d", xt = list(nseg = c(6, 4))) +
                    (1 | rowf) + (1 | colf), data = d)
score <- function(fit) {
  pr <- predictmeans(fit, "variety")$pairs
  truth <- eff[as.character(pr$level1)] - eff[as.character(pr$level2)]
  c(error = sqrt(mean((pr$estimate - truth)^2)), mean_SED = mean(pr$std.error),
    coverage = mean(pr$conf.low <= truth & truth <= pr$conf.high), df = median(pr$df))
}
round(rbind(blocks = score(lm(ysim ~ rep + variety, data = d)), `AR1 x AR1 + nugget` = score(fB_sim),
            `pspline2d trend` = score(fP_sim), `pspline2d + AR1 x AR1` = score(fS_sim)), 3)
```

    ##                       error mean_SED coverage      df
    ## blocks                0.364    0.453    0.987 120.000
    ## AR1 x AR1 + nugget    0.188    0.157    0.907  86.801
    ## pspline2d trend       0.182    0.169    0.930  88.561
    ## pspline2d + AR1 x AR1 0.185    0.156    0.897  92.569

In this trial every spatial model halves the error of the block analysis
(about 0.19 against 0.36). The AR1 x AR1 fit estimates the correlations
a little too high (0.91 and 0.94 against the true 0.84 and 0.9), as it
takes part of the trend into them, and here the spatial models claim
SEDs somewhat smaller than their actual error. One trial is one draw,
though. Over 100 simulated trials
([sim-spatial-models.R](https://github.com/dongwenluo/predictmeans/blob/main/dev/sim-spatial-models.R))
the claimed SEDs match the errors:

| model | error of the differences | SED claimed (root mean square) | coverage of 95% limits |
|----|----|----|----|
| blocks | 0.364 | 0.378 | 0.959 |
| AR1 x AR1 + nugget | 0.186 | 0.184 | 0.946 |
| pspline2d trend | 0.198 | 0.196 | 0.946 |
| pspline2d + AR1 x AR1 (phi from [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html)) | 0.188 | 0.182 | 0.941 |

Each spatial model is about twice as precise as the block analysis
(errors 0.19-0.20 against 0.36), and each model’s SEDs match its error;
the coverages are within about one Monte Carlo SE (0.004) of 0.95, the
block analysis being slightly conservative. With correlation this
strong, AR1 x AR1 alone does as well as the model with both parts, which
gains nothing. The combined model’s coverage is the lowest (0.941), as
expected of SEDs that take the supplied correlations as known, though
the difference is within about two Monte Carlo SEs. In 4 of its 100 fits
glmmTMB’s Hessian was not positive definite; predictmeans then gives z
tests and says so in `settings$df_method`.

Two points to keep in mind:

- The SEs and Satterthwaite df of the `propto()` fit are conditional on
  the supplied correlations; they do not allow for the correlations
  being estimated. Estimating them in the same fit needs an outer search
  over $`(\phi_{row}, \phi_{col})`$, a refit at each step.
- The spline and the AR1 x AR1 effect compete for the same variation. On
  the real Slate Hall yields, with the correlations of `fB`, three of
  the spline’s five variances are estimated at about zero, glmmTMB warns
  that the Hessian is not positive definite (so the SEs cannot be
  trusted), and the mean SED barely moves (0.605 against 0.617). There,
  fit one or the other (sections 2 and 3) and compare their SEDs and
  residual variograms.

## Checked against Genstat

[`corAR1xAR1()`](https://dongwenluo.github.io/predictmeans/reference/corAR1xAR1.md)
was checked against a Genstat run of these models
([ar1ar1-slatehall.gen](https://github.com/dongwenluo/predictmeans/blob/main/dev/genstat/ar1ar1-slatehall.gen)):

|  | predictmeans / nlme | Genstat |
|----|----|----|
| AR1 x AR1: phi row, column | 0.4586, 0.6838 | 0.4586, 0.6838 |
| with nugget: phi; units variance | 0.6827, 0.8438; 0.486 | 0.6827, 0.8438; 0.486 |
| REML deviance difference | 7.00 | 7.00 |
| 25 means and 300 SEDs of each model | within 1e-6 |  |
| variety F test d.d.f. (`df_method = "KR-average"`) | 79.99, 75.67 | 80.0, 75.7 |

The SEDs agree with `vcov_adjust = FALSE` (Genstat’s are not adjusted);
the default Kenward-Roger adjusted SEs are slightly larger. The test is
[test-cor-ar1xar1.R](https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-cor-ar1xar1.R).

The models of section 3 were run in Genstat 24
([spatial-slatehall.gen](https://github.com/dongwenluo/predictmeans/blob/main/dev/genstat/spatial-slatehall.gen):
`VCOMPONENTS`, `TENSORSPLINE` for SpATS, `V2DSPLINE` for LVIS and the
thin-plate spline, `VAROWCOLUMNDESIGN` for Genstat’s own choice), with
the same fixed parts. REML deviance (-2 log L) and mean SED of the 300
variety differences (unadjusted, as Genstat’s):

| model | blocking | predictmeans: deviance, SED | Genstat: deviance, SED |
|----|----|----|----|
| no spatial term | with / no | 555.86, 1.0843 / 571.31, 1.0933 | 555.86, 1.0843 / 571.31, 1.0933 |
| rows, columns in replicates | with | 485.39, 0.6249 | 485.39, 0.6249 |
| AR1 x AR1 + nugget | with / no | 460.98, 0.5914 / 479.52, 0.6043 | 460.76, 0.5918 / 479.52, 0.6043 |
| SpATS (`xt = list(center = FALSE)`) | with / no | 460.97, 0.5951 / 491.09, 0.6271 | 460.96, 0.5951 / 491.09, 0.6272 |
| LVIS | with / no | 459.13, 0.5898 / 477.89, 0.6022 | 459.13, 0.5898 / 477.89, 0.6022 |
| thin-plate spline | with / no | 461.96, 0.6036 / 506.90, 0.7351 | 461.08, 0.5981 / 501.64, 0.6885 |

They agree except where the models differ: Genstat lets the variance of
columns within replicates go negative (-0.06) in the AR1 x AR1 fit with
the blocks, where [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) keeps
it at 0; and its thin-plate spline is the full `THINPLATE` basis, where
`s(col, row, k = 30)` is mgcv’s rank-30 one. Genstat’s SpATS uses the
raw coordinates for its linear-by-smooth terms, as
`xt = list(center = FALSE)`; the article’s default centres them.
Genstat’s automatic selection (`VAROWCOLUMNDESIGN`, which tries rows,
columns and AR1 structures, not spline surfaces) also chose AR1 x AR1
with a nugget, and dropped the replicates. The test is
[test-genstat-spatial.R](https://github.com/dongwenluo/predictmeans/blob/main/tests/testthat/test-genstat-spatial.R).

## References

- Gilmour, A. R., Cullis, B. R. and Verbyla, A. P. (1997). Accounting
  for natural and extraneous variation in the analysis of field
  experiments. *Journal of Agricultural, Biological, and Environmental
  Statistics*, 2, 269-293.
- Piepho, H. P., Boer, M. P. and Williams, E. R. (2022). Two-dimensional
  P-spline smoothing for spatial analysis of plant breeding trials.
  *Biometrical Journal*, 64, 835-857.
- Piepho, H. P., Möhring, J., Pflugfelder, M., Hermann, W. and
  Williams, E. R. (2015). Problems in parameter estimation for power and
  AR(1) models of spatial correlation in designed field experiments.
  *Communications in Biometry and Crop Science*, 10, 3-16.
- Rodríguez-Álvarez, M. X., Boer, M. P., van Eeuwijk, F. A. and
  Eilers, P. H. C. (2018). Correcting for spatial heterogeneity in plant
  breeding experiments with P-splines. *Spatial Statistics*, 23, 52-71.
- Williams, E. R. (2026). Modern methods for the spatial analysis of
  field trials. VSNi blog, 4 November 2026.
  <https://vsni.co.uk/modern-methods-for-the-spatial-analysis-of-field-trials/>
