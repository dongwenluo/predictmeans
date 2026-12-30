# Smooth curves in mixed models

When a response changes with a covariate along a curve whose shape is
not known,
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
fits it as a penalized spline inside a linear or generalized linear
mixed model (Ruppert, Wand and Carroll 2003). The spline’s wiggly part
is a random effect, so the amount of smoothing is estimated by REML
along with the other variance components, and the usual mixed-model
tools apply. Smooths are written in the model formula, as for
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), next to fixed
and lme4 random terms.
[`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
predicts the curves with confidence bands;
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
gives means and comparisons of factor levels with the smooth included.

## Data and model

The `Dialyzer` data (package nlme) give the ultrafiltration rate of 20
dialyzers at seven transmembrane pressures, at two blood flow rates
(`QB`, 200 or 300 dl/min).

``` r

library(predictmeans)
library(ggplot2)      # autoplot()
data(Dialyzer, package = "nlme")
Dialyzer <- as.data.frame(Dialyzer)
```

The rate rises with pressure and levels off. The model has a curve for
each blood flow rate, `s(pressure, by = QB)`, and a random intercept and
slope for each dialyzer:

``` r

fm <- semireg(rate ~ s(pressure, by = QB, bs = "os", k = 4) + (pressure | Subject),
              data = Dialyzer)
```

`bs = "os"` is the O’Sullivan penalized spline (Wand and Ormerod 2008)
with `k` interior knots; any mgcv basis can be used instead (the default
is a thin plate spline). Each curve is split into a straight line, whose
terms (`QB + QB:pressure`) are added to the fixed effects automatically,
and a smooth departure from it, a block of random effects with its own
variance.

| Written | Meaning |
|----|----|
| `s(x)` | one curve |
| `s(x, by = f)` | a curve per level of `f`, a variance each (`id = 1`: one shared) |
| `s(x, by = z)`, `z` numeric | varying coefficient |
| `s(x, f)` | common curve + a deviation curve per level of `f` |
| `s(x, f1*f2)` | common curve + deviations for `f1`, `f2`, `f1:f2`, a variance each |
| `s(x1, x2)`, `s(x1, x2, bs = "ztps")` | surface |
| `t2(x1, x2)` | tensor-product surface (covariates on different scales), a variance per penalty; [`te()`](https://rdrr.io/pkg/mgcv/man/te.html) is fitted as [`t2()`](https://rdrr.io/pkg/mgcv/man/t2.html) |
| `s(x, bs = "user", xt = list(basis = f))` | a basis of your own, `f(x)` (checked before the fit) |
| `(s(x, k = 10) | g)` | random curve per subject: `(x | g)` + a spline deviation |

[`?semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
has the full table. `anova(fm)` gives the tests of the fixed effects
(Type III, Kenward-Roger df) and, for each smooth term, the likelihood
ratio test of its variance being zero: a significant smooth term means
the curve is not a straight line. A smooth made of several blocks (here
the curves of the two levels of `QB`; a
[`t2()`](https://rdrr.io/pkg/mgcv/man/t2.html) term) also gets a row
“jointly”: is there any curve at all? Its p-value is conservative; near
your level use `anova(fm, joint_method = "bootstrap")`.

``` r

anova(fm)
```

| Term          |      F |  Df | Df.res | Pr(\>F) |
|:--------------|-------:|----:|-------:|--------:|
| QB            |   7.50 |   1 |   19.1 |   0.013 |
| <QB:pressure> | 850.44 |   2 |   19.1 | \<0.001 |

Analysis of Deviance Table (Type III Wald F tests with Kenward-Roger
df). Response: rate.

| Smooth                            | Variance |    LRT |       p |
|:----------------------------------|---------:|-------:|--------:|
| s_pressure_QB200                  |    28.92 | 241.52 | \<0.001 |
| s_pressure_QB300                  |    24.53 | 225.29 | \<0.001 |
| s(pressure):QB (2 blocks jointly) |          | 299.20 | \<0.001 |

Likelihood ratio tests of variance = 0 (the curve is its straight-line
part).  
Reference distribution: 0.5 chi2(0) + 0.5 chi2(1) (s_pressure_QB200,
s_pressure_QB300); binomial mixture of chi2(0..2) (s(pressure):QB (2
blocks jointly)).  
Caution: A numeric covariate is in an interaction: Type III tests of the
other terms are at covariate = 0; centre the covariate if 0 is not a
meaningful value.

## Curves with confidence bands

``` r

cur <- semipred(fm, "QB", "pressure")
cur
#> Curves of 'QB' along pressure
#> 95% limits; Satterthwaite (fixed + smooth coefficients) df
#>   QB pressure estimate std.error    df conf.low conf.high
#>  200    0.235    2.720    1.0383 40.53   0.6225     4.818
#>  200    0.240    3.030    1.0224 38.63   0.9612     5.099
#>  200    0.245    3.340    1.0080 36.95   1.2971     5.382
#>  200    0.250    3.650    0.9950 35.47   1.6305     5.669
#>  200    0.255    3.960    0.9833 34.17   1.9617     5.957
#>  200    0.260    4.270    0.9727 33.02   2.2906     6.248
#>  200    0.280    5.508    0.9396 29.67   3.5886     7.428
#>  200    0.285    5.818    0.9332 29.07   3.9093     7.726
#>  200    0.290    6.127    0.9275 28.55   4.2287     8.025
#>  200    0.292    6.253    0.9252 28.35   4.3586     8.147
#> ... 220 more rows: as.data.frame(x) gives the table.
#> autoplot(x) draws the plot (layouts: ?autoplot.pm_curves).
autoplot(cur)
```

![plot of chunk unnamed-chunk-5](smooth-unnamed-chunk-5-1.png)

plot of chunk unnamed-chunk-5

The result prints a summary and holds its tables in the layout of
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md):
`as.data.frame(cur)` (or `cur$means`) has `estimate`, `std.error`, `df`,
`conf.low` and `conf.high` with the pressure under its own name. Nothing
is drawn unless asked
([`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
as here, or `plot = TRUE`). The 1.x table is still in `cur$pred_df`.

The band is pointwise: at each pressure it covers the true curve with
95% probability (`conf_level = 0.95`). Before version 2.0 these limits
were 90% limits; `conf_level = 0.9` gives them. They are t limits with
the Satterthwaite df of each point (column `df`), from the variance
components of the design (here the dialyzers) and the residual.

A **simultaneous** band covers the whole curve at once with 95%
probability, so it is wider. Use it to judge the shape of the curve over
its whole range:

``` r

sim <- semipred(fm, "QB", "pressure", band = "simultaneous")
p <- sim$means
head(data.frame(pressure = p$pressure, df = p$df, pointwise = qt(0.975, p$df),
                simultaneous = (p$adj.conf.high - p$estimate) / p$std.error))
#>   pressure       df pointwise simultaneous
#> 1    0.235 40.52936  2.020253     3.086423
#> 2    0.240 38.62777  2.023314     3.095751
#> 3    0.245 36.94856  2.026288     3.104834
#> 4    0.250 35.46880  2.029149     3.113596
#> 5    0.255 34.16676  2.031879     3.121974
#> 6    0.260 33.02220  2.034463     3.129921
autoplot(sim)
```

![plot of chunk unnamed-chunk-6](smooth-unnamed-chunk-6-1.png)

plot of chunk unnamed-chunk-6

The critical values come from 10,000 draws of the estimates’
distribution (a multivariate t), with a fixed seed, so the band is the
same each time. In the table the pointwise limits stay in
`conf.low`/`conf.high` and the simultaneous band is in
`adj.conf.low`/`adj.conf.high`, as the adjusted limits of
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).

## Where do the curves differ?

`contr` gives the difference between two curves, here 300 minus 200
dl/min, with its band. Where a simultaneous band excludes zero, the
curves differ, with the error rate controlled over the whole range of
pressures. Here the higher blood flow rate gives a higher
ultrafiltration rate from a pressure of about 1.2 upwards:

``` r

dif <- semipred(fm, "QB", "pressure", contr = c(2, 1), band = "simultaneous")
dif$significant
#>       from   to direction
#> 1 1.204694 3.03         >
autoplot(dif)
```

![plot of chunk unnamed-chunk-7](smooth-unnamed-chunk-7-1.png)

plot of chunk unnamed-chunk-7

`as.data.frame(dif)` has the difference at each pressure in the columns
of `predictmeans()$pairs`, with `p.adj`: the share of the simulated
maxima at least as large, below 0.05 exactly where the simultaneous band
leaves out zero.

**Three or more curves.** `contr = "pairwise"` takes all pairs, and
weights that sum to 0 any contrast
(`contr = list("c vs a, b" = c(a = -0.5, b = -0.5, c = 1))`). The
simultaneous band and `p.adj` then hold over all points of all
contrasts, so nothing more is needed for the number of pairs. Below,
four blocks and three treatments, of which `c` alone has another curve:

``` r

set.seed(4)
d3 <- expand.grid(x = 0:10, g = factor(c("a", "b", "c")), block = factor(1:4))
d3$y <- sin(d3$x/2)*(1 + (d3$g == "c")) + rnorm(4, 0, 0.4)[d3$block] +
  rnorm(nrow(d3), 0, 0.4)
f3 <- semireg(y ~ s(x, by = g, bs = "os", k = 6) + (1 | block), data = d3)
p3 <- semipred(f3, "g", "x", contr = "pairwise", band = "simultaneous")
p3
#> 3 contrast(s) of the curves of 'g' along x
#> 95% limits; adj.conf.*: 95% simultaneous band; Satterthwaite (fixed + smooth coefficients) df
#> Curves equal along x? max |t| over the points of each contrast (simulated); p.adj: over all the contrasts; ranges: simultaneous band
#>  contrast max |t| p.value p.adj  x where not 0                                
#>  a - b    2.495   0.1537  0.3582 -                                            
#>  a - c    5.664   0.0001  0.0001 1.0000 to 5.102 (< 0); 7.5510 to 10.000 (> 0)
#>  b - c    7.472   0.0001  0.0001 0.8163 to 5.306 (< 0); 6.9388 to 10.000 (> 0)
#> 
#>  contrast      x estimate std.error  df conf.low conf.high adj.conf.low
#>     a - b 0.0000   0.1709    0.2371 123  -0.2983    0.6401      -0.6114
#>     a - b 0.2041   0.1328    0.2064 123  -0.2758    0.5414      -0.5484
#>     a - b 0.4082   0.0920    0.1881 123  -0.2803    0.4643      -0.5287
#>  adj.conf.high statistic p.value p.adj
#>         0.9532    0.7209  0.4723     1
#>         0.8140    0.6433  0.5212     1
#>         0.7127    0.4892  0.6256     1
#> ... 174 more rows: as.data.frame(x) gives the table.
#> autoplot(x) draws the plot (layouts: ?autoplot.pm_curves).
#> 
#> Advice:
#> i Few levels for block (4): its variance is poorly estimated (often as
#>   zero); consider it as a fixed effect if its levels are of interest.
autoplot(p3)
```

![plot of chunk several-curves](smooth-several-curves-1.png)

plot of chunk several-curves

`p.value` tests one pair alone, `p.adj` allows for the three pairs. The
smallest `p.adj` tests that all the curves are equal.

## Which smooths: `sm_term`

By default the curves use every smooth of the fit. `sm_term` picks some:
a term as written in the formula, a smooth as labelled, a covariate (all
its smooths) or a block name (`names(fm$u_lst)`). `settings$sm_term`
records the blocks used:

``` r

semipred(fm, "QB", "pressure", sm_term = "s(pressure, by = QB)")$settings$sm_term
#> [1] "s_pressure_QB200" "s_pressure_QB300"
semipred(fm, "QB", "pressure", sm_term = "s(pressure):QB300")$settings$sm_term
#> [1] "s_pressure_QB300"
```

A smooth of another covariate adds a constant to the curves; the
result’s advice says so (see the additive model below).

## Slopes and curvature: `deriv`

`deriv = 1` gives the slope of each curve along the covariate,
`deriv = 2` its curvature, with the same bands and df. Where the band
lies above zero the rate still rises with pressure; the ranges are
printed with the result and kept in `significant` (here with a
simultaneous band, which holds over the whole range at once). The table
`slp$slopes` adds the t test of slope = 0:

``` r

slp <- semipred(fm, "QB", "pressure", deriv = 1, band = "simultaneous")
slp$significant
#>   level  from       to direction
#> 1   200 0.235 1.661020       > 0
#> 2   300 0.235 2.060306       > 0
autoplot(slp)
```

![plot of chunk unnamed-chunk-9](smooth-unnamed-chunk-9-1.png)

plot of chunk unnamed-chunk-9

`contr` with `deriv` compares the slopes of two curves. The derivatives
are those of the whole fitted curve (fixed and smooth parts), for any
basis, and for the O’Sullivan basis equal the exact derivatives of the
basis (`ZOSull(drv = )`). For generalized models they are on the link
scale. In a simulation their bands covered the true slope and curvature
0.97-1.00 at the 95% level.

## Means of factor levels

[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
accepts a
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
fit. The means of the blood flow rates include the smooth (as
[`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
gives at the same pressure), at the mean pressure or at values given by
name:

``` r

predictmeans(fm, "QB")
```

| QB  |  Mean |   SE | Lower 95% | Upper 95% |
|:----|------:|-----:|----------:|----------:|
| 200 | 44.66 | 0.97 |     42.66 |     46.65 |
| 300 | 51.21 | 0.97 |     49.22 |     53.20 |

Each mean: covariates at their mean.  
Means at pressure = 1.538.  
Degrees of freedom of the means (Satterthwaite (fixed + smooth
coefficients)): 29.3 to 29.5 (mean 29.4); of the pairs: 29.4.  
SED: 1.38; LSD (5%): 2.81.

``` r

predictmeans(fm, "QB", covariate = c(pressure = 1))$means
#>    QB estimate std.error       df conf.low conf.high estimable
#> 1 200 36.30263 0.9244872 36.54526 34.42865  38.17660      TRUE
#> 2 300 38.81293 0.9262742 36.79462 36.93576  40.69009      TRUE
```

Contrasts of these means and the joint test that they are equal take the
fit, or the result for means at another value of the covariate:

``` r

pm1 <- predictmeans(fm, "QB", covariate = c(pressure = 1))
contrastmeans(pm1, "pairwise")
```

| Contrast  | Estimate |   SE |   df | Lower 95% | Upper 95% |     p |
|:----------|---------:|-----:|-----:|----------:|----------:|------:|
| 200 - 300 |    -2.51 | 1.31 | 36.7 |     -5.16 |      0.14 | 0.063 |

Degrees of freedom: Satterthwaite (fixed + smooth coefficients).  
Contrasts at pressure = 1.

``` r

pm_joint(fm, "QB")
```

| Term | Num df | Den df |     F |       p |
|:-----|-------:|-------:|------:|--------:|
| QB   |      1 |   29.4 | 22.70 | \<0.001 |

Test of equal means of QB.  
Denominator df: Satterthwaite (fixed + smooth coefficients).

`anova(fm)` answers another question: it tests the terms of the model,
not the means at a pressure.

For gaussian fits the tests are t tests with Satterthwaite df (next
section), and
[`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
uses the same df for its bands (column `df`); generalized fits get the
df of the design’s strata, as GLMMs do (normal-based when the model has
no random term besides the smooths).

## What predictmeans adds

A smoothing program
([`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), gamm4) fits
these models too. predictmeans adds the mixed-model inference around
them.

**Means at a covariate value in a designed experiment.** Three
treatments on the whole plots of six blocks, measured at eleven times; a
curve over time for each treatment. The treatment means at time 5
include the curves’ random coefficients, and their comparisons rest on
the whole-plot variation, so they have far fewer degrees of freedom than
the 180 residual df. predictmeans gives them Satterthwaite df for the
combination of fixed and smooth coefficients (as SAS does for estimates
that involve random effects), from the variance components of the design
with the smoothing parameters held at their estimates; in simulations
normal-based tests rejected a true null hypothesis too often, and normal
bands of the curves covered 0.91 instead of 0.95.

``` r

set.seed(11)
sp <- expand.grid(t = 0:10, A = factor(c("a1", "a2", "a3")), Block = factor(1:6))
sp$y <- 2 + sin(sp$t/2) + c(0, 0.5, 1)[sp$A]*sp$t/10 + rnorm(6, 0, 0.5)[sp$Block] +
  rnorm(18, 0, 0.4)[interaction(sp$Block, sp$A)] + rnorm(nrow(sp), 0, 0.3)
fsp <- semireg(y ~ s(t, by = A, bs = "os", k = 6) + (1 | Block) + (1 | Block:A),
               data = sp)
pm <- predictmeans(fsp, "A", covariate = c(t = 5), adj = "none")
summary(pm)
#> Predicted means for 'A' (semireg model; df: Satterthwaite (fixed + smooth coefficients))
#> Confidence limits: 95%
#> 
#>   A estimate std.error    df conf.low conf.high group
#>  a1    2.354    0.2423 8.659    1.802     2.905     a
#>  a2    2.416    0.2432 8.781    1.863     2.968     a
#>  a3    2.695    0.2426 8.704    2.144     3.247     a
#> 
#> 3 pairwise comparisons; 0 with p < 0.05.
#>  contrast estimate std.error    df conf.low conf.high statistic p.value
#>   a1 - a2 -0.06181    0.1992 17.62  -0.4809   0.35729   -0.3103  0.7599
#>   a1 - a3 -0.34150    0.1985 17.39  -0.7596   0.07661   -1.7203  0.1031
#>   a2 - a3 -0.27969    0.1996 17.75  -0.6994   0.13999   -1.4016  0.1783
#> 
#> SED: min 0.1985, mean 0.1991, max 0.1996
#> LSD (5%): min 0.4181, mean 0.419, max 0.4197 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Covariates fixed at: t = 5
pm$means
#>    A estimate std.error       df conf.low conf.high group estimable
#> 1 a1 2.353834 0.2423023 8.659083 1.802401  2.905267     a      TRUE
#> 2 a2 2.415646 0.2431558 8.781221 1.863493  2.967798     a      TRUE
#> 3 a3 2.695334 0.2426143 8.703587 2.143640  3.247028     a      TRUE
pm$pairs[c("level1", "level2", "estimate", "std.error", "df", "p.value")]
#>   level1 level2    estimate std.error       df   p.value
#> 1     a1     a2 -0.06181205 0.1991743 17.61641 0.7599429
#> 2     a1     a3 -0.34150024 0.1985129 17.38920 0.1031244
#> 3     a2     a3 -0.27968819 0.1995537 17.74765 0.1782902
```

The smooth terms are written in the formula: `s(t, by = A)` adds the
fixed terms `A + A:t` (the straight lines) itself.

**The same model in
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html).** With the
random effects as `s(., bs = "re")` terms,
[`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) reaches the same REML
fit, and predictmeans gives the same differences, standard errors and
(nearly) the same Satterthwaite df, those of the whole-plot comparison.
mgcv’s own summaries and emmeans use the residual df
(`df_method = "residual"` here):

``` r

library(mgcv)
sp$BA <- interaction(sp$Block, sp$A)
fgam <- gam(y ~ A + s(t, by = A, bs = "os", k = 6) + s(Block, bs = "re") + s(BA, bs = "re"),
            data = sp, method = "REML")
pg <- predictmeans(fgam, "A", covariate = c(t = 5), adj = "none")
data.frame(pair = paste(pm$pairs$level1, pm$pairs$level2), estimate = pm$pairs$estimate,
           se_semireg = pm$pairs$std.error, se_gam = pg$pairs$std.error,
           df_semireg = pm$pairs$df, df_gam = pg$pairs$df, df_residual = fgam$df.residual) |> format(digits = 3)
#>    pair estimate se_semireg se_gam df_semireg df_gam df_residual
#> 1 a1 a2  -0.0618      0.199  0.199       17.6   17.6         166
#> 2 a1 a3  -0.3415      0.199  0.199       17.4   17.4         166
#> 3 a2 a3  -0.2797      0.200  0.200       17.7   17.7         166
```

The df matter. In 1000 simulated split plots like this one
(`dev/sim-semireg-vs-others/` in the source repository), the 95% limits
covered as follows; every fitter gave the same standard errors:

| fitter | the three differences at t = 5 | mean of a1 at t = 5 | df |
|----|----|----|----|
| [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md), [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md) | 0.94-0.96 | 0.94 | 16 and 12 |
| [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), `gamm4()` on the residual df | 0.93-0.94 | 0.92 | 165-180 |

(The `gam` part of [`gamm()`](https://rdrr.io/pkg/mgcv/man/gamm.html)
and `gamm4()` does not hold the random effects, so predictmeans still
has only the residual df there.)

**Which differences between curves are needed?** In `s(x, f1*f2)` the
curves are a common curve plus deviation curves for `f1`, `f2` and
`f1:f2`, each with its own variance.
[`anova()`](https://rdrr.io/r/stats/anova.html) tests each variance (the
likelihood ratio against its boundary distribution, as
`varcomp(fit, test = TRUE)`) and
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
shows their sizes. Here the shapes differ by `f1` only:

``` r

set.seed(1)
dd <- expand.grid(x = seq(0, 1, length = 25), f1 = factor(c("p", "q")),
                  f2 = factor(c("u", "v", "w")), rep = 1:4)
dd$id <- interaction(dd$f1, dd$f2, dd$rep)
dd$y <- sin(2*pi*dd$x) + (dd$f1 == "q")*1.5*sin(pi*dd$x)^2 +
  rnorm(nlevels(dd$id), 0, 0.2)[dd$id] + rnorm(nrow(dd), 0, 0.25)
fx <- semireg(y ~ s(x, f1*f2, bs = "os", k = 8) + (1 | id), data = dd)
anova(fx)$smooth[c("term", "variance", "LRT", "p.value")]
#>        term     variance        LRT      p.value
#> 1       s_x 0.3163341461  5.7060122 8.453452e-03
#> 2    s_x_f1 0.0927825403 26.9861473 1.024594e-07
#> 3    s_x_f2 0.0000000000  0.0000000 1.000000e+00
#> 4 s_x_f1_f2 0.0002387765  0.1328027 3.577718e-01
```

The curves of all six combinations are computed at once;
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
chooses the layout without computing again: by default the first factor
colours the curves and the second makes the panels; `group` and `panel`
swap them, and two panel factors give a grid:

``` r

c2 <- semipred(fx, "f1:f2", "x")
autoplot(c2)
```

![plot of chunk unnamed-chunk-14](smooth-unnamed-chunk-14-1.png)

plot of chunk unnamed-chunk-14

``` r

autoplot(c2, group = "f2", panel = "f1", data = FALSE)
```

![plot of chunk unnamed-chunk-14](smooth-unnamed-chunk-14-2.png)

plot of chunk unnamed-chunk-14

The test is conservative: in 200 simulated data sets like these, with no
`f2` or `f1:f2` differences, it rejected at the 5% level in 1-3% of
them, and it found the `f1` difference in all.
[`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
on `fx$semer` gives a permutation test when a level closer to 5%
matters.

**Counts: rate ratios between curves.**
[`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
fits the same smooths with glmmTMB, so a negative binomial with zero
inflation is available. `contr` gives the difference of two curves on
the log scale and as a ratio, with a simultaneous band and the ranges
where the ratio differs from 1:

``` r

set.seed(5)
cn <- expand.grid(x = seq(0, 3, length = 30), trt = factor(c("ctl", "trt")), site = factor(1:8))
cn$y <- rnbinom(nrow(cn), size = 3,
                mu = exp(1 + sin(cn$x) + (cn$trt == "trt")*0.5*cn$x + rnorm(8, 0, 0.3)[cn$site]))
cn$y[runif(nrow(cn)) < 0.1] <- 0
fc <- semireg_tmb(y ~ s(x, by = trt, bs = "os", k = 6) + (1 | site), ziformula = ~ 1,
                  family = glmmTMB::nbinom2, data = cn)
rr <- semipred(fc, "trt", "x", contr = c("trt", "ctl"), band = "simultaneous")
rr$significant
#>        from to direction
#> 1 0.7241379  3         >
autoplot(rr)
```

![plot of chunk unnamed-chunk-15](smooth-unnamed-chunk-15-1.png)

plot of chunk unnamed-chunk-15

**Subject-specific curves.** `(s(age, k = 10) | idnum)` gives each
subject a random straight line, `(age | idnum)`, and a random spline
deviation with one variance for all subjects (Durban et al. 2005). The
heights of 28 black boys of the Indiana growth study
(`data(growthIndiana)`), fitted as in Harezlak, Ruppert and Wand (2018,
section 9.2); the fit is the same as that of their
[`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) code:

``` r

data(growthIndiana)
gb <- subset(growthIndiana, male == 1 & black == 1)
gb$idnum <- factor(gb$idnum)
fg <- semireg(height ~ s(age, bs = "os", k = 20, xt = list(range = c(5.5, 20))) +
                (s(age, k = 10, xt = list(range = c(5.5, 20))) | idnum), data = gb)
logLik(fg$semer)
#> 'log Lik.' -935.7451 (df=8)
autoplot(semipred(fg, "age", "age"))
```

![plot of chunk unnamed-chunk-16](smooth-unnamed-chunk-16-1.png)

plot of chunk unnamed-chunk-16

The population curve leaves out the subjects’ curves; `anova(fg)` would
test whether they are needed beyond straight lines.

## Other model forms

Each example below is complete; the data are simulated unless named.

**Several smooths and a varying coefficient.** An additive model with a
curve in `x1`, and an effect of `z` that changes smoothly with `x2`
(`by = z`, a numeric variable):

``` r

set.seed(2)
da <- data.frame(x1 = runif(200), x2 = runif(200), z = rnorm(200))
da$y <- sin(3*da$x1) + da$z*sin(2*pi*da$x2) + rnorm(200, 0, 0.3)
fa <- semireg(y ~ s(x1, bs = "os") + s(x2, by = z, bs = "os"), data = da)
anova(fa)$smooth[c("term", "variance", "LRT", "p.value")]
#>     term   variance      LRT      p.value
#> 1   s_x1 0.03875716 122.8299 7.596575e-29
#> 2 s_x2_z 0.33715120 188.0839 4.164359e-43
autoplot(semipred(fa, covariate = "x1"))
```

![plot of chunk unnamed-chunk-17](smooth-unnamed-chunk-17-1.png)

plot of chunk unnamed-chunk-17

``` r

autoplot(semipred(fa, covariate = "x1", sm_term = "x1"))
```

![plot of chunk unnamed-chunk-17](smooth-unnamed-chunk-17-2.png)

plot of chunk unnamed-chunk-17

The first curve includes `s(x2, by = z)` as a constant (its advice says
so); with `sm_term = "x1"` it is the smooth of `x1` alone.

**A surface.** Copper grade over a mining area (`data(copper)`): a
thin-plate surface over the plane (`bs = "ztps"`) and a curve in depth,
on the log scale, back-transformed for the plots:

``` r

data(copper)
fcu <- semireg(log(grade) ~ s(zcoord, bs = "os") + s(xcoord, ycoord, bs = "ztps", k = 6),
               data = copper)
autoplot(semipred(fcu, covariate = c("xcoord", "ycoord"), trans = exp))
```

![plot of chunk unnamed-chunk-18](smooth-unnamed-chunk-18-1.png)

plot of chunk unnamed-chunk-18

**Binary responses.** The probability of a response over `x` for two
groups, with a random effect of cluster; `contr` gives the log odds
ratio of the curves and the odds ratio:

``` r

set.seed(4)
db <- expand.grid(x = seq(0, 1, length = 25), g = factor(c("a", "b")), cl = factor(1:12))
db$y <- rbinom(nrow(db), 1, plogis(-1 + 2*sin(pi*db$x) + 0.8*(db$g == "b")*db$x +
                                     rnorm(12, 0, 0.5)[db$cl]))
fbin <- semireg(y ~ s(x, by = g, bs = "os", k = 6) + (1 | cl), family = binomial,
                data = db)
autoplot(semipred(fbin, "g", "x"))
```

![plot of chunk unnamed-chunk-19](smooth-unnamed-chunk-19-1.png)

plot of chunk unnamed-chunk-19

``` r

head(as.data.frame(semipred(fbin, "g", "x", contr = c("b", "a")))[
  c("x", "odds.ratio", "odds.ratio.conf.low", "odds.ratio.conf.high")])
#>            x odds.ratio odds.ratio.conf.low odds.ratio.conf.high
#> 1 0.00000000  0.6343059           0.1770304             2.272740
#> 2 0.02040816  0.7153854           0.2423427             2.111787
#> 3 0.04081633  0.8013880           0.3170116             2.025865
#> 4 0.04166667  0.8050530           0.3202508             2.023759
#> 5 0.06122449  0.8904422           0.3950419             2.007097
#> 6 0.08163265  0.9800029           0.4675640             2.054063
```

With a log or logit link, `contr` plots the ratio (or odds ratio) of the
two curves on a log axis with the line at 1: the exponential of the
difference on the model scale, whose values are in the columns `diff`,
`ses` (also as `SE_contr`), `LL` and `UL`. `contr_scale = "response"`
plots the difference of the back-transformed curves instead, with a band
of its own (profile limits, see
[`vignette("response-scale")`](https://dongwenluo.github.io/predictmeans/articles/response-scale.md));
the marks under it show where the curves differ on the model scale,
where the test is made.

**Curves by two factors, and an empty cell.** A curve for each cell of
two factors can be written three ways; they are different models:

| Written | Curves | Variances |
|----|----|----|
| `s(x, by = AB)`, `AB` one factor of the cells | a curve per cell, each on its own | one per cell |
| `s(x, A:B)` | common curve + a deviation per cell | one for the deviations |
| `s(x, A*B)` | common curve + deviations for `A`, `B` and `A:B` | one each |

`by` takes one variable: `s(x, by = A:B)` stops with a message. Below,
one cell has no data. The fit drops its fixed columns;
[`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
gives that cell’s curve as NA, the curves of `A` average the cells each
level has (with a warning), and `contr` compares the two levels of `A`
on the cells both have (column `over`), as
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
does:

``` r

set.seed(2061)
d2 <- data.frame(x = runif(480, -2, 2), A = gl(2, 240, labels = c("a", "b")),
                 B = factor(sample(c("u", "v"), 480, TRUE)), id = gl(24, 20))
d2$y <- rpois(480, exp(1 + 0.6*sin(1.5*d2$x)*(d2$A == "b") + 0.4*d2$x*(d2$B == "v") +
                         rnorm(24, 0, 0.2)[d2$id]))
d2 <- subset(d2, !(A == "a" & B == "v"))          # no data for the cell a:v
f2 <- semireg(y ~ s(x, A*B, bs = "os", k = 6) + (1 | id), family = poisson, data = d2)
autoplot(semipred(f2, "A:B", "x"))
```

![plot of chunk unnamed-chunk-20](smooth-unnamed-chunk-20-1.png)

plot of chunk unnamed-chunk-20

``` r

dA <- semipred(f2, "A", "x", contr = c("a", "b"))
dA$significant
#>       from        to direction
#> 1 -1.74837 -0.440324         >
head(as.data.frame(dA)[c("x", "ratio", "ratio.conf.low", "ratio.conf.high", "over")], 3)
#>           x    ratio ratio.conf.low ratio.conf.high over
#> 1 -1.992076 1.679218      0.8942971        3.153061  B u
#> 2 -1.982049 1.677295      0.8996663        3.127069  B u
#> 3 -1.980352 1.676969      0.9005682        3.122724  B u
```

`over` says the levels of `A` are compared at `B = u`: `B` has effects
of its own in `s(x, A*B)`, so comparing on the cell both levels have
removes them. With `s(x, A:B)` the cells have no shared effect of `B` to
remove, and each level’s curve averages its own observed cells.
[`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
fits these models too.

**Comparing two cells: `contr` on `"A:B"`, or a factor of the cells?**
`contr` takes two cells of a term of several factors, by position in the
table of curves or by label (`contr = c("b:u", "b:v")`). A factor of the
cells, `C <- interaction(A, B, sep = ":")`, gives the same cells, but
`s(x, C)` is a different model from `s(x, A*B)`, and its comparisons
differ:

- `s(x, A*B)` has a common curve and deviation curves for `A`, `B` and
  `A:B`, each with its own variance. When the shape changes with `A`
  only, the `B` and `A:B` variances are estimated near zero: the two `B`
  levels within a level of `A` share the shape, which the data of both
  levels estimate together.
- `s(x, C)` has one deviation curve per cell with one variance for all
  of them: each cell’s shape is estimated from its own data, shrunk
  alike towards the common curve.

So the estimated curves differ a little, and the SEs of differences
within a level of `A` can differ a lot. Here the shape changes with `A`
only:

``` r

set.seed(4417)
dd <- data.frame(x = runif(480, 0, 3), A = gl(2, 240, labels = c("a", "b")),
                 B = factor(sample(c("u", "v"), 480, TRUE)), id = gl(24, 20))
dd$y <- 2 + sin(2*dd$x)*(dd$A == "b") + 0.5*(dd$B == "v") + rnorm(24, 0, 0.3)[dd$id] +
  rnorm(480, 0, 0.5)
dd$C <- interaction(dd$A, dd$B, sep = ":", lex.order = TRUE)
g1 <- semireg(y ~ s(x, A*B, bs = "os", k = 8) + (1 | id), data = dd)
g2 <- semireg(y ~ s(x, C, bs = "os", k = 8) + (1 | id), data = dd)
c(AIC(g1$semer), AIC(g2$semer))
#> [1] 778.7239 789.6951
at <- c(0.5, 1.5, 2.5)
q1 <- semipred(g1, "A:B", "x", contr = c("b:u", "b:v"), at = at)$pairs
q2 <- semipred(g2, "C", "x", contr = c("b:u", "b:v"), at = at)$pairs
data.frame(x = at, AxB = q1$estimate, C = q2$estimate, se.AxB = q1$std.error, se.C = q2$std.error)
#>     x        AxB          C     se.AxB      se.C
#> 1 0.5 -0.5604447 -0.5383332 0.09963183 0.1422201
#> 2 1.5 -0.6284862 -0.6829029 0.07561529 0.1341998
#> 3 2.5 -0.7161324 -0.7073659 0.10268978 0.1356761
```

The difference b:u - b:v is about -0.5 in both (the `B` shift); its SEs
are 25% to 45% smaller under `s(x, A*B)`, which uses that the two curves
have the same shape. Which is right depends on the question and the
data, not on the function: choose the model
([`anova()`](https://rdrr.io/r/stats/anova.html) of the smooths,
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
AIC; here 779 against 790 favours `A*B`), then compare cells of it with
`contr`. Do not fit `s(x, C)` only to make a contrast; it changes the
model.

**A factor and a covariate that carry the same information.** When the
levels of a factor cover different ranges of the covariate (animals of a
resistant line have low breeding values, those of a susceptible line
high ones), the factor’s curves are estimated only where the ranges
overlap; elsewhere each curve is the model’s extrapolation.
[`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
and
[`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
then say so (advice `covariate_confounded`, `extrapolation_cell`,
`contr_overlap`). Which model to fit depends on how the two are related:

- the factor is defined from the covariate (a cut of it): use one of
  them, the covariate with a smooth for the shape, or the factor for the
  groups;
- the covariate is an outcome of the factor (measured after the factor
  was set, as a breeding value of a selection line): compare the
  factor’s levels without the covariate, and study the covariate’s
  effect within each level;
- otherwise compare levels only where their ranges overlap, with `at`,
  and compare other factors within each level of this one (each with its
  own range).

``` r

set.seed(3391)
dc <- data.frame(G = factor(rep(c("R", "S"), each = 200)), A = factor(sample(c("L", "E"), 400, TRUE)))
dc$x <- ifelse(dc$G == "R", runif(400, -70, -25), runif(400, -30, 55))
dc$col <- factor(paste(dc$A, sample(1:3, 400, TRUE)))
dc$y <- rpois(400, exp(2 + 0.01*dc$x + 0.8*(dc$A == "L") + rnorm(6, 0, 0.2)[as.integer(dc$col)]))
fc2 <- semireg(y ~ s(x, A*G, bs = "os", k = 6) + (1 | col), family = poisson, data = dc)
advice(semipred(fc2, "A:G", "x"))$id
#> [1] "extrapolation_cell"   "covariate_confounded"
# A within the group S, over the range both levels of A have there: contr takes two cells of "A:G"
# (positions in the table of curves, or labels)
rS <- with(subset(dc, G == "S"), c(max(tapply(x, A, min)), min(tapply(x, A, max))))
dcS <- semipred(fc2, "A:G", "x", contr = c("L:S", "E:S"), at = seq(rS[1], rS[2], length.out = 40))
print(dcS$settings$test, digits = 2)
#>   statistic              method points p.value
#> 1        12 max-|t| (simulated)     40 0.00076
```

Within one group the comparison is free of the confounding: its points
lie where both curves have data. In data where a factor’s levels sit in
different groups of a random effect (each group one level), its
comparison has few df; the advice `low_df_contrast` says why when they
fall below 5.

**Repeated measures with serial correlation.** Curves over time for
three treatments, twelve subjects, AR(1) correlation of the residuals
within a subject
([`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md),
glmmTMB’s `ar1()` as the residual covariance, `dispformula = ~0`);
treatment means at a time with Satterthwaite df:

``` r

set.seed(9)
dr <- expand.grid(t = 1:8, id = factor(1:12))
dr$A <- factor(rep(c("a1", "a2", "a3"), each = 32))
dr$y <- sin(dr$t/3) + rnorm(12, 0, 0.4)[dr$id] +
  unlist(lapply(1:12, function(i) as.numeric(arima.sim(list(ar = 0.6), 8, sd = 0.4))))
dr$tf <- factor(dr$t)
far <- semireg_tmb(y ~ s(t, by = A, bs = "os", k = 4) + (1 | id) + ar1(tf + 0 | id),
                   dispformula = ~0, data = dr)
predictmeans(far, "A", covariate = c(t = 4), adj = "none")$pairs[
  c("level1", "level2", "estimate", "std.error", "df", "p.value")]
#>   level1 level2    estimate std.error       df   p.value
#> 1     a1     a2 -0.21464779 0.3486296 20.31444 0.5449362
#> 2     a1     a3 -0.30286816 0.3191345 17.27065 0.3556974
#> 3     a2     a3 -0.08822037 0.3358212 19.11296 0.7955923
```

**A tensor-product surface.** Two covariates on different scales
(`data(ozoneCalif)`: inversion base height in feet, its temperature in
degrees F) call for [`t2()`](https://rdrr.io/pkg/mgcv/man/t2.html),
whose smoothness differs by direction; each of its penalties is a random
effect with its own variance, and `x1 + x2 + x1:x2` are added to the
fixed effects:

``` r

data(ozoneCalif)
fo <- semireg(ozone ~ t2(inversion.base.height, inversion.base.temp) +
                s(daggett.pressure.gradient, bs = "os", k = 15), data = ozoneCalif)
anova(fo)$smooth[c("term", "variance", "LRT", "p.value")]
#>                                                               term  variance
#> 1                                      s_daggett_pressure_gradient  4.591269
#> 2                   t2_inversion_base_height_inversion_base_temp_1  0.000000
#> 3                   t2_inversion_base_height_inversion_base_temp_2  1.124284
#> 4                   t2_inversion_base_height_inversion_base_temp_3 12.919219
#> 5 t2(inversion.base.height,inversion.base.temp) (3 blocks jointly)        NA
#>          LRT      p.value
#> 1 36.3152899 8.392096e-10
#> 2  0.0000000 1.000000e+00
#> 3  0.7662851 1.906844e-01
#> 4  8.4072003 1.868689e-03
#> 5 26.5674409 1.640430e-06
autoplot(semipred(fo, covariate = c("inversion.base.height", "inversion.base.temp")))
```

![plot of chunk unnamed-chunk-24](smooth-unnamed-chunk-24-1.png)

plot of chunk unnamed-chunk-24

**A basis of your own.** A seasonal cycle on a straight trend: two years
of daily values and a Fourier basis (`bs = "user"`, with no fixed part
of its own, `null = "none"`). The basis function is checked before the
fit: it must give the same row for the same day whatever data it is
given.

``` r

set.seed(3)
ds <- data.frame(day = 1:730)
ds$y <- 10 + 0.002*ds$day + 2*sin(2*pi*ds$day/365) + rnorm(730)
season <- function(d) cbind(sin(2*pi*d/365), cos(2*pi*d/365), sin(4*pi*d/365), cos(4*pi*d/365))
fs <- semireg(y ~ day + s(day, bs = "user", xt = list(basis = season, null = "none")),
              data = ds)
autoplot(semipred(fs, covariate = "day"))
```

![plot of chunk unnamed-chunk-25](smooth-unnamed-chunk-25-1.png)

plot of chunk unnamed-chunk-25

**A basis and a penalty of your own.** Without a penalty the basis’s
coefficients are independent (a ridge penalty).
`xt = list(basis = , penalty = )` gives them a penalty of your own; a
cubic B-spline basis from `splines` with a second-difference penalty is
the P-spline of Eilers and Marx, the same fit as `s(x, bs = "ps")`. The
straight line, which the penalty leaves alone, becomes the fixed part:

``` r

set.seed(5)
dp <- data.frame(x = runif(150, 0, 3), g = factor(rep(c("a", "b"), 75)))
dp$y <- sin(2*dp$x) + 0.5*(dp$g == "b") + rnorm(150, 0, 0.3)
kn <- seq(-0.75, 3.75, by = 0.25)          # knots fixed in the function, not taken from the data
bsp <- function(x) splines::splineDesign(kn, x, ord = 4, outer.ok = TRUE)
P2 <- crossprod(diff(diag(length(kn) - 4), differences = 2))
fp <- semireg(y ~ g + s(x, bs = "user", xt = list(basis = bsp, penalty = P2)), data = dp)
predictmeans(fp, "g", covariate = c(x = 1.5))$means[c("g", "estimate", "std.error", "df")]
#>   g  estimate  std.error  df
#> 1 a 0.1759214 0.06883714 147
#> 2 b 0.6847442 0.06933698 147
```

## semireg(), semireg_tmb() or another fitter?

| The data and model | Fit with | Why |
|----|----|----|
| A designed experiment (blocks, plots, subjects, crossed or nested effects) with curves | [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md) | smoothing variances by REML with the design’s; means and differences with the design’s df; derivatives, simultaneous bands, tests of equal curves and of each smooth ([`anova()`](https://rdrr.io/r/stats/anova.html)) |
| As above, with counts (negative binomial, zero inflation), proportions (beta) or AR1 errors | [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md) | glmmTMB’s families and covariance structures, the same df; slower |
| A field trial with a spatial trend | [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md) with `bs = "lvis"` or `"pspline2d"` ([`?spatial_splines`](https://dongwenluo.github.io/predictmeans/reference/spatial_splines.md)) | checked against Genstat; the same bases fit the same model in [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), `gamm4()` and brms |
| Many observations, independent | [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), or [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) for very large data | fast; [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) slows down with a random effect of many levels |
| [`te()`](https://rdrr.io/pkg/mgcv/man/te.html)/[`ti()`](https://rdrr.io/pkg/mgcv/man/te.html), soap film, location-scale families | [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) | not available in [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md) |
| A monotone or convex curve | [`scam::scam()`](https://rdrr.io/pkg/scam/man/scam.html) | shape constraints |
| A Bayesian fit | brms or [`rstanarm::stan_gamm4()`](https://mc-stan.org/rstanarm/reference/stan_gamm4.html) | [`s()`](https://rdrr.io/pkg/mgcv/man/s.html) with mgcv’s bases, or semireg’s |

Time for one smooth and a random intercept of 50 groups (one core):
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
0.7 s at 2,000 rows and 7.5 s at 50,000;
[`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
5 s and 89 s; [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) 0.9 s and
39 s; [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) 0.07 s and 0.8 s;
`gamm4()` 1.6 s and 52 s. With many groups the order turns: at 10,000
rows and 2,000 groups
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
took 5 s and [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) 325 s (67
s with `discrete = TRUE`), because
[`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) holds the random effect
as dense columns and lme4 keeps it sparse.

A spline basis given as a matrix in a random term (sommer,
[`lme()`](https://rdrr.io/pkg/nlme/man/lme.html),
[`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)) gives the right
treatment differences, but predictmeans then sees only its fixed part:
its curves are straight lines (advice `random_matrix`). Write the smooth
as [`s()`](https://rdrr.io/pkg/mgcv/man/s.html) instead.

## Which spline, where

A spline enters a predictmeans analysis in one of three ways. Each row
of the table is checked in the tests against the program that fitted the
model ([`predict()`](https://rdrr.io/r/stats/predict.html),
[`predict.gam()`](https://rdrr.io/pkg/mgcv/man/predict.gam.html), or
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) for the same
model).

| The spline | Fit with | What predictmeans does |
|----|----|----|
| `bs()`, `ns()`, [`poly()`](https://rdrr.io/r/stats/poly.html); splines2’s `bSpline()`, `naturalSpline()`, `mSpline()`, `iSpline()` (no penalty) | [`lm()`](https://rdrr.io/r/stats/lm.html), [`glm()`](https://rdrr.io/r/stats/glm.html), [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html), `glmmTMB()` | means, curves, slopes from the fitted basis (its knots kept) |
| [`s()`](https://rdrr.io/pkg/mgcv/man/s.html) with `bs = "tp"`, `"ts"`, `"cr"`, `"cs"`, `"cc"`, `"ps"`, `"cp"`, `"ds"`, `"bs"`, `"ad"`, `"gp"`; `by`; [`te()`](https://rdrr.io/pkg/mgcv/man/te.html), [`ti()`](https://rdrr.io/pkg/mgcv/man/te.html), [`t2()`](https://rdrr.io/pkg/mgcv/man/t2.html); `"re"`, `"fs"` | [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) | means, curves and SEs from [`predict.gam()`](https://rdrr.io/pkg/mgcv/man/predict.gam.html)’s matrix; random-effect smooths left out |
| [`s()`](https://rdrr.io/pkg/mgcv/man/s.html) with `bs = "tp"`, `"ts"`, `"cr"`, `"cs"`, `"cc"`, `"ps"`, `"cp"`, `"os"`, `"ztps"`, `"lvis"`, `"pspline2d"`, `"user"`; [`t2()`](https://rdrr.io/pkg/mgcv/man/t2.html) | [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md), [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md) | the smoothing variances by REML with the other variance components; Satterthwaite df (gaussian fits); derivatives; simultaneous bands |
| smooths in each linear predictor of `gaulss`, `gammals`, `twlss`, `ziplss`, `shash`, `multinom`, `mvn` families | [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) with a list of formulas | means of the first predictor (the location); `twlss`, `gammals`: also as means of the response; `ziplss`: `mean_type = "overall"` for the mean of the response; `mean_type = "lp2"`, … for the other predictors |

Some cautions:

- A function that wraps a basis (`f <- function(x) ns(x, df = 4)`) loses
  its knots on new data; predictmeans stops instead of giving a wrong
  curve. Write `ns()` in the formula.
- An I-spline basis gives a monotone curve only with non-negative
  coefficients, which none of these fits impose.
- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits [`te()`](https://rdrr.io/pkg/mgcv/man/te.html) as
  [`t2()`](https://rdrr.io/pkg/mgcv/man/t2.html) and refuses
  [`ti()`](https://rdrr.io/pkg/mgcv/man/te.html): their penalties
  overlap, while
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits each smooth as independent random-effect blocks. Fit them with
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) when you need
  them as written.
- Without `penalty`, a `bs = "user"` basis has iid coefficients: the
  curve is shrunk towards its fixed part, and the result depends on the
  basis chosen.
- For [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) fits of
  non-gaussian families the standard errors include the uncertainty of
  the smoothing parameters (`vcov(fit, unconditional = TRUE)`), as
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  does for
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits; `vcov = vcov(fit)` gives mgcv’s default.

**Several linear predictors.** A location-scale model, `gaulss`, with a
smooth in the mean and one in the standard deviation (mgcv’s “logb”
link: log(sd - b), b small). The means are of the first predictor;
`mean_type = "lp2"` gives those of the second:

``` r

library(mgcv)
set.seed(8)
dl <- data.frame(g = factor(rep(c("a", "b", "c"), 100)), x = runif(300, 0, 3))
dl$y <- sin(2*dl$x) + as.numeric(dl$g)/3 + rnorm(300, 0, exp(-1 + 0.4*dl$x))
fl <- gam(list(y ~ g + s(x), ~ s(x)), family = gaulss(), data = dl)
predictmeans(fl, "g", covariate = c(x = 1.5))$means[c("g", "estimate", "std.error")]
#>   g  estimate std.error
#> 1 a 0.4084568 0.1130320
#> 2 b 0.7655892 0.1063521
#> 3 c 1.0428999 0.1138361
predictmeans(fl, "g", covariate = c(x = 1.5), mean_type = "lp2")$means[c("g", "estimate", "std.error")]
#>   g   estimate  std.error
#> 1 a -0.4209793 0.07768672
#> 2 b -0.4209793 0.07768672
#> 3 c -0.4209793 0.07768672
```

## Examples from the semiparametric regression literature

The package has the data of M. P. Wand’s examples, which
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
reproduces (checked in the package tests): `growthIndiana` (above),
`SBMDfem`, `ozoneCalif`, `scallop` (with `scallopKnots` and
`scallopBdry`), `wageTUnion` and `copper` (with `copperKnots`). Their
help pages have the analyses; a few here.

**Bone density by ethnic group** (`SBMDfem`): a curve over age,
ethnicity as a fixed effect and a random intercept per girl; the groups
compared at age 15:

``` r

data(SBMDfem)
SBMDfem$idnum <- factor(SBMDfem$idnum)
fsb <- semireg(spnbmd ~ s(age, bs = "os", k = 15) + ethnicity + (1 | idnum),
               data = SBMDfem)
pm_sb <- predictmeans(fsb, "ethnicity", covariate = c(age = 15), adj = "tukey")
summary(pm_sb)
#> Predicted means for 'ethnicity' (semireg model; df: Kenward-Roger (pairs; adjusted SEs); Satterthwaite (fixed + smooth coefficients) (means))
#> Confidence limits: 95%
#> 
#>  ethnicity estimate std.error    df conf.low conf.high group
#>      Asian   0.9919   0.01647 274.9   0.9595     1.024    a 
#>      Black   1.0981   0.01441 274.1   1.0697     1.126     b
#>   Hispanic   1.0050   0.01643 289.7   0.9727     1.037    a 
#>      White   1.0179   0.01611 264.9   0.9862     1.050    a 
#> 
#> 6 pairwise comparisons; 3 with adjusted p < 0.05.
#>          contrast estimate std.error    df adj.conf.low adj.conf.high statistic
#>     Asian - Black -0.10618   0.02066 228.8     -0.15965      -0.05271   -5.1394
#>  Asian - Hispanic -0.01316   0.02165 228.3     -0.06919       0.04286   -0.6081
#>  Black - Hispanic  0.09302   0.02051 231.6      0.03994       0.14609    4.5349
#>     Asian - White -0.02606   0.02164 223.6     -0.08207       0.02994   -1.2045
#>     Black - White  0.08012   0.02041 223.6      0.02728       0.13295    3.9248
#>  Hispanic - White -0.01290   0.02149 225.9     -0.06853       0.04273   -0.6001
#>    p.value     p.adj
#>    < 1e-04   < 1e-04
#>     0.5438    0.9294
#>    < 1e-04   < 1e-04
#>     0.2297    0.6246
#>  0.0001156 0.0006643
#>      0.549    0.9319
#> 
#> SED: min 0.02041, mean 0.02106, max 0.02165
#> LSD (5%, tukey): min 0.05284, mean 0.05451, max 0.05603 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, adjusted by 'tukey'.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Covariates fixed at: age = 15
pm_sb$means
#>   ethnicity  estimate  std.error       df  conf.low conf.high group estimable
#> 1     Asian 0.9918785 0.01647278 274.8882 0.9594497  1.024307     a      TRUE
#> 2     Black 1.0980570 0.01440646 274.1369 1.0696956  1.126418     b      TRUE
#> 3  Hispanic 1.0050416 0.01642609 289.7213 0.9727120  1.037371     a      TRUE
#> 4     White 1.0179401 0.01610810 264.8706 0.9862239  1.049656     a      TRUE
```

**Scallop catches over the sea floor** (`scallop`): a thin-plate surface
with the knots of the original fit, drawn inside the boundary of the
survey area on the scale of the catch:

``` r

data(scallop); data(scallopKnots); data(scallopBdry)
fsc <- semireg(asinh(tot.catch) ~ s(longitude, latitude, bs = "ztps",
                                   xt = list(knots = as.matrix(scallopKnots))),
               data = scallop)
autoplot(semipred(fsc, covariate = c("longitude", "latitude"), boundary = scallopBdry,
                  trans = sinh))
```

![plot of chunk unnamed-chunk-29](smooth-unnamed-chunk-29-1.png)

plot of chunk unnamed-chunk-29

**Union membership over the wage** (`wageTUnion`): penalised spline
logistic regression, the probability with its band:

``` r

data(wageTUnion)
fw <- semireg(unionMember ~ s(wage, bs = "os", k = 15), family = binomial,
              data = wageTUnion)
autoplot(semipred(fw, "wage", "wage"))
```

![plot of chunk unnamed-chunk-30](smooth-unnamed-chunk-30-1.png)

plot of chunk unnamed-chunk-30

## From 1.x

[`smZ()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md)
and `smoothZ` were removed in 2.0:
[`vignette("migrating")`](https://dongwenluo.github.io/predictmeans/articles/migrating.md)
shows each 1.x form beside its formula form (they give the same fits)
and the 1.x models of the overview article beside their 2.0 code. Other
changes since 1.x: the optimizer is `nloptwrap`
(`control = lmerControl(optimizer = "bobyqa")` gives 1.x’s),
[`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
limits are 95% (1.x: 90%), `anova(fit)` replaces lmerTest, and
generalized fits include the uncertainty of the smoothing parameters in
their bands.

## Further reading

- [`?semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
  [`?semipred`](https://dongwenluo.github.io/predictmeans/reference/semipred.md);
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits the same models with glmmTMB, which also allows negative binomial
  and other families.
- [`vignette("missing-cells", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md):
  the rules for empty cells that
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  follows.
- Article [Semiparametric regression: worked
  examples](https://dongwenluo.github.io/predictmeans/articles/semireg-examples.html):
  larger data sets (apartment prices, school scores, respiratory
  infections, pollen counts and a spatial smooth of copper grades).

## References

Durban, M., Harezlak, J., Wand, M. P. and Carroll, R. J. (2005). Simple
fitting of subject-specific curves for longitudinal data. *Statistics in
Medicine*, 24, 1153-1167.

Harezlak, J., Ruppert, D. and Wand, M. P. (2018). *Semiparametric
Regression with R*. Springer.

Ruppert, D., Wand, M. P. and Carroll, R. J. (2003). *Semiparametric
Regression*. Cambridge University Press.

Wand, M. P. and Ormerod, J. T. (2008). On semiparametric regression with
O’Sullivan penalized splines. *Australian and New Zealand Journal of
Statistics*, 50, 179-198.
