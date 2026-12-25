# Variance structures with dwreml: spatial trials, several sites, repeated measures

dwreml (Butler, Welham and others) fits linear mixed models written as
in ASReml-R: almost any covariance matrix for the random effects and the
errors, as a product of simple ones. predictmeans takes such a fit like
any other: means, comparisons, tests, variance components, plots. This
article shows how to choose and use the structures, on real trials:

|  | question | structure |
|----|----|----|
| [1](#field) | a smooth field trend and the plot error: AR1 x AR1 | `ar1(Row):ar1(Column)`, `units` |
| [2](#extraneous) | sowing and spraying patterns on top of it | the same, with fixed and random row and column terms |
| [3](#sites) | varieties at several sites, a field trend at each | `dsum()`, [`diag()`](https://rdrr.io/r/base/diag.html), `corh()`, `rr()` |
| [4](#repeated) | repeated measures, random slopes | `corv()`, `ar1h()`, `ante()`, `us()`, [`str()`](https://rdrr.io/r/utils/str.html) |
| [5](#traits) | several traits | `us(trait)` |
| [6](#related) | related lines (marker or pedigree data) | `vm()` |

dwreml is not on CRAN, and the package website cannot run it, so this
page was made with dwreml 1.0.95 and the results stored. How the numbers
are computed and checked is in [other model
classes](https://dongwenluo.github.io/predictmeans/articles/other-classes.md)
and [how predictmeans is
checked](https://dongwenluo.github.io/predictmeans/articles/validation.md).

``` r

library(predictmeans)
library(dwreml)
library(ggplot2)
```

``` r

dwreml.options(trace = FALSE, maxit = 200)
```

Two small helpers are used throughout. dwreml stops when the likelihood
settles, sometimes before the variance parameters do: `converged()`
continues until both have. `compare()` lists the REML log-likelihood and
AIC of fits with the **same fixed effects** (REML likelihoods of
different fixed effects cannot be compared).

``` r

converged <- function(fit) {
  for (i in 1:5) if (!all(fit$converge)) fit <- update(fit)
  fit
}
compare <- function(fits) {
  ll <- lapply(fits, logLik)
  d <- data.frame(logLik = vapply(ll, as.numeric, 0), parameters = vapply(ll, attr, 0, "df"))
  d$AIC <- -2 * d$logLik + 2 * d$parameters
  d
}
```

## 1. A field trend: AR1 x AR1

The Slate Hall Farm trial: 25 wheat varieties, 6 replicates, 10 rows by
15 columns of plots. Each replicate is a 5 x 5 square, with its rows
(`RowBlk`) and columns (`ColBlk`) as incomplete blocks. dwreml wants the
data in the order of the residual formula.

``` r

data(shf)
shf <- shf[order(shf$Row, shf$Column), ]
fits <- list(
  blocks = dwreml(yield ~ Rep + Variety, random = ~ RowBlk + ColBlk, data = shf),
  AR1xAR1 = dwreml(yield ~ Rep + Variety, residual = ~ ar1(Row):ar1(Column), data = shf),
  `AR1xAR1 + plot error` = dwreml(yield ~ Rep + Variety, random = ~ units, residual = ~ ar1(Row):ar1(Column),
                                  data = shf))
```

``` r

fits <- lapply(fits, converged)
```

``` r

compare(fits)
```

    #>                         logLik parameters      AIC
    #> blocks               -681.2027          3 1368.405
    #> AR1xAR1              -676.0673          3 1358.135
    #> AR1xAR1 + plot error -671.9322          4 1351.864

`ar1(Row):ar1(Column)` makes the correlation of two plots
$`\rho_R^{|\Delta row|}\,\rho_C^{|\Delta column|}`$: it falls smoothly
with the distance in each direction. `units` adds an independent error
for each plot (the *nugget*: measurement error, small-scale variation).
Without it, that error must go into the correlations, which come out too
low:

``` r

varcomp(fits$AR1xAR1)
```

| Component                      | Estimate |       SE |    2.5 % |   97.5 % |
|:-------------------------------|---------:|---------:|---------:|---------:|
| residual: correlation (Row)    |     0.47 |     0.09 |     0.27 |     0.63 |
| residual: correlation (Column) |     0.71 |     0.07 |     0.54 |     0.83 |
| Residual                       | 42213.33 | 10217.66 | 27640.11 | 72375.30 |

Limits of the variances by the Satterthwaite method.

``` r

varcomp(fits[["AR1xAR1 + plot error"]])
```

| Component                      | Estimate |       SE |    2.5 % |    97.5 % |
|:-------------------------------|---------:|---------:|---------:|----------:|
| units                          |  4836.38 |  1631.28 |  2745.63 |  10695.38 |
| residual: correlation (Row)    |     0.71 |     0.10 |     0.45 |      0.86 |
| residual: correlation (Column) |     0.88 |     0.06 |     0.69 |      0.95 |
| Residual                       | 57752.07 | 24980.13 | 28745.68 | 169736.13 |

Limits of the variances by the Satterthwaite method.

AIC takes the model with both. The variogram of its normalized residuals
should stay near 1 at every lag. With 150 plots, values between 0.8 and
1.2 are chance (585 data sets simulated from this model,
`dev/dwreml-probe/sim-variogram.R`), so nothing here speaks against it:

``` r

v <- residvariogram(fits[["AR1xAR1 + plot error"]], row = "Row", col = "Column", plot = FALSE)
autoplot(v)
```

![Residual variogram of AR1 x AR1 with plot
error](figures/variance-structures-shf-variogram-1.png)

**The model in full**, for the report
([`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
typesets it):

``` r

fit <- fits[["AR1xAR1 + plot error"]]
pm_equation(fit)
```

``` math
\begin{aligned}
\text{yield}_{ij} &= \mu + \alpha_{i} + \gamma_{j} + u_{ij} + \epsilon_{ij} \\
u_{ij} &\sim \mathrm{N}(0, \sigma_{\text{units}}^{2}) \\
\boldsymbol{\epsilon} &\sim \mathrm{N}(0, \sigma^{2}\,\boldsymbol{\Sigma}_{\text{Row}}(\rho_{\text{Row}}) \otimes \boldsymbol{\Sigma}_{\text{Column}}(\rho_{\text{Column}}))
\end{aligned}
```

$`i`$ = 1, …, 6: the levels of Rep (1, 2, 3, 4, 5, 6).  
$`j`$ = 1, …, 25: the levels of Variety (1, 2, 3, 4, 5, …, 25).  
$`\mu`$: the overall constant; $`\alpha_{i}`$: the effect of Rep;
$`\gamma_{j}`$: the effect of Variety.  
$`u_{ij}`$: the random effects of units, independent between levels.  
$`\boldsymbol{\epsilon}`$: the vector of the errors $`\epsilon_{ij}`$
(Column within Row); random effects and errors are independent.  
$`\boldsymbol{\Sigma}_{\text{Row}}`$: the AR(1) correlation matrix of
Row: $`\rho_{\text{Row}}^{|r - s|}`$ between levels r and s, in the
order of the levels.  
$`\boldsymbol{\Sigma}_{\text{Column}}`$: the AR(1) correlation matrix of
Column: $`\rho_{\text{Column}}^{|r - s|}`$ between levels r and s, in
the order of the levels.  
The correlation of two errors is the product of those of their levels of
Row and Column (separable).

The effects are identified by the contrasts of the fit: Rep, Variety:
contr.treatment (the first level’s effects are 0).

**What it changes for the varieties.** The joint test and the
comparisons, with Kenward-Roger df:

``` r

pm_joint(fit, "Variety")
```

| Term    | Num df | Den df |     F |       p |
|:--------|-------:|-------:|------:|--------:|
| Variety |     24 |   76.2 | 10.20 | \<0.001 |

Test of equal means of Variety.  
Denominator df: Kenward-Roger.

``` r

sed <- function(f) mean(predictmeans(f, "Variety", adj = "none")$pairs$std.error)
round(vapply(fits, sed, 0), 1)            # mean SE of a difference between two varieties
```

    #>               blocks              AR1xAR1 AR1xAR1 + plot error 
    #>                 62.3                 59.2                 61.0

``` r

p <- predictmeans(fit, "Variety", adj = "tukey")
best <- p$pairs[order(p$pairs$p.adj), ]
head(best[c("contrast", "estimate", "std.error", "df", "adj.conf.low", "adj.conf.high", "p.adj")], 4)
```

    #>     contrast  estimate std.error       df adj.conf.low adj.conf.high        p.adj
    #> 163  10 - 19 -454.5239  61.57510 85.13468    -687.3815     -221.6664 2.873236e-08
    #> 181  10 - 20 -453.9804  61.12225 81.11627    -685.5020     -222.4589 2.910437e-08
    #> 76   10 - 13 -431.0171  57.59350 68.54915    -650.5517     -211.4825 5.274656e-08
    #> 220  10 - 22 -415.4700  61.66016 79.52919    -649.1897     -181.7503 6.629542e-07

The structure is chosen by its likelihood, not by the smallest SE: AR1 x
AR1 without plot error gives a smaller one, but fits worse (AIC 1358
against 1352).

### The trend as a smooth surface

The same model can be written with the trend as a random effect and the
plot error as the residual. `ar1v()` is `ar1()` with a variance:

``` r

field <- converged(dwreml(yield ~ Rep + Variety, random = ~ ar1v(Row):ar1(Column), residual = ~ idv(units), data = shf))
```

``` r

c(field$loglik, fit$loglik)               # the same model
```

    #> [1] -671.9322 -671.9322

``` r

varcomp(field)
```

| Component                        | Estimate |       SE |    2.5 % |    97.5 % |
|:---------------------------------|---------:|---------:|---------:|----------:|
| Row:Column                       | 57762.56 | 24984.39 | 28751.09 | 169764.36 |
| Row:Column: correlation (Row)    |     0.71 |     0.10 |     0.45 |      0.86 |
| Row:Column: correlation (Column) |     0.88 |     0.06 |     0.69 |      0.95 |
| Residual                         |  4839.39 |  1631.31 |  2748.15 |  10695.84 |

Limits of the variances by the Satterthwaite method.

Now
[`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
predicts the trend at every plot, smoothed over its neighbours
(kriging), with its prediction error:

``` r

trend <- se_ranef(field)
i <- match(paste(shf$Row, shf$Column, sep = ":"), trend$level)
maps <- data.frame(Row = as.integer(shf$Row), Column = as.integer(shf$Column),
                   yield = shf$yield - mean(shf$yield), trend = trend$estimate[i], residual = residuals(field))
long <- data.frame(maps[rep(seq_len(nrow(maps)), 3), 1:2], value = unlist(maps[3:5]),
                   what = factor(rep(names(maps)[3:5], each = nrow(maps)), names(maps)[3:5],
                                 c("yield - mean", "predicted field trend", "residual (plot error)")))
ggplot(long, aes(Column, Row, fill = value)) +
  geom_tile() +
  facet_wrap(~ what) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", name = NULL) +
  scale_x_continuous(breaks = c(1, 5, 10, 15)) +
  scale_y_reverse(breaks = c(1, 4, 7, 10)) +
  coord_equal(expand = FALSE)
```

![Maps of the field: yields, predicted trend,
residuals](figures/variance-structures-shf-map-1.png)

The large patches are the trend; what is left looks like noise. A plot
without a yield gets its predicted trend too, from its neighbours: keep
it in the data with `na.action = na.method(y = "include")`.

### More than one description of the field

Blocks and trend can both be in the model. A larger model can never have
a lower maximum of the likelihood, but the first fit of dwreml does:

``` r

first <- dwreml(yield ~ Rep + Variety, random = ~ RowBlk + ColBlk + units, residual = ~ ar1(Row):ar1(Column), data = shf)
```

``` r

second <- dwreml(yield ~ Rep + Variety, random = ~ RowBlk + ColBlk + idv(units, init = 0.1),
                 residual = ~ ar1(Row, init = 0.7):ar1(Column, init = 0.9), data = shf)
```

``` r

compare(list(`AR1xAR1 + plot error` = fit, `+ blocks` = converged(first), `+ blocks, better start` = converged(second)))
```

    #>                           logLik parameters      AIC
    #> AR1xAR1 + plot error   -671.9322          4 1351.864
    #> + blocks               -676.0672          6 1364.134
    #> + blocks, better start -670.4222          6 1352.844

The first fit stopped with the variances of the blocks and of `units` at
zero, and `converged()` does not get it away from there. Starting near
the values of the smaller model does (`init =`; variances relative to
the residual variance). Always compare the log-likelihood of a model
with those of the smaller models inside it. Here the blocks add little
once the trend is in the model (AIC is not lower), so the trend with
plot error is kept.

Other smooth surfaces (tensor product splines, thin-plate splines,
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md))
are compared with AR1 x AR1 on the same trial in [spatial analysis of a
field
trial](https://dongwenluo.github.io/predictmeans/articles/spatial.md).
Correlations that depend on the distance itself (exponential, spherical,
Gaussian) are not in dwreml 1.0.95: use
[`gls()`](https://rdrr.io/pkg/nlme/man/gls.html) or
[`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) with
[`corExp()`](https://rdrr.io/pkg/nlme/man/corExp.html),
[`corSpher()`](https://rdrr.io/pkg/nlme/man/corSpher.html) or
[`corGaus()`](https://rdrr.io/pkg/nlme/man/corGaus.html).

## 2. Extraneous variation: sowing and spraying

Fields also have patterns that are not smooth: machines work in rows and
columns. The South Australian wheat trial of Gilmour, Cullis and Verbyla
(1997; `gilmour.serpentine` in the package agridat) has 107 varieties on
22 rows by 15 columns. It was sown three rows at a time (left, middle
and right row of the drill) and sprayed up and down the columns.

``` r

g <- agridat::gilmour.serpentine
g$Row <- factor(g$row)
g$Col <- factor(g$col)
g <- g[order(g$Col, g$Row), ]
s1 <- converged(dwreml(yield ~ gen, random = ~ units, residual = ~ ar1(Col):ar1(Row), data = g))
```

``` r

v <- residvariogram(s1, row = "Row", col = "Col", plot = FALSE)
autoplot(v)
```

![Residual variogram of the serpentine trial, with dips at 3 and 6 rows
and at 4 columns](figures/variance-structures-serp-1.png)

The semivariance dips at 3 and 6 rows and at 4 columns: those plots are
more alike than their neighbours. The drill repeats every 3 rows, the
sprayer (up one column, down the next) every 4 columns. These effects
have a cause, so they go in the model as fixed factors. Starting values
near those of `s1` (`varcomp(s1)`, relative to the residual variance)
keep dwreml from stopping short:

``` r

g$drill <- factor(ifelse(g$row %% 3 == 0, "middle", "outer"))
g$spray <- factor((g$col - 1) %% 4 + 1)
s2 <- converged(dwreml(yield ~ gen + drill + spray, random = ~ idv(units, init = 0.3),
                       residual = ~ ar1(Col, init = 0.7):ar1(Row, init = 0.9), data = g))
```

``` r

s3 <- converged(dwreml(yield ~ gen + drill + spray, random = ~ Row + Col + idv(units, init = 0.3),
                       residual = ~ ar1(Col, init = 0.7):ar1(Row, init = 0.9), data = g))
```

``` r

anova(s2)
```

    #> Analysis of Deviance Table (Type III Wald F tests with Kenward-Roger df)
    #> 
    #> Response: yield
    #>                  F  Df Df.res  Pr(>F)    
    #> (Intercept) 68.441   1   3.82 0.00142 ** 
    #> gen          4.698 106 142.20 < 2e-16 ***
    #> drill       19.306   1  60.09 4.6e-05 ***
    #> spray        4.247   3   9.42 0.03775 *  
    #> ---
    #> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    #> 
    #> Advice:
    #> i Unbalanced data: Type III tests compare equally weighted cell means (contrasts as
    #>   sum-to-zero), meaningful with an interaction present. With no interaction, Type II tests of
    #>   main effects are more powerful.

``` r

predictmeans(s2, "drill", adj = "none")
```

| drill  |       Mean |    SE | Lower 95% | Upper 95% |
|:-------|-----------:|------:|----------:|----------:|
| middle | 542.77^(a) | 67.69 |    351.97 |    733.56 |
| outer  | 573.78^(b) | 67.46 |    382.84 |    764.73 |

Each mean: averaged over gen, spray with equal weights.  
Degrees of freedom of the means (Kenward-Roger): 3.8 to 3.9 (mean 3.8);
of the pairs: 60.1.  
SEs: Kenward-Roger adjusted.  
Means sharing a letter: no difference detected at the 5% level, p not
adjusted (not evidence that they are equal).  
SED: 7.06; LSD (5%): 14.12.  
Note: Few degrees of freedom (3.81): intervals are wide and p-values
depend on the df method; report it (df_method) and interpret with care.

``` r

compare(list(`drill and spray` = s2, `+ random rows and columns` = s3))
```

    #>                              logLik parameters      AIC
    #> drill and spray           -1048.744          4 2105.488
    #> + random rows and columns -1048.183          6 2108.365

The middle rows of the drill yielded 31 less (SED 7, 60 df). The two
means themselves have wide limits: with correlations this close to 1 the
level of the whole field is poorly known, and it cancels in the
difference. Random rows and columns catch patterns without a known
cause; here they add nothing once the two known ones are in the model.
([`anova()`](https://rdrr.io/r/stats/anova.html) judges the fixed terms:
likelihoods or AIC of REML fits with different fixed terms are not
comparable.)

## 3. Several sites

A maize trial at 6 sites (counties), 64 genotypes in 3 replicates at
each (`besag.met` in agridat). Each site has its own field trend and
residual variance, `dsum(~ ar1(Row):ar1(Col) | Site)`; the question is
how the genotype effects of the sites are related:

``` r

d <- agridat::besag.met
d <- data.frame(Site = d$county, Rep = d$rep, Geno = d$gen, Row = factor(d$row), Col = factor(d$col), yield = d$yield)
d <- d[order(d$Site, d$Row, d$Col), ]
keep <- na.method(y = "include")                         # plots without a yield keep their place in the field
met <- list(
  `no field trend` = dwreml(yield ~ Site + Site:Rep, random = ~ diag(Site):Geno,
                            residual = ~ dsum(~ units | Site), na.action = keep, data = d),
  `diag: unrelated` = dwreml(yield ~ Site + Site:Rep, random = ~ diag(Site):Geno,
                             residual = ~ dsum(~ ar1(Row):ar1(Col) | Site), na.action = keep, data = d),
  `corh: one correlation` = dwreml(yield ~ Site + Site:Rep, random = ~ corh(Site):Geno,
                                   residual = ~ dsum(~ ar1(Row):ar1(Col) | Site), na.action = keep, data = d),
  `rr + diag: factor analytic` = dwreml(yield ~ Site + Site:Rep, random = ~ rr(Site, 1):Geno + diag(Site):Geno,
                                        residual = ~ dsum(~ ar1(Row):ar1(Col) | Site), na.action = keep, data = d))
```

``` r

met <- lapply(met, converged)
```

``` r

compare(met)
```

    #>                               logLik parameters      AIC
    #> no field trend             -3804.010         12 7632.020
    #> diag: unrelated            -3658.496         24 7364.992
    #> corh: one correlation      -3623.757         25 7297.514
    #> rr + diag: factor analytic -3619.072         30 7298.143

The field trends matter most. The genotype effects are clearly
correlated between sites; one correlation for all pairs of sites does as
well as the factor analytic model. Its genetic variances, the
correlation, and the field at the first site:

``` r

corh <- met[["corh: one correlation"]]
v <- varcomp(corh)
v[grepl("Geno|C1", rownames(v)), ]
```

| Component                           | Estimate |    SE |  2.5 % | 97.5 % |
|:------------------------------------|---------:|------:|-------:|-------:|
| Site:Geno: C1                       |    97.86 | 23.96 |  63.80 | 168.96 |
| Site:Geno: C2                       |    21.14 | 10.76 |   9.54 |  79.97 |
| Site:Geno: C3                       |    75.87 | 26.45 |  42.38 | 173.27 |
| Site:Geno: C4                       |    47.16 | 18.04 |  25.12 | 118.91 |
| Site:Geno: C5                       |    99.34 | 21.49 |  67.74 | 159.75 |
| Site:Geno: C6                       |    16.18 | 16.54 |   4.30 | 738.75 |
| Site:Geno: correlation (Site)       |     0.71 |  0.10 |   0.46 |   0.85 |
| residual.Site_C1: correlation (Row) |     0.43 |  0.08 |   0.25 |   0.58 |
| residual.Site_C1: correlation (Col) |     0.40 |  0.09 |   0.22 |   0.56 |
| residual.Site_C1                    |   178.80 | 26.15 | 136.87 | 243.58 |

Limits of the variances by the Satterthwaite method.

The site means, with SEs and df from each site’s own errors and
genotypes:

``` r

predictmeans(corh, "Site", adj = "tukey")
```

| Site |       Mean |   SE | Lower 95% | Upper 95% |
|:-----|-----------:|-----:|----------:|----------:|
| C1   | 149.31^(a) | 2.45 |    144.24 |    154.38 |
| C2   |  57.57^(b) | 3.15 |     50.98 |     64.16 |
| C3   |  88.29^(c) | 2.03 |     84.17 |     92.41 |
| C4   | 144.97^(a) | 2.31 |    140.18 |    149.77 |
| C5   | 116.95^(d) | 2.59 |    111.61 |    122.29 |
| C6   |  87.90^(c) | 2.82 |     82.10 |     93.71 |

Each mean: averaged over Rep with equal weights.  
Degrees of freedom of the means (Kenward-Roger): 19.4 to 36.1 (mean
24.9); of the pairs: 31.6 to 45.3 (mean 37.7).  
SEs: Kenward-Roger adjusted.  
Means sharing a letter: no difference detected at the 5% level, p
adjusted by ‘tukey’ (not evidence that they are equal).  
SED: 2.85 to 4.18 (mean 3.47); LSD (5%, tukey): 8.54 to 12.50 (mean
10.41).

[`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md)
summarises the factor analytic fit: the loadings and the variance
explained at each site, the genetic correlations, and for each genotype
its overall performance (OP):

``` r

fa <- pm_fa(met[["rr + diag: factor analytic"]])
fa$sites
```

    #>   Site      FA1 specific variance percent.FA1  percent
    #> 1   C1 9.149412 11.68162 95.39337    87.75426 87.75426
    #> 2   C2 3.491877 12.41654 24.60974    49.54625 49.54625
    #> 3   C3 6.499974 40.27925 82.52892    51.19377 51.19377
    #> 4   C4 5.275476 22.24127 50.07191    55.58135 55.58135
    #> 5   C5 8.991893 18.85049 99.70463    81.09366 81.09366
    #> 6   C6 2.675201 57.90927 65.06597    10.99914 10.99914

``` r

round(fa$correlation, 2)
```

    #>      C1   C2   C3   C4   C5   C6
    #> C1 1.00 0.66 0.67 0.70 0.84 0.31
    #> C2 0.66 1.00 0.50 0.52 0.63 0.23
    #> C3 0.67 0.50 1.00 0.53 0.64 0.24
    #> C4 0.70 0.52 0.53 1.00 0.67 0.25
    #> C5 0.84 0.63 0.64 0.67 1.00 0.30
    #> C6 0.31 0.23 0.24 0.25 0.30 1.00

``` r

head(fa$genotypes, 3)
```

    #>   Geno  estimate std.error        df   conf.low conf.high rmsd        FA1 sites
    #> 1  G01  2.200700  2.907158 103.40844  -3.564693  7.966092   NA  0.3659312     6
    #> 2  G02  1.301634  2.878444  96.79932  -4.411430  7.014699   NA  0.2164351     6
    #> 3  G03 -9.617901  2.787242  88.36721 -15.156639 -4.079164   NA -1.5992594     6

``` r

autoplot(fa, type = "performance")
```

![Overall performance of the best genotypes with prediction
limits](figures/variance-structures-met-fa-1.png)

The factor explains most of the genetic variance at some sites and
little at C6, whose ranking of the genotypes is its own. With two or
more factors (`rr(Site, 2)`), `autoplot(fa)` is a biplot and
`type = "stability"` shows OP against the stability of each genotype
(RMSD).

## 4. Repeated measures

A distance in the skull (mm) of 16 boys and 11 girls at ages 8, 10, 12
and 14
([`nlme::Orthodont`](https://rdrr.io/pkg/nlme/man/Orthodont.html)). The
errors of a child are correlated; children are independent,
`id(Subject)`. The candidates, from the simplest to any covariance
matrix:

``` r

h <- as.data.frame(nlme::Orthodont)
h <- h[order(h$Sex, as.character(h$Subject), h$age), ]
h$Subject <- factor(h$Subject, levels = unique(h$Subject), ordered = FALSE)
h$Age <- factor(h$age)
rep_fits <- list(
  `corv: one correlation` = dwreml(distance ~ Sex * Age, residual = ~ id(Subject):corv(Age), data = h),
  `ar1v: falls with time` = dwreml(distance ~ Sex * Age, residual = ~ id(Subject):ar1v(Age), data = h),
  `ar1h: + a variance per age` = dwreml(distance ~ Sex * Age, residual = ~ id(Subject):ar1h(Age), data = h),
  `ante: antedependence` = dwreml(distance ~ Sex * Age, residual = ~ id(Subject):ante(Age, 1), data = h),
  `us: any` = dwreml(distance ~ Sex * Age, residual = ~ id(Subject):us(Age), data = h),
  `corv for each sex` = dwreml(distance ~ Sex * Age, residual = ~ dsum(~ id(Subject):corv(Age) | Sex), data = h))
```

``` r

rep_fits <- lapply(rep_fits, converged)
```

``` r

compare(rep_fits)
```

    #>                               logLik parameters      AIC
    #> corv: one correlation      -119.8104          2 243.6208
    #> ar1v: falls with time      -125.3797          2 254.7595
    #> ar1h: + a variance per age -124.3580          5 258.7160
    #> ante: antedependence       -123.6085          7 261.2169
    #> us: any                    -115.1235         10 250.2471
    #> corv for each sex          -111.2829          4 230.5657

The best has one correlation between ages, but its own for each sex:

``` r

best <- rep_fits[["corv for each sex"]]
varcomp(best)
```

| Component                              | Estimate |   SE | 2.5 % | 97.5 % |
|:---------------------------------------|---------:|-----:|------:|-------:|
| residual.Sex_Male: correlation (Age)   |     0.48 | 0.13 |  0.18 |   0.70 |
| residual.Sex_Male                      |     5.49 | 1.30 |  3.62 |   9.30 |
| residual.Sex_Female: correlation (Age) |     0.87 | 0.06 |  0.68 |   0.95 |
| residual.Sex_Female                    |     4.92 | 1.99 |  2.54 |  13.22 |

Limits of the variances by the Satterthwaite method.

``` r

predictmeans(best, "Sex:Age", atvar = "Age", adj = "none")
```

| Age | Sex    |      Mean |   SE | Lower 95% | Upper 95% |
|:----|:-------|----------:|-----:|----------:|----------:|
| 8   | Male   | 22.87^(a) | 0.59 |     21.69 |     24.06 |
|     | Female | 21.18^(a) | 0.67 |     19.73 |     22.63 |
| 10  | Male   | 23.81^(a) | 0.59 |     22.62 |     25.00 |
|     | Female | 22.23^(a) | 0.67 |     20.77 |     23.68 |
| 12  | Male   | 25.72^(a) | 0.59 |     24.53 |     26.91 |
|     | Female | 23.09^(b) | 0.67 |     21.64 |     24.54 |
| 14  | Male   | 27.47^(a) | 0.59 |     26.28 |     28.66 |
|     | Female | 24.09^(b) | 0.67 |     22.64 |     25.54 |

Degrees of freedom of the means (Kenward-Roger): 12.3 to 35.5 (mean
23.9); of the pairs: 31.8.  
SEs: Kenward-Roger adjusted.  
Means sharing a letter: no difference detected at the 5% level, p not
adjusted within each level of Age (not evidence that they are equal).  
SED: 0.89; LSD (5%): 1.81.

**Random slopes.** [`str()`](https://rdrr.io/r/utils/str.html) gives an
intercept and a slope for each child, with a covariance between them (as
`(t | Subject)` in lme4), and
[`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
compares the growth rates. Age is counted from 11, so the intercept is a
child in the middle of the data, which also keeps the fit stable:

``` r

h$t <- h$age - 11
slopes <- converged(dwreml(distance ~ Sex * t, data = h,
                           random = ~ str(~ Subject + Subject:t, ~ us(2, init = c(3, -0.1, 0.1)):id(27))))
```

``` r

varcomp(slopes)
```

| Component                    | Estimate |   SE | 2.5 % | 97.5 % |
|:-----------------------------|---------:|-----:|------:|-------:|
| Subject                      |     3.35 | 1.07 |  1.95 |   7.06 |
| Subject: cov((Intercept), t) |     0.07 | 0.13 | -0.18 |   0.26 |
| Subject: t                   |     0.03 | 0.04 |  0.01 |   3.53 |
| Residual                     |     1.72 | 0.33 |  1.22 |   2.60 |

Limits of the variances by the Satterthwaite method.

``` r

pm_slopes(slopes, "t", "Sex")
```

| Sex    | Slope |   SE |   df | Lower 95% | Upper 95% |       p |
|:-------|------:|-----:|-----:|----------:|----------:|--------:|
| Male   |  0.78 | 0.09 | 25.0 |      0.61 |      0.96 | \<0.001 |
| Female |  0.48 | 0.10 | 25.0 |      0.27 |      0.69 | \<0.001 |

Slopes of distance per unit of t, at t = 0.  
Degrees of freedom: Kenward-Roger.

| Comparison    | Difference |   SE |   df | Lower 95% | Upper 95% |     p |
|:--------------|-----------:|-----:|-----:|----------:|----------:|------:|
| Male - Female |       0.30 | 0.13 | 25.0 |      0.03 |      0.58 | 0.033 |

Differences between slopes of distance per unit of t, at t = 0.  
Degrees of freedom: Kenward-Roger.

## 5. Several traits

Barley lines of the cross Steptoe x Morex (150 lines,
`steptoe.morex.pheno` in agridat), yield and height at 6 of its
environments. The traits are stacked in one column, with the factor
`trait` in the fixed terms and `us(trait)` for the lines and for the
errors of a plot:

``` r

data(steptoe.morex.pheno, package = "agridat")
w <- subset(steptoe.morex.pheno, env %in% c("ID91", "MN92", "MTi91", "OR91", "SKo92", "WA91") &
              !gen %in% c("Steptoe", "Morex"))
w <- droplevels(w)
w$plot <- factor(seq_len(nrow(w)))
two <- data.frame(w[rep(seq_len(nrow(w)), each = 2), c("env", "gen", "plot")],
                  trait = factor(rep(c("yield", "height"), nrow(w)), c("yield", "height")),
                  y = as.vector(rbind(w$yield, w$height)))
biv <- converged(dwreml(y ~ trait + trait:env, random = ~ us(trait, init = c(0.3, -1, 60)):gen,
                        residual = ~ id(plot):us(trait, init = c(1, 0.5, 50)), data = two))
```

``` r

v <- varcomp(biv)
v
```

| Component                     | Estimate |   SE | 2.5 % | 97.5 % |
|:------------------------------|---------:|-----:|------:|-------:|
| trait:gen: yield              |     0.28 | 0.05 |  0.20 |   0.41 |
| trait:gen: cov(yield, height) |    -1.49 | 0.47 | -2.25 |  -0.59 |
| trait:gen: height             |    64.30 | 8.40 | 50.56 |  84.55 |
| residual: yield               |     0.93 | 0.05 |  0.85 |   1.04 |
| residual: cov(yield, height)  |     0.79 | 0.25 |  0.31 |   1.26 |
| residual: height              |    48.77 | 2.53 | 44.17 |  54.13 |

Limits of the variances by the Satterthwaite method.

``` r

g <- setNames(v$vcov, rownames(v))                             # the genetic correlation of the two traits:
g[["trait:gen.height.yield"]]/sqrt(g[["trait:gen.yield"]] * g[["trait:gen.height"]])
```

    #> [1] -0.3518619

A term without `trait` is taken for each trait, with its own plot scale,
SED and letters; nothing is averaged over traits:

``` r

p <- predictmeans(biv, "env", adj = "tukey")
p
```

| trait  | env   |       Mean |   SE | Lower 95% | Upper 95% |
|:-------|:------|-----------:|-----:|----------:|----------:|
| yield  | ID91  |   7.49^(a) | 0.09 |      7.31 |      7.67 |
|        | MN92  |   4.90^(b) | 0.09 |      4.73 |      5.08 |
|        | MTi91 |   5.85^(c) | 0.09 |      5.68 |      6.03 |
|        | OR91  |   5.91^(c) | 0.09 |      5.73 |      6.09 |
|        | SKo92 |   7.47^(a) | 0.09 |      7.29 |      7.65 |
|        | WA91  |   5.50^(d) | 0.09 |      5.32 |      5.67 |
| height | ID91  | 114.05^(a) | 0.87 |    112.35 |    115.76 |
|        | MN92  |  95.67^(b) | 0.87 |     93.96 |     97.38 |
|        | MTi91 | 108.82^(c) | 0.87 |    107.11 |    110.53 |
|        | OR91  |  99.14^(d) | 0.87 |     97.44 |    100.85 |
|        | SKo92 | 113.94^(a) | 0.87 |    112.23 |    115.65 |
|        | WA91  | 126.78^(e) | 0.87 |    125.07 |    128.48 |

Means on the model scale: yield, height.  
Degrees of freedom of the means (Kenward-Roger): 341.7 to 708.1 (mean
524.9); of the pairs: 744.9 to 745.0 (mean 744.9).  
SEs: Kenward-Roger adjusted.  
Means sharing a letter: no difference detected at the 5% level, p
adjusted by ‘tukey’ within each level of trait (not evidence that they
are equal).  
yield: SED 0.112; LSD (5%, tukey) 0.319. height: SED 0.806; LSD (5%,
tukey) 2.3.

``` r

autoplot(p)
```

![Means of yield and height by environment, a panel for each
trait](figures/variance-structures-traits-means-1.png)

## 6. Related lines

The same cross has 223 markers. They give a relationship matrix K of the
lines, and `vm(gen, K)` its covariance to the line effects (genomic
prediction, GBLUP). `ide(gen)` adds what the markers do not explain:

``` r

data(steptoe.morex.geno, package = "agridat")
M <- do.call(cbind, lapply(steptoe.morex.geno$geno, function(chr) chr$data))
M <- 2 * M - 3                                                 # -1, 1
M[is.na(M)] <- 0
rownames(M) <- as.character(steptoe.morex.geno$pheno$gen)
K <- tcrossprod(M)/ncol(M) + diag(0.01, nrow(M))               # (a small ridge: K must be positive definite)
b <- droplevels(subset(steptoe.morex.pheno, gen %in% rownames(M)))
b$gen <- factor(b$gen, levels = rownames(M))
assign("K", K, envir = globalenv())                            # dwreml looks for K in the global environment
gs <- list(`gen: unrelated lines` = dwreml(yield ~ env, random = ~ gen, data = b),
           `vm(gen, K): markers` = dwreml(yield ~ env, random = ~ vm(gen, K), data = b),
           `both` = dwreml(yield ~ env, random = ~ vm(gen, K) + ide(gen), data = b))
```

``` r

gs <- lapply(gs, converged)
```

``` r

compare(gs)
```

    #>                         logLik parameters      AIC
    #> gen: unrelated lines -767.0504          2 1538.101
    #> vm(gen, K): markers  -759.7803          2 1523.561
    #> both                 -750.5930          3 1507.186

``` r

varcomp(gs$both)
```

| Component  | Estimate |   SE | 2.5 % | 97.5 % |
|:-----------|---------:|-----:|------:|-------:|
| vm(gen, K) |     0.11 | 0.04 |  0.06 |   0.25 |
| ide(gen)   |     0.04 | 0.01 |  0.03 |   0.10 |
| Residual   |     0.62 | 0.02 |  0.58 |   0.66 |

Limits of the variances by the Satterthwaite method.

The markers explain about 70% of the variance between lines (0.11 of
0.15). The heritability of the line means (both terms), and the five
best lines by the marker part, with their predicted yields:

``` r

heritability(gs$both, "gen", method = "cullis")
```

| Form   | Heritability |   SE | Lower 95% | Upper 95% |
|:-------|-------------:|-----:|----------:|----------:|
| Cullis |         0.83 | 0.03 |      0.75 |      0.89 |

Heritability on a line-mean basis.  
Cullis: 1 - mean variance of a difference of two BLUPs / (2 x genotypic
variance).  
Variance of vm(gen, K) + ide(gen) 0.15 (half the mean variance of a
difference of two genotypes); residual 0.6197.  
SE and limits: delta method on the variance parameters (limits on the
logit scale).

``` r

u <- se_ranef(gs$both, predict = TRUE)
u <- u[u$group == "vm(gen, K)", ]
head(u[order(-u$prediction), c("level", "estimate", "std.error", "prediction", "prediction.std.error")], 5)
```

    #>  level estimate std.error prediction prediction.std.error
    #>   SM83   0.5248    0.1610      5.832               0.1609
    #>  SM179   0.5169    0.1880      5.824               0.1872
    #>   SM91   0.4870    0.1713      5.794               0.1740
    #>   SM73   0.4604    0.1587      5.768               0.1587
    #>   SM44   0.4538    0.1697      5.761               0.1726

## What to check in every fit

- **Convergence**: both elements of `fit$converge` are 1, and no larger
  model has a lower log-likelihood than a smaller one. Else continue
  with [`update()`](https://rdrr.io/r/stats/update.html) or give
  starting values.
- **Variances at zero, correlations at 1**:
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  says so. The structure asks for more than the data tell: take a
  simpler one.
- **The residuals**:
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
  for a field,
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  and
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  for the rest.
- **The structure**: AIC or a likelihood-ratio test between fits with
  the same fixed effects.
- **Standard errors** of means, differences, predicted random effects
  ([`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md))
  and
  [`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md)
  allow for the estimated variance parameters (Kenward-Roger). Few
  levels or sites leave them wide: that is the information in the data.

## References

Gilmour AR, Cullis BR, Verbyla AP (1997). Accounting for natural and
extraneous variation in the analysis of field experiments. *Journal of
Agricultural, Biological, and Environmental Statistics* 2, 269-293.

Kenward MG, Roger JH (1997). Small sample inference for fixed effects
from restricted maximum likelihood. *Biometrics* 53, 983-997.

Smith A, Cullis B, Thompson R (2001). Analyzing variety by environment
data using multiplicative mixed models and adjustments for spatial field
trend. *Biometrics* 57, 1138-1147.
