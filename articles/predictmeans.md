# Getting started with predictmeans

predictmeans gives predicted (least-squares) means, standard errors,
LSDs, letters and pairwise comparisons for `lm`, `glm`, `aov`, `gls`,
`lme`, `lmer`, `glmer`, `glmmTMB`, `gam` and `semireg` models (and
ordinal, survival, Bayesian and other classes, in the articles), with
Kenward–Roger or Satterthwaite degrees of freedom for mixed models,
permutation tests, and tables and figures for a paper. This vignette
works through one split-plot experiment from the fitted model to the
report table.

![From a fitted model to the report: diagnostics, tests, means and
contrasts, variance components, then tables and
plots](../reference/figures/workflow.webp)

## Why predictmeans

- **Defaults chosen on evidence** (simulation, literature):
  Kenward–Roger df and adjusted SEs for REML `lmer` fits; permutation
  p-values $`(b+1)/(B+1)`$; `aov` with `Error()` analysed by strata,
  with SEs from the stratum mean squares (as Genstat); means over empty
  cells averaged with equal weight over the observed cells, with a
  warning naming them.
- **Checked against outside references** in the package tests: real SAS
  PROC MIXED and Genstat runs
  ([`vignette("sas")`](https://dongwenluo.github.io/predictmeans/articles/sas.md)),
  pbkrtest, [`nlme::lme`](https://rdrr.io/pkg/nlme/man/lme.html) and
  emmeans.
- **Robust across model classes**: when a result cannot be computed
  correctly, the function stops with a message saying why, rather than
  returning a wrong number.
- **Advice from the data**: when this fit needs a caution (empty cells,
  singular fit, small df, …), the result says so in one line with what
  to do; read it with `advice(x)`, turn it off with
  `options(predictmeans.advice = FALSE)`.
- **Reproducible**: permutation and bootstrap results are identical for
  any `ncore`.

## A split-plot experiment

The oats data (Yates 1935) are a split plot: three varieties on whole
plots within six blocks, four nitrogen levels on subplots. Fit the model
with a named data frame (`data = Oats`): predictmeans reads the data
again from it.

``` r

library(predictmeans)
Oats <- as.data.frame(nlme::Oats)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats)
```

Before reading the means, check the model with
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
and
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
([`vignette("checking", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/checking.md)).

## Predicted means and pairwise comparisons

``` r

pm <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")
summary(pm)
#> Predicted means for 'nitro:Variety' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>      Variety nitro estimate std.error    df conf.low conf.high group
#>  Golden Rain     0    80.00     9.107 16.08    60.70      99.3   a  
#>  Golden Rain   0.2    98.50     9.107 16.08    79.20     117.8   ab 
#>  Golden Rain   0.4   114.67     9.107 16.08    95.37     134.0    bc
#>  Golden Rain   0.6   124.83     9.107 16.08   105.53     144.1     c
#>   Marvellous     0    86.67     9.107 16.08    67.37     106.0   a  
#>   Marvellous   0.2   108.50     9.107 16.08    89.20     127.8    b 
#>   Marvellous   0.4   117.17     9.107 16.08    97.87     136.5    b 
#>   Marvellous   0.6   126.83     9.107 16.08   107.53     146.1    b 
#>      Victory     0    71.50     9.107 16.08    52.20      90.8   a  
#>      Victory   0.2    89.67     9.107 16.08    70.37     109.0   a  
#>      Victory   0.4   110.83     9.107 16.08    91.54     130.1    b 
#>      Victory   0.6   118.50     9.107 16.08    99.20     137.8    b 
#> 
#> 18 pairwise comparisons within each level of Variety; 10 with adjusted p < 0.05.
#>           by  contrast estimate std.error df adj.conf.low adj.conf.high
#>  Golden Rain   0 - 0.2  -18.500     7.683 45       -39.00        1.9958
#>  Golden Rain   0 - 0.4  -34.667     7.683 45       -55.16      -14.1709
#>  Golden Rain   0 - 0.6  -44.833     7.683 45       -65.33      -24.3375
#>  Golden Rain 0.2 - 0.4  -16.167     7.683 45       -36.66        4.3291
#>  Golden Rain 0.2 - 0.6  -26.333     7.683 45       -46.83       -5.8375
#>  Golden Rain 0.4 - 0.6  -10.167     7.683 45       -30.66       10.3291
#>   Marvellous   0 - 0.2  -21.833     7.683 45       -42.33       -1.3375
#>   Marvellous   0 - 0.4  -30.500     7.683 45       -51.00      -10.0042
#>   Marvellous   0 - 0.6  -40.167     7.683 45       -60.66      -19.6709
#>   Marvellous 0.2 - 0.4   -8.667     7.683 45       -29.16       11.8291
#>   Marvellous 0.2 - 0.6  -18.333     7.683 45       -38.83        2.1625
#>   Marvellous 0.4 - 0.6   -9.667     7.683 45       -30.16       10.8291
#>      Victory   0 - 0.2  -18.167     7.683 45       -38.66        2.3291
#>      Victory   0 - 0.4  -39.333     7.683 45       -59.83      -18.8375
#>      Victory   0 - 0.6  -47.000     7.683 45       -67.50      -26.5042
#>      Victory 0.2 - 0.4  -21.167     7.683 45       -41.66       -0.6709
#>      Victory 0.2 - 0.6  -28.833     7.683 45       -49.33       -8.3375
#>      Victory 0.4 - 0.6   -7.667     7.683 45       -28.16       12.8291
#>  statistic   p.value    p.adj
#>    -2.4079    0.0202  0.09004
#>    -4.5122   < 1e-04  0.00026
#>    -5.8354   < 1e-04  < 1e-04
#>    -2.1042   0.04098   0.1673
#>    -3.4275  0.001313 0.006939
#>    -1.3233    0.1924   0.5533
#>    -2.8418  0.006719  0.03281
#>    -3.9698 0.0002562 0.001416
#>    -5.2280   < 1e-04  < 1e-04
#>    -1.1280    0.2653   0.6744
#>    -2.3862   0.02129  0.09436
#>    -1.2582    0.2148   0.5938
#>    -2.3645   0.02243  0.09884
#>    -5.1196   < 1e-04  < 1e-04
#>    -6.1174   < 1e-04  < 1e-04
#>    -2.7550  0.008441  0.04058
#>    -3.7529 0.0004985 0.002714
#>    -0.9979    0.3237   0.7514
#> 
#> SED: 7.683 (equal for all pairs)
#> LSD (5%, tukey): 20.5 (equal for all pairs)
#> p-values: t tests, adjusted by 'tukey'.
#> Means sharing a letter: no difference detected at the 5% level within each level of Variety (not evidence that they are equal).
advice(pm)
#> [1] id    level text 
#> <0 rows> (or 0-length row.names)
```

`atvar = "Variety"` compares the nitrogen levels within each variety;
`adj = "tukey"` adjusts for the comparisons within each variety. Without
`adj`, no comparisons are asked for (the pairs are still tabulated,
unadjusted, and there are no letters). `advice(pm)` lists any caution
this fit and these data call for; here there is none.

## Tables to work with

Every result carries three stable tables: `means` and `pairs` (plain
data frames with fixed, unrounded columns, easy to filter, join or
export) and `settings` (a list of how they were computed).

``` r

head(pm$means)
#>       Variety nitro  estimate std.error       df  conf.low conf.high
#> 1 Golden Rain     0  80.00000   9.10701 16.08144  60.70194  99.29806
#> 2 Golden Rain   0.2  98.50000   9.10701 16.08144  79.20194 117.79806
#> 3 Golden Rain   0.4 114.66667   9.10701 16.08144  95.36861 133.96472
#> 4 Golden Rain   0.6 124.83333   9.10701 16.08144 105.53528 144.13139
#> 5  Marvellous     0  86.66667   9.10701 16.08144  67.36861 105.96472
#> 6  Marvellous   0.2 108.50000   9.10701 16.08144  89.20194 127.79806
#>   comparison.low comparison.high group n estimable
#> 1       69.75210        90.24790     a 6      TRUE
#> 2       88.25210       108.74790    ab 6      TRUE
#> 3      104.41877       124.91456    bc 6      TRUE
#> 4      114.58544       135.08123     c 6      TRUE
#> 5       76.41877        96.91456     a 6      TRUE
#> 6       98.25210       118.74790     b 6      TRUE
head(pm$pairs)
#>            by  contrast          level1          level2  estimate std.error
#> 1 Golden Rain   0 - 0.2   0:Golden Rain 0.2:Golden Rain -18.50000  7.682948
#> 2 Golden Rain   0 - 0.4   0:Golden Rain 0.4:Golden Rain -34.66667  7.682948
#> 3 Golden Rain   0 - 0.6   0:Golden Rain 0.6:Golden Rain -44.83333  7.682948
#> 4 Golden Rain 0.2 - 0.4 0.2:Golden Rain 0.4:Golden Rain -16.16667  7.682948
#> 5 Golden Rain 0.2 - 0.6 0.2:Golden Rain 0.6:Golden Rain -26.33333  7.682948
#> 6 Golden Rain 0.4 - 0.6 0.4:Golden Rain 0.6:Golden Rain -10.16667  7.682948
#>         df  conf.low   conf.high adj.conf.low adj.conf.high statistic
#> 1 45.00014 -33.97425  -3.0257499    -38.99579      1.995794 -2.407930
#> 2 45.00014 -50.14092 -19.1924165    -55.16246    -14.170873 -4.512157
#> 3 45.00014 -60.30758 -29.3590832    -65.32913    -24.337540 -5.835434
#> 4 45.00014 -31.64092  -0.6924165    -36.66246      4.329127 -2.104227
#> 5 45.00014 -41.80758 -10.8590832    -46.82913     -5.837540 -3.427504
#> 6 45.00014 -25.64092   5.3075835    -30.66246     10.329127 -1.323277
#>        p.value        p.adj      lsd p.method
#> 1 2.020357e-02 9.004248e-02 15.47425    tukey
#> 2 4.576126e-05 2.600347e-04 15.47425    tukey
#> 3 5.476774e-07 3.213104e-06 15.47425    tukey
#> 4 4.097729e-02 1.673400e-01 15.47425    tukey
#> 5 1.312508e-03 6.939258e-03 15.47425    tukey
#> 6 1.924277e-01 5.532559e-01 15.47425    tukey
```

The same tables come from
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) or
[`tidy()`](https://generics.r-lib.org/reference/tidy.html);
`tidy(pm, scale = "response")` puts the back-transformed values in the
standard columns, and
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives every
other result
([`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
[`anova()`](https://rdrr.io/r/stats/anova.html), …) in the same names
([`?tidy_results`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)):

``` r

head(as.data.frame(pm, what = "pairs"), 3)
#>            by contrast        level1          level2  estimate std.error
#> 1 Golden Rain  0 - 0.2 0:Golden Rain 0.2:Golden Rain -18.50000  7.682948
#> 2 Golden Rain  0 - 0.4 0:Golden Rain 0.4:Golden Rain -34.66667  7.682948
#> 3 Golden Rain  0 - 0.6 0:Golden Rain 0.6:Golden Rain -44.83333  7.682948
#>         df  conf.low conf.high adj.conf.low adj.conf.high statistic
#> 1 45.00014 -33.97425  -3.02575    -38.99579      1.995794 -2.407930
#> 2 45.00014 -50.14092 -19.19242    -55.16246    -14.170873 -4.512157
#> 3 45.00014 -60.30758 -29.35908    -65.32913    -24.337540 -5.835434
#>        p.value        p.adj      lsd p.method
#> 1 2.020357e-02 9.004248e-02 15.47425    tukey
#> 2 4.576126e-05 2.600347e-04 15.47425    tukey
#> 3 5.476774e-07 3.213104e-06 15.47425    tukey
```

## Plots

``` r

ggplot2::autoplot(pm)
```

![](predictmeans_files/figure-html/unnamed-chunk-7-1.png)

``` r

ggplot2::autoplot(pm, type = "pvalue")
```

![](predictmeans_files/figure-html/unnamed-chunk-7-2.png)

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws every plot from the result
([`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
draws none): the means with one average LSD bar (the default),
`type = "bar"`, `type = "ci"` (each mean with its confidence limits; on
the response scale when the means are back-transformed) and
`type = "pvalue"`. `data = TRUE` adds the observations; `x`, `group` and
`panel` place the factors; with `atvar` each level is a panel with its
own LSD.

``` r

ggplot2::autoplot(pm, type = "bar")
```

![](predictmeans_files/figure-html/unnamed-chunk-8-1.png)

``` r

ggplot2::autoplot(pm, type = "ci", data = TRUE)
```

![](predictmeans_files/figure-html/unnamed-chunk-8-2.png)

## Tables and figures for a paper

[`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
turns a result into a report table: the means with their letters as
superscripts, the SE and limits, and notes under the table that say what
the numbers are (df, adjustment, SED and LSD, cautions of
[`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md)).
It computes nothing new. With `atvar` the table is nested, a block per
variety; two factors without `atvar` give a wide table with the SE, SED
and LSD in rows under it.

``` r

tb <- pm_publish(pm, caption = "Grain yield (bushels/acre).")
tb
```

| Variety     | nitro |        Mean |   SE | Lower 95% | Upper 95% |
|:------------|:------|------------:|-----:|----------:|----------:|
| Golden Rain | 0     |   80.00^(a) | 9.11 |     60.70 |     99.30 |
|             | 0.2   |  98.50^(ab) | 9.11 |     79.20 |    117.80 |
|             | 0.4   | 114.67^(bc) | 9.11 |     95.37 |    133.96 |
|             | 0.6   |  124.83^(c) | 9.11 |    105.54 |    144.13 |
| Marvellous  | 0     |   86.67^(a) | 9.11 |     67.37 |    105.96 |
|             | 0.2   |  108.50^(b) | 9.11 |     89.20 |    127.80 |
|             | 0.4   |  117.17^(b) | 9.11 |     97.87 |    136.46 |
|             | 0.6   |  126.83^(b) | 9.11 |    107.54 |    146.13 |
| Victory     | 0     |   71.50^(a) | 9.11 |     52.20 |     90.80 |
|             | 0.2   |   89.67^(a) | 9.11 |     70.37 |    108.96 |
|             | 0.4   |  110.83^(b) | 9.11 |     91.54 |    130.13 |
|             | 0.6   |  118.50^(b) | 9.11 |     99.20 |    137.80 |

Grain yield (bushels/acre). {.table}

Degrees of freedom of the means (Kenward-Roger): 16.1; of the pairs:
45.0.  
SEs: Kenward-Roger adjusted.  
Means sharing a letter: no difference detected at the 5% level, p
adjusted by ‘tukey’ within each level of Variety (not evidence that they
are equal).  
SED: 7.68; LSD (5%, tukey): 20.50.

`format(tb, "latex")` gives a booktabs table for a PDF,
`format(tb, "markdown")` a pipe table, and in R Markdown or Quarto the
table prints itself in the right form; `flextable::as_flextable(tb)`
makes a Word table (the flextable package). Small verbs change the
labels, notes, caption or digits without touching a number, and
[`pm_inline()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
quotes a number for the text exactly as the table writes it:

``` r

tb <- pm_publish_header(tb, estimate = "Yield")
pm_inline(tb, "Victory:0.6", "{estimate} bushels/acre (95% CI {conf.low} to {conf.high})")
#> [1] "118.50 bushels/acre (95% CI 99.20 to 137.80)"
```

[`pm_publish_merge()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
puts tables of several responses side by side. For figures,
`autoplot(pm, type = "bar", letters = TRUE)` writes the same letters
above the bars, with one average LSD bar and one caption sentence;
[`pm_figure()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
gives a plot one text size and a journal column width, and
[`pm_save()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
writes it at that size:

``` r

fig <- pm_figure(ggplot2::autoplot(pm, type = "bar", letters = TRUE), width = "single")
fig
```

![](predictmeans_files/figure-html/unnamed-chunk-11-1.png)

A shared letter means only that the test did not find a difference at
the level used. It is not evidence that the means are equal, and it is
not transitive: a can share a letter with b and b with c while a and c
differ. To show how large each difference is and how well it is known,
plot the differences with their limits; to show that two treatments are
practically the same, test equivalence within a margin `d` that matters:

``` r

ggplot2::autoplot(pm, type = "pairs")
```

![](predictmeans_files/figure-html/unnamed-chunk-12-1.png)

``` r

pm_eq <- predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey", equivalence = 10)
head(pm_eq$pairs[, c("by", "contrast", "estimate", "p.adj", "p.equiv")], 3)
#>            by contrast  estimate        p.adj   p.equiv
#> 1 Golden Rain  0 - 0.2 -18.50000 9.004248e-02 0.8627719
#> 2 Golden Rain  0 - 0.4 -34.66667 2.600347e-04 0.9987770
#> 3 Golden Rain  0 - 0.6 -44.83333 3.213104e-06 0.9999787
```

### The model as equations

[`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
writes the fitted model for the methods section: in symbols with what
each index and effect is, the distributions of the random terms and
errors, and the contrasts that identify the effects. Like the tables, it
prints as text in the console and as LaTeX or Word equations in R
Markdown and Quarto.

``` r

pm_equation(fm)
```

``` math
\begin{aligned}
\text{yield}_{ijk} &= \mu + \alpha_{i} + \gamma_{j} + (\alpha\gamma)_{ij} + u_{k} + v_{jk} + \epsilon_{ijk} \\
u_{k} &\sim \mathrm{N}(0, \sigma_{\text{Block}}^{2}) \\
v_{jk} &\sim \mathrm{N}(0, \sigma_{\text{Variety:Block}}^{2}) \\
\epsilon_{ijk} &\sim \mathrm{N}(0, \sigma^{2})
\end{aligned}
```

$`i`$ = 1, …, 4: the levels of nitro (0, 0.2, 0.4, 0.6).  
$`j`$ = 1, …, 3: the levels of Variety (Golden Rain, Marvellous,
Victory).  
$`k`$ = 1, …, 6: the levels of Block (VI, V, III, IV, II, I).  
$`\mu`$: the overall constant; $`\alpha_{i}`$: the effect of nitro;
$`\gamma_{j}`$: the effect of Variety; $`(\alpha\gamma)_{ij}`$: the
interaction of nitro and Variety.  
$`u_{k}`$: the random effects of Block, independent between levels.  
$`v_{jk}`$: the random effects of Variety:Block, independent between
levels.  
$`\epsilon_{ijk}`$: independent errors; random effects and errors are
independent.

The effects are identified by the contrasts of the fit: nitro, Variety:
contr.treatment (the first level’s effects are 0).

`type = "fitted"` gives the estimates (factor levels as indicators \[f =
b\]) with the variance components;
[`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
of it is the table of coefficients with their SEs, Kenward–Roger df and
limits. With nitrogen as a covariate, `type = "by"` gives one regression
line per variety; each coefficient is an exact contrast of the model’s
coefficients, so it has its own SE and df:

``` r

Oats2 <- transform(Oats, nitro = as.numeric(as.character(nitro)))
fv <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats2)
eq <- pm_equation(fv, type = "by")
eq
```

``` math
\begin{aligned}
\text{Variety = Golden Rain: } \widehat{\text{yield}} &= 81.9 + 75.33\,\text{nitro} \\
\text{Variety = Marvellous:  } \widehat{\text{yield}} &= 90.42 + 64.58\,\text{nitro} \\
\text{Variety = Victory:     } \widehat{\text{yield}} &= 73.3 + 81.08\,\text{nitro}
\end{aligned}
```

Estimates rounded to 4 significant digits; their SEs, df and limits:
pm_publish() of the result.  
Equations of a typical unit (random effects 0).

``` r

pm_publish(eq)
```

| Variety     | Coefficient | Estimate |    SE |   df | Lower 95% | Upper 95% |       p |
|:------------|:------------|---------:|------:|-----:|----------:|----------:|--------:|
| Golden Rain | Intercept   |    81.90 |  8.57 | 12.8 |     63.36 |    100.44 | \<0.001 |
|             | nitro       |    75.33 | 11.86 | 51.0 |     51.53 |     99.14 | \<0.001 |
| Marvellous  | Intercept   |    90.42 |  8.57 | 12.8 |     71.88 |    108.95 | \<0.001 |
|             | nitro       |    64.58 | 11.86 | 51.0 |     40.78 |     88.39 | \<0.001 |
| Victory     | Intercept   |    73.30 |  8.57 | 12.8 |     54.76 |     91.84 | \<0.001 |
|             | nitro       |    81.08 | 11.86 | 51.0 |     57.28 |    104.89 | \<0.001 |

Coefficients of the equations of yield for each level of Variety in
nitro.  
Degrees of freedom: Kenward-Roger.  
Equations of a typical unit (random effects 0).

The same calls work for glm, glmer, glmmTMB, lme, gls, `aov` with
`Error()`, ordinal and multinomial fits, betareg, survreg, coxph, mmrm,
gam and
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
smooths, and Bayesian fits (posterior medians);
[`?pm_equation`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
lists what each class writes.

## Degrees of freedom and standard errors

`df_method = "auto"` (the default) chooses the df by the model:

| Model | Default df | Other choices of `df_method` |
|----|----|----|
| REML `lmer`, `lme`, `gls` | Kenward–Roger, with adjusted SEs (as SAS `DDFM=KR`) | `"Satterthwaite"`, `"containment"`, `"between-within"`, `"KR-expected"`, `"KR-average"` |
| `dwreml` | Kenward–Roger, first order (as SAS `KR(FIRSTORDER)`) | `"Satterthwaite"`, `"KR-average"`, `"residual"` |
| ML `lmer`, `lme`, `gls` | Satterthwaite, from the ML likelihood | `"containment"`, `"between-within"` |
| `glmer`, `glmmTMB` | `"inner-outer"`: the df of the grouping level at which each effect varies | `"containment"`, `"between-within"` (`glmer`), `"residual"` |
| `glm`, `gam`: Poisson, binomial, negative binomial | none: z tests (`"asymptotic (z)"`), as emmeans and SAS GLIMMIX | `"residual"` (t tests, as 1.x) |
| `lm`; `glm`, `gam` with an estimated dispersion (Gaussian, Gamma, quasi-) | residual df |  |
| `gam`, `bam`, `scam` with random effects, `s(g, bs = "re")` | Satterthwaite | `"residual"` |
| `aov` with `Error()` | by strata, Satterthwaite’s df across strata |  |

`settings$df_method` of the result says which was used. For the split
plot (a REML `lmer` fit) the default gives Kenward–Roger SEs and df.
Other choices:

``` r

# Satterthwaite df
pm_s <- predictmeans(fm, "Variety", df_method = "Satterthwaite")
summary(pm_s)
#> Predicted means for 'Variety' (lmerMod model; df: Satterthwaite)
#> Confidence limits: 95%
#> Each mean: averaged over nitro with equal weights.
#> 
#>      Variety estimate std.error    df conf.low conf.high
#>  Golden Rain   104.50     7.798 8.869    86.82     122.2
#>   Marvellous   109.79     7.798 8.869    92.11     127.5
#>      Victory    97.62     7.798 8.869    79.95     115.3
#> 
#> SED: 7.079 (equal for all pairs)
#> LSD (5%): 15.77 (equal for all pairs)
#> No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 3 pairs.
# SAS DDFM=CONTAIN (containment) df, with unadjusted standard errors
pm_c <- predictmeans(fm, "Variety", df_method = "containment")
summary(pm_c)
#> Predicted means for 'Variety' (lmerMod model; df: containment)
#> Confidence limits: 95%
#> Each mean: averaged over nitro with equal weights.
#> 
#>      Variety estimate std.error df conf.low conf.high
#>  Golden Rain   104.50     7.798 10    87.13     121.9
#>   Marvellous   109.79     7.798 10    92.42     127.2
#>      Victory    97.62     7.798 10    80.25     115.0
#> 
#> SED: 7.079 (equal for all pairs)
#> LSD (5%): 15.77 (equal for all pairs)
#> No comparisons asked for: adj = "none" (or a method, e.g. "tukey") compares the 3 pairs.
rbind(Satterthwaite = pm_s$means$df[1], containment = pm_c$means$df[1])
#>                    [,1]
#> Satterthwaite  8.868755
#> containment   10.000000
```

`df_method = "between-within"` gives SAS’s `DDFM=BETWITHIN` df.
Kenward–Roger uses the observed information of the variance parameters,
as SAS does; `"KR-expected"` uses the expected information, as pbkrtest
and emmeans. The two agree in balanced designs; with missing values only
the observed information is valid, and in simulations it kept the 5%
level where the expected one rejected 8.5% of true hypotheses.
`"KR-average"` uses the average information of Genstat’s REML and gives
Genstat’s df (with `vcov_adjust = FALSE`, also its SEDs). For `lme` and
`gls` models with correlation or variance structures, `"Satterthwaite"`,
`"Kenward-Roger"`, `"KR-expected"` and `"KR-average"` are available too.
[`vignette("sas", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/sas.md)
shows how each matches SAS PROC MIXED.

ML fits get Satterthwaite df because Kenward–Roger’s adjustment is
derived for REML. For Poisson, binomial and negative binomial `glm` fits
the dispersion is known, so there are no residual df to use: in
simulations, t tests on the residual df rejected 0.3–4.5% of true
hypotheses at the 5% level, and z tests 3.6–5.7%.

## Averaging over other factors

Means of a main effect average over the other factors in the model.
`weights` chooses how: `"equal"` (the default), `"proportional"` (as SAS
`LSMEANS / OM`), `"outer"`, `"cells"` or `"flat"`, with the same
definitions as emmeans.

``` r

predictmeans(fm, "nitro", weights = "proportional")$means
#>   nitro  estimate std.error       df  conf.low conf.high comparison.low
#> 1     0  79.38889  7.174754 6.791824  62.31730  96.46047       74.92186
#> 2   0.2  98.88889  7.174754 6.791824  81.81730 115.96047       94.42186
#> 3   0.4 114.22222  7.174754 6.791824  97.15064 131.29381      109.75519
#> 4   0.6 123.38889  7.174754 6.791824 106.31730 140.46047      118.92186
#>   comparison.high  n estimable
#> 1        83.85592 18      TRUE
#> 2       103.35592 18      TRUE
#> 3       118.68925 18      TRUE
#> 4       127.85592 18      TRUE
```

## Contrasts

[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
tests contrasts among the means: comparisons with a control, trends,
contrasts written by the names of the means
([`specify_contrast()`](https://dongwenluo.github.io/predictmeans/reference/specify_contrast.md)),
joint tests and slopes. They are worked through in
[`vignette("contrasts", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/contrasts.md).

## Covariates and the reference grid

[`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)
builds the reference grid behind every mean. Covariates are set to their
means by default (`cov_reduce` changes that), and may enter the model
through transformations such as
[`poly()`](https://rdrr.io/r/stats/poly.html), `ns()`,
[`log()`](https://rdrr.io/r/base/Log.html) or smooth terms of a `gam`.
Here the drug means are at the mean log dose:

``` r

data(Drug)
fm_glm <- glm(cbind(R, N - R) ~ Drug + log10Dose, family = binomial, data = Drug)
predictmeans(fm_glm, "Drug", adj = "none")$means
#>          Drug log10Dose   estimate std.error  df    conf.low  conf.high
#> 1    Morphine  0.603011  0.1739917 0.1223041 Inf -0.06571997  0.4137034
#> 2     Amidone  0.603011  0.5660805 0.1370736 Inf  0.29742128  0.8347398
#> 3 Phenadoxone  0.603011  2.4185555 0.2045918 Inf  2.01756299  2.8195480
#> 4   Pethidine  0.603011 -1.7574624 0.1693986 Inf -2.08947760 -1.4254471
#>   comparison.low comparison.high  response response.std.error response.conf.low
#> 1    -0.00369742       0.3516809 0.5433885         0.03034579         0.4835759
#> 2     0.36693366       0.7652274 0.6378583         0.03166332         0.5738120
#> 3     2.12131502       2.7157960 0.9182314         0.01536127         0.8826288
#> 4    -2.00357261      -1.5113521 0.1471084         0.02125403         0.1101238
#>   response.conf.high group n estimable
#> 1          0.6019756     a 3      TRUE
#> 2          0.6973562     b 3      TRUE
#> 3          0.9437231     c 3      TRUE
#> 4          0.1938091     d 5      TRUE
```

For a glm the means are also given on the response scale (here
probabilities); see
[`vignette("response-scale")`](https://dongwenluo.github.io/predictmeans/articles/response-scale.md).

## When to use predictmeans, emmeans or marginaleffects

predictmeans has been on CRAN since July 2014, before emmeans (2017; its
predecessor lsmeans from 2012) and marginaleffects (2021). Version 2.0
rewrote its inference and checked it against SAS, Genstat and emmeans.
The three packages agree where they should: for linear and standard
mixed models with equal weights, predictmeans’ means, SEs and pairs
equal emmeans’ (checked in the tests).

**Where predictmeans is the better choice: designed experiments and
mixed models.**

- *Degrees of freedom for mixed models*, checked against SAS PROC MIXED
  and Genstat: Kenward–Roger by default for `lmer`, `lme` and `gls`
  (with prior weights and offsets), Satterthwaite, containment,
  between-within, and inner-outer df for GLMMs. emmeans takes
  Kenward–Roger and Satterthwaite from pbkrtest/lmerTest for `lmer`
  only; marginaleffects uses z tests unless told otherwise.
- *Outputs of designed experiments*: LSDs, letters, comparison intervals
  whose overlap matches the test, SED tables, and `aov` with `Error()`
  analysed by strata as Genstat does, missing plots included.
- *Unbalanced data*: a stated rule for empty cells, aliased covariates
  and factors confounded in the data, each with a warning, where emmeans
  often gives NA.
- *Permutation and bootstrap inference*: Freedman–Lane permutations for
  linear, mixed and generalized mixed models, Westfall–Young adjustment,
  permutation limits.
- *Smooth curves in mixed models*:
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  with curves, derivatives and tests of equal curves.
- *Advice from this fit and these data* stored in every result, and one
  package for variance components and their tests, heritability, R² of
  mixed models, diagnostics and variograms.
- *Report tables and figures* built from the result
  ([`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md),
  [`pm_figure()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)),
  with the df, adjustment and cautions written under the table.

**Where emmeans or marginaleffects is the better choice.**

- *Many more model classes.* predictmeans has its own code for about 20
  ([`?predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  names them); others are handled through emmeans’ basis (the article
  [Other model
  classes](https://dongwenluo.github.io/predictmeans/articles/other-classes.html)),
  with means, pairs and contrasts but not permutation tests,
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  or R².
- *Quantities that are not linear in the coefficients*: marginaleffects
  gives response-scale contrasts, ratios, average marginal effects and
  counterfactual predictions for any function. predictmeans works on the
  linear predictor and back-transforms (zero-inflated `glmmTMB` means
  are the exception).
- *Bayesian fits*: predictmeans works on the draws of `brms`, `rstanarm`
  and `MCMCglmm` fits (article [Bayesian
  fits](https://dongwenluo.github.io/predictmeans/articles/bayesian.html))
  for the families listed there; for other families use emmeans or
  marginaleffects.
- *Contrast syntax*: emmeans’ nested contrasts, contrast families and
  `regrid` are richer.
- *Fewer dependencies*: marginaleffects is light; predictmeans imports
  lme4, nlme, mgcv and ggplot2 (glmmTMB is suggested: needed only for
  glmmTMB fits and
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)).

Two differences are by design. With nested treatments or missing
combinations predictmeans averages with equal weights over the
combinations that exist, where emmeans weights by the nesting or gives
NA
([`vignette("missing-cells")`](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md));
and its default df for mixed models is Kenward–Roger.

In short: for field trials, animal and plant experiments and repeated
measures, predictmeans is the natural default; for observational data,
non-linear quantities or unusual model classes, use emmeans or
marginaleffects. The packages work together: predictmeans can borrow
emmeans’ basis, and its numbers can be checked against emmeans.

## Where to go next

- [`vignette("checking", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/checking.md):
  checking the model with
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  and
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md).
- [`vignette("contrasts", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/contrasts.md):
  other adjustments for multiple testing, comparisons with a control,
  trends, joint tests (slices) and slopes.
- [`vignette("response-scale", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/response-scale.md):
  GLMs, GLMMs and transformed responses: means and standard errors on
  the response scale, ratios and odds ratios.
- [`vignette("missing-cells", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md):
  empty cells, confounded factors and means that cannot be estimated.
- [`vignette("R2_glmm", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/R2_glmm.md):
  adjusted R² for mixed models.
- [`vignette("migrating", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/migrating.md):
  what changed from version 1.x.
- [`vignette("resampling", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/resampling.md):
  permutation and parametric bootstrap tests
  ([`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md),
  [`permindex()`](https://dongwenluo.github.io/predictmeans/reference/permindex.md),
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md))
  for linear, generalized linear and mixed models, also for pairwise
  comparisons and contrasts through `permlist`.
- [`vignette("smooth", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md):
  smooth curves in mixed models
  ([`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)),
  with simultaneous confidence bands.
- [`vignette("sas", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/sas.md):
  matching SAS PROC MIXED.
- Articles on the
  [website](https://dongwenluo.github.io/predictmeans/articles/): one
  trial from the plan to the report, a gallery of plots by question,
  ordinal and categorical responses, survival, spatial field trials,
  variance structures with `dwreml`, tree improvement, Bayesian fits,
  other model classes (also several responses in one fit), and worked
  semiparametric examples.
