# Plots and Summary of Predicted Means

`autoplot()` draws a
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
result as a ggplot2 object: the means with one LSD bar (as predictmeans
1.x), as bars, as horizontal confidence intervals, or the pairwise
p-values. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
the same and prints it. [`print()`](https://rdrr.io/r/base/print.html)
shows the means with a footer that states the degrees of freedom, the
number of pairs and how many differ, the SED and LSD ranges, the p-value
adjustment and the covariate values used;
[`summary()`](https://rdrr.io/r/base/summary.html) shows the same with
the table of pairs (at most 50 rows; all are in the `pairs` element).
The column names are those of the `means` and `pairs` tables. All are
built from the `means` and `pairs` tables of the result: they do not
compute statistics, so they can be used in reports and Shiny apps (e.g.
`renderPlot(autoplot(pm))`) or made interactive with
[`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).
Titles, labels and font sizes are changed with ggplot2, e.g.
`autoplot(pm) + labs(title = "Yield") + theme_bw(14)`.

## Usage

``` r
# S3 method for class 'predictmeans'
autoplot(object, type = c("means", "bar", "ci", "pvalue", "pairs"),
         interval = c("lsd", "sed", "ci", "comparison", "none"),
         scale = c("auto", "model", "response"),
         data = FALSE, x = NULL, group = NULL, panel = NULL,
         scales = c("fixed", "free_y"), lines = TRUE,
         jitter = 0.1, values = FALSE, letters = FALSE, ...)

# S3 method for class 'predictmeans'
plot(x, ...)

# S3 method for class 'pm_bayesmeans'
plot(x, ...)

# S3 method for class 'predictmeans'
print(x, digits = getOption("predictmeans.digits", 4),
      legacy = identical(getOption("predictmeans.print"), "legacy"), ...)

# S3 method for class 'predictmeans'
summary(object, digits = getOption("predictmeans.digits", 4), ...)

# S3 method for class 'summary.predictmeans'
print(x, digits = x$digits, pairs_table = TRUE, ...)

# S3 method for class 'pm_bayesmeans'
autoplot(
  object,
  type = c("means", "pairs", "draws"),
  scale = c("auto", "model", "response"),
  what = c("means", "pairs"),
  ...
)

# S3 method for class 'pm_bayesmeans'
plot(x, ...)
```

## Arguments

- object:

  A result of
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).

- type:

  `"means"` (the default): points joined by lines for each level of
  `group`; `"bar"`: a bar chart of the means; `"ci"`: each mean with its
  confidence limits, drawn horizontally (one row per mean; on the
  response scale when the means are back-transformed); `"pvalue"`: a
  square level plot of the adjusted pairwise p-values (the plot of
  [`PMplot`](https://dongwenluo.github.io/predictmeans/reference/PMplot.md);
  with `atvar` the comparisons within each of its levels are blocks down
  the diagonal), which needs the `pairs` table; `"pairs"`: a forest plot
  of the pairwise comparisons, one row per pair with its limits
  (simultaneous ones when `adj` gives them) and a reference line; when
  the differences are log ratios (log or logit link, Cox models,
  `survreg` on log time) the ratios (ratios of means, odds, hazard or
  time ratios) are drawn on a log axis (`scale = "model"`: the
  differences). (`"response"` of earlier 2.0 versions is `type = "ci"`
  or `scale = "response"`.)

- scale:

  `"model"`: the scale of the model (e.g. `log(y + 1)` or the link);
  `"response"`: the back-transformed means (needs them); `"auto"` (the
  default): `"response"` for `type = "ci"` when the means are
  back-transformed, else `"model"`. LSD and SED bars exist only on the
  model scale.

- what:

  For a Bayesian result with `type = "draws"`: the posterior
  distributions of the `"means"` or of the `"pairs"`.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  arguments of `autoplot()`, with `xvar` for its `x` (in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) `x` is the
  result). Otherwise not used.

- x, group, panel:

  Names of factors of `modelterm` for the x axis, the lines (colours)
  and the panels. The defaults: with `atvar`, the panels are its levels
  and x the first other factor; else x is the first factor, group the
  second and the panels the rest. These replace `plotord` of
  predictmeans 1.x.

- interval:

  For `"means"` and `"bar"`: `"lsd"` (the default) draws one bar of the
  average LSD beside the means of each panel, as predictmeans 1.x: two
  means differ at the level of the result when they are further apart
  than the bar (exactly so when all the LSDs are equal; the caption
  gives their range when they are not). It is the LSD that goes with the
  p-values: adjusted when `adj` has a critical value. With `atvar` each
  panel (level of `atvar`) gets the LSD of the pairs compared within it.
  `"sed"` draws the average SED instead; `"ci"` confidence limits on
  each mean (for each mean, not for comparing means: two means can
  differ while their limits overlap); `"comparison"` comparison
  intervals (mean \\\pm c\\SE\\, \\c = crit \times SED/(SE_1 + SE_2)\\
  averaged over the pairs: means differ when their bars do not overlap;
  see
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md));
  `"none"`. One LSD bar replaces the half-LSD bars on each mean of
  earlier 2.0 versions: those said the same when the SEDs are equal, and
  looked like confidence limits.

- scales:

  For `"means"` and `"bar"` with panels: `"fixed"` (the default), one y
  axis for all panels, with the LSD (SED) bar at the same place in each,
  from the lowest point of the plot, so equal LSDs look equal;
  `"free_y"`, each panel its own y range, with its bar from its own
  lowest point (the bars are then read within their panel only: the
  caption says so).

- data:

  Add the observations (`TRUE`; jittered points), from
  [`pm_data`](https://dongwenluo.github.io/predictmeans/reference/pm_data.md)
  of the model, on the scale shown: the transformed response on the
  model scale, the original response on the response scale. For a link
  function the data are shown only on the response scale. A data frame
  can be given instead (with the factors of `modelterm` and the
  response).

- lines:

  For `type = "means"`: join the means of a group by lines (`TRUE`) or
  not.

- jitter:

  Horizontal jitter of the data points, in units of the x categories.

- values:

  For `type = "pvalue"`: print each p-value on its tile (the default is
  `FALSE`).

- letters:

  For bar charts (`type = "bar"`; other types stop): `TRUE` writes the
  letters of the result (column `group` of `means`, as printed) above
  each bar, draws one average LSD bar for the whole chart (the mean of
  the LSDs of the pairs the letters compare; `interval = "none"` for no
  bar) and no error bars, and says in one caption sentence what the
  letters mean (level, adjustment, within which `atvar` levels) and what
  the bar is. No LSD bar on the response scale (an LSD is a difference
  on the model scale) or with `scales = "free_y"` (one bar cannot be
  read across panels). The result must have letters (comparisons asked
  for with `adj`, `atvar` or `letter_ci`). For a journal figure add
  [`pm_figure`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md).

- digits:

  Significant digits printed (4 by default).
  `options(predictmeans.digits = )` sets it for every print and summary
  method of the package;
  [`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  has its own `digits` (decimals, 2).

- legacy:

  `TRUE` prints the tables of predictmeans 1.x (`"Predicted Means"`,
  `"Standard Error of Means"`, ...), as
  [`print()`](https://rdrr.io/r/base/print.html) did up to version
  2.0.2; `options(predictmeans.print = "legacy")` makes it the default.
  The 1.x tables stay elements of the result either way.

- pairs_table:

  `FALSE` leaves out the table of pairs (as
  [`print()`](https://rdrr.io/r/base/print.html)).

## Value

`autoplot()` returns a `ggplot` object;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) prints it and
returns it invisibly; [`summary()`](https://rdrr.io/r/base/summary.html)
returns an object whose print method shows the table and footer.

## See also

[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
[`tidy.predictmeans`](https://dongwenluo.github.io/predictmeans/reference/tidy.predictmeans.md),
[`pm_data`](https://dongwenluo.github.io/predictmeans/reference/pm_data.md),
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

## Examples

``` r
  library(predictmeans)
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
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
#>           by  contrast estimate std.error df statistic   p.value    p.adj
#>  Golden Rain   0 - 0.2  -18.500     7.683 45   -2.4079    0.0202  0.09004
#>  Golden Rain   0 - 0.4  -34.667     7.683 45   -4.5122   < 1e-04  0.00026
#>  Golden Rain   0 - 0.6  -44.833     7.683 45   -5.8354   < 1e-04  < 1e-04
#>  Golden Rain 0.2 - 0.4  -16.167     7.683 45   -2.1042   0.04098   0.1673
#>  Golden Rain 0.2 - 0.6  -26.333     7.683 45   -3.4275  0.001313 0.006939
#>  Golden Rain 0.4 - 0.6  -10.167     7.683 45   -1.3233    0.1924   0.5533
#>   Marvellous   0 - 0.2  -21.833     7.683 45   -2.8418  0.006719  0.03281
#>   Marvellous   0 - 0.4  -30.500     7.683 45   -3.9698 0.0002562 0.001416
#>   Marvellous   0 - 0.6  -40.167     7.683 45   -5.2280   < 1e-04  < 1e-04
#>   Marvellous 0.2 - 0.4   -8.667     7.683 45   -1.1280    0.2653   0.6744
#>   Marvellous 0.2 - 0.6  -18.333     7.683 45   -2.3862   0.02129  0.09436
#>   Marvellous 0.4 - 0.6   -9.667     7.683 45   -1.2582    0.2148   0.5938
#>      Victory   0 - 0.2  -18.167     7.683 45   -2.3645   0.02243  0.09884
#>      Victory   0 - 0.4  -39.333     7.683 45   -5.1196   < 1e-04  < 1e-04
#>      Victory   0 - 0.6  -47.000     7.683 45   -6.1174   < 1e-04  < 1e-04
#>      Victory 0.2 - 0.4  -21.167     7.683 45   -2.7550  0.008441  0.04058
#>      Victory 0.2 - 0.6  -28.833     7.683 45   -3.7529 0.0004985 0.002714
#>      Victory 0.4 - 0.6   -7.667     7.683 45   -0.9979    0.3237   0.7514
#>  adj.conf.low adj.conf.high
#>        -39.00        1.9958
#>        -55.16      -14.1709
#>        -65.33      -24.3375
#>        -36.66        4.3291
#>        -46.83       -5.8375
#>        -30.66       10.3291
#>        -42.33       -1.3375
#>        -51.00      -10.0042
#>        -60.66      -19.6709
#>        -29.16       11.8291
#>        -38.83        2.1625
#>        -30.16       10.8291
#>        -38.66        2.3291
#>        -59.83      -18.8375
#>        -67.50      -26.5042
#>        -41.66       -0.6709
#>        -49.33       -8.3375
#>        -28.16       12.8291
#> 
#> SED: 7.683 (equal for all pairs)
#> LSD (5%, tukey): 20.5 (equal for all pairs)
#> p-values: t tests, adjusted by 'tukey'.
#> Means sharing a letter: no difference detected at the 5% level within each level of Variety (not evidence that they are equal).
#> Comparison intervals: mean +/- 1.125 SE (72.3% intervals); means differ at the 5% level when these do not overlap. The 95% confidence limits are not for comparing means.
  ggplot2::autoplot(pm)

  ggplot2::autoplot(pm, data = TRUE)

  ggplot2::autoplot(pm, type = "bar")

  ggplot2::autoplot(pm, type = "bar", letters = TRUE)

  ggplot2::autoplot(pm, type = "ci")

  ggplot2::autoplot(pm, type = "pvalue")

  plot(predictmeans(fm, "nitro:Variety"), xvar = "Variety", group = "nitro")

  fl <- lm(log(yield) ~ nitro * Variety, data = Oats)
  ggplot2::autoplot(predictmeans(fl, "nitro:Variety"), type = "ci", data = TRUE)
#> The response is log(yield): the means are also given back-transformed to the original scale (trans = I for the model scale only).
```
