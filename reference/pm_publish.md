# Tables for a Paper

`pm_publish()` turns a result into a table for a paper or report,
typeset for LaTeX/PDF, Word (through flextable or Markdown) or the
console, so no number is copied by hand. Every number is read from the
result (its `means`, `pairs`, `contrasts`, or the table of
[`anova()`](https://rdrr.io/r/stats/anova.html) or
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md));
nothing is computed again, so the table always agrees with
[`print()`](https://rdrr.io/r/base/print.html) and
[`tidy()`](https://generics.r-lib.org/reference/tidy.html). The notes
under the table say what the numbers are (scale, df method, letters,
SED/LSD, back-transformation) and carry the cautions of
[`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md).

The object holds the content only (numbers, roles, headers, notes); how
it looks is decided when it is drawn:
[`print()`](https://rdrr.io/r/base/print.html) (plain text),
`format(x, "latex")`, `format(x, "markdown")`,
`flextable::as_flextable(x)` (Word, PowerPoint), and in R Markdown or
Quarto a chunk that returns the table gives LaTeX for a PDF and Markdown
otherwise. A chunk that returns a result itself (e.g. `pm`) shows its
`pm_publish()` tables the same way: every table
[`print()`](https://rdrr.io/r/base/print.html) shows (the ANOVA and the
coefficients of
[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
the slopes and their pairs of
[`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
the class probabilities of an ordinal fit, the pairs with their
equivalence tests when only `equivalence` is given), with the advice
once; a result that `pm_publish()` cannot set (curves of more than 20
points without `at`, a surface) shows the console view. Results of
Bayesian fits give the same tables with the posterior median, SD,
credible limits and pd. `options(predictmeans.knit = "console")` gives
the console view of [`print()`](https://rdrr.io/r/base/print.html) for
every result.

## Usage

``` r
# S3 method for class 'pm_bayesmeans'
pm_publish(
  x,
  table = c("means", "pairs", "probs"),
  digits = 2,
  caption = NULL,
  ...
)

# S3 method for class 'pm_bayescontrasts'
pm_publish(x, digits = 2, caption = NULL, ...)

# S3 method for class 'contrastmeans'
pm_publish(x, digits = 2, caption = NULL, ...)

# S3 method for class 'pm_curves'
pm_publish(
  x,
  table = c("means", "pairs", "slopes"),
  at = NULL,
  digits = 2,
  caption = NULL,
  ...
)

# S3 method for class 'anova'
pm_publish(x, digits = 2, caption = NULL, intercept = FALSE, ...)

# S3 method for class 'pm_semi_anova'
pm_publish(
  x,
  table = c("fixed", "smooth"),
  digits = 2,
  caption = NULL,
  intercept = FALSE,
  ...
)

# S3 method for class 'pm_varcomp'
pm_publish(x, digits = 2, caption = NULL, ...)

# S3 method for class 'pm_slopes'
pm_publish(x, table = c("slopes", "pairs"), digits = 2, caption = NULL, ...)

# S3 method for class 'pm_ranef'
pm_publish(x, digits = 2, caption = NULL, ...)

# S3 method for class 'pm_fa'
pm_publish(
  x,
  table = c("genotypes", "sites", "correlation"),
  digits = 2,
  caption = NULL,
  ...
)

# S3 method for class 'pm_joint'
pm_publish(x, digits = 2, caption = NULL, ...)

# S3 method for class 'pm_permmodels'
pm_publish(
  x,
  table = c("anova", "coefficients"),
  digits = 2,
  caption = NULL,
  intercept = FALSE,
  ...
)

# S3 method for class 'pm_equation'
pm_publish(x, digits = 2, caption = NULL, ...)

# S3 method for class 'pm_heritability'
pm_publish(x, digits = 2, caption = NULL, ...)

# S3 method for class 'pm_r2'
pm_publish(x, digits = 2, caption = NULL, ...)

# S3 method for class 'pm_bayes_r2'
pm_publish(x, digits = 2, caption = NULL, ...)

pm_publish(x, ...)

# S3 method for class 'predictmeans'
pm_publish(
  x,
  table = c("means", "pairs", "probs"),
  layout = c("auto", "long", "wide"),
  digits = 2,
  caption = NULL,
  ...
)
```

## Arguments

- x:

  A result of
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`semipred`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
  [`covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`pm_slopes`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
  [`pm_joint`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
  [`se_ranef`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md),
  [`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  (also
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)),
  [`varcomp`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  [`heritability`](https://dongwenluo.github.io/predictmeans/reference/heritability.md),
  [`R2_model`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  (in percent, as printed),
  [`pm_fa`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md),
  [`pm_equation`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  (`type = "fitted"` or `"by"`), or an
  [`anova()`](https://rdrr.io/r/stats/anova.html) table (of a model
  fitted with lme4: the package's own table; of a
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit).

- table:

  For
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  results: `"means"` (the default), `"pairs"` (the pairwise comparisons:
  difference, SE, df, limits, p-values) or `"probs"` (the class
  probabilities of an ordinal fit); for curves `"means"`, `"pairs"`
  (with `contr`) or `"slopes"` (`semipred(deriv = )`); for
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  `"slopes"` or `"pairs"`; for
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  `"anova"` or `"coefficients"`; for
  [`anova()`](https://rdrr.io/r/stats/anova.html) of a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit `"fixed"` or `"smooth"`; for
  [`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md)
  `"genotypes"`, `"sites"` or `"correlation"`.

- digits:

  Decimals: one number for all estimates (2 by default; p-values have 3,
  df 1), or a named vector by role, e.g.
  `c(estimate = 1, std.error = 2, p.value = 4)`. The numbers are stored
  unrounded; the views round them.

- caption:

  The caption (title) of the table.

- ...:

  Not used.

- at:

  For
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  and
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  results: the covariate values whose means make the rows; they must be
  values of the result's grid (give `at` to the call that made it for
  other values).

- intercept:

  For [`anova()`](https://rdrr.io/r/stats/anova.html) tables (and those
  of
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)):
  keep the `(Intercept)` row (`FALSE`, the default, leaves it out: in a
  Type III table it tests whether the average of the cell means is zero,
  which is not a question of the study; SAS and Genstat do not show it).
  [`anova()`](https://rdrr.io/r/stats/anova.html) itself keeps the row.

- layout:

  For means: `"auto"` (the default): one factor long (one row per mean);
  two factors and no `atvar` wide (the first factor of `modelterm` down,
  the second across, the SE, SED and LSD in rows under the means, as a
  Genstat table of means); with `atvar` nested: the `atvar` factors (in
  the order given) are the outer row blocks, the other factors the rows
  within them, as the letters compare means within each block; more
  factors, or back-transformed means (the wide grid holds one scale),
  long. `"long"` or `"wide"` force one (wide needs two factors).

## Value

An object of class `pm_publish`: a list with `rows` (row headers),
`cols` (column keys, labels, roles, scales and spanning headers),
`cells` (row, column, unrounded value, letters), `digits`, `notes` (kind
and text), `caption` and `styling`.

## Details

Letters are those of the result (column `group` of `means`):
superscripts by default, a column with `print(x, letters = "column")`. A
result without letters (no comparisons asked for, or more than 100
means) gives a table without letters. Means that cannot be estimated
print as an en dash, with a note. Back-transformed means are shown with
their limits next to the model-scale means; SE, SED and LSD stay on the
model scale (a note says so).

The note kinds: `scale`, `covariate` (the values the other covariates
are held at), `back_transform`, `df`, `letters`, `sed_lsd`,
`adjustment`, `observed_cells`, `not_estimable`, `advice` (each line of
`advice(x)`) and `user`
([`pm_publish_note`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)).

## See also

[`pm_publish_views`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_views.md)
(drawing the table),
[`pm_publish_header`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
(changing labels, digits, notes, caption; merging and stacking tables;
numbers in the text with
[`pm_inline()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)),
[`pm_equation`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
(the model as equations),
[`pm_figure`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
(figures)

## Examples

``` r
library(predictmeans)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
pm <- predictmeans(fm, "nitro:Variety", adj = "tukey")
summary(pm)
#> Predicted means for 'nitro:Variety' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>  nitro     Variety estimate std.error    df conf.low conf.high  group
#>      0 Golden Rain    80.00     9.107 16.08    60.70      99.3 ab    
#>      0  Marvellous    86.67     9.107 16.08    67.37     106.0 abcd  
#>      0     Victory    71.50     9.107 16.08    52.20      90.8 a     
#>    0.2 Golden Rain    98.50     9.107 16.08    79.20     117.8 abcdef
#>    0.2  Marvellous   108.50     9.107 16.08    89.20     127.8 bcdef 
#>    0.2     Victory    89.67     9.107 16.08    70.37     109.0 abc e 
#>    0.4 Golden Rain   114.67     9.107 16.08    95.37     134.0 cdef  
#>    0.4  Marvellous   117.17     9.107 16.08    97.87     136.5 ef    
#>    0.4     Victory   110.83     9.107 16.08    91.54     130.1 bcdef 
#>    0.6 Golden Rain   124.83     9.107 16.08   105.53     144.1 f     
#>    0.6  Marvellous   126.83     9.107 16.08   107.53     146.1 f     
#>    0.6     Victory   118.50     9.107 16.08    99.20     137.8 d f   
#> 
#> 66 pairwise comparisons; 18 with adjusted p < 0.05.
#>                           contrast estimate std.error    df adj.conf.low
#>       0:Golden Rain - 0:Marvellous   -6.667     9.715 30.23       -41.00
#>          0:Golden Rain - 0:Victory    8.500     9.715 30.23       -25.83
#>           0:Marvellous - 0:Victory   15.167     9.715 30.23       -19.17
#>    0:Golden Rain - 0.2:Golden Rain  -18.500     7.683 45.00       -44.97
#>     0:Marvellous - 0.2:Golden Rain  -11.833     9.715 30.23       -46.17
#>        0:Victory - 0.2:Golden Rain  -27.000     9.715 30.23       -61.33
#>     0:Golden Rain - 0.2:Marvellous  -28.500     9.715 30.23       -62.83
#>      0:Marvellous - 0.2:Marvellous  -21.833     7.683 45.00       -48.30
#>         0:Victory - 0.2:Marvellous  -37.000     9.715 30.23       -71.33
#>   0.2:Golden Rain - 0.2:Marvellous  -10.000     9.715 30.23       -44.33
#>        0:Golden Rain - 0.2:Victory   -9.667     9.715 30.23       -44.00
#>         0:Marvellous - 0.2:Victory   -3.000     9.715 30.23       -37.33
#>            0:Victory - 0.2:Victory  -18.167     7.683 45.00       -44.63
#>      0.2:Golden Rain - 0.2:Victory    8.833     9.715 30.23       -25.50
#>       0.2:Marvellous - 0.2:Victory   18.833     9.715 30.23       -15.50
#>    0:Golden Rain - 0.4:Golden Rain  -34.667     7.683 45.00       -61.13
#>     0:Marvellous - 0.4:Golden Rain  -28.000     9.715 30.23       -62.33
#>        0:Victory - 0.4:Golden Rain  -43.167     9.715 30.23       -77.50
#>  0.2:Golden Rain - 0.4:Golden Rain  -16.167     7.683 45.00       -42.63
#>   0.2:Marvellous - 0.4:Golden Rain   -6.167     9.715 30.23       -40.50
#>      0.2:Victory - 0.4:Golden Rain  -25.000     9.715 30.23       -59.33
#>     0:Golden Rain - 0.4:Marvellous  -37.167     9.715 30.23       -71.50
#>      0:Marvellous - 0.4:Marvellous  -30.500     7.683 45.00       -56.97
#>         0:Victory - 0.4:Marvellous  -45.667     9.715 30.23       -80.00
#>   0.2:Golden Rain - 0.4:Marvellous  -18.667     9.715 30.23       -53.00
#>    0.2:Marvellous - 0.4:Marvellous   -8.667     7.683 45.00       -35.13
#>       0.2:Victory - 0.4:Marvellous  -27.500     9.715 30.23       -61.83
#>   0.4:Golden Rain - 0.4:Marvellous   -2.500     9.715 30.23       -36.83
#>        0:Golden Rain - 0.4:Victory  -30.833     9.715 30.23       -65.17
#>         0:Marvellous - 0.4:Victory  -24.167     9.715 30.23       -58.50
#>            0:Victory - 0.4:Victory  -39.333     7.683 45.00       -65.80
#>      0.2:Golden Rain - 0.4:Victory  -12.333     9.715 30.23       -46.67
#>       0.2:Marvellous - 0.4:Victory   -2.333     9.715 30.23       -36.67
#>          0.2:Victory - 0.4:Victory  -21.167     7.683 45.00       -47.63
#>      0.4:Golden Rain - 0.4:Victory    3.833     9.715 30.23       -30.50
#>       0.4:Marvellous - 0.4:Victory    6.333     9.715 30.23       -28.00
#>    0:Golden Rain - 0.6:Golden Rain  -44.833     7.683 45.00       -71.30
#>     0:Marvellous - 0.6:Golden Rain  -38.167     9.715 30.23       -72.50
#>        0:Victory - 0.6:Golden Rain  -53.333     9.715 30.23       -87.67
#>  0.2:Golden Rain - 0.6:Golden Rain  -26.333     7.683 45.00       -52.80
#>   0.2:Marvellous - 0.6:Golden Rain  -16.333     9.715 30.23       -50.67
#>      0.2:Victory - 0.6:Golden Rain  -35.167     9.715 30.23       -69.50
#>  0.4:Golden Rain - 0.6:Golden Rain  -10.167     7.683 45.00       -36.63
#>   0.4:Marvellous - 0.6:Golden Rain   -7.667     9.715 30.23       -42.00
#>      0.4:Victory - 0.6:Golden Rain  -14.000     9.715 30.23       -48.33
#>     0:Golden Rain - 0.6:Marvellous  -46.833     9.715 30.23       -81.17
#>      0:Marvellous - 0.6:Marvellous  -40.167     7.683 45.00       -66.63
#>         0:Victory - 0.6:Marvellous  -55.333     9.715 30.23       -89.67
#>   0.2:Golden Rain - 0.6:Marvellous  -28.333     9.715 30.23       -62.67
#>    0.2:Marvellous - 0.6:Marvellous  -18.333     7.683 45.00       -44.80
#>  adj.conf.high statistic   p.value     p.adj
#>        27.6661   -0.6862    0.4978    0.9999
#>        42.8328    0.8749    0.3885    0.9989
#>        49.4995    1.5612    0.1289    0.9098
#>         7.9677   -2.4079    0.0202    0.4218
#>        22.4995   -1.2180    0.2326    0.9831
#>         7.3328   -2.7792  0.009281    0.2383
#>         5.8328   -2.9336  0.006339    0.1792
#>         4.6344   -2.8418  0.006719    0.1976
#>        -2.6672   -3.8085 0.0006386   0.02605
#>        24.3328   -1.0293    0.3115    0.9956
#>        24.6661   -0.9950    0.3276    0.9967
#>        31.3328   -0.3088    0.7596         1
#>         8.3010   -2.3645   0.02243    0.4493
#>        43.1661    0.9092    0.3704    0.9985
#>        53.1661    1.9386   0.06194    0.7275
#>        -8.1990   -4.5122   < 1e-04  0.002412
#>         6.3328   -2.8821  0.007205    0.1975
#>        -8.8339   -4.4433   0.00011  0.005188
#>        10.3010   -2.1042   0.04098    0.6225
#>        28.1661   -0.6348    0.5304    0.9999
#>         9.3328   -2.5733   0.01522    0.3367
#>        -2.8339   -3.8257 0.0006094   0.02498
#>        -4.0323   -3.9698 0.0002562   0.01212
#>       -11.3339   -4.7006   < 1e-04  0.002621
#>        15.6661   -1.9214   0.06415    0.7377
#>        17.8010   -1.1280    0.2653    0.9916
#>         6.8328   -2.8307  0.008181    0.2172
#>        31.8328   -0.2573    0.7987         1
#>         3.4995   -3.1738  0.003446    0.1107
#>        10.1661   -2.4876    0.0186     0.384
#>       -12.8656   -5.1196   < 1e-04 0.0003508
#>        21.9995   -1.2695    0.2139    0.9771
#>        31.9995   -0.2402    0.8118         1
#>         5.3010   -2.7550  0.008441     0.234
#>        38.1661    0.3946    0.6959         1
#>        40.6661    0.6519    0.5194    0.9999
#>       -18.3656   -5.8354   < 1e-04   < 1e-04
#>        -3.8339   -3.9286 0.0004598   0.01939
#>       -19.0005   -5.4898   < 1e-04 0.0003067
#>         0.1344   -3.4275  0.001313   0.05226
#>        17.9995   -1.6812     0.103    0.8629
#>        -0.8339   -3.6198  0.001064   0.04093
#>        16.3010   -1.3233    0.1924    0.9715
#>        26.6661   -0.7892    0.4362    0.9996
#>        20.3328   -1.4411    0.1598    0.9451
#>       -12.5005   -4.8207   < 1e-04  0.001898
#>       -13.6990   -5.2280   < 1e-04 0.0002463
#>       -21.0005   -5.6956   < 1e-04 0.0001742
#>         5.9995   -2.9164  0.006616    0.1851
#>         8.1344   -2.3862   0.02129    0.4355
#> ... 16 more rows: the pairs element (tidy(x, "pairs")) has them all.
#> 
#> SED: min 7.683, mean 9.161, max 9.715
#> LSD (5%, tukey): min 26.47, mean 32.19, max 34.33 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, adjusted by 'tukey'.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> 
#> Advice:
#> i 2 of 66 pairs are judged differently by the average LSD than by their own
#>   test (LSDs 26.5 to 34.3): use the p-values or pairs$lsd.
pm_publish(pm)                                   # wide: nitro down, Variety across
#> ──────────────────────────────────────────────────────────────
#>                      Variety
#> nitro                  Golden Rain    Marvellous       Victory
#> ──────────────────────────────────────────────────────────────
#> 0                     80.00 ab       86.67 abcd    71.50 a
#> 0.2                   98.50 abcdef  108.50 bcdef   89.67 abce
#> 0.4                  114.67 cdef    117.17 ef     110.83 bcdef
#> 0.6                  124.83 f       126.83 f      118.50 df
#> ──────────────────────────────────────────────────────────────
#> SE                     9.11
#> SED min                7.68
#> SED max                9.72
#> LSD (5%, tukey) min   26.47
#> LSD (5%, tukey) max   34.33
#> ──────────────────────────────────────────────────────────────
#> Degrees of freedom of the means (Kenward-Roger): 16.1; of the pairs: 30.2 to 45.0 (mean 34.3).
#> SEs: Kenward-Roger adjusted.
#> Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' (not evidence that they are equal).
#> Confidence limits of the means: layout = "long".
#> SE, SED and LSD in the rows under the means (min and max when they differ between means or pairs).
#> Note: 2 of 66 pairs are judged differently by the average LSD than by their own test (LSDs 26.5 to 34.3): use the p-values or pairs$lsd.
pm_publish(predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey"))   # nested
#> ─────────────────────────────────────────────────────────
#> Variety      nitro       Mean    SE  Lower 95%  Upper 95%
#> ─────────────────────────────────────────────────────────
#> Golden Rain  0       80.00 a   9.11      60.70      99.30
#>              0.2     98.50 ab  9.11      79.20     117.80
#>              0.4    114.67 bc  9.11      95.37     133.96
#>              0.6    124.83 c   9.11     105.54     144.13
#> Marvellous   0       86.67 a   9.11      67.37     105.96
#>              0.2    108.50 b   9.11      89.20     127.80
#>              0.4    117.17 b   9.11      97.87     136.46
#>              0.6    126.83 b   9.11     107.54     146.13
#> Victory      0       71.50 a   9.11      52.20      90.80
#>              0.2     89.67 a   9.11      70.37     108.96
#>              0.4    110.83 b   9.11      91.54     130.13
#>              0.6    118.50 b   9.11      99.20     137.80
#> ─────────────────────────────────────────────────────────
#> Degrees of freedom of the means (Kenward-Roger): 16.1; of the pairs: 45.0.
#> SEs: Kenward-Roger adjusted.
#> Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' within each level of Variety (not evidence that they are equal).
#> SED: 7.68; LSD (5%, tukey): 20.50.
pm_publish(pm, layout = "long", digits = 1)
#> ───────────────────────────────────────────────────────────
#> nitro  Variety              Mean   SE  Lower 95%  Upper 95%
#> ───────────────────────────────────────────────────────────
#> 0      Golden Rain   80.0 ab      9.1       60.7       99.3
#> 0      Marvellous    86.7 abcd    9.1       67.4      106.0
#> 0      Victory       71.5 a       9.1       52.2       90.8
#> 0.2    Golden Rain   98.5 abcdef  9.1       79.2      117.8
#> 0.2    Marvellous   108.5 bcdef   9.1       89.2      127.8
#> 0.2    Victory       89.7 abce    9.1       70.4      109.0
#> 0.4    Golden Rain  114.7 cdef    9.1       95.4      134.0
#> 0.4    Marvellous   117.2 ef      9.1       97.9      136.5
#> 0.4    Victory      110.8 bcdef   9.1       91.5      130.1
#> 0.6    Golden Rain  124.8 f       9.1      105.5      144.1
#> 0.6    Marvellous   126.8 f       9.1      107.5      146.1
#> 0.6    Victory      118.5 df      9.1       99.2      137.8
#> ───────────────────────────────────────────────────────────
#> Degrees of freedom of the means (Kenward-Roger): 16.1; of the pairs: 30.2 to 45.0 (mean 34.3).
#> SEs: Kenward-Roger adjusted.
#> Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' (not evidence that they are equal).
#> SED: 7.7 to 9.7 (mean 9.2); LSD (5%, tukey): 26.5 to 34.3 (mean 32.2).
#> Note: 2 of 66 pairs are judged differently by the average LSD than by their own test (LSDs 26.5 to 34.3): use the p-values or pairs$lsd.
print(pm_publish(predictmeans(fm, "nitro", adj = "tukey")), letters = "column")
#> ────────────────────────────────────────────
#> nitro    Mean       SE  Lower 95%  Upper 95%
#> ────────────────────────────────────────────
#> 0       79.39  a  7.17      62.32      96.46
#> 0.2     98.89  b  7.17      81.82     115.96
#> 0.4    114.22  c  7.17      97.15     131.29
#> 0.6    123.39  c  7.17     106.32     140.46
#> ────────────────────────────────────────────
#> Each mean: averaged over Variety with equal weights.
#> Degrees of freedom of the means (Kenward-Roger): 6.8; of the pairs: 45.0.
#> SEs: Kenward-Roger adjusted.
#> Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' (not evidence that they are equal).
#> SED: 4.44; LSD (5%, tukey): 11.83.
format(pm_publish(predictmeans(fm, "nitro", adj = "tukey")), "latex")
#>  [1] "% needs \\usepackage{booktabs, multirow, graphicx, threeparttable}"                                                                
#>  [2] "\\begin{table}[htbp]"                                                                                                              
#>  [3] "\\centering"                                                                                                                       
#>  [4] "\\begin{threeparttable}"                                                                                                           
#>  [5] "\\begin{tabular}{lrrrr}"                                                                                                           
#>  [6] "\\toprule"                                                                                                                         
#>  [7] "nitro & Mean & SE & Lower 95\\% & Upper 95\\% \\\\"                                                                                
#>  [8] "\\midrule"                                                                                                                         
#>  [9] "0 & 79.39\\textsuperscript{a} & 7.17 & 62.32 & 96.46 \\\\"                                                                         
#> [10] "0.2 & 98.89\\textsuperscript{b} & 7.17 & 81.82 & 115.96 \\\\"                                                                      
#> [11] "0.4 & 114.22\\textsuperscript{c} & 7.17 & 97.15 & 131.29 \\\\"                                                                     
#> [12] "0.6 & 123.39\\textsuperscript{c} & 7.17 & 106.32 & 140.46 \\\\"                                                                    
#> [13] "\\bottomrule"                                                                                                                      
#> [14] "\\end{tabular}"                                                                                                                    
#> [15] "\\begin{tablenotes}[flushleft]\\footnotesize"                                                                                      
#> [16] "\\item Each mean: averaged over Variety with equal weights."                                                                       
#> [17] "\\item Degrees of freedom of the means (Kenward-Roger): 6.8; of the pairs: 45.0."                                                  
#> [18] "\\item SEs: Kenward-Roger adjusted."                                                                                               
#> [19] "\\item Means sharing a letter: no difference detected at the 5\\% level, p adjusted by 'tukey' (not evidence that they are equal)."
#> [20] "\\item SED: 4.44; LSD (5\\%, tukey): 11.83."                                                                                       
#> [21] "\\end{tablenotes}"                                                                                                                 
#> [22] "\\end{threeparttable}"                                                                                                             
#> [23] "\\end{table}"                                                                                                                      
```
