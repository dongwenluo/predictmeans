# Tables for a Paper

`pm_publish()` turns a result into a table for a paper or report,
typeset for LaTeX/PDF, Word (through flextable or Markdown) or the
console, so no number is copied by hand. Every number is read from the
result (its `means`, `pairs`, `contrasts`, or the table of
[`anova()`](https://rdrr.io/r/stats/anova.html) or
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md));
nothing is computed again, so the table always agrees with
[`print()`](https://rdrr.io/r/base/print.html) and `tidy()`. The notes
under the table say what the numbers are (scale, df method, letters,
SED/LSD, back-transformation) and carry the cautions of
[`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md).

The object holds the content only (numbers, roles, headers, notes); how
it looks is decided when it is drawn:
[`print()`](https://rdrr.io/r/base/print.html) (plain text),
`format(x, "latex")`, `format(x, "markdown")`,
`flextable::as_flextable(x)` (Word, PowerPoint), and in R Markdown or
Quarto a chunk that returns the table gives LaTeX for a PDF and Markdown
otherwise.

## Usage

``` r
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
  or an [`anova()`](https://rdrr.io/r/stats/anova.html) table (of a
  model fitted with lme4: the package's own table).

- digits:

  Decimals: one number for all estimates (2 by default; p-values have 3,
  df 1), or a named vector by role, e.g.
  `c(estimate = 1, std.error = 2, p.value = 4)`. The numbers are stored
  unrounded; the views round them.

- caption:

  The caption (title) of the table.

- ...:

  Not used.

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
  fit `"fixed"` or `"smooth"`.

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
  factors long. `"long"` or `"wide"` force one (wide needs two factors).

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
numbers in the text),
[`pm_figure`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
(figures)

## Examples

``` r
library(predictmeans)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
pm <- predictmeans(fm, "nitro:Variety", adj = "tukey")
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
#> Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' (not evidence that they are equal).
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
#> Degrees of freedom of the means (Kenward-Roger): 6.8; of the pairs: 45.0.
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
#> [16] "\\item Degrees of freedom of the means (Kenward-Roger): 6.8; of the pairs: 45.0."                                                  
#> [17] "\\item Means sharing a letter: no difference detected at the 5\\% level, p adjusted by 'tukey' (not evidence that they are equal)."
#> [18] "\\item SED: 4.44; LSD (5\\%, tukey): 11.83."                                                                                       
#> [19] "\\end{tablenotes}"                                                                                                                 
#> [20] "\\end{threeparttable}"                                                                                                             
#> [21] "\\end{table}"                                                                                                                      
```
