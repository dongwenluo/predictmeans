# Draw a pm_publish Table

A
[`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
table drawn as plain text
([`print()`](https://rdrr.io/r/base/print.html), `format(x, "text")`),
LaTeX (`format(x, "latex")`: booktabs, multirow, graphicx and
threeparttable), Markdown for pandoc (`format(x, "markdown")`) or a
flextable for Word and PowerPoint (`flextable::as_flextable(x)`). In R
Markdown or Quarto a chunk that returns the table draws it as LaTeX for
a PDF and as Markdown otherwise.

## Usage

``` r
# S3 method for class 'pm_publish'
as_flextable(
  x,
  letters = c("superscript", "column"),
  ci = c("columns", "joined"),
  rotate = TRUE,
  decimal_mark = ".",
  font_size = 9,
  ...
)

# S3 method for class 'pm_publish'
knit_print(x, options = NULL, ...)

# S3 method for class 'pm_publish'
format(
  x,
  format = c("text", "latex", "markdown"),
  letters = c("superscript", "column"),
  ci = c("columns", "joined"),
  rotate = TRUE,
  decimal_mark = ".",
  ...
)

# S3 method for class 'pm_publish'
print(x, ...)
```

## Arguments

- x:

  A `pm_publish` table.

- letters:

  `"superscript"` (the default): the letters after each mean as
  superscripts; `"column"`: in a column of their own.

- ci:

  `"columns"` (the default): lower and upper limits in two columns;
  `"joined"`: one column "(lower, upper)".

- rotate:

  LaTeX and flextable: the labels of the outer row blocks (nested
  tables) run vertically along their block (`TRUE`, the default); LaTeX
  falls back to a group row when a label is longer than its block.

- decimal_mark:

  The decimal mark, `"."` or `","`.

- font_size:

  Font size in points of the Word table (the footer one point smaller).

- ...:

  Passed on to [`format()`](https://rdrr.io/r/base/format.html) from
  [`print()`](https://rdrr.io/r/base/print.html); not used otherwise.

- options:

  Chunk options (from knitr; not used).

- format:

  `"text"`, `"latex"` or `"markdown"`.

## Value

[`format()`](https://rdrr.io/r/base/format.html): a character vector
(lines). [`print()`](https://rdrr.io/r/base/print.html): `x`, invisibly.
`as_flextable()`: a `flextable`.

## See also

[`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)

## Examples

``` r
library(predictmeans)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
tab <- pm_publish(predictmeans(fm, "nitro", adj = "tukey"), caption = "Grain yield")
tab
#> Grain yield
#> ───────────────────────────────────────────
#> nitro      Mean    SE  Lower 95%  Upper 95%
#> ───────────────────────────────────────────
#> 0       79.39 a  7.17      62.32      96.46
#> 0.2     98.89 b  7.17      81.82     115.96
#> 0.4    114.22 c  7.17      97.15     131.29
#> 0.6    123.39 c  7.17     106.32     140.46
#> ───────────────────────────────────────────
#> Each mean: averaged over Variety with equal weights.
#> Degrees of freedom of the means (Kenward-Roger): 6.8; of the pairs: 45.0.
#> SEs: Kenward-Roger adjusted.
#> Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' (not evidence that they are equal).
#> SED: 4.44; LSD (5%, tukey): 11.83.
print(tab, letters = "column", ci = "joined")
#> Grain yield
#> ────────────────────────────────────────
#> nitro    Mean       SE            95% CI
#> ────────────────────────────────────────
#> 0       79.39  a  7.17    (62.32, 96.46)
#> 0.2     98.89  b  7.17   (81.82, 115.96)
#> 0.4    114.22  c  7.17   (97.15, 131.29)
#> 0.6    123.39  c  7.17  (106.32, 140.46)
#> ────────────────────────────────────────
#> Each mean: averaged over Variety with equal weights.
#> Degrees of freedom of the means (Kenward-Roger): 6.8; of the pairs: 45.0.
#> SEs: Kenward-Roger adjusted.
#> Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' (not evidence that they are equal).
#> SED: 4.44; LSD (5%, tukey): 11.83.
cat(format(tab, "latex"), sep = "\n")
#> % needs \usepackage{booktabs, multirow, graphicx, threeparttable}
#> \begin{table}[htbp]
#> \centering
#> \begin{threeparttable}
#> \caption{Grain yield}
#> \begin{tabular}{lrrrr}
#> \toprule
#> nitro & Mean & SE & Lower 95\% & Upper 95\% \\
#> \midrule
#> 0 & 79.39\textsuperscript{a} & 7.17 & 62.32 & 96.46 \\
#> 0.2 & 98.89\textsuperscript{b} & 7.17 & 81.82 & 115.96 \\
#> 0.4 & 114.22\textsuperscript{c} & 7.17 & 97.15 & 131.29 \\
#> 0.6 & 123.39\textsuperscript{c} & 7.17 & 106.32 & 140.46 \\
#> \bottomrule
#> \end{tabular}
#> \begin{tablenotes}[flushleft]\footnotesize
#> \item Each mean: averaged over Variety with equal weights.
#> \item Degrees of freedom of the means (Kenward-Roger): 6.8; of the pairs: 45.0.
#> \item SEs: Kenward-Roger adjusted.
#> \item Means sharing a letter: no difference detected at the 5\% level, p adjusted by 'tukey' (not evidence that they are equal).
#> \item SED: 4.44; LSD (5\%, tukey): 11.83.
#> \end{tablenotes}
#> \end{threeparttable}
#> \end{table}
cat(format(tab, "markdown"), sep = "\n")
#> | nitro | Mean | SE | Lower 95% | Upper 95% |
#> | :-- | --: | --: | --: | --: |
#> | 0 | 79.39^a^ | 7.17 | 62.32 | 96.46 |
#> | 0.2 | 98.89^b^ | 7.17 | 81.82 | 115.96 |
#> | 0.4 | 114.22^c^ | 7.17 | 97.15 | 131.29 |
#> | 0.6 | 123.39^c^ | 7.17 | 106.32 | 140.46 |
#> 
#> Table: Grain yield
#> 
#> Each mean: averaged over Variety with equal weights.\
#> Degrees of freedom of the means (Kenward-Roger): 6.8; of the pairs: 45.0.\
#> SEs: Kenward-Roger adjusted.\
#> Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' (not evidence that they are equal).\
#> SED: 4.44; LSD (5%, tukey): 11.83.
```
