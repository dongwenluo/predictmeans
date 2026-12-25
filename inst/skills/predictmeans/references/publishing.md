# Tables and figures for a paper

## Tables

```r
pm <- predictmeans(fm, "nitro:Variety", adj = "tukey")
summary(pm)
tb <- pm_publish(pm)                  # two factors: wide (Genstat-style); with atvar: nested
tb                                    # plain text
format(tb, "latex"); format(tb, "markdown")
flextable::as_flextable(tb)           # Word, PowerPoint (flextable in Suggests)
pm_inline(pm_publish(predictmeans(fm, "nitro", adj = "tukey")), "0.2",
          "{estimate} ({conf.low}, {conf.high})")   # numbers in the text: "98.89 (81.82, 115.96)"
```

- `pm_publish()` takes results of `predictmeans()`, `contrastmeans()`, `covariatemeans()`/`semipred()` (give
  `at` covariate values), `pm_slopes()`, `pm_joint()`, `se_ranef()`, `permmodels()`/`bootmodels()`, `varcomp()`,
  `heritability()`, `R2_model()` (percent), `anova()` of lme4 and semireg fits, and `pm_equation()`. It recomputes nothing: numbers are the
  result's, stored unrounded.
- Arguments: `table` (`"means"`, `"pairs"`, `"probs"`, `"slopes"`, ...), `layout` (`"auto"`, `"long"`,
  `"wide"`), `digits` (one number or by role, e.g. `c(estimate = 1, p.value = 4)`), `caption`.
- Notes under the table give the scale, df method, letters, SED/LSD, back-transformation and every `advice()`
  caution. Keep them.
- Letters are superscripts; `print(tb, letters = "column")` for a column.
- Change a table: `pm_publish_header()`, `pm_publish_digits()`, `pm_publish_caption()`, `pm_publish_note()`;
  combine: `pm_publish_merge()` (same rows), `pm_publish_stack()`; look: `pm_publish_style()`.
- In R Markdown or Quarto a chunk that returns the table gives LaTeX for PDF and Markdown otherwise; a chunk that
  returns a result shows its `pm_publish()` tables (`options(predictmeans.knit = "console")`: the console view).

## The model as equations

```r
pm_equation(fm)                        # symbols, what each index and effect is, distributions, constraints
pm_equation(fm, type = "fitted")       # the estimates and variance components
pm_publish(pm_equation(fv, type = "by"))   # one regression line per level, each coefficient with SE and df
```

- For the methods section; prints as text, as LaTeX or Word equations in R Markdown and Quarto.

## Figures

```r
p <- ggplot2::autoplot(pm, type = "bar", letters = TRUE)   # letters: bar charts only, one average LSD bar
pm_figure(p, width = "single")                              # journal size, text and legend fitted
pm_save(pm_figure(p), "fig1.tiff")                         # type from the extension
```

- `pm_figure(width = "single" | "onehalf" | "double" | mm)`; `theme_publish()` for other ggplots.
- `autoplot()` also exists for `pm_slopes()`, `se_ranef()` (caterpillar), `pm_fa()` (biplot, `"pve"`,
  `"stability"`), permutation/bootstrap results, curves, and forest plots of pairs and contrasts.
