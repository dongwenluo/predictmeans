# Publication Style, Theme, Figure Size and Saving

Figures from predictmeans (`autoplot()` of any result) or any other
ggplot2 plot, made ready for a journal:

- `pm_publish_style()` returns the style: text size (by default 9, 10
  and 11 pt for single, 1.5 and double column figures; one number for
  all, or sizes named by width, e.g. `c(single = 8, double = 10)`, the
  others kept) and font, the smallest text allowed, column widths, the
  tallest figure and the resolution. Change it for a session with
  `options(predictmeans.publish = list(base_size = 8, dpi = 1000))` or
  for one call through its arguments.

- `theme_publish()`: white, black axes, no grid, all text at one size.

- `pm_figure()` applies the theme, sets the letters and other text in
  the plot to the same size, takes the title, subtitle and caption out
  of the figure (a journal prints them in the figure legend; they are
  kept with the figure, and `pm_save()` prints them) and stores the
  print size. It fits the plot to that width: text at the style's size
  for the width, the legend on top of bar charts (in as many rows as
  needed) and on the right of other plots, letters wider than their bar
  read upright, x labels wider than their place at 45 degrees (90 when
  the ticks are close), room for the label of the LSD bar, and a message
  when the panel titles are cut.

- `pm_save()` writes TIFF, PNG, PDF, EPS or SVG at the print size and
  resolution, and reports the size, resolution and smallest text.

## Usage

``` r
pm_publish_style(...)

theme_publish(base_size = NULL, family = NULL, grid = NULL, legend = NULL)

pm_figure(
  p,
  width = "single",
  height = NULL,
  grid = NULL,
  legend = NULL,
  text = c("legend", "keep")
)

pm_save(plot, file, width = NULL, height = NULL, dpi = NULL, quiet = FALSE)
```

## Arguments

- ...:

  For `pm_publish_style()`: settings that replace those of the style for
  this call (`base_size`, `family`, `min_pt`, `line_pt`, `single`,
  `onehalf`, `double`, `max_height`, `dpi`, `grid`, `legend`). Not used
  otherwise.

- base_size, family:

  Text size (pt) and font family; the style's by default (its
  single-column size for `theme_publish()`).

- grid:

  `"none"`, `"y"` (light lines across) or `"xy"`.

- legend:

  `"auto"` (the default): on top for bar charts (`pm_figure()` sets the
  keys in as many rows as the width needs), on the right for other
  plots; or `"top"`, `"bottom"`, `"right"`, `"none"`.

- p, plot:

  A `ggplot` object.

- width:

  `"single"`, `"onehalf"` or `"double"` (column widths of the style), or
  a width in mm.

- height:

  Height in mm; by default 3/4 of the width (cut to the style's
  `max_height`).

- text:

  `"legend"` (the default): the title, subtitle and caption leave the
  figure for its legend; `"keep"`: they stay in it.

- file:

  File name; the type is taken from its extension (`.tiff`, `.tif`,
  `.png`, `.pdf`, `.eps`, `.svg`).

- dpi:

  Resolution of TIFF and PNG files; the style's by default.

- quiet:

  `TRUE`: no report.

## Value

`pm_publish_style()`: a list. `theme_publish()`: a ggplot2 theme.
`pm_figure()`: the plot, with attribute `"pm_figure"` (width, height,
the legend text). `pm_save()`: invisibly, a list with the file, its size
in mm and its resolution.

## See also

[`autoplot.predictmeans`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md),
[`autoplot_forest`](https://dongwenluo.github.io/predictmeans/reference/autoplot_forest.md)

## Examples

``` r
library(predictmeans)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
pm <- predictmeans(fm, "nitro", adj = "tukey")
fig <- pm_figure(ggplot2::autoplot(pm, type = "bar", letters = TRUE))
fig

pm_save(fig, file.path(tempdir(), "Fig1.pdf"))
#> Saved Fig1.pdf: 85 x 64 mm (vector); smallest text 9 pt.
#> For the figure legend: Means of yield for 'nitro'. Bars sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' (not evidence that they are equal); the vertical bar is the average LSD (5%, tukey) of those pairs
```
