# Change, Quote and Combine Publication Tables

Small functions that change how a
[`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
table is shown and return the table, so they can be piped; none of them
changes a number. `pm_inline()` gives one number (or a few) of the table
for the running text, written exactly as the table writes it.
`pm_publish_merge()` puts tables of several responses side by side under
spanning headers; `pm_publish_stack()` puts tables one above the other.

## Usage

``` r
pm_publish_header(x, ...)

pm_publish_note(x, ..., drop = NULL)

pm_publish_caption(x, caption)

pm_publish_digits(x, ...)

pm_inline(
  x,
  row,
  pattern = "{estimate} ({conf.low}, {conf.high})",
  col = NULL,
  decimal_mark = "."
)

pm_publish_merge(tables)

pm_publish_stack(tables)
```

## Arguments

- x:

  A `pm_publish` table.

- ...:

  `pm_publish_header()`: new labels, named by column key or role
  (`estimate = "Yield (t/ha)"`); the keys and roles are in `x$cols`.
  `pm_publish_note()`: notes to add (strings). `pm_publish_digits()`:
  decimals by role (`estimate = 1, p.value = 4`).

- drop:

  Kinds of notes to leave out (`x$notes$kind`, e.g. `"sed_lsd"`;
  `"user"` for notes added before).

- caption:

  The caption (one string), or `NULL` for none.

- row:

  The row: its labels in the order of the row headers
  (`c("Golden Rain", "0.2")`), or one string with them joined by `":"`.

- pattern:

  The text, with column keys or roles in braces: `{estimate}`,
  `{std.error}`, `{conf.low}`, `{conf.high}`, `{p.value}`, `{df}`,
  `{letters}`, or a key such as `{rest}`.

- col:

  Which column when a role is in several: its label, key, spanning
  header or scale (`"model"`, `"response"`); in a wide table the level
  across (`"Marvellous"`).

- decimal_mark:

  The decimal mark.

- tables:

  A named list of `pm_publish` tables. Merged: the same rows; the names
  become the spanning headers. Stacked: the same columns; the names
  become row groups.

## Value

`pm_inline()`: a string; the others: a `pm_publish` table.

## Details

Notes found in every table of a merge or stack are kept once; the others
start with the table's name. Each table keeps its own digits.

## See also

[`pm_publish`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md),
[`pm_publish_views`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_views.md)

## Examples

``` r
oats <- transform(as.data.frame(nlme::Oats), nitro = factor(nitro))
fm <- lm(yield ~ nitro * Variety + Block, data = oats)
tb <- pm_publish(predictmeans(fm, "nitro", adj = "tukey"))
tb <- pm_publish_header(tb, estimate = "Yield (bushels/acre)")
tb <- pm_publish_caption(tb, "Table 1. Grain yield by nitrogen rate.")
tb <- pm_publish_note(tb, "Split-plot trial, 6 blocks.", drop = "df")
pm_publish_digits(tb, estimate = 1)
#> Table 1. Grain yield by nitrogen rate.
#> ───────────────────────────────────────────────────────
#> nitro  Yield (bushels/acre)    SE  Lower 95%  Upper 95%
#> ───────────────────────────────────────────────────────
#> 0                    79.4 a  3.76      71.86      86.92
#> 0.2                  98.9 b  3.76      91.36     106.42
#> 0.4                 114.2 c  3.76     106.69     121.75
#> 0.6                 123.4 c  3.76     115.86     130.92
#> ───────────────────────────────────────────────────────
#> Each mean: averaged over Variety, Block with equal weights.
#> Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' (not evidence that they are equal).
#> SED: 5.31; LSD (5%, tukey): 14.08.
#> Split-plot trial, 6 blocks.
pm_inline(tb, "0.6", "{estimate} (95% CI {conf.low} to {conf.high})")
#> [1] "123.39 (95% CI 115.86 to 130.92)"
```
