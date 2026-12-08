# pm_publish(): tables for a paper (design, 2026-12-08)

The maintainer's review note (2026-12-08) and answers. A table set in type straight from a result, so no number is
copied by hand. Model and view are kept apart: how the table is stored never depends on how it is drawn.
Figures came first (step 0: `autoplot(letters = TRUE)`, forest plots, `pm_figure()`, `pm_save()`).

## Model: `pm_publish(x, ...)`, class `pm_publish`
A plain list. Every number is read from the result (`means`, `pairs`, `contrasts`, the tables of `anova()` and
`varcomp()`, `settings`, `attr(x, "advice")`); `pm_publish()` computes no statistic.
- `rows`: one row per table row. It holds:
  - the row headers (one column per header level, outer first);
  - `block` (outer group, for nested layouts);
  - `kind` (`"value"`, or `"summary"` for the SED/LSD rows of a wide table).
- `cols`: one row per column, with `key`, `label`, `role` (estimate, std.error, conf.low, conf.high, df, statistic,
  p.value, p.adj, sed, lsd, vcov, ...), `scale` (model / response) and `span` (a spanning header, e.g. the level
  of the column factor in a wide table).
- `cells`: `row`, `col`, `value` (unrounded), `letters` (on estimate cells only).
- `digits`: one per role, default 2 (`digits =` a number or a named vector; p-values 3, df 1).
- `notes`: `kind` and `text`. The kinds:
  - `scale`, `back_transform`, `df`, `letters`, `sed_lsd`, `adjustment`;
  - `observed_cells`, `not_estimable`;
  - `advice`, `user`.
  The texts are made in one helper per kind. The letters text is `pm_letters_note()`, shared with the plots.
- `caption`, `styling`: header labels and user notes set by the verbs (`pm_publish_header()`, ...).

## Layout of means (predictmeans)
- One factor: long (one row per mean; Mean, SE, limits).
- Two factors, no `atvar`: wide.
  - The first factor of `modelterm` goes down, the second across.
  - The cells hold the means with their letters, all on the model scale.
  - SED and LSD rows go under the means, as Genstat does: one value when the SEDs are equal, else min and max
    (with the mean in a note).
- `atvar` given: nested long.
  - The atvar factors, in the order given, are the outer row blocks.
  - The other factors, in `modelterm` order, are the inner rows.
  - The letters compare within a block, as the result does.
  - Examples: `"A:B:C"`, `atvar = "B"` gives B/(A:C); `atvar = c("C", "B")` gives (C:B)/A.
- Three or more factors without `atvar`: long.
- Back-transformed means: the long layout adds the response-scale mean and its limits, labelled as on the response
  scale. The SE, SED and LSD stay on the model scale, and a note says so.
- Robust:
  - No letters in the result (no comparisons asked for, or more than 100 means): no letters and no letter note,
    never empty letters.
  - A non-estimable mean prints as an en dash, with a note.
  - Means averaged over observed cells (column `over`) get a note naming them.
  - An unknown result stops with a clear message.

## Views: one grid, several renderers
`pm_publish_grid()` turns the model into text (rounding, en dash, `<0.001`, superscript or column letters, joined
or separate limits). It is the only place numbers become text. The views draw the grid and write nothing back:
- **text:** `print()` and `format(p, "text")`.
- **LaTeX:** `format(p, "latex")`.
  - booktabs, with `r` columns;
  - letters as `\textsuperscript{}`;
  - outer row blocks as `\multirow` + `\rotatebox`, or a `\multicolumn` group row with `\cmidrule` when the label
    is longer than its block;
  - notes in `threeparttable`'s `tablenotes`.
  - Packages needed: booktabs, multirow, graphicx, threeparttable.
- **Markdown:** `format(p, "markdown")`. A pandoc pipe table, letters as `^ab^`, notes as paragraphs under it, the
  caption as `Table: `.
- **knitr:** `knit_print()` gives LaTeX for a LaTeX target, else Markdown, so one chunk serves PDF and Word.
- **Word:** `as_flextable()` (flextable in Suggests).
  - horizontal rules only;
  - letters with `as_sup()`;
  - outer blocks merged and rotated;
  - notes in the footer.

siunitx `S` columns are not used: a number followed by superscript letters leaves its number parser (question 1
below), and decimal alignment is not worth a second code path now.

## Verbs (ideas from gtsummary's modify_*, inline_text, tbl_merge/tbl_stack; no dependency)
- `pm_publish_header()`, `pm_publish_note()`, `pm_publish_caption()`, `pm_publish_digits()`: change the styling,
  never a number.
- `pm_inline(p, level, "{estimate} ({conf.low}, {conf.high})")`: a number for the text, rounded as in the table.
- `pm_publish_merge()`: several responses side by side under spanning headers; the same rows are required.
- `pm_publish_stack()`: tables one above the other.

## Other results
- `contrastmeans()` and the pairs of `predictmeans()` (`table = "pairs"`): estimate, SE, df, limits, p (adjusted
  where the result adjusts; the limits say whether they are simultaneous).
- `semipred()` / `covariatemeans()`: the means at chosen covariate values (`at`). Only values on the result's grid
  are used: re-run the call with `at =` for others, never interpolated.
- `anova()` (the package's own tables: F, df, residual df, p).
- `varcomp()`: estimate, SE, limits.

## Questions for an outside check
1. Check: can siunitx S columns align a cell that holds a number followed by superscript letters (e.g.
   `12.3\textsuperscript{ab}`) without escaping it out of the number parser?
2. Check: does pandoc keep the notes under a Markdown pipe table when it converts to .docx?
3. Check: can a knitr knit_print method tell a LaTeX target from a Word target (`knitr::is_latex_output()`,
   `knitr::pandoc_to()`) in both R Markdown and Quarto?
4. Check: is one LSD per table misleading when the SEDs differ between pairs (unbalanced data), so the table must
   then show min/max LSDs or none?
5. Check: does `\multirow{n}{*}{\rotatebox{90}{label}}` put the rotated label in the middle of n rows that hold
   `\cmidrule`s or extra row spacing?
6. Check: can letter groups disagree with the adjusted pairwise p-values printed in the same table?
