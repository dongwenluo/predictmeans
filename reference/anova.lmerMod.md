# ANOVA Tables for lmer and dwreml Fits with Kenward-Roger or Satterthwaite df

[`anova()`](https://rdrr.io/r/stats/anova.html) of a single `lmer` fit
(and of a gaussian
[`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
fit, `fit$semer`), or of a `dwreml` fit (ASReml-R syntax, any variance
structure), gives F tests with denominator degrees of freedom, computed
by the package's own code: Type III tests with Kenward-Roger df by
default, as SAS PROC MIXED `DDFM=KR`. This replaces the tables of
lmerTest, which predictmeans attached before 2.0. With several models,
`anova(m1, m2)` is lme4's likelihood ratio comparison, unchanged. The
method is registered when predictmeans is loaded (also by
`predictmeans::`), so from then on
[`anova()`](https://rdrr.io/r/stats/anova.html) of one `lmerMod` fit
gives this table in place of lme4's (no df, no p-values) for the whole
session; lme4's own table (sequential sums of squares, no df) stays
available as `lme4:::anova.merMod(fit)`.

## Usage

``` r
# S3 method for class 'dwreml'
anova(
  object,
  ...,
  type = c("III", "II", "I"),
  ddf = c("Kenward-Roger", "Satterthwaite", "KR-average", "residual"),
  type1_basis = c("design", "fitted"),
  advice = TRUE
)

# S3 method for class 'lmerMod'
anova(
  object,
  ...,
  type = c("III", "II", "I"),
  ddf = c("Kenward-Roger", "Satterthwaite", "KR-average", "lme4"),
  type1_basis = c("design", "fitted"),
  advice = TRUE
)
```

## Arguments

- object:

  An `lmer` fit (class `lmerMod`) or a `dwreml` fit.

- ...:

  `lmer`: other fitted models, then lme4's comparison of the models.
  `dwreml`: not used.

- type:

  `"III"` (default), `"II"` or `"I"`; also `3`, `2`, `1`.

- ddf:

  `"Kenward-Roger"` (default; adjusted covariance and scaled F, as SAS
  `DDFM=KR`), `"Satterthwaite"`, `"KR-average"` (F = Wald/numerator df
  from the unadjusted covariance, with Kenward-Roger df from the average
  information, as Genstat), `"lme4"` (`lmer` only) or `"residual"`
  (`dwreml` only).

- type1_basis:

  For `type = "I"`: `"design"` (default) builds the sequential
  hypotheses from \\X'X\\, as SAS and lmerTest; `"fitted"` from
  \\X'V^{-1}X\\, as Genstat's "sequentially adding terms".
  `type = "I", type1_basis = "fitted", ddf = "KR-average"` gives
  Genstat's Wald and F statistics, and `type = "II", ddf = "KR-average"`
  its "dropping individual terms". Genstat prints every term's Type II
  d.d.f. in its sequential table too; here each test has the d.d.f. of
  its own hypothesis.

- advice:

  Logical: add a note on the choice of type when the data are unbalanced
  or have empty cells (default `TRUE`).

## Value

An `anova` table: for each term the numerator df, the denominator df
(column heading names the method), the F value and its p-value. With
`advice = TRUE` a note on the type is kept in `attr(, "advice")` (read
it with
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)).

## Details

Type III hypotheses do not depend on the contrasts the model was fitted
with (sum-to-zero coding, as SAS Type 3). With empty cells (aliased
coefficients) each term is tested on the cells with data: an interaction
by its contrasts that use no empty cell (one df fewer per empty cell), a
main effect whose means average over empty cells on the cells its means
share, as
[`pm_joint`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md);
the table says so, and the intercept is not tested. A covariate, and its
interactions, are tested as with complete data where the data can
estimate the hypothesis, else the row is NA (two covariates that measure
the same thing); Type II are those of
[`car::Anova()`](https://rdrr.io/pkg/car/man/Anova.html); Type I
(sequential) are by default those of SAS (`HTYPE=1`) and lmerTest, built
from \\X'X\\, so they depend on the design only. Genstat's "sequentially
adding terms" builds them from \\X'V^{-1}X\\ (`type1_basis = "fitted"`):
each term after the earlier ones in the mixed model's own fit, with
parts that add up to the whole Wald statistic, but hypotheses that move
with the estimated variances. With unbalanced data the two can differ
for every term but the last. Kenward-Roger F tests use the adjusted
covariance of the fixed effects (`pbkrtest`'s, observed information); a
variance component estimated as zero is left out of the adjustment, as
in SAS. `ddf = "lme4"` gives lme4's own table (sums of squares and F
values without df or p-values).

With lmerTest attached,
[`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) is lmerTest's and its
fits are of class `lmerModLmerTest`: their
[`anova()`](https://rdrr.io/r/stats/anova.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) are lmerTest's
(Satterthwaite by default), and this method applies to fits of
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html). Everything
else in predictmeans works the same with either class.

## dwreml fits

The hypotheses are those of an `lmer` fit and the tables equal those of
`lmer` where it can fit the model; covariance and df are those of
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
for these fits: Kenward-Roger without its second-derivative term (SAS
`DDFM=KR(FIRSTORDER)`). dwreml's own `Wald()` gives chi-square tests,
too liberal in small trials; its statistics are `Df * F` with
`ddf = "KR-average"`: the sequential ones of
`type = "I", type1_basis = "fitted"`, the conditional ones of
`type = "II"`. `ddf = "residual"` skips the evaluations Kenward-Roger df
need: quick in a large trial, but the SEs are unadjusted and the tests
liberal. To compare the variance models of two fits with the same fixed
effects use `dwreml::lrt()`.

## Which type of test

With balanced data (equal numbers in all cells) Types I, II and III give
the same tests. With unbalanced data:

- Type I:

  sequential: each term adjusted for the terms before it, so the order
  in the formula matters. Use it when the order is meaningful, e.g. a
  block or a covariate to be removed first.

- Type II:

  each term adjusted for all terms that do not contain it (the principle
  of marginality). The most powerful tests of main effects when the
  interactions are negligible; with an interaction present the main
  effects are not well defined.

- Type III:

  each term adjusted for all others, testing equally weighted cell
  means; meaningful with an interaction present, and here independent of
  the model's contrasts. A covariate in an interaction makes the other
  terms be tested at covariate = 0: centre it.

With empty cells no type answers the question of a main effect over all
cells: Type III uses the cells with data (and says so). State the
comparisons of interest on the cell means instead, with
[`pm_joint`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
or
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).

## See also

[`anova.semireg`](https://dongwenluo.github.io/predictmeans/reference/anova.semireg.md),
[`pm_joint`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
[`df_term`](https://dongwenluo.github.io/predictmeans/reference/df_term.md),
[`permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)

## Examples

``` r
library(predictmeans)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
anova(fm)
#> Analysis of Deviance Table (Type III Wald F tests with Kenward-Roger df)
#> 
#> Response: yield
#>                     F Df Df.res   Pr(>F)    
#> (Intercept)   245.137  1      5 1.93e-05 ***
#> nitro          37.686  3     45 2.46e-12 ***
#> Variety         1.485  2     10    0.272    
#> nitro:Variety   0.303  6     45    0.932    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
anova(fm, ddf = "Satterthwaite")
#> Analysis of Deviance Table (Type III Wald F tests with Satterthwaite df)
#> 
#> Response: yield
#>                     F Df Df.res   Pr(>F)    
#> (Intercept)   245.137  1      5 1.93e-05 ***
#> nitro          37.686  3     45 2.46e-12 ***
#> Variety         1.485  2     10    0.272    
#> nitro:Variety   0.303  6     45    0.932    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
anova(fm, type = "I")
#> Type I Analysis of Variance Table with Kenward-Roger's method
#>               Sum Sq Mean Sq NumDF DenDF F value   Pr(>F)    
#> nitro          20021    6674     3    45  37.686 2.46e-12 ***
#> Variety          526     263     2    10   1.485    0.272    
#> nitro:Variety    322      54     6    45   0.303    0.932    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```
