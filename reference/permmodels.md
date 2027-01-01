# Permutation Tests of the Terms and Coefficients of a Model

Permutation t tests of the coefficients of the fixed effects and
permutation F (or chi-square) tests of the terms of a model fitted by
`aov`, `lm`, `glm`, `gls`, `lme`, `lmer`, `glmer`, `glmmTMB`, `mmrm`,
`gam` or
[`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md).
p-values are (b + 1)/(B + 1): b of the B permuted statistics at least as
large as the observed one. Results are the same for any `ncore`.

## Usage

``` r
permmodels(model, nperm=4999, type=c("I", "II", "III", 1, 2, 3), 
  test_statistic=c("Chisq", "F", "LR", "Wald"), exact=FALSE, data=NULL, ncore=1, seed,
  method=c("auto", "raw", "freedman-lane"), perms=NULL, refit=TRUE, robust=FALSE, ...)
```

## Arguments

- model:

  Model object returned by `aov`, `lm`, `glm`, `gls`, `lme`, `lmer`,
  `glmer`, `glmmTMB`,
  [`mmrm::mmrm`](https://openpharma.github.io/mmrm/latest-tag/reference/mmrm.html),
  `gam`, `bam`,
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
  [`semireg_tmb`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  or [`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html). For a
  `clmm`, each main-effect term of a variable applied to whole clusters
  (constant within the clusters of a random effect) is tested by
  re-randomising it: its values are relabelled among the clusters within
  strata (the other cluster-level variables, such as fixed blocks, and
  coarser random effects the clusters are nested in), the model refitted
  and its Wald chi-square compared. This is exact for the null
  hypothesis that the variable has no effect at all (main effect and
  interactions), whatever the within-cluster effects and cluster sizes.
  The clusters are those of the coarsest random effect within which the
  variable is constant; numeric covariates stay with their clusters.
  `perms` is refused and `exact` not used. When the allocations (one per
  relabelling of the values, which give the same statistic, for equal
  group sizes) are at most `nperm` all are used (exact p-values); refits
  that do not converge count as at least as extreme. A note gives, for
  each variable, the strata, the number of allocations and the smallest
  attainable p-value (6 clusters split 3/3: 20 allocations, p at least
  0.1); other terms get none. The result's attribute `"resampling"` is
  `"cluster randomisation"`. In a simulation with 6-12 clusters
  ([`dev/sim-clmm-few/`](https://github.com/dongwenluo/predictmeans/tree/main/dev/sim-clmm-few/))
  it held the level but was weak (power 11% where the inner-outer t test
  and
  [`bootmodels`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  had 31-34%; z tests rejected 9-11% of true nulls).
  [`bootmodels`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  tests every term, by a parametric bootstrap under the global null.

- nperm:

  The number of permutations. The default is 4999.

- type:

  The type of the tests: "I", "II" or "III" (or 1, 2, 3). Type III tests
  are those of sum-to-zero contrasts whatever contrasts the model was
  fitted with (as SAS Type 3);
  [`car::Anova()`](https://rdrr.io/pkg/car/man/Anova.html) gives them
  only for models fitted with such contrasts (with R's default treatment
  contrasts it tests each main effect at the first level of the other
  factors).

- test_statistic:

  The statistic of Type II and III tests with `method = "raw"`: F for
  `lm`; chi-square for `lme`, `gls` and `mmrm`; `"Chisq"` or `"F"` for
  `lmer`; `"LR"`, `"Wald"` or `"F"` for `glm`. Type I tests use F. A
  statistic the model does not have is replaced by the one it has, with
  a message; with `method = "freedman-lane"` the F (or t) statistics are
  permuted and a different `test_statistic` is ignored with a message.
  The F tests of an `lmer` model are Kenward-Roger F tests with the
  observed information of the variance parameters, as in the rest of
  predictmeans ([`car::Anova()`](https://rdrr.io/pkg/car/man/Anova.html)
  uses the expected information; the two agree for balanced data).

- exact:

  `TRUE`: `perms` holds every permutation the design allows (a complete
  enumeration), so p-values are the proportion of them with a statistic
  at least as large as the observed one. Otherwise (the default `FALSE`)
  the observed data count as one of the permutations: p = (b + 1)/(B +
  1), never 0. `exact = TRUE` without `perms`, or with repeated columns,
  is ignored with a warning; so is it when a refit fails (the
  enumeration is then incomplete).
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  with this result use it too: exact p-values, max-\|t\| adjustments and
  permutation limits.

- data:

  The data the model was fitted to, when they cannot be found from the
  model's call (e.g. after transforming variables outside the data).

- ...:

  Not used: `prt` and `fo` (before 2.0) stop with their 2.0 spelling.
  Nothing is printed during the call:
  [`print()`](https://rdrr.io/r/base/print.html) of the result shows the
  tables. A model whose formula is held in a variable (`lm(f, data)`;
  1.x's `fo`) is detected and refitted in this session only.

- ncore:

  Number of cores (default 1; before predictmeans 2.0: 3). Each
  permutation has its own seed, so the results do not depend on `ncore`.

- seed:

  A random number seed, for reproducible results; the user's random
  number stream is left as it was.

- method:

  How the data are permuted: `"freedman-lane"` or `"raw"`; `"auto"` (the
  default) chooses the more robust one for the model class, which is
  `"freedman-lane"` for every class at present. `"raw"` is the scheme of
  predictmeans 1.x. See Details.

- perms:

  Optional matrix of permutations to use instead of free ones, one row
  per observation used in the model and one column per permutation (e.g.
  from
  [`permindex`](https://dongwenluo.github.io/predictmeans/reference/permindex.md),
  for permutations within blocks or of whole plots); `nperm` is then its
  number of columns. Use `exact = TRUE` when its columns are all the
  permutations the design allows.

- refit:

  For `method = "freedman-lane"` with mixed models (`lmer`, `lme`,
  `gls`, `mmrm`, and `glmer`, `glmmTMB` through their working linear
  mixed model): refit the model to each permuted data set (the default),
  so the variance parameters are estimated again each time. `FALSE`
  holds the covariance of the data at the fit (no refits, much faster),
  which rejects too often when the variance parameters rest on few
  units. In a simulation (test of the whole-plot factor of a split plot,
  true null, 5% level) `refit = FALSE` rejected 8.6%, 7.2%, 6.0% and
  5.6% with 6, 12, 24 and 48 blocks (whole-plot error df 15, 33, 69 and
  141), and refits 5.0%, 6.2%, 5.4% and 4.6% (Kenward-Roger 4.6% to
  6.4%); at the 1% level `refit = FALSE` rejected up to 2.8%. So
  `refit = FALSE` suits a quick look, or a final test when the error df
  of the tested terms exceed about 100; otherwise keep the refits (for
  199 permutations of the split plot's three terms on one core: 8 s with
  6 blocks, 25 s with 48). For `mmrm` fits with an unstructured
  covariance (interaction of treatment and 4 visits, some visits
  missing) `refit = FALSE` rejected 19% and 14% with 14 and 24 subjects,
  refits 5.0% and 4.2%.

- robust:

  For `lm`, `aov` and `glm` models with `method = "freedman-lane"`:
  tests for error variances that are unequal while the model assumes
  them equal. The statistics are heteroscedasticity-robust (HC3
  sandwich) t and Wald F statistics (DiCiccio and Romano, 2017), and the
  signs of the reduced model's residuals are flipped at random instead
  of permuted (a wild bootstrap; Davidson and Flachaire, 2008), so each
  residual stays with its own unit and keeps its variance. In a
  simulation with group SDs 3, 1, 1 (2000 data sets per case) the usual
  and permutation F tests rejected 19-24% of true null hypotheses at the
  5% level, these tests 5-7% (normal errors) or about 9% (strongly
  skewed errors, against 11-14% for the HC3 F test), and 5.4% with equal
  variances. The tables show the robust statistics; pairs and contrasts
  from the result use them too (robust t, and confidence limits from
  robust standard errors). Type II tests match
  `car::Anova(model, type = "II", white.adjust = "hc3")`. Not with
  `perms`. The default is `FALSE`.

## Value

A list of class `"pm_permmodels"`: `COEFFICENTS` (permutation t tests of
the coefficients), `ANOVA` (permutation tests of the terms, of the
`type` asked for) and `permlist` (with `method = "raw"`: the
coefficients and covariance of each refit, for
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
and
[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)).
Values are stored rounded to 4 decimals; the notes give the smallest
attainable p-value, 1/(B + 1). Advice on the number of permutations is
kept in `attr(, "advice")`
([`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)).
With `method = "freedman-lane"`, `permlist` is `NULL` and the result has
a fourth component, `perm`: what is needed to test any comparison with
the same permutations. Give the whole result to
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
or
[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
(argument `permlist`) for Freedman-Lane p-values of pairwise comparisons
and contrasts. With `method = "raw"`, component `dist` keeps the
permuted statistics of each test. `autoplot()` draws them
([`autoplot_perm`](https://dongwenluo.github.io/predictmeans/reference/autoplot_perm.md)).
If refits fail, the number left out is in attribute `"failures"`; a
p-value is NA when no resample gave a statistic, and the call stops when
every refit fails (never p = 1 from failures alone).

## Which method

With `method = "auto"` (the default since predictmeans 2.0) the method
is chosen by model class from a simulation study
([`dev/permutation-plan.md`](https://github.com/dongwenluo/predictmeans/blob/main/dev/permutation-plan.md)):
at present Freedman-Lane for every class, the only one for `glmer` and
`glmmTMB` models. Use `method = "raw"` for the results of predictmeans
1.x.

Freedman-Lane matters when the model has a covariate with extreme values
(skewed, or with outliers) that is related to the tested term: permuting
the response then rejected 6 to 7% of true null hypotheses at the 5%
level, and Freedman-Lane 4 to 5% (Anderson and Legendre (1999) found the
same). In other designs the two agreed. For mixed models with such a
covariate the `"raw"` scheme was slightly liberal (6.3%); the
Satterthwaite F test (4.6%;
[`anova.lmerMod`](https://dongwenluo.github.io/predictmeans/reference/anova.lmerMod.md)
or
[`pm_joint`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md))
and `method = "freedman-lane"` (4.6%) kept the level.

## What is permuted

- `method = "raw"`:

  The response for `lm`, `aov` and `glm` models; for `gls`, `mmrm`,
  `lme` and `lmer` models the fitted values and the decorrelated
  residuals of the model together. Each permutation refits the model,
  and the refits are kept in `permlist`. The residuals are decorrelated
  with the symmetric square root of their covariance, so the results do
  not depend on the order of the data (predictmeans 1.x used the
  Cholesky factor, which made tests of terms that vary within blocks
  reject too often).

- `method = "freedman-lane"`, `lm` and `aov`:

  (Freedman and Lane, 1983) Each test has its own permutations: the
  residuals of the model without the tested term (for type I and II
  tests also without the terms that contain it; for a t test, without
  that coefficient) are permuted and added back to that model's fitted
  values, and the statistic is computed again. The statistics come from
  QR projections, so no model is refitted and it is fast; weights and
  offsets are allowed.

- `method = "freedman-lane"`, `lmer`, `lme`, `gls` and `mmrm`:

  With `refit = TRUE` (the default) the model without the tested term is
  fitted, its residuals are decorrelated with the symmetric square root
  of its covariance, permuted, correlated again and added to its fitted
  values, and the model is refitted to each permuted data set; the
  statistics are the model's Wald t and F statistics (unadjusted
  covariance). One set of refits serves a term and its coefficients;
  pairs and contrasts in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  get one set of refits for their family (the model with all the
  compared means equal).

  With `refit = FALSE` the covariance of the data, V, is fixed at the
  fitted model: the data and the design are decorrelated with the
  symmetric square root of V, so least squares on them gives the same
  statistics, and the permutations are done as for `lm`, without refits.
  That is much faster, but the permuted statistics then behave as if V
  were known, so comparisons whose error rests on few units rejected too
  many true null hypotheses in a simulation study (whole-plot factor of
  a split plot with 6 blocks: 8.6% at the 5% level, against 5.0% with
  refits; pairs of whole-plot means 6.2%).

- `method = "freedman-lane"`, GLMs and GLMMs:

  The model is first linearised at the fit (working response and working
  variances on the link scale, as in
  [`permlmer`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md));
  GLMMs are then treated as the working linear mixed model (weights from
  the working variances), refitted to each permuted working response
  when `refit = TRUE`. The t and F statistics are Wald statistics on the
  working scale with the dispersion estimated from the working
  residuals, so overdispersion affects them much less than
  likelihood-ratio tests (in a pilot study with overdispersed counts:
  8-10% against 35% at the 5% level).

- `gam` and `bam` (Freedman-Lane only):

  The smooths are written as the random effects they are, with the
  smoothing parameters fixed at the fit: their penalised part is in the
  covariance of the data, their straight line is in every reduced model.
  The tests are those of the parametric terms
  ([`anova()`](https://rdrr.io/r/stats/anova.html) of the fit tests the
  smooths), without refits, as with `refit = FALSE`. Comparisons between
  few groups of a `bs = "re"` term then reject too often, as above: fit
  those with `lmer` or
  [`semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md).

- `semireg` and `semireg_tmb`:

  As `lmer`, `glmer` and `glmmTMB`, the smooths being random effects
  whose variances (smoothing parameters) are estimated again in every
  refit. The tests are those of the fixed effects in
  [`anova()`](https://rdrr.io/r/stats/anova.html) of the fit, which also
  tests the smooths; the result cannot be given to
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  as `permlist`: use
  [`semipred`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)`(contr = )`
  for curves.

Type III tests are of the sum-to-zero hypotheses (as SAS), whatever the
contrasts of the fit.

For mixed models, GLMs and GLMMs the tables show these statistics and
the permutation p-values; type I tests are sequential in the GLS metric
(as [`anova()`](https://rdrr.io/r/stats/anova.html) of lme4 and nlme).
The result can be given to
[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
and
[`contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
as for `lm`.

## References

Davidson, R. and Flachaire, E. (2008). The wild bootstrap, tamed at
last. *Journal of Econometrics*, 146, 162-169.

DiCiccio, C. J. and Romano, J. P. (2017). Robust permutation tests for
correlation and regression coefficients. *Journal of the American
Statistical Association*, 112, 1211-1220.

Anderson, M. J. and Legendre, P. (1999). An empirical comparison of
permutation methods for tests of partial regression coefficients in a
linear model. *Journal of Statistical Computation and Simulation*, 62,
271-303.

Freedman, D. and Lane, D. (1983). A nonstochastic interpretation of
reported significance levels. *Journal of Business & Economic
Statistics*, 1, 292-298.

## See also

[`permlmer`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md),
[`permindex`](https://dongwenluo.github.io/predictmeans/reference/permindex.md),
[`permstats`](https://dongwenluo.github.io/predictmeans/reference/permstats.md),
[`permcombine`](https://dongwenluo.github.io/predictmeans/reference/permcombine.md),
[`bootmodels`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
[`advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

## Examples

``` r
library(predictmeans)
Oats$nitro <- factor(Oats$nitro)
fm <- lme(yield ~ nitro*Variety, random=~1|Block/Variety, data=Oats)
# fm <- lmer(yield ~ nitro*Variety+(1|Block/Variety), data=Oats)

# \donttest{
## Permutation test for model terms (99 permutations to keep the example
## quick; use the default or more in practice)
permlme <- permmodels(model=fm, nperm=99, ncore=1)

## Permutation test for multiple comparisons
predictmeans(model=fm, modelterm="nitro:Variety", atvar="Variety", adj="BH",
  permlist=permlme)
#> Predicted means for 'nitro:Variety' (lme model; df: permutation)
#> Confidence limits: 95% (the model's t limits of each mean; the permutation tests are of the comparisons)
#> 
#>      Variety nitro estimate std.error df conf.low conf.high group
#>  Golden Rain     0    80.00     9.107 NA    60.70      99.3   a  
#>  Golden Rain   0.2    98.50     9.107 NA    79.20     117.8    b 
#>  Golden Rain   0.4   114.67     9.107 NA    95.37     134.0    bc
#>  Golden Rain   0.6   124.83     9.107 NA   105.53     144.1     c
#>   Marvellous     0    86.67     9.107 NA    67.37     106.0   a  
#>   Marvellous   0.2   108.50     9.107 NA    89.20     127.8    b 
#>   Marvellous   0.4   117.17     9.107 NA    97.87     136.5    bc
#>   Marvellous   0.6   126.83     9.107 NA   107.53     146.1     c
#>      Victory     0    71.50     9.107 NA    52.20      90.8   a  
#>      Victory   0.2    89.67     9.107 NA    70.37     109.0    b 
#>      Victory   0.4   110.83     9.107 NA    91.54     130.1     c
#>      Victory   0.6   118.50     9.107 NA    99.20     137.8     c
#> 
#> 18 pairwise comparisons within each level of Variety; 13 with adjusted p < 0.05. summary() lists them.
#> SED: 7.683 (equal for all pairs)
#> LSD (5%, not adjusted): min 13.83, mean 16.57, max 19.54 (they differ: use each pair's p-value or LSD)
#> 'BH' is step-wise: no LSD goes with its adjusted p-values; compare the means by them.
#> p-values: permutation (99 permutations), adjusted by 'BH'.
#> Means sharing a letter: no difference detected at the 5% level within each level of Variety (not evidence that they are equal).

## Permutation test for specified contrasts
cm <- rbind(c(-1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
            c(0, 0, 1, 0, 0, 0, 0, -1, 0, 0, 0, 0))
contrastmeans(model=fm, modelterm="nitro:Variety", ctrmatrix=cm, permlist=permlme)
#> Contrasts of 'nitro:Variety' (95% limits; p.adj: none; 99 permutations)
#>    contrast estimate std.error df conf.low conf.high statistic p.value p.adj
#>  contrast 1    -8.50     9.715 NA   -27.68     10.68   -0.8749    0.38  0.38
#>  contrast 2   -45.67     9.715 NA   -68.24    -23.09   -4.7006    0.01  0.01

## The same by lmer, type II tests; refit = FALSE is much faster (no refits)
fm3 <- lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats)
permmodels(fm3, nperm = 99, type = "II", seed = 1, ncore = 1)
#> 
#> Coefficients of (fixed) effects:
#>                            Estimate Std. Error t value Perm_p_value
#> (Intercept)                 80.0000      9.107  8.7844             
#> nitro0.2                    18.5000      7.683  2.4079         0.02
#> nitro0.4                    34.6667      7.683  4.5122         0.01
#> nitro0.6                    44.8333      7.683  5.8354         0.01
#> VarietyMarvellous            6.6667      9.715  0.6862         0.57
#> VarietyVictory              -8.5000      9.715 -0.8749         0.43
#> nitro0.2:VarietyMarvellous   3.3333     10.865  0.3068         0.78
#> nitro0.4:VarietyMarvellous  -4.1667     10.865 -0.3835         0.71
#> nitro0.6:VarietyMarvellous  -4.6667     10.865 -0.4295         0.71
#> nitro0.2:VarietyVictory     -0.3333     10.865 -0.0307         0.99
#> nitro0.4:VarietyVictory      4.6667     10.865  0.4295         0.66
#> nitro0.6:VarietyVictory      2.1667     10.865  0.1994         0.92
#> 
#> Note: Perm_p_value of t test is obtained using ‘99’ Freedman-Lane permutations. The smallest attainable p-value is 1/(99 + 1) = 0.01.
#> 
#> ANOVA:
#> Type II F tests (Freedman-Lane permutations; the model refitted to each permuted data set)
#>               Df F value Perm_p_value
#> nitro          3 37.6857         0.01
#> Variety        2  1.4853         0.24
#> nitro:Variety  6  0.3028         0.93
#> 
#> Note: Perm_p_value of F test is obtained using ‘99’ Freedman-Lane permutations. The smallest attainable p-value is 1/(99 + 1) = 0.01.
#> 
#> Advice:
#> ! Only 99 resamples: p-values at the floor (0.01) only say 'as small as can
#>   be shown' (Monte Carlo SE about 0.022 at p = 0.05). Use nperm = 999 or
#>   more (4999 for reporting); 'seed' makes it reproducible.
#> 
permmodels(fm3, nperm = 999, type = "II", seed = 1, refit = FALSE)
#> 
#> Coefficients of (fixed) effects:
#>                            Estimate Std. Error t value Perm_p_value
#> (Intercept)                 80.0000      9.107  8.7844             
#> nitro0.2                    18.5000      7.683  2.4079        0.019
#> nitro0.4                    34.6667      7.683  4.5122        0.001
#> nitro0.6                    44.8333      7.683  5.8354        0.001
#> VarietyMarvellous            6.6667      9.715  0.6862        0.494
#> VarietyVictory              -8.5000      9.715 -0.8749        0.390
#> nitro0.2:VarietyMarvellous   3.3333     10.865  0.3068        0.753
#> nitro0.4:VarietyMarvellous  -4.1667     10.865 -0.3835        0.712
#> nitro0.6:VarietyMarvellous  -4.6667     10.865 -0.4295        0.654
#> nitro0.2:VarietyVictory     -0.3333     10.865 -0.0307        0.975
#> nitro0.4:VarietyVictory      4.6667     10.865  0.4295        0.688
#> nitro0.6:VarietyVictory      2.1667     10.865  0.1994        0.849
#> 
#> Note: Perm_p_value of t test is obtained using ‘999’ Freedman-Lane permutations. The smallest attainable p-value is 1/(999 + 1) = 0.001.
#> 
#> ANOVA:
#> Type II F tests with the covariance of the data fixed at the fitted model
#>               Df F value Perm_p_value
#> nitro          3 37.6857        0.001
#> Variety        2  1.4853        0.230
#> nitro:Variety  6  0.3028        0.939
#> 
#> Note: Perm_p_value of F test is obtained using ‘999’ Freedman-Lane permutations. The smallest attainable p-value is 1/(999 + 1) = 0.001.
#> 
# }

## Freedman-Lane permutations for a linear model with a covariate
mtcars$cyl <- factor(mtcars$cyl)
fm2 <- lm(mpg ~ wt + cyl, data = mtcars)
pfl <- permmodels(fm2, nperm = 999, type = "II", seed = 1, method = "freedman-lane")
## ... and for the pairwise comparisons of the cyl means
predictmeans(fm2, "cyl", permlist = pfl)$pairs
#>   contrast level1 level2 estimate std.error df   conf.low conf.high statistic
#> 1    4 - 6      4      6 4.255582  1.386073 NA  1.2624600  7.248705  3.070244
#> 2    4 - 8      4      8 6.070860  1.652288 NA  2.5872000  9.554519  3.674214
#> 3    6 - 8      6      8 1.815277  1.357634 NA -0.9896159  4.620170  1.337089
#>   p.value p.adj      lsd    p.method
#> 1   0.009 0.009 2.993122 permutation
#> 2   0.003 0.003 3.483660 permutation
#> 3   0.185 0.185 2.804893 permutation
## Robust (HC3) statistics, for error variances that differ between the cyl groups
permmodels(fm2, nperm = 999, type = "II", seed = 1, robust = TRUE)
#> 
#> Coefficients of (fixed) effects (robust standard errors):
#>             Estimate Robust SE t value Perm_p_value
#> (Intercept)   33.991    2.1414  15.873             
#> wt            -3.206    0.7548  -4.247        0.001
#> cyl6          -4.256    1.2893  -3.301        0.003
#> cyl8          -6.071    1.6077  -3.776        0.004
#> 
#> Note: Perm_p_value of robust t test is obtained using ‘999’ sign flips of the Freedman-Lane residuals (wild bootstrap). The smallest attainable p-value is 1/(999 + 1) = 0.001.
#> 
#> ANOVA:
#> Type II robust (HC3) Wald F tests (Freedman-Lane residuals, sign flips)
#>     Df F value Perm_p_value
#> wt   1  18.035        0.001
#> cyl  2   7.181        0.007
#> 
#> Note: Perm_p_value of robust F test is obtained using ‘999’ sign flips of the Freedman-Lane residuals (wild bootstrap). The smallest attainable p-value is 1/(999 + 1) = 0.001.
#> 
```
