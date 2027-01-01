# Changelog

## predictmeans (development version)

### Changes that affect results

- **`permmodels(type = "III")` tested the wrong hypothesis for terms in
  a higher interaction** (main effects in `A*B`, `A:B` in `A*B*C`, the
  slope `x` in `A*x`; also in 2.0.2), with the default method and the
  default treatment contrasts: the table showed the F of the Type III
  test, but the permutation p-value belonged to the test at the first
  level of the other factor (an example: 0.136 instead of 0.027). With
  `robust = TRUE`, and in `glm`, `lmer`, `glmer`, `lme`, `gls` and
  `glmmTMB` fits, the F was that of the other test too. Fits with
  sum-to-zero contrasts, Type I and II tests, interactions of the
  highest order and pairs of means were right. Rerun such analyses.

- **[`MASS::glmmPQL()`](https://rdrr.io/pkg/MASS/man/glmmPQL.html)
  fits**: comparisons had thousands of residual df (3123 in an example
  with 96 plots); now inner-outer df as for
  [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) (82, as
  `summary(fit)`), the standard errors of `summary(fit)` (until now 4%
  smaller) and means back-transformed to the scale of the response.
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  gives the right SE of the dispersion. Functions that refit the model
  stop with a message: PQL has no likelihood.

- **`ordinal::clmm(link = "cloglog")` with one random term fits the
  `"loglog"` model**, and the other way round (a fault of ordinal
  2026.7.26; `clm()` and fits with two random terms are right). Class
  probabilities and equations of such fits used the link named in the
  call and were wrong. They now use the link that was fitted, and the
  advice `clmm_link_swapped` says so.

- **[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  of `glmmTMB` fits** was about 0 for `betabinomial`, `ordbeta` and
  zero-inflated `nbinom2` fits, wrong or NA with a dispersion model, and
  failed for eight other families. It now uses the variance of each
  family, row by row, and stops for those without one on the link scale.
  A gaussian fit with a log link now has its residual variance on that
  scale (0.27 where it gave 0.14 in an example).

- **[`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  of [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) fits with a
  dispersion** (`Gamma`, gaussian with a log link) counted the
  dispersion twice: a total of 70% where `glmmTMB()` and now
  predictmeans give 57 to 59%, with one random term larger than all
  random terms together. Variances of
  [`cs()`](https://paulbuerkner.com/brms/reference/cs.html) and `ar1()`
  terms of such fits were too small by the dispersion. Poisson, binomial
  and negative binomial fits were right.

- **`glmmTMB` fits with the `ordinal()` family**: every standard error
  was NA. They now give what
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) gives:
  latent means, comparisons and class probabilities
  (`mean_type = "prob"`).

- **[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  and
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)**:
  the quantile residuals of zero-inflated `glmmTMB` fits left out the
  extra zeros, and those of `nbinom2` fits with a dispersion model were
  missing; both are right now, and `nbinom1`, `nbinom12` and
  [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) negative binomial
  fits have quantile residuals too.
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  no longer tests residuals of counts for normality when they are not
  normal by design (quasi, GEE, hurdle fits), and flags their outliers
  by the skewed tail of a count (false alarms in 0 to 4% of simulated
  data sets; the limit of 3 gave up to 76%). It tests interactions in
  [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html),
  [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html),
  [`rq()`](https://rdrr.io/pkg/quantreg/man/rq.html) and other classes
  by the Type III hypothesis, where it said that there was “no estimable
  effect”.

- `anova(type = "I", type1_basis = "fitted")` lost digits with a
  covariate far from 0 (F values 0.1% off with raw years) and stopped
  with an error for values near 20000. Both are corrected.

- [`MASS::rlm()`](https://rdrr.io/pkg/MASS/man/rlm.html) fits:
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  printed the p-values of least squares beside the robust t values, and
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  an R2 without a robust definition; these functions now stop and say
  so, as for the `$gam` part of
  [`gamm()`](https://rdrr.io/pkg/mgcv/man/gamm.html) and `gamm4()` fits
  (use `$lme` or `$mer`).
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  names a `glmmTMB` covariance structure that
  [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) does not have, and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  and
  [`pm_data()`](https://dongwenluo.github.io/predictmeans/reference/pm_data.md)
  work on [`gee::gee()`](https://rdrr.io/pkg/gee/man/gee.html) fits.

- **[`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md):
  the SEs and limits of random effects (BLUPs) and of their predicted
  values now allow for the estimated variance parameters** in REML fits
  of `lmer`, `lme`, gaussian
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and `dwreml`: the first-order Kenward-Roger rule of the means, with t
  limits (new columns `df`, `prediction.df`). The effects do not change.
  Until now the variances were taken as known, and the 95% limits were
  too short: in simulated trials they covered 86 to 89% with 4 or 6
  blocks and 82 to 85% with random slopes of 10 subjects, now 95 to 98%
  (fits with a variance estimated as zero, whose limits are 0 to 0, not
  counted). With many levels little changes (100 genotypes: 3% wider).
  `vcov_adjust = FALSE` gives the earlier numbers (SAS `Std Err Pred`
  without `DDFM=KR`), `type = "conditional"` those of 1.x. ML fits,
  `glmer` and `glmmTMB` fits are as before.

- **Default changed: [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html),
  [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) and `scam()` fits
  with random effects** (`s(g, bs = "re")`, `bs = "fs"`) now get
  Satterthwaite df, one for each mean and comparison, in every function.
  The residual df used before (as in mgcv and emmeans; z tests for
  counts and binary data) are far too many when a comparison rests on a
  few blocks or whole plots: with 4 blocks 9 to 11% of true null
  hypotheses of a whole-plot treatment were rejected at 5%, now 4 to 7%.
  Estimates and standard errors are unchanged, and so are fits without
  random effects. `df_method = "residual"` gives the residual df; the
  advice `gam_residual_df` then says when they matter.

- **Covariates far from 0 (raw years such as 2021) or in large or small
  units** gave wrong standard errors in some model classes, without a
  word (also in 2.0.2). The same model on the centred covariate was
  right. Now both give the same:

  - [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html): lme4’s own
    covariance is wrong there (in an example with years 2016 to 2023 the
    SE of a slope was half of the right one, those of pairs of means off
    by up to 6%); predictmeans now computes it accurately itself.
  - [`aov()`](https://rdrr.io/r/stats/aov.html) with `Error()`: the part
    of the covariate between the blocks was lost, so SEs of means and
    pairs were too large.
  - `glmmTMB()`: its covariance is wrong with a covariate in hundreds or
    thousands (SEs of slopes half or double the right ones); recomputed
    from its exact gradients.
  - `polr()`: SEs then come from the exact information (its own were
    wrong by any factor), also with `model = FALSE` and with a term that
    `polr()` drops. Without the data (removed since) predictmeans stops.
  - `polr()`, [`multinom()`](https://rdrr.io/pkg/mgcv/man/multinom.html)
    and `glmmTMB()` can also stop short of the maximum there: the advice
    `optimum_not_reached` now says so, by how much, and to centre the
    covariate.
  - `clmm()`: its standard errors cannot be repaired; predictmeans stops
    and says to centre the covariate.
  - [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
    of [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) fits: the
    SEs and z values of the coefficients were lme4’s.
  - [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
    of `glmmTMB()` fits: SEs were a few percent off.
  - [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    of [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
    `glmmTMB()` fits warns there (its refits can stop short and give
    wrong distances, mostly too large), and
    [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
    of a [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) fit
    says that the test of a term such as `A:year` depends on the origin.

- **[`multinom()`](https://rdrr.io/pkg/mgcv/man/multinom.html) fits with
  several covariates of different size could have standard errors far
  too small** (also in 2.0.2), with ordinary covariates too: nnet’s
  covariance leaves out directions of small information. In an example
  with a temperature, a moisture between 0.1 and 0.16 and a rare class,
  SEs were half or a sixtieth of the right ones. predictmeans now
  inverts the whole information, in every function. Other fits are
  unchanged.

- [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
  of GEE fits (`geeglm()`) uses the model-based covariance of the
  coefficients (Preisser and Qaqish 1996). The robust one is singular,
  or nearly, with few clusters: distances of 12,000, or negative ones.

- [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
  warns when some of its refits fail and says why; until now their
  distances were NA without a word. `glmmTMB()` fits whose dispersion
  runs far beyond its limit (no overdispersion) could have standard
  errors a few percent off, from rounding error in glmmTMB’s covariance;
  where its search stopped far from the maximum they are now those given
  the variance estimates, and the advice says so. A variance of a
  [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) or `glmmTMB()`
  fit that the search leaves at 1e-15 instead of 0 counts as zero in
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md),
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  their advice and
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  (below a millionth of the residual variance on the link scale), in
  every family. A `glmmTMB()` fit that stopped short of its maximum is
  named by every function that shows its variances, and
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  of a fit with raw years keeps the SEs of the other variances when one
  is 0. Standard errors that may be wrong because of a covariate far
  from 0 are named in the advice of every result (`vcov_far_covariate`),
  not only in a message the first time.

- Small corrections:
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  gives the Box-Cox line also for
  [`lm()`](https://rdrr.io/r/stats/lm.html) fits whose weights are all
  equal, and its spread test no longer ranks the rounding errors of
  residuals that are 0
  ([`quantreg::rq()`](https://rdrr.io/pkg/quantreg/man/rq.html));
  [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  shows the offset of a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit by its own name.

- [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  of [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) fits with prior
  `weights` simulated every observation with the same variance (lme4’s
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) ignores the
  weights), so its p-values were wrong when the weights differ. They are
  now drawn with variance sigma^2/w. The same for the envelope of
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
  and the bootstrap of
  [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md).

- Tests of the smooths and random effects of binomial
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits with a `cbind(successes, failures)` response, and of
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits of proportions with the trials as `weights`, were wrong
  ([`anova()`](https://rdrr.io/r/stats/anova.html),
  `varcomp(test = TRUE)`): the model without the term was fitted with
  the wrong number of trials, so p-values were near 0
  ([`cbind()`](https://rdrr.io/r/base/cbind.html)) or 1 (proportions)
  whatever the data. The other two ways to write the response were
  right; now all four agree.

- Permutation tests of mixed models refitted to each permuted data set
  ([`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  and
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  with its `permlist`): a statistic equal to the observed one could
  count as smaller, because the optimiser stops at slightly different
  points. Statistics within 0.1% of the observed one now count as equal.
  This matters with few distinct permutations; otherwise p-values change
  by less than 0.001.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits (gaussian): SEs of curves with `unconditional = TRUE`, and
  Satterthwaite df and variance component SEs of fits with random
  slopes, could now and then be wrong by any amount without a word
  (seen: SEs of 5.9 instead of 0.85; also in 2.0.2). lme4’s stored
  deviance function read memory that R (seen in 4.4) had given to
  another object. Estimates and ordinary SEs do not use it. If you used
  one of these with R 4.4, rerun it.

- `semipred(band = "simultaneous")`: `p.adj` is now below 0.05 exactly
  where the band leaves out 0. The p-value counted the 10,000 simulated
  draws, the band’s critical value lies between two of them, so a
  p-value very close to 0.05 could contradict the band (also in 2.0.2).
  The bands do not change; the p-values change by less than 0.0001.

- [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  and
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  of `glmmTMB()` fits of proportions with the trials as `weights` took
  every proportion as one trial: wrong quantile residuals, and with them
  the checks of outliers, normality and equal variances. They now equal
  those of the same fit with
  [`cbind()`](https://rdrr.io/r/base/cbind.html).

- [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  of `glmmTMB()` fits of proportions with the trials as `weights`
  counted the trials twice in the refits, so its p-values were wrong;
  they now equal those of the
  [`cbind()`](https://rdrr.io/r/base/cbind.html) form.

- The mixed model inside a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  or
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fit (`fit$semer`) is no longer refitted from its formula, which holds
  only the names of the smooths: `CookD(fit$semer)`,
  `bootmodels(fit$semer)` and
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
  lost the smooths without a word and now stop and say what to use (the
  fit itself, see New features). `simulate(fit$semer)` of a gaussian fit
  had the same fault and now draws from the fitted model.

- [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  of `gam` and `bam` fits treated the smooth’s coefficients as fixed
  effects, so tests of the parametric terms were far too conservative or
  without any meaning. The smooths are now random effects with the fit’s
  smoothing parameters: with `s(g, bs = "re")` the results are those of
  `lmer(... + (1 | g), refit = FALSE)`. Fits that cannot be written so
  (`paraPen`, `min.sp`, correlated errors, several linear predictors)
  stop.

- **Type III tests with a logical variable** (`y ~ A * treated`,
  `treated` `TRUE`/`FALSE`; also in 2.0.2): it was taken as a covariate,
  so the other factors were tested at `FALSE` instead of over both
  levels. A logical now gives the results of `factor(treated)` in every
  test and check, and works in `gam` and `scam` fits (it stopped).

- Type III tests with empty cells or aliased coefficients: covariates
  are now tested (they were NA), and, when a covariate is in an
  interaction, the factors are tested at covariate = 0 as in every other
  fit (they were tested at its mean).

- `varcomp(test = TRUE)`: the covariance of an intercept and the slopes
  of a factor, `(A | Block)` in `lmer`, `glmer` and `semireg` fits,
  always had LRT 0 and p = 1, because lme4’s `||` does not separate the
  levels of a factor. The reduced model is now fitted with independent
  terms.

- GEE and survey fits (`geeglm`, `gee`, `svyglm`):
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  gives the dispersion of the fit’s own summary with its SE (for
  `svyglm` it was divided by the design df: 22.3 instead of 0.53 in an
  example); `bias_adjust = TRUE` with a transformed response used the
  square of the variance for `svyglm`;
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  tests interactions with the robust or design-based covariance (F with
  the design df, as
  [`survey::regTermTest()`](https://rdrr.io/pkg/survey/man/regTermTest.html)),
  not by a likelihood ratio, and its residuals are not weighted by the
  sampling weights.
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  and, for GEE fits,
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  and
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  stop with a message.

- Limits on the response scale are no longer estimate ± t SE (the delta
  method, as in emmeans). A difference or contrast of back-transformed
  means gets profile limits: its smallest and largest value over the
  confidence region of the means on the model scale. For a pair they
  leave out 0 exactly when the model-scale test is significant, so a
  risk difference and its odds ratio agree (not with
  `average = "response"`, another quantity, nor when the pair has a
  `response.df`, nor for a back-transformation that rises and falls). In
  simulations the old 95% limits missed on one side in up to 6% (log
  scale, 4 per group) or 8% (correlated logits) of data sets instead of
  2.5%; the new ones 2 to 3% in nearly all cases, at most 4%
  (`dev/sim-response-limits/`). A mean with `average = "response"` gets
  its limits on the link scale, so they stay inside the range (a
  probability above 0), and in mixed models the df of that average
  (`response.df`), not those of the link-scale mean. Equivalence and
  non-inferiority tests with `equivalence_scale = "response"` use the
  same limits: with few events the delta-method test rejected up to 10%
  at the 5% level, this one 5%. The SEs are unchanged. Also for
  `covariatemeans(contr = )` and `semipred(contr = )`. Class
  probabilities (multinomial and non-parallel ordinal fits) now have
  these differences too: the `response` columns of the pairs with the
  default `mean_type = "prob"`, margins included.

- Pairs of
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  means that average over an empty cell (also in 2.0.2) compared
  different cells: with no data for `a1:b2`, `a1 - a2` was a1 at b1
  against a2 averaged over b1 and b2, although the warning said that
  pairs use the cells both means have. They now do, as for every other
  model, and the tables have the column `over`. Means are unchanged.

- [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  and
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md):
  contrast weights with names of which only some are levels of the means
  now stop and name the wrong ones. Before, all names were ignored and
  the weights used by position.

- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  and
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  with `contr` and `band = "simultaneous"`: the band of the difference
  on the response scale has its own critical value. It used that of the
  model scale, which is too small for parallel lines or curves (one
  difference on the model scale, a different one at each covariate value
  on the response scale): the 95% band covered all values in 90% of data
  sets, now 95%. The difference also gets its own df (`response.df`,
  shown when they are not those of the model scale), as the pairs of
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  have.

- Cox models with
  [`strata()`](https://rdrr.io/pkg/survival/man/strata.html) or
  [`frailty()`](https://rdrr.io/pkg/survival/man/frailty.html) and
  [`poly()`](https://rdrr.io/r/stats/poly.html), an offset or an
  interaction written before its main effects no longer stop.

- A character or logical variable used inside a call in the formula,
  such as `as.numeric(dose)` with `dose` stored as text or
  `I(1 * treated)`, is now evaluated at its values. Before, the means
  were computed at the codes 1, 2, … of its levels, so they were wrong
  (`emmeans` does the same).

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  take `df_method = "inner-outer"` for
  [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) fits, as the help
  says; it stopped before.
  [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fits with `factor(x)`
  in the formula no longer stop.

- `predictmeans(atvar = )` works for factors stored as character
  variables in `lm`, `glm`, `gls`, `lme`, `gam`, `glmmTMB` and `aov`
  fits (it stopped with “subscript out of bounds”).

- [`contrast_family()`](https://dongwenluo.github.io/predictmeans/reference/contrast_family.md):
  a covariate held at one value is no longer counted as a factor of the
  term (`interaction =` stopped; the contrast names of `by =` held the
  covariate’s value), and families of levels whose names contain “:” are
  no longer joined, which changed their adjusted p-values.

- [`anova()`](https://rdrr.io/r/stats/anova.html) of a gaussian
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit refits each reduced model also from the full fit’s variances and
  keeps the higher REML, so a reduced model that holds the full optimum
  cannot stop below it at a local optimum. On the field where the REML
  restart was needed, three smooth blocks estimated at variance 0 had
  LRT 0.21 (p = 0.32); now 0. The tests of smooth variances take up to
  40% longer when a second refit is needed.

- Covariates that are nearly collinear, such as `year + I(year^2)` with
  years around 2000: the Kenward-Roger and Satterthwaite results of
  [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) and
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits lost all accuracy to rounding (a mean with SE 34 instead of 0.39
  and 0.004 df instead of 4.8), and
  [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) and
  [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html) fits fell back to
  other df. In
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits of counts or proportions even a day of the year (196 to 205) gave
  SEs of 1.0 instead of 0.13. They now agree with the fit that has the
  covariate centred: to 1e-4 for
  [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) and
  [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html); for
  [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) and
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  usually within 0.5% (SE) and 1% (df), more when a variance is near 0,
  because the estimates of `lme4` itself are less accurate then. The new
  advice `collinear_covariate` says to centre the covariate.
  [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
  gives the distances (it stopped), and containment df no longer depend
  on the origin of the covariate.

- Negative binomial `glmmTMB()` fits to data without overdispersion: the
  size runs to infinity, and rounding error in its second derivative
  reached the SEs of the means (22% too large in one of 120 simulated
  data sets). The SEs are now those given the size, equal to the Poisson
  fit. The advice names this limit for `nbinom1`, truncated and
  beta-binomial fits too.

- [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  and Satterthwaite df of
  [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) fits with random
  slopes made inside a function with `start =` or `control =` given as a
  variable no longer stop (“object ‘th’ not found”).

- [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md):
  Satterthwaite limits of a variance whose SE is far larger than the
  estimate had a lower limit above the estimate (8e6 for 0.0001); it is
  now 0.

- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  no longer stops when the data hold missing responses: with `data =`
  given (any model), for `lme` fits also without it (“arguments imply
  differing number of rows”), and for `lmer` fits with a combination of
  factor levels without data. Which combinations have data is now read
  from the rows the fit used.

- Data with missing values: 16 functions (21 kinds of call) are now
  tested on some 50 kinds of fit against the same fit to the data
  without the unused rows. Wrong before:

  - `varcomp(test = TRUE)`: when the grouping factor under test had
    missing values, the reduced model was fitted to more rows than the
    full one, so the two log-likelihoods could not be compared (p =
    0.007 instead of 1 for a variance estimated at 0, with 4 missing
    values of 96).
    [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
    stopped when a fixed covariate had missing values.
  - `permmodels(method = "raw")` of
    [`glm()`](https://rdrr.io/r/stats/glm.html) fits permuted missing
    responses into the rows of the fit.
    [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
    of [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fits stopped
    (either method) when a column the model does not use had missing
    values.
  - [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    of fits with `subset` given by position (`subset = -(1:10)`) left
    out rows twice.
  - [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
    of [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fits: column `n`
    counted rows with a missing response.
  - [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
    of `glmmTMB` and `mmrm` fits: the default `at` was the covariate’s
    mean over all rows, not over the rows of the fit.
  - Weights or an offset given outside the data (`weights = d$w`,
    `offset = O`): `varcomp(test = TRUE)` left out a test,
    [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
    [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    and `permmodels(method = "raw")` stopped or gave NA when the fit had
    missing values or a subset. Refits now take them from the fit, and a
    test that cannot be made says why.
  - [`pm_data()`](https://dongwenluo.github.io/predictmeans/reference/pm_data.md)
    of `coxme` fits gave no rows.
  - Fits with `na.action = na.exclude`: `lmer` fits lost the
    Kenward-Roger adjustment (with a message),
    [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
    and
    [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
    stopped,
    [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
    of `lm` fits gave NA.
  - A factor level without data:
    [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
    and the interaction test of
    [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
    work for `lme` and `gls` fits; `mmrm` and `stanreg` fits stop with a
    message that says to drop the level
    ([`droplevels()`](https://rdrr.io/r/base/droplevels.html)).

- Refits and permutations, wrong before with complete data too:

  - A `subset` that repeats rows (a bootstrap sample) or puts them in
    another order:
    [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
    of `glmmTMB()` fits and
    [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    of [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
    `glmmTMB()` fits were wrong;
    [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
    stopped with repeated rows.
  - Data changed after the fit (values, or a covariate made a factor):
    [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md),
    [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
    [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
    and `varcomp(test = TRUE)` refitted the changed data without a word.
    Refits of `lm`, `glm`, `gam`, `lmer`, `glmer` and `glmmTMB` fits now
    use the values stored in the fit; `lme` and `gls` fits, and fits
    made with `model = FALSE`, stop when their data have changed.
  - The formula, family and contrasts of a refit are those of the fit: a
    formula taken from a list in a loop (`lm(f[[i]], d)`) or other
    `options(contrasts = )` since the fit gave refits of another model.
    The same for the random effects of
    [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fits
    (`random = rs[[i]]`), and for factors that are only in the random or
    zero-inflation terms. When a refit does not have the design of the
    fit (`lme` and `gls`: its likelihood, when `correlation` or
    `weights` came from a variable), it stops.
    [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
    and
    [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
    of [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fits with
    `contrasts` in the call work.
  - Refits of [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) fits
    with a variance estimated at (nearly) 0 could stop at once at that
    value, depending on the machine’s rounding, so p-values of
    [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
    [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md),
    [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
    and `varcomp(test = TRUE)` could be wrong (0.475 instead of 0.500 in
    an example). They now start where the fit itself did. Refits of
    [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) fits with
    random slopes also stopped short; they now go through both stages of
    [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html).
  - Random slopes of a factor, character or logical variable
    (`(treat | block)`) after `options(contrasts = )` had changed since
    the fit:
    [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
    SEs and limits, raw permutations and
    [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
    ([`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fits) could use
    the new contrasts without a word, and `bias_adjust` stopped. The
    contrasts of the fit are now found again.
  - [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
    takes a logical variable as a factor (it stopped);
    [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    of `gam` and `bam` fits works with empty cells (the distances of the
    [`lm()`](https://rdrr.io/r/stats/lm.html) or
    [`glm()`](https://rdrr.io/r/stats/glm.html) fit).
  - [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    of `gam` fits with an estimated family parameter (`nb`, `tw`,
    `scat`, `betar`) given as a function or a variable changed the
    parameter inside the user’s fit, and with it later residuals and
    predictions.
  - [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    of `geeglm()` fits and of
    [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) fits with
    `AR.start` works again.
  - `multinom` fits read after `options(contrasts = )` had changed had
    SEs of another model; `polr` fits stopped.
  - [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
    and
    [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
    of [`aov()`](https://rdrr.io/r/stats/aov.html) fits stopped for Type
    II and III tests.
  - An offset of variables that are not columns of the data, such as
    `glmmTMB(offset = log(d$x))`:
    [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
    stopped, though the means leave the offset out.
  - Terms that depend on all rows (`scale(x)`, `poly(x, 2)`, `ns(x, 4)`,
    `cut(x, 3)`):
    [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    computed them again without the rows left out, so that it compared
    coefficients of different variables. Refits now keep the terms of
    the fit: the distances are those of the same model with the terms as
    variables of the data.
  - [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
    of fits with sum-to-zero contrasts gave the means of other levels
    when the levels of a factor were put in another order after the fit;
    it now stops and says that the data have changed. The same for
    changed dates.
  - Type III tests stopped (or used another variable of that name in the
    workspace) for `lm`, `glm`, `lmer`, `glmer` and `glmmTMB` fits with
    a term such as `log(x)` or `scale(x)`; with empty cells,
    `factor(dose)`, `factor(dose > 0)` and `interaction(A, B)` are now
    tested as a factor of the data is.
  - `CookD(group = )`: rows without a value of the group were left out
    of every refit; they now stay in, with a message.
  - [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    of `svyglm` fits gave 0 for every group, and
    [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
    ignored the survey design; both now stop with a message.
  - `permmodels(method = "raw")` of binomial
    [`glm()`](https://rdrr.io/r/stats/glm.html) fits given as a
    proportion with weights left the totals in place; they now move with
    the proportion, as with `cbind(successes, failures)`. `glm.nb()`
    fits stopped.
  - Tibbles with `subset` and missing values:
    [`pm_data()`](https://dongwenluo.github.io/predictmeans/reference/pm_data.md)
    gave rows that the fit had not used;
    [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html) and
    [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fits stopped.
  - `permmodels(method = "raw")` of
    [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) and
    [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html) fits with a
    transformed response (`log(y)`) gave p = 1 for every test, as the
    permuted values were never used; with a variable that is not in the
    data, the p-values were wrong because the rows are sorted by group.
  - `permmodels(method = "raw")` of weighted
    [`lm()`](https://rdrr.io/r/stats/lm.html) fits without `data`
    stopped, or used another variable with the name of the weights if
    the workspace had one.
  - [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    of [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) fits with
    weights, [`offset()`](https://rdrr.io/r/stats/offset.html) or
    transformed variables gave only NA. When every refit fails,
    [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
    and the permutation tests now stop with the reason.
  - `varcomp(test = TRUE)`: a variance estimated at 0 could have p = 0.5
    instead of 1 (rounding of a likelihood ratio of 0); its parametric
    bootstrap left out the offset of a fit with one random term.
  - [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
    of `glmmTMB()` fits wrote the `offset` argument twice, and stopped
    with `log(x)` or [`poly()`](https://rdrr.io/r/stats/poly.html)
    terms.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  (gaussian, lme4 engine): when lme4 stops with some variances at 0 and
  others not, the fit is restarted twice with the zero variances set
  positive, and the highest REML is kept (advice `reml_restart` says
  so). On a 12 x 10 field with `s(col, row, bs = "pspline2d")` lme4 had
  stopped at a local optimum (REML -57.07 against -56.96; treatment
  differences 1.5e-2 off, SEs up to 10%); in a simulation this happened
  in 1 field of 40. Fits with variances at 0 take up to three times as
  long.

- predictmeans’ own spline bases `s(x, bs = "os")`, `"ztps"` and
  `"user"` now carry mgcv’s sum-to-zero constraint in fitters other than
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md).
  [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) and
  [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) fits with them now
  give
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)’s
  REML fit (before, the basis’s constant doubled the intercept and
  curves were about 1e-4 off);
  [`gamm()`](https://rdrr.io/pkg/mgcv/man/gamm.html), `gamm4()` and
  brms, which stopped or doubled the intercept, now fit them (a `user`
  basis with a penalty whose unpenalised part holds the constant, such
  as B-splines with a difference penalty, too). The same for
  `bs = "lvis"` and `"pspline2d"` (the basis’s constant is dropped
  outside
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)):
  [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) and `gamm4()` fit
  them as
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  does (pairs moved by up to 1.5e-2 on a test field), also with a factor
  `by`. With several variances (2-D `lvis`, `pspline2d`),
  [`gamm()`](https://rdrr.io/pkg/mgcv/man/gamm.html) and
  [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) can stop well below
  the REML optimum (2-D `lvis`: 0.56 in log-likelihood): use
  [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), `gamm4()` or
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  for them.
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  results are unchanged.

- Containment df (`df_method = "containment"` for lmer; the default for
  sommer fits): a random effect now also contains a fixed term when, in
  the data, the term’s columns lie in the span of its Z, not only when
  it has the term’s variables. Plots labelled 1..12 instead of within
  treatment gave the treatment the residual df (44 in a whole-plot
  design where Kenward-Roger gives 8); they now give 8, as coding the
  plot as `trt:rep` did.

- `svyglm` fits with `weights = "rows"`: SEs of the means, pairs,
  contrasts and joint tests now include the sampling error of the
  covariate mix (Korn-Graubard linearization, or the replicates of a
  replicate-weight design). Holding the mix fixed covered single means
  73-83% in a simulation; the new SEs 94-96%. With
  `average = "response"` (or an identity link) the means are the
  predictive margins of
  [`survey::svypredmeans()`](https://rdrr.io/pkg/survey/man/svypredmeans.html)
  (offsets at 0). When the rows cannot be checked against the fit the
  SEs hold the mix fixed and the advice says why.
  `options(predictmeans.survey_margins = FALSE)` gives the earlier SEs.

- The same for `weights = "proportional"` and `"cells"` (SEs include the
  sampling error of the survey-weighted shares of the cells) and for
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md);
  checked against refits over replicate weights (1e-8). Also
  `weights = "outer"`: its SEs include the sampling error of each
  factor’s shares (checked against the influence of each row found by
  refitting, 1e-5, and the jackknife over replicate weights by hand,
  1e-10); in a simulation of cluster samples single means covered 97.5%
  (10 clusters) and 94.6% (30), against 85.6% and 80.1% with the shares
  held fixed (`dev/sim-survey-outer.R`).

- [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  failed for every `svyglm` fit (“Can’t find the data”); it works now.

- Rows with prior weight 0 (a survey domain made with
  [`subset()`](https://rdrr.io/r/base/subset.html), zero `glm` weights)
  no longer set the covariates’ reference values or
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)’s
  default `at` (they gave values outside the domain), and no longer make
  every `weights = "proportional"` mean NA when a level averaged over
  has only such rows.

- `svyglm` fits with `factor(x)` in the formula, and model terms written
  as `factor(x)`, work (they stopped).

- New advice `survey_covariates_fixed`: with `weights = "proportional"`,
  `"outer"` or `"cells"` the covariates are at one value, so the means
  are not population means (`"rows"` averages over them). Difference
  curves say what their SEs include; the fallback advice says what to
  do.

- A saturated `glm` (0 residual df) no longer warns “NaNs produced”.

- A level whose rows all have weight 0 (a survey domain made with
  [`subset()`](https://rdrr.io/r/base/subset.html) of a calibrated
  design, zero `glm` weights) gave a mean equal to another level’s, and
  a difference of 0 with SE 0; it is now not estimable (NA).

- A `svyglm` fit with more coefficients than design df (primary sampling
  units minus strata) stops with a plain message; it gave z tests
  without a word.

- The estimand line knows an unnamed `covariate = 0.5` (one value per
  covariate): it said “covariates at their mean”.

- Results of mixed models keep the Kenward-Roger or Satterthwaite pieces
  for `contrastmeans(result)` in the space of the means when there are
  fewer means than coefficients: 10 times smaller for 20 means of 120
  coefficients, the same df (to 1e-12).

- Non-inferiority and non-superiority notes name the direction (“of the
  first level to the second”);
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  and
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  of a Bayesian, curve, slope or contrast result stop with “pass the
  model” (a Bayesian result was taken for a model and gave an unrelated
  error).

- `pm_joint(df_method = 12)` takes a number (the user’s df), as
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md);
  `contrastmeans(joint = TRUE)` with a numeric `df_method` now tests on
  that df (it used the model’s).

- A joint test whose contrasts have a singular covariance
  (e.g. `vcov = ~ cluster` with fewer clusters than contrasts + 1) stops
  with a plain message instead of “system is computationally singular”.

- Response-scale differences of the pairs (new in this version) now have
  their own df (`response.df`, shown when they differ from the pairs’
  df): in a mixed model the difference of two back-transformed means
  carries the means’ variance, e.g. df 4.1 instead of 34 with 5 blocks,
  so the earlier limits were too narrow. Simultaneous limits on the
  response scale only with `adj = "bonferroni"` or `"sidak"` (Tukey’s
  and the mvt critical values belong to the model-scale differences).

- `vcov = "HC0"` to `"HC3"` and `vcov = ~ cluster` stop for classes that
  inherit from `lm` but are not least squares or a glm (`geeglm`, `gam`,
  `svyglm`, `rlm`, …): their sandwich was built from the wrong bread.
  The df of `vcov = ~ cluster` count only the clusters with rows in the
  fit.

- `weights = "rows"` counts the cases or trials of each row (binomial
  trials, case weights) and the survey weights of `svyglm` fits, as the
  other schemes: aggregated data and one row per case give the same
  means.

- `vcov = ~ cluster` (cluster-robust CR1) now gives t tests with the
  number of clusters minus one df instead of the residual df, which were
  too liberal with few clusters (a 5% test rejected 12.9% of true nulls
  with 6 clusters, 8.8% with 10; with clusters - 1 df 6.9% and 5.8%).
  `df_method = "residual"` keeps the residual df. GEE fits (`geeglm`,
  `gee`) with fewer than 40 clusters get the advice `gee_few_clusters`.

- [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  with a `contrast_family(by = )` matrix adjusts the p-values and
  simultaneous limits within each level of `by` (one family per level,
  as emmeans’ `by` and `predictmeans(atvar = )`); before, all rows were
  one family, so adjusted p-values were larger.
  [`print()`](https://rdrr.io/r/base/print.html) says so (“within each
  level of Variety (3 families)”). To keep one family, remove the mark:
  `attr(cf, "family") <- NULL`. Matrices made by hand or with
  [`rbind()`](https://rdrr.io/r/base/cbind.html) are one family as
  before.

- Survey fits
  ([`survey::svyglm`](https://rdrr.io/pkg/survey/man/svyglm.html)):
  `weights = "proportional"`, `"outer"` and `"cells"` now count the
  survey weights, not the rows, so the means are population means (as
  emmeans); with `"cells"` they equal survey’s design-based domain means
  (`svyby()`). Before, a stratified sample was averaged with its sample
  shares (`apistrat`: 596.33 instead of 600.74). `settings$weights_by`
  says `"survey weights"`.

- [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html) with nested groups in
  its correlation (`corCompSymm(form = ~ 1 | Block/Plot)`) gets
  Kenward-Roger or Satterthwaite df as the same groups in one factor do.
  Before, a message said that they were not available and the residual
  df were used (57 instead of 14.7 between whole plots of a split plot),
  with unadjusted SEs. With `df_method = "between-within"` the subjects
  are now these plots, not the blocks (15 and 42 df instead of 10 and
  15).

- [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html) and
  [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) with a given residual
  SD (`glsControl(sigma = 10)`, `lmeControl(sigma = )`): it is known, so
  comparisons that depend on it alone are z tests (infinite df), and
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  gives it no standard error. Before, it was counted as estimated.

- **The results of a given fit no longer depend on the units of the
  data** (also in 2.0.2). Several tolerances were absolute numbers, so a
  response in very large or small units, or a covariate with large
  numbers, changed more than the units (an optimiser may still stop
  elsewhere in other units: heed its convergence warning,
  e.g. [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) with random
  slopes over minutes):

  - Satterthwaite df of `lmer` and `semireg` fits, and the SEs of
    [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
    were wrong for a residual SD above 100,000 or so (cell counts,
    plants per ha): in an example 4 million df instead of 46, and an SE
    of the residual variance of practically 0.
  - [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
    called the variance of a slope, or of a `gam` smooth, 0 when the
    covariate had large numbers (minutes instead of days), and rounded
    small variances to 0.0000.
  - Kenward-Roger with a covariate in other units could give a wrong
    “not positive definite” message and use the expected information (df
    16.1 instead of 15.9 in an example), and with a response in very
    small units it left out the variance components.
  - The SE on the response scale of a mean of `1/y` (or another negative
    power) was wrong for a large `y` (above about 1e4), and the average
    LSD was rounded too coarsely for a response below about 0.001.
  - Data changed after a `gls` or `lm` fit were not noticed for a
    response below about 1e-8, and the `"inner-outer"` df took a
    covariate in such units as constant.

  Data in ordinary units give the same results as before.

- **One very large variance no longer hides the others** (also in
  2.0.2). A variance was taken as zero when it was small beside the
  largest one; now only when it is practically zero beside the residual
  variance:

  - `lme` fits with animals, blocks or farms that differ by more than
    about 100 residual SDs: the variance of the plots within them
    counted as known, so the df were too large (130 instead of 22 in an
    example, without a message), and correlation and variance-function
    parameters had SE 0 in
    [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md).
  - [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
    gave the residual variance, and any other small one, as 0 without SE
    when the largest was more than a million times larger.

- **[`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) and
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits with a variance stopped just short of zero** (also in 2.0.2).
  lme4’s default optimiser sometimes leaves a variance whose estimate is
  0 a little above it (14 of 2,378 simulated fits, up to 1e-4 of the
  residual variance). It counted as estimated, and the Kenward-Roger df
  could be far too small: 9 instead of 51 in the worst case. A variance
  of at most 1e-3 of the residual one now counts as zero when the fit’s
  likelihood (REML) with it at 0 is at least as good; the output then
  says that the fit is singular. The fit itself is not changed.

- **[`diag()`](https://rdrr.io/r/base/diag.html),
  [`cs()`](https://paulbuerkner.com/brms/reference/cs.html) and `ar1()`
  terms of [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)** (lme4
  2.0 and later; also in 2.0.2) were read as unstructured covariance
  matrices.
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and every other function now use the structure of the term, with the
  results of the same model written another way (`(x || g)` for
  `diag(x | g)`; [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html) with
  `corExp(nugget = TRUE)` for `ar1()`):

  - Kenward-Roger df were wrong, mostly too small: 3 instead of 12 for a
    [`diag()`](https://rdrr.io/r/base/diag.html) slope, 15 instead of 73
    for `diag(hom = TRUE)`, 17 instead of 72 to 135 for days in an
    `ar1()` model of the `sleepstudy` data. The SEs changed by about 1 %
    or less. Satterthwaite df stopped for `ar1()` and were wrong for
    [`cs()`](https://paulbuerkner.com/brms/reference/cs.html).
  - [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
    gave NA or wrong rows. It now has the variance (one row, `id.var`,
    with `hom = TRUE`) and the correlation (`cor.id`), with SEs, limits
    and tests, also for
    [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) fits.
  - [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
    permuted with a wrong covariance when a structured term of the null
    model is part of an unstructured one, and refused some nested models
    (`(1 | g)` within `cs(0 + f | g)`).
  - A [`cs()`](https://paulbuerkner.com/brms/reference/cs.html) fit that
    lme4 returns without estimates (NaN; the correlation near 1) stops
    with what to do.

- **Random slopes with a correlation of ±1** (`(x | id)` in
  [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) and
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits that lme4 calls singular; also in 2.0.2): the Kenward-Roger df
  could be far too small, down to 0.005 where 17 is right, because a
  correlation at its bound was taken as estimated. It is now taken as
  known, as a variance at 0 is; the df agree with those of
  [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html) and of lmerTest. With
  the intercept variance at 0, the Satterthwaite df and the SEs of
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  are now exactly those of `(0 + x | id)`; and
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  gives no interval for a covariance whose correlation is ±1.

- [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  of singular [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) fits
  (lme4 2.1): the SEs were wrong (0.22 instead of 0.08 in an example).

- **Fits on rescaled covariates** (`lmerControl(autoscale = TRUE)` of
  lme4 2.1, or `check.scaleX` with “rescale”; also
  [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html)): SEs and df were
  partly those of the rescaled columns (an SE of 0.24 instead of 0.72,
  0.3 df instead of 12). All results are now those of the same fit in
  your units. Centred columns without an intercept are another model
  than the formula’s: this stops, with what to do.

- [`anova()`](https://rdrr.io/r/stats/anova.html) Type III of a model
  with an aliased covariate and no factor stopped with “0 (non-NA)
  cases”; it now gives the tests, with 0 df for the aliased covariates.

- [`anova()`](https://rdrr.io/r/stats/anova.html) of
  [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) fits with
  `type = "I", type1_basis = "fitted", ddf = "Satterthwaite"`: the df of
  terms with several df depended on rounding errors. They are now well
  defined; the F values and every other option are unchanged.

- [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  stopped for a factor with many numeric levels (25 varieties called 1
  to 25) and for more than 5000 random effects; it now checks them.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits with a random slope of your own, `(x | id)`, could stop short of
  their REML optimum: at a correlation of ±1, and mostly when `x` has
  very large or small units (26 of 119 simulated fits, by up to 29 in
  the deviance; also in 2.0.2). The search now goes on in parameters
  without units and also leaves saddle points, so the fit is the same in
  any units of `x` (211 simulated data sets in three units: deviances
  equal to 0.007) and from any origin: with years or dates as `x` it
  equals the fit of the centred covariate (it could stop over 100
  log-likelihood units short); advice `reml_restart` says when this
  changed the fit.

- Two means that the model sets equal (a constraint of the fit,
  hand-made contrasts; also in 2.0.2): one of them had no letter, and
  `adj = "mvt"` stopped. Their difference is now 0 with SE 0 and no test
  (p-value NA, not counted in the adjustment), and they share a letter;
  advice `pairs_equal_by_model`.

- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  and
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md):
  when the plot could not be drawn (a warning says so), the result lost
  its class and its advice;
  [`print()`](https://rdrr.io/r/base/print.html) then showed a plain
  list.

### Changes to the result tables

- [`print()`](https://rdrr.io/r/base/print.html) of a
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  result says what its equivalence test tests and leaves out the SEs of
  the ratios (they are in `$contrasts`);
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  of the contrasts has the p-values of that test.

- The notes under the means of
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  (and so in R Markdown) give the result of an equivalence test also
  when `adj` is given, as [`print()`](https://rdrr.io/r/base/print.html)
  does.

- `autoplot(type = "pairs")` with `atvar`: each row names only the
  levels compared (the panel names the level of `atvar`), and the panels
  stand one above another with the full width; before, the labels
  repeated the level and the panels were too narrow to read.

- Pairs of back-transformed means (a link or `trans`) have the
  difference of the means shown on the response scale: `response` (a
  difference of probabilities, counts, …), `response.std.error` (delta
  method) and its limits (`response.conf.*`, `response.adj.conf.*`),
  next to the ratio or odds ratio. With `bias_adjust` or
  `average = "response"` it is the difference of those means. Estimate
  and SE equal emmeans’
  [`regrid()`](https://rvlenth.github.io/emmeans/reference/regrid.html)
  then [`pairs()`](https://rdrr.io/r/graphics/pairs.html); the limits
  are profile limits with the pair’s own df (see above).
  [`summary()`](https://rdrr.io/r/base/summary.html) shows it;
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  keeps the ratio.

- [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  keeps its values unrounded (they were rounded to 4 decimals); it
  prints 4 significant digits, small variances as 1.2e-05 instead of
  0.0000.

### New features

- **Contrasts and joint tests of
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits**: `contrastmeans(fit, "A", ...)` and `pm_joint(fit, "A")` now
  take these fits, smooths included, with the rules of the pairs of
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md):
  Kenward-Roger where the smooths cancel, Satterthwaite where they do
  not, the strata’s df for generalized fits. They also take the (saved)
  result, so means at any value of the covariate can be compared:
  `contrastmeans(predictmeans(fit, "A", covariate = c(x = 5)), "trt.vs.ctrl")`.
  In simulated split plots with 4 blocks the tests at 5% rejected 4.5 to
  5.4% of true hypotheses; the Wald test of the same model fitted by
  [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) 8.8%.

- **[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  of
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits takes `weights` and `average = "response"`**, as for other models
  (they stopped): means weighted by the data’s frequencies, by your
  weights or over the data rows (`weights = "rows"`), and averages of
  back-transformed cells. The pairs have the differences of the
  back-transformed means with their limits
  (`equivalence_scale = "response"` tests them), also in
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  of a result. For zero-inflated
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits `mean_type = "overall"` gives the overall means (1 - pi) mu,
  zeros included.

- **[`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
  [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
  and [`simulate()`](https://rdrr.io/r/stats/simulate.html) take
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits.** Every refit keeps the smooths and estimates their smoothing
  parameters again; the tests are those of the fixed effects in
  `anova(fit)`. `simulate(fit, nsim)` draws new blocks, plots and
  observations around the estimated curves, or new curves too
  (`smooths = "new"`).
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  of a count or binary
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit with a variance at 0 now has the SEs of the others.

- [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  writes random terms over the levels of a factor: `(0 + time | id)`,
  the `ar1()`, [`cs()`](https://paulbuerkner.com/brms/reference/cs.html)
  and [`diag()`](https://rdrr.io/r/base/diag.html) terms of lme4 2.0,
  and `ar1`, `hetar1`, `toep` and `homtoep` of glmmTMB (they stopped).

- Clear messages where a smooth cannot be used: means,
  [`df_term()`](https://dongwenluo.github.io/predictmeans/reference/df_term.md),
  [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  and
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
  of `glmmTMB()` fits with its own
  [`s()`](https://paulbuerkner.com/brms/reference/s.html) terms stop and
  print the
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  call to use, and
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  and other tables call such a term by its name, not `dummy`;
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  stops for `bs = "ad"` and `bs = "sz"` with the smooths to use instead.

- Results from the mixed model inside a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit (`contrastmeans(fit$semer, ...)` instead of
  `contrastmeans(fit, ...)`) now say that the smooths are left out
  (advice `smooths_left_out`). There they are random effects held at 0,
  so with a curve for each treatment the differences are those of the
  straight-line parts only: in an example 0.27 (p = 0.25) where the fit
  gives 0.71 (p = 0.01) and the truth is 0.78. Also in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md);
  use the fit itself.

- **Differences of more than two curves**:
  `semipred(contr = "pairwise")` compares all pairs of the curves of a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  or
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fit, `"trt.vs.ctrl"` and the other families of
  [`contrast_family()`](https://dongwenluo.github.io/predictmeans/reference/contrast_family.md)
  work too, and weights that sum to 0 give any contrast of three or more
  curves (`contr = list("c vs a, b" = c(a = -0.5, b = -0.5, c = 1))`).
  Each contrast has the numbers of its own call; with
  `band = "simultaneous"` one band and one `p.adj` hold over all points
  of all contrasts, and `settings$test` has a test for each contrast,
  alone (`p.value`) and adjusted (`p.adj`). Also for slopes (`deriv`),
  surfaces, ratios and the response scale;
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws a panel for each. `covariatemeans(contr = )` still compares two
  lines.

- Simultaneous bands of curves are up to 2.5 times faster when the
  points have different df (the same numbers).

- **[`mmrm::mmrm()`](https://openpharma.github.io/mmrm/latest-tag/reference/mmrm.html)
  fits: everything beyond the means.**
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  gives the variances, covariances or correlations of the visits with
  standard errors and intervals, for every covariance structure of mmrm
  and a covariance per group;
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  its explained variance; `CookD(group = "subject")` the influence of
  whole subjects;
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  and
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  resampling tests, also for pairs and contrasts (`permlist`), some 20
  refits a second;
  [`df_term()`](https://dongwenluo.github.io/predictmeans/reference/df_term.md)
  the df. New advice, `mmrm_few_subjects`: with an unstructured
  covariance and few subjects, joint tests with mmrm’s default
  Satterthwaite df reject too often (13-15% at 5% with 14 subjects and 4
  visits).
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  and
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  now use mmrm’s normalized residuals (the correlation within a subject
  removed, each visit by its own variance), not residuals divided by one
  standard deviation. Checked against SAS PROC MIXED: ten covariance
  structures, R2, residuals and Cook’s distances. Corrected: with data
  not sorted by subject,
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  and
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  named the wrong rows and plotted the wrong observed values (also in
  2.0.2). A fit with [`offset()`](https://rdrr.io/r/stats/offset.html)
  stops: mmrm ignores it.

- **Several responses in one fit**:
  [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`aov()`](https://rdrr.io/r/stats/aov.html) fits of
  `cbind(y1, y2, ...)`, and
  [`VGAM::vglm()`](https://rdrr.io/pkg/VGAM/man/vglm.html) fits whose
  means have a linear predictor (`poissonff`, `binomialff`,
  `negbinomial`, `uninormal`, `binormal`, `betaff`, `gamma2`, …; one or
  several responses), and `dwreml` fits of responses stacked with a
  factor `trait`, work alike in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  and
  [`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md).
  The responses are the levels of a factor `trait`;
  `predictmeans(fit, "A")` gives the means, tests and letters of each
  response, `"trait:A"` also compares responses with the right
  covariance. One contrast tested over several responses jointly is
  Hotelling’s T². See the section *Several responses* of
  [`?predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md).
  Nothing is averaged or pooled over the responses: SEDs and LSDs are
  given for each. Reduced-rank fits (`rrvglm()`) stop.

- [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) fits that stopped
  short of their REML (or ML) optimum are now reported (advice
  `optimum_not_reached`) with the means, contrasts, slopes, tests,
  permutation and bootstrap tests,
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md),
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  and
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  of the fit, and by
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  ([`df_term()`](https://dongwenluo.github.io/predictmeans/reference/df_term.md),
  [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
  and
  [`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)
  return plain numbers and do not say it). It happens with random
  slopes, at a correlation of ±1 or when the covariate has very large or
  small units or is far from 0 (years, dates), often without a
  convergence warning from lme4. The line gives both log-likelihoods and
  the `update(fit, start = ...)` call that reaches the higher one; the
  results stay those of your fit. In simulations of such models about 4
  in 10 fits were short; all but one of them (at a separate local
  optimum) were found, and each of 780 calls run as printed reached the
  log-likelihood it names (`dev/sim-lmer-optimum.R`).

- A formula may use a vector that is not in the data, such as the knots
  in `ns(x, knots = KN)` or the breaks in `cut(x, B)`:
  [`lm()`](https://rdrr.io/r/stats/lm.html),
  [`glm()`](https://rdrr.io/r/stats/glm.html),
  [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html), `glmmTMB()` and
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits give the results of the values written out (they stopped, asking
  for the data). `mgcv` cannot predict from such a
  [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html): the message says so.
  When the vector, or a single constant such as `TH` in
  `pmax(x - TH, 0)`, was changed after the fit, it stops and names it:
  the means were those of another model.

- Advice for [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) fits by
  REML with empty cells or collinear terms: `mgcv` then counts the
  coefficients it cannot estimate, so its smoothing parameters and SEs
  are slightly off. The advice (`gam_reml_aliased`) says how to refit.

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  takes a factor that is in the formula only inside another call, such
  as `relevel(trt, ref = "b")` or `interaction(trt, site)`, by its own
  name (“object ‘trt’ not found” before). Where the call cannot be
  evaluated for the means
  ([`interaction()`](https://rdrr.io/r/base/interaction.html) with a
  combination that has no data or with a numeric variable, `cut(x, 3)`),
  it stops and says what to write.

- [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  also gives each contrast on the response scale (`response` with its
  SE, df and limits): the difference of two probabilities or counts, a
  difference of such differences, from the model or from a saved
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  result; estimate and SE equal emmeans’ `contrast(regrid())`.
  `equivalence_scale = "response"` works for contrasts too (“at most
  0.05 below the control”). Pairs and contrasts of Bayesian fits have
  the same columns, from the draws.

- `contrastmeans(result, contrasts)`: with a saved result the contrasts
  may be the second argument, e.g. `contrastmeans(pm, "trt.vs.ctrl")`.
  Results with class probabilities (multinomial fits) are compared
  within each class.

- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  (and so R Markdown) makes tables of
  [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md)
  (the forms with their definition, the variances behind them, SEs and
  limits where there are some) and
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  results (percent, as printed), for every class of fit that has them.

- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  (and so R Markdown) sets the means, pairs, class probabilities and
  contrasts of Bayesian fits: posterior median, SD, credible limits, pd,
  and the probability within the margins.

- `pm_slopes(model, "x")` without a term gives one slope, averaged over
  the factors of the model, as
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  gives one curve; so a model without factors (`y ~ x`) has a slope too.
  The advice `slopes_averaged` says when the slope differs between the
  levels of a factor averaged over.

- Contrasts without a matrix: `ctrmatrix` of
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  and
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  also takes the name of a family
  (`contrastmeans(fit, "nitro", "trt.vs.ctrl")`), a list of named
  vectors (`list("A - B" = c(A = 1, B = -1))`) or a data frame.

- `modelterm` is read as the formula spells it: `"dose"` finds
  `factor(dose)`, and spaces around `:` and backticks are accepted.
  `pm_slopes(df_method = 10)` takes a fixed df, as
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  does.

- Clear messages where R’s own were unhelpful: a data frame given as the
  model, `trans = "exp"` in quotes, a term written `A*B`, a family name
  given to
  [`contrast_family()`](https://dongwenluo.github.io/predictmeans/reference/contrast_family.md)
  in place of the means,
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  of a fit that is not from
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md).

- Advice `random_matrix`: when a random term holds a numeric matrix (a
  spline or spatial basis given as Z, as in
  `lme(random = list(g = pdIdent(~ Z - 1)))`, `lmer(... + (0 + Z | g))`,
  glmmTMB `homdiag(0 + Z | g)` or sommer `vsm(ism(Z))`),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  say that their curves and slopes are the fixed part only (a straight
  line, not the fitted smooth: use
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  or [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)), and
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  that its means hold the term at 0 while the differences do not depend
  on it.

- `scam` fits (shape-constrained smooths): means, contrasts, curves,
  slopes and joint tests from scam’s own basis
  (`predict(type = "lpmatrix")`), constrained coefficients and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html), so they equal
  `predict(fit, se.fit = TRUE)` (1e-10); residual df as for `gam`.
  Functions that refit or use residuals still stop with a clear message.
  In a simulation (`dev/sim-scam.R`) pointwise means covered 91.6-96.3%
  and slopes 93-98%, except next to a flat stretch, where slopes covered
  74%: advice `scam_constraint` says so when a slope is within 2 SE of
  0.

- `sommer` fits (`mmes()`, and the deprecated `mmer()`), single-trait
  and gaussian: the fit’s fixed effects with the covariance from
  sommer’s [`predict()`](https://rdrr.io/r/stats/predict.html) (means
  equal sommer’s, 1e-8), containment df from the factors of the random
  terms (equal to [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)’s);
  columns dropped for rank are not estimable, as for `lm`. The fit’s own
  design (its `W`) is checked against the one predictmeans builds, so
  other contrasts at prediction time stop instead of giving wrong means.
  Advice `sommer_df` when a random term is not made of factors (z tests)
  or the SEs lack a Kenward-Roger adjustment with unbalanced groups and
  few df. sommer is in Suggests.

- `dwreml` fits (ASReml-R syntax; gaussian, one response): means,
  contrasts, curves, slopes and joint tests for any variance structure
  (AR1 x AR1, `us()`, `corgh()`, factor analytic, `dsum()` over sites,
  relationship matrices), with first-order Kenward-Roger SEs and df as
  for `gls` and `lme`. They equal `lmer`, `gls` and `lme` for the models
  those can fit, SAS `DDFM=KR(FIRSTORDER)` for an AR(1) model with
  missing values, and a calculation by hand for a multi-site trial. Fits
  with `weights`, [`offset()`](https://rdrr.io/r/stats/offset.html) or
  `family` stop: dwreml 1.0.95 ignores these without a word. Advice
  `dwreml_df` and `correlation_at_bound`. dwreml is not on CRAN and is
  used only when a fit of it is given.

- [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  for `dwreml` fits: variances, covariances and correlations of any
  variance structure, with SEs and limits. They equal SAS
  `PROC MIXED COVTEST CL` (variance components, random slopes, AR(1),
  unstructured residuals) and a calculation by hand for field and
  multi-site trials. `us()`,
  [`chol()`](https://rdrr.io/pkg/SparseM/man/SparseM.solve.html),
  `ante()` and `rr()` are given as the variances and covariances they
  imply; `information = "average"` gives the SEs of dwreml’s
  [`summary()`](https://rdrr.io/r/base/summary.html).

- [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  for `dwreml` fits: the random effects (BLUPs, e.g. of random
  varieties) of any variance structure with prediction-error or
  conditional SEs, and their predicted values (`predict = TRUE`). They
  equal `lmer`, SAS’s `Std Err Pred` for a split plot
  (`vcov_adjust = FALSE`), and a calculation by hand for `us()`,
  `rr() + diag()`, a relationship matrix and AR1 x AR1 fields. For
  `rr(Site, k):Geno` the genotype effects by site are given, not the
  scores.

- [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md)
  for `dwreml` fits, with any residual structure and with related
  genotypes (`vm(Geno, K)`: the forms then compare the mean variance of
  a difference of two genotypes). Every form but the simulated one has a
  standard error by the delta method, without a bootstrap.

- [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  for `dwreml` fits, by both methods and for any structure: equal to
  `lmer`, `lme` and `gls` where those fit the same model. A random term
  of `units` (the nugget of a spatial model) and the trend of correlated
  residuals count as residual, with a note.

- [`anova()`](https://rdrr.io/r/stats/anova.html) and
  [`df_term()`](https://dongwenluo.github.io/predictmeans/reference/df_term.md)
  for `dwreml` fits: F tests of types I, II and III with Kenward-Roger
  or Satterthwaite df, equal to those of `lmer` fits for the same model
  (types II and III in the same layout; dwreml’s own `Wald()` has no
  denominator df).

- [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  and
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
  for `dwreml` fits, any variance structure: normalized residuals as for
  `gls` and `lme`, with the nugget (`units`) as part of the residual.

- [`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md):
  the factor analytic summary of `rr(Site, k):Geno + diag(Site):Geno` in
  a `dwreml` fit: loadings, percentage of genetic variance explained at
  each site, genetic correlations, overall performance and stability (OP
  and RMSD) of every genotype, and its total effect at every site with
  SE.
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws the biplot, the variance explained, performance against
  stability and the best genotypes;
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  gives the tables for a paper. SEs and t limits allow for the estimated
  loadings and variances: in simulated trials the 95% limits covered 94
  to 96%, against 85 to 93% with these taken as known
  (`vcov_adjust = FALSE`).

- Kenward-Roger SEs and df of `lmer` fits with many levels in nested
  terms are much faster: 0.03 s instead of 29 s for 1,500 subjects
  (every function that uses them; the same numbers).

- [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  for `dwreml` fits writes any variance structure as a direct product of
  one matrix per factor, e.g. AR(1) x AR(1) errors with a nugget, a
  section per site, `us(Site):Geno`, reduced rank terms and relationship
  matrices, with a sentence on each matrix and the estimates of
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md).

- `equivalence_scale` in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md):
  equivalence and non-inferiority margins as ratios
  (`equivalence = c(0.8, 1.25), equivalence_scale = "ratio"` for log,
  logit and Cox models: tested as their logs, the note names the odds or
  hazard ratio), or on the response scale in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  (a risk difference non-inferiority margin, `c(-0.05, Inf)`, tested
  with the response differences, their SEs and df).

- [`pm_eff_size()`](https://dongwenluo.github.io/predictmeans/reference/pm_eff_size.md):
  standardised differences (effect sizes) of a
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  or
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  result, divided by an SD you give, with SEs and limits that include
  the SD’s uncertainty, as
  [`emmeans::eff_size()`](https://rvlenth.github.io/emmeans/reference/eff_size.html)
  (equal effect sizes and SEs); the limits use the df of each
  difference.

- [`gee::gee()`](https://rdrr.io/pkg/gee/man/gee.html) fits work: their
  robust (sandwich) covariance with z tests, as emmeans (they stopped
  before).
  [`geepack::geeglm()`](https://rdrr.io/pkg/geepack/man/geeglm.html) and
  [`survey::svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html) fits
  are now tested against emmeans; the help of
  [`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)
  says that survey shares are taken as known in the SEs.

- [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  and
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  take a
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  result in place of the model: the result’s means, covariance and df
  method, with the same numbers as from the model (Kenward-Roger and
  Satterthwaite df included), also for a result read back with
  [`readRDS()`](https://rdrr.io/r/base/readRDS.html). Results whose df
  can’t be rebuilt this way (means over empty cells, permutation,
  Bayesian) stop and ask for the model.

- Interaction contrasts:
  `contrast_family(K, interaction = c("poly", "pairwise"))` gives
  comparisons of comparisons (does the linear trend in nitrogen differ
  between two varieties?), one family per factor; the same coefficients,
  names and numbers as emmeans’ `contrast(interaction = )`.

- One line says whose mean each row is (`settings$estimand`, printed
  under the header and the first note of
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)):
  e.g. “Each mean: for a typical herd (random effects at 0)”, “averaged
  over tension with weights proportional to their frequencies;
  covariates at their mean”. Only when a mean averages over something.

- `weights = "rows"` averages over the data rows (G-computation): each
  mean is the average of the predictions of every row of the fit with
  the factor(s) of the term set to that level, each row keeping its own
  other factors and covariates. With `average = "response"` it equals
  emmeans’ `counterfactuals` and marginaleffects’
  `avg_predictions(variables = )` (means, SEs and response-scale
  differences). In
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md).

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  no longer say “Covariates fixed at” when they are averaged over their
  observed values (`cov_reduce = "average"`, `weights = "rows"`).

- Your own weights: `weights` in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  also takes a named numeric vector over the levels of a factor averaged
  over (`weights = c(L = 2, M = 1, H = 1)`, e.g. the intended share of
  each site) or a data frame of factor columns and a `weight` column.
  Scaled to sum 1 in each mean (= emmeans’ numeric weights); the scaled
  weights are in `settings$user_weights` and printed in one line.
  Weights that do not fit the factors averaged over stop with a clear
  message.

- Non-inferiority and non-superiority tests: `equivalence = c(-d, Inf)`
  (or `c(-Inf, d)`) gives one one-sided t test of H0: difference \<= -d
  (\>= d), and [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  now name it so (“Non-inferiority p”), not “equivalence”. The p-values
  are those of before (`p.equiv`; equal to emmeans’
  `test(side = ">", delta = d)`).
  [`print()`](https://rdrr.io/r/base/print.html) also says what
  `p.equiv` tests when comparisons are asked for. `c(-Inf, Inf)` stops.

- `atvar` that is not a character vector stops for a single factor too:
  `at = list(x = 1)` was taken as `atvar` and ignored. Hold a covariate
  at a value with `covariate = c(x = 1)`.

### Documentation

- New article “Variance structures with dwreml”: AR1 x AR1 field trends
  with plot error, sowing and spraying patterns, several sites with
  their own fields and correlated genotype effects, repeated measures
  and random slopes, two traits and related lines, each with the choice
  of the structure and the means, tests and plots of the fit.

- New articles on the website: “A designed experiment, from the plan to
  the report” (a split plot from its questions and design to the table,
  figure, equation and sentences of the report, and the precision of the
  next trial) and “Plots by question” (every plot, with the call and how
  to read it).

- The help pages of
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md),
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md),
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md),
  [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  and
  [`pm_draws()`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md)
  are arranged by question, with short arguments that point to sections.
  [`?predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  has a table of the degrees of freedom by model class and lists the
  tables to use before the 1.x ones.

- [`vignette("smooth")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md):
  [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) is fast only when the
  random effects have few levels; with 2,000 groups it took 325 s where
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  took 5 s (outside check).

- [`vignette("smooth")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md):
  the split-plot example fitted by
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) beside
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  (the same differences and standard errors; residual df 166 against
  17), with the coverage of 1000 simulated split plots
  ([`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  0.94-0.96, [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) and
  `gamm4()` 0.92-0.94); a new section “semireg(), semireg_tmb() or
  another fitter?” with timings.

- Article “Other model classes”: a section on
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)’s
  spline bases in other fitters (gam, gamm4, brms) and on a spline given
  as a random-effect matrix (sommer, lme, lmer, glmmTMB): right
  treatment differences, but means at the spline’s 0 and curves that are
  only the straight-line part.

- New article “How predictmeans is checked”: every outside reference of
  the tests (SAS, Genstat, emmeans, pbkrtest, lmerTest, …) with its
  tolerance and test file, and the simulation studies with their
  findings, among them a new one on Kenward-Roger in small split plots
  with a whole-plot variance at or near zero.

- The overview article indexes questions (“Which treatment differs from
  the control?”) and designed experiments (blocks, split plot, alpha
  lattice, repeated measures, several sites, spatial) with the call and
  the section that shows each. The help of
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and the Getting started article say what a shared letter does not
  mean, with the forest plot of differences and `equivalence` as
  alternatives.

- New article “predictmeans for emmeans users”: each common emmeans call
  and its predictmeans call, the numbers of both side by side, and where
  they differ on purpose.

## predictmeans 2.0.2

### Changes that affect results

- Data read again from the call (no `data =`) are now checked against
  the fit, for every term (`log(x)`, `factor(b)`, `poly(x, 2)`,
  `ns(x, 3)`, …). A data frame changed after the fit stops with a
  message to refit or give `data =`, instead of giving other means
  without a word (an outside review saw an lm mean move from 8.77 to
  64.88). Reordered rows, `subset =` and rows with NA keep the means of
  the fit.

- A mean that cannot be estimated is now NA on every scale. Before, its
  class probabilities (ordinal fits) and its response-scale mean with
  `average = "response"` came back finite, with SEs and limits
  (e.g. `clm(rating ~ temp + alias)` with `alias` a copy of `warm`).
  Probabilities and response-scale means that use a non-estimable cell
  are NA; `mean_type = "overall"` of zero-inflated fits stops there with
  a message. Estimable differences are kept.

- Back-transformed means of a transformed response (`sqrt(y)`, `y^p`,
  `1/y`, `asin(sqrt(y))`, Box-Cox) and of sqrt and inverse links follow
  one rule, in every table, curve and plot:

  - a sqrt-scale interval through 0 is clipped at 0 before squaring (it
    was squared limit by limit and could exclude its own mean: 1.10 in
    \[9.23, 26.39\]; now \[0, 26.39\]);
  - a model-scale interval wholly outside the values the response can
    take has NA limits, and a mean or curve outside them has no SE; an
    interval of `1/y` that contains 0 has no response-scale interval
    (NA, with a message);
  - means that equal their own back-transformation (sqrt means of 1)
    keep their response columns and `bias_adjust`; decreasing inverses
    (`1/y`) no longer give the 1.x `mean_table` limits upside down;
  - odd powers (`y^3`, `y^-1`) are back-transformed on the whole line,
    so negative values no longer stop; `pm_boxcox(y, 0.5)` with
    `bias_adjust = TRUE` now equals `sqrt(y)`;
  - the `Bk_` columns of `mean_table` follow `bias_adjust` and
    `average = "response"` (they showed the median).

- `average = "response"` with factors confounded in the data gave NA
  without a word; the means now average the combinations that exist,
  with a warning, as on the link scale.

- Complete separation (no maximum likelihood estimate, so Wald SEs and
  p-values are artefacts). The means, curve points, slopes, pairs and
  contrasts that use the separated rows now have NA SEs, limits and
  p-values in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  and semireg means. Their estimates are their limits: -Inf or +Inf on
  the link scale, 0 or 1 on the response scale (ratios 0 or Inf), NA
  where the sign is not determined. Details:

  - the separated rows are found from the data (rows whose linear
    predictor keeps moving when the fit is iterated further; prior
    weights of 0 and offsets taken into account), not from the size of
    an SE; the signs come from the cone of directions in which the fit
    runs, do not depend on a covariate’s units and agree with
    detectseparation;
  - letters leave these rows out; plots of means and pairs draw
    -Inf/+Inf as open triangles at the edge, curve plots leave them out
    and say so; the test of two curves is not given;
    `semipred(contr = )` gives NA rows instead of stopping;
  - large but finite SEs (quasi-separation, few data, extrapolated ends)
    keep their Wald numbers with a caution; a band much wider than the
    rest is clipped at the edge of the view, with a caption;
  - also handled:
    [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html) (a
    degenerate SE) and monotone likelihood in Cox models (a level nested
    in a stratum, or whose subjects all leave before the first event, is
    NA instead of a difference of 0 with SE 0). An effect within a
    separated level (B in A + B) keeps its test; zero-inflated overall
    means over separated and other cells keep their SEs; smooths of
    separated levels are also named for mgcv `gam(s(x, by = g))` fits;
    [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
    no longer says “The fit is still valid” when a smooth is reduced to
    a straight line. Clean fits are not affected.

- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  on a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit left the smooths out (straight lines, without a warning); it now
  gives the curves of
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md).
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  on a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit now stops and points to `semipred(deriv = 1)`, and
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  points to `anova(fit)` (they used the fixed part only). Found by the
  AI evaluation in `dev/ai-eval/`.

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  of a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit no longer ignores options without a word: a number in `df_method`
  sets the df of all means and pairs, `equivalence` adds TOST p-values,
  and `vcov`, `permlist`, `exclude`, `data`, other `df_method` values
  and other `mean_type` values stop with a message (`meandecr`,
  `letter_ci` warn; `mean_type = "conditional"` is accepted). Bayesian
  fits stop on `average = "response"`.

- A term that computes its basis from the rows it is given (a function
  wrapping `ns()`, or `x - mean(x)`) is now found also in balanced data
  sorted by replicate, where the means and curves were silently wrong
  (at x = 5: 1.735 instead of 1.369). Such fits stop and say to write
  the basis in the formula.

- Resampling tests
  ([`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md),
  `permglmm()`, ordinal `clmm` fits) no longer give p = 1 when no
  resampled data set gave a statistic: such a p-value is NA, and when
  every refit fails the call stops and says why. When 5% or more of the
  refits fail, the advice says so (the p-values come from the others).

- `pm$LSD` follows the pairs: its maximum, minimum and mean (per factor,
  and per `atvar` level) are those of the pairs’ own LSDs, each with its
  own df and family, also without `atvar`. With Kenward-Roger or
  Satterthwaite df the pairs have different df; before, one df was used
  for all (Oats `lmer`, Tukey: largest LSD 34.33, was 33.47). The
  attribute `"Degree of freedom"` is the pairs’ df (a range when they
  differ). Fits with one residual df are unchanged. The `lsd_varies`
  advice gives the same range and says “unadjusted” for step-wise
  methods (holm, BH).
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  of
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  draws the simultaneous limits when the result has them.

- Letters are lowercase (a, b, c), as most journals print them,
  everywhere: `means$group`, the mean table, printed output, plots and
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md).
  `options(predictmeans.letters = "upper")` gives A, B, C as before. A
  factor named `group` is no longer overwritten by the letters (they are
  left out, with a message).

- mgcv soap-film smooths (`s(x, z, bs = "so")`): one point outside the
  boundary made every mean of the call NA; now only that point is NA,
  the advice says why and what to give, curve captions mention the gaps,
  and `contr =` gives NA there (it stopped with an obscure error).
  Sphere (`"sos"`) and Markov random field (`"mrf"`) smooths are checked
  against
  [`predict.gam()`](https://rdrr.io/pkg/mgcv/man/predict.gam.html).

- Fits of scam, gss, SpATS, fields and rms (`ols()`, `lrm()`, `cph()`)
  stop with a message that names the class and what to use instead, in
  every function that takes a model. scam fits took the `lm` route
  before, with the wrong coefficients.
  [`rms::rcs()`](https://rdrr.io/pkg/rms/man/rms.trans.html) and
  lspline’s bases work in [`lm()`](https://rdrr.io/r/stats/lm.html),
  [`glm()`](https://rdrr.io/r/stats/glm.html) and
  [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html).

- `varcomp(ci_method = "profile")` put one component’s profile limits on
  another for fits with random slopes; the intervals are now matched by
  name and checked against
  [`confint()`](https://rdrr.io/r/stats/confint.html).

- The back-transformed means of Poisson fits in the 1.x `mean_table`
  (`Bk_Mean`, `Bk_LL`, `Bk_UL`) are no longer rounded to whole numbers
  (0.33 \[0.16, 0.70\] was shown as 0 \[0, 1\]). The `means` table is
  unchanged.

### Changes to the result tables

- One column order in the `means` and `pairs` tables of every front end
  (predictmeans, contrastmeans, covariatemeans, semipred, pm_slopes,
  semireg and Bayesian means): the keys first (with `atvar`, its factors
  before the others), the model-scale statistics (the estimate with its
  precision and limits,
  `estimate std.error df conf.low conf.high adj.conf.low adj.conf.high`,
  then its test, `statistic p.value p.adj`: the limits sit next to the
  estimate they describe, as in the means table;
  [`summary()`](https://rdrr.io/r/base/summary.html) shows the limits
  that go with the p-values used), each back-transformed block whole
  (`response`, `response.std.error`, `response.conf.low`,
  `response.conf.high`; `ratio` with its limits), then `group`, `n`,
  `estimable`, `p.method`.
  [`summary()`](https://rdrr.io/r/base/summary.html) showed
  `response.std.error` before `estimate`; it now reads the same order.
  Bayesian tables: `posterior.sd` after `estimate`,
  `response.posterior.sd` after `response`.
- `pairs` has a `contrast` column (“A:L - B:L”; within a level of
  `atvar` without its factors, “A - B”).
- With `atvar`, `pairs` lists only the pairs within its levels (the
  families that are tested and adjusted); the pairs across levels, with
  no adjusted p-value, are left out. The advice on many unadjusted tests
  counted them too.
- The letters in `means$group` are stored without padding spaces
  (`group == "a"` works); printing aligns them.
- Ratio columns (`ratio`, `odds.ratio`, `hazard.ratio`, `time.ratio`)
  come with their SE (`ratio.std.error`, delta method, as emmeans) and,
  with simultaneous limits (`adj.conf.*`), their simultaneous limits
  (`ratio.adj.conf.low`, `ratio.adj.conf.high`); before, the ratio
  limits stayed pointwise under `adj = "tukey"` and the like. Same in
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)/[`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  pairs, semireg and Bayesian means.
- `tidy(x, scale = "response")` gives a table with the back-transformed
  means (or the ratios of pairs and contrasts) in the standard columns
  `estimate`, `std.error`, `conf.low`, `conf.high`, `adj.conf.*`, and a
  `scale` column naming them (“response”, “ratio”, “odds ratio”, …); the
  tests are the same on both scales and stay. `tidy(x)` is unchanged
  (`scale = "model"`). For predictmeans, contrastmeans, covariatemeans,
  semipred, pm_slopes (checks the scale the slopes were made on) and
  Bayesian results.
- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html) are
  re-exported (generics moved from Suggests to Imports: no other
  dependency), so `tidy(x)` works after
  [`library(predictmeans)`](https://dongwenluo.github.io/predictmeans/).
  Every result has a
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) in one
  vocabulary
  ([`?tidy_results`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)):
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md),
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md),
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)/[`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  (`what = "coefficients"` or `"anova"`),
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md),
  [`anova()`](https://rdrr.io/r/stats/anova.html) of lmer and semireg
  fits,
  [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md),
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md),
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md);
  row names go to `term`, `Std. Error`/`SE` to `std.error`, `Pr(>F)` to
  `p.value`, `Perm_p_value` to `p.perm`, … The printed results keep
  their names.
  [`glance()`](https://generics.r-lib.org/reference/glance.html) for
  contrastmeans, curves, pm_slopes and semireg fits.
- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) of a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit gives its fixed-effect coefficients, as for other fits; the smooth
  terms with `tidy(fit, "smooths")` (the default before).
- With a factor named `group`, the letters are kept in `.group` (as
  emmeans) instead of being left out.
- Joint F tests
  ([`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md),
  `contrastmeans(joint = TRUE)$joint`, the curves’ `settings$test`) name
  the F statistic `statistic`, as every other table; `$F.ratio` and
  `[["F.ratio"]]` still read it.
- `print(pm)` shows the means (the columns of `pm$means`) with a footer:
  the number of pairs and how many differ, SED, LSD, adjustment.
  `summary(pm)` adds the table of pairs (50 rows at most; all are in
  `pm$pairs`). The 1.x list is printed by `print(pm, legacy = TRUE)` or
  `options(predictmeans.print = "legacy")`; its elements are unchanged.
- Every print and summary method shows 4 significant digits; `digits =`
  in the call or `options(predictmeans.digits = )` changes it.
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  keeps 2 decimals.
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  prints 4 significant digits of the percentages.
- In R Markdown and Quarto a chunk that returns a result (predictmeans,
  contrastmeans, curves, pm_slopes, pm_joint, se_ranef, permmodels,
  varcomp, anova of a semireg fit) shows its
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  tables: every table [`print()`](https://rdrr.io/r/base/print.html)
  shows (the ANOVA and the coefficients of
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  the slopes and their pairs of
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
  the smooth terms of [`anova()`](https://rdrr.io/r/stats/anova.html) of
  a semireg fit, every row of
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)),
  the class probabilities of an ordinal fit, the equivalence tests when
  only `equivalence` is given), the advice once, under the last (none
  with `options(predictmeans.advice = FALSE)`); results
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  cannot set (curves of more than 20 points without `at`, Bayesian
  means) keep the console view. `options(predictmeans.knit = "console")`
  gives the console view of
  [`print()`](https://rdrr.io/r/base/print.html) for every result. The
  notes of the means say what
  [`print()`](https://rdrr.io/r/base/print.html) says: Kenward-Roger
  adjusted SEs, a sandwich covariance, normal (z) limits, permutation
  tests, the comparison intervals behind `letter_ci` letters, the
  equivalence tests; a column whose values would show as 0.00 gets more
  decimals.
- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  of means with back-transformed values uses the long layout by default
  (the wide grid holds one scale; an explicit `layout = "wide"` says
  where they are), and its note says how cells were averaged (“Over
  block: …”).
- With a step-wise adjustment (holm, BH, …)
  [`print()`](https://rdrr.io/r/base/print.html)/[`summary()`](https://rdrr.io/r/base/summary.html)
  label the LSD “not adjusted”, say in one line that no LSD goes with
  the adjusted p-values.
- [`print()`](https://rdrr.io/r/base/print.html)/[`summary()`](https://rdrr.io/r/base/summary.html)
  explain the comparison intervals (and say that the confidence limits
  are not for comparing means) only with `letter_ci = TRUE`, when the
  letters come from them; the intervals stay in `means` and
  `settings$comparison`, and `autoplot(interval = "comparison")`
  explains them in its caption.
- The note on back-transformed means says what they are: for a
  transformed response “the median of yield for one observation” (the
  inverse of a monotone transformation keeps the median of the normal
  model scale), “also the geometric mean” for `log(y)`, `log10(y)`,
  `log2(y)`; `bias_adjust = "taylor"` is labelled an approximate mean.
  Means over other factors add one line: the median (or mean) holds for
  each cell, and the cells are averaged on the model or link scale
  before back-transforming (`average = "response"` averages the
  back-transformed cells); `settings$back_transform$note`.
- [`print()`](https://rdrr.io/r/base/print.html)/[`summary()`](https://rdrr.io/r/base/summary.html)
  show a covariate held at one value once, in the “Covariates fixed at”
  line, not also as a constant column of the means (the `means` table
  and [`tidy()`](https://generics.r-lib.org/reference/tidy.html) keep
  the column).
- [`summary()`](https://rdrr.io/r/base/summary.html) shows `p.adj` only
  when it differs from `p.value` (an adjustment, or permutation
  p-values).
- `tidy(x, scale = "response")` of differences on the response scale
  (`contr_scale = "response"`) leaves out `statistic` (it is the
  model-scale one; `p.value` stays the model-scale test). A factor named
  `scale` keeps its name (the column naming the block is then `.scale`).
- [`summary()`](https://rdrr.io/r/base/summary.html) of Bayesian means
  gives their printed view, so `summary(pm)` works for every result.
- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  with a step-wise adjustment (holm, BH): one short note on the LSD
  instead of two.
- [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  prints the intercept’s missing permutation p-value blank, as in the
  ANOVA table.
- [`summary()`](https://rdrr.io/r/base/summary.html) of means from a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit stopped with “argument is of length zero”; their
  `settings$covariates` is now a data frame, as for other fits.

### New features

- Tables for a paper.
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  turns a result of
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  or an anova table into a report table: means with letters as
  superscripts (or in a column), SE and limits; two factors in a wide
  table with SE, SED and LSD rows; `atvar` levels as nested blocks;
  notes under the table (df, adjustment, SED and LSD,
  back-transformation, every caution of
  [`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md)).
  It computes nothing new and rounds only when it draws (`digits =` by
  role). It prints as text, LaTeX (`format(x, "latex")`) and Markdown,
  prints itself in R Markdown and Quarto, and
  `flextable::as_flextable(x)` makes a Word table.
  [`pm_publish_header()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md),
  [`pm_publish_note()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md),
  [`pm_publish_caption()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  and
  [`pm_publish_digits()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  change the look without touching a number;
  [`pm_inline()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  quotes a number for the text exactly as the table writes it;
  [`pm_publish_merge()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  and
  [`pm_publish_stack()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  combine tables. Curve tables use points of the curve only (`at =` in
  the call). `table = "probs"` gives the class probabilities of ordinal
  fits.

- Figures for a paper. `autoplot(pm, type = "bar", letters = TRUE)`
  writes the letters above each bar, with one average LSD bar for the
  whole chart and one caption sentence saying what the letters and the
  bar are.
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  now draws
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  contrasts and
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  components as forest plots.
  [`pm_figure()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
  gives any ggplot one text size, black axes and no grid, moves its
  title and caption to the legend text, and fits it to a single, 1.5 or
  double column (text 9, 10 or 11 pt; legend placement, letters and x
  labels adjusted when space is short).
  [`pm_save()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
  writes TIFF, PNG, PDF, EPS or SVG at that size and resolution. The
  sizes live in
  [`pm_publish_style()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
  (`options(predictmeans.publish = list(...))`).
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  results now always have class `pm_varcomp` (printed as before).

- More results draw with
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  (slopes, or with `what = "pairs"` their differences),
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  (a caterpillar plot per grouping factor and term), and
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  and
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
  (the histogram of the resampled statistic with the observed value and
  the p-value). The raw scheme,
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  and
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
  now keep their resampled statistics for this (`$dist`,
  `attr(, "perm_dist")`).

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md):
  `adj` now also asks for the comparisons. `adj = NULL` (the new
  default) asks for none; a method (`"none"` for unadjusted, `"tukey"`,
  …) compares the pairs and gives the p-value matrices and letters, as
  `pairwise = TRUE` did. `pairwise` is deprecated: it still works, with
  a message once per session. Results are unchanged; only an explicit
  `adj = "none"` now also shows the comparisons.

- [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  and
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  take `mean_type = "lp2"`, `"lp3"`, … for gam fits with several linear
  predictors (gaulss, multinom, …), as
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  do. Before, they always used the first.

- `semipred(contr = )` with several factors (`modelterm = "A:B"`)
  compares any two cells of the table of curves, by position (first
  factor slowest) or label (`"Lamb:Resistant"`); before, a combined
  factor had to be made and the model refitted.
  [`vignette("smooth")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md)
  shows why a factor of the cells (`s(x, C)`) is a different model from
  `s(x, A*B)`.

- `settings` of
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  records the weighting scheme (`weights`) and how covariates not given
  were set (`cov_reduce`: `"mean"`, `"median"`, `"average"` or
  `"function"`).

- New advice on the health of the fit, for every model class
  ([`?advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)):
  `param_at_boundary` (fitted values at the boundary of a non-identity
  link: complete or quasi-separation, naming the coefficients, levels
  and smooths involved), `component_at_boundary` (a zero-inflation part
  or negative binomial size at its bound), `loglik_na`, `aliased_fixed`
  (coefficients dropped and the factors confounded in the data),
  `vcov_not_usable` (no finite SE), and `vcov_engine_nan` for
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits. `few_re_levels` (a random factor with fewer than 5 levels) now
  shows on every front end of a mixed model;
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  and
  [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
  results carry advice; the advice of
  [`anova()`](https://rdrr.io/r/stats/anova.html) tables prints below
  the table. Plots of a result with such a caution say so in their
  caption; glmmTMB’s Hessian caution is left out only when one of these
  lines explains it.

- New advice for curves
  ([`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)):
  `extrapolation_cell` (curves beyond the data of their own level, of
  the cells they average over, or outside a surface’s data outline),
  `contr_overlap` (the two curves of `contr` have data over different
  ranges), `covariate_confounded` (a factor’s levels cover nearly
  disjoint covariate ranges) and `low_df_contrast` (a difference of
  curves with fewer than 5 df). New section in
  [`vignette("smooth")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md).

- An agent skill ships with the package (the open Agent Skills format:
  Claude Code, Claude apps and other agents):
  `system.file("skills", "predictmeans", package = "predictmeans")`;
  copy the folder into the agent’s skills folder. A short `SKILL.md`
  gives the workflow, the rules for reporting (every caution of
  [`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md),
  the scale of each number) and the pitfalls; one reference file per
  topic (result tables, scales, contrasts, curves, resampling,
  publishing, Bayesian fits) is read only when a task needs it.
  `llms-context.md` now points to these files. `dev/ai-eval/` evaluates
  the skill with AI agents.

- [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  writes the statistical model of a fit as equations for a paper: the
  model in symbols (effects notation, mu + alpha_i + (alpha gamma)\_ij +
  beta x_ij + e_ijk, with the distribution, what each index runs over
  and the contrasts that identify the effects), the regression notation
  (one coefficient per column, factor levels as indicators \[f = b\]) or
  the fitted equation with the estimates (significant digits). Text,
  LaTeX and Markdown (Word gets native equations through pandoc); R
  Markdown chunks render it. For lm, aov (also with `Error()` strata),
  glm, lmer, glmer, lme and gls fits: random intercepts and slopes with
  their covariance, nlme variance functions and correlations, and the
  estimated variance components in the fitted form. `type = "by"` writes
  one fitted equation per level of a factor in the covariates (an
  ANCOVA’s line per group, `poly(x, 2)` as a quadratic in x, a glm on
  the link scale with its exact response form, a mixed model’s typical
  unit); each coefficient is an exact contrast of the model’s
  coefficients, so `pm_publish(eq)` gives them with SEs, df
  (Kenward-Roger for lmer) and limits, as it does the coefficients of
  `type = "fitted"`. A spline in the covariate stops (no closed form).
  glmmTMB fits too: NB1, NB2, beta and Tweedie families, zero-inflation
  and dispersion models written as their own linear predictors. Ordinal
  fits (polr, clm, clmm: link of P(y \<= c) = theta_c - eta, with the
  thresholds) and multinom fits (log odds of each class against the
  first). betareg (mean and precision models), survreg (log T = eta +
  sigma W, the error of `dist`), coxph (log h(t) = log h_0(t) + eta),
  coxme (the same with normal random effects) and mmrm fits (errors
  correlated within subject, with the estimated variances and
  correlations). gam fits: each smooth written as f_j(x) with its basis
  (by-factor smooths, varying coefficients, random-intercept smooths as
  random terms) and its effective df when fitted; semireg fits: each
  smooth’s penalised part with its variance, the coefficient table with
  semireg’s df. Bayesian fits (brms, rstanarm, MCMCglmm; MCMCglmm
  poisson and categorical with their latent residual `units`): the same
  model with posterior medians; tables of posterior medians, SDs,
  credible intervals and pd (also by level, from the draws). Each
  equation row holds as many terms as fit on a line; the main vignette
  shows it in “The model as equations”. When the rounded equation would
  not give the fitted values (a year with its square), more digits are
  shown, with a note; `pm_publish(eq)` gives each coefficient the
  decimals of its SE. The fit’s advice (separation, singular fits) is
  stored and printed with the equation.

- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  makes tables of four more results:
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  (`table = "slopes"` or `"pairs"`),
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  (BLUPs with their SE and limits, by term; predicted values beside them
  with `predict = TRUE`),
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  (one row per test) and
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)/[`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  (`table = "anova"` or `"coefficients"`, with the permutation p-values
  and their note). The notes say what the numbers are: the scale of the
  slopes, the type of SE, the df method, the number of permutations.
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  results now record the term tested (`attr(, "modelterm")`).

- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  of an [`anova()`](https://rdrr.io/r/stats/anova.html) table leaves out
  the `(Intercept)` row of Type III tables (it tests whether the average
  of the cell means is zero; SAS and Genstat do not show it);
  `intercept = TRUE` keeps it.
  [`anova()`](https://rdrr.io/r/stats/anova.html) itself is unchanged.

- `pm_slopes(scale = "response")` gives the slopes of the mean on the
  response scale: for a Poisson fit the change in the expected count per
  unit of the covariate, for a logistic fit the change in probability,
  with delta-method SEs, at `at`. The inverse link, or the inverse of a
  transformed response, is chosen as in
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md);
  other factors are averaged on the link scale first, as
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  does (with no other factor this equals
  `emmeans::emtrends(regrid = "response")`). The advice says which mean
  the slope is of (a typical cluster, offset at 0, …). The default
  (`"link"`) is unchanged.

- Class probabilities of Bayesian ordinal fits (`mean_type = "prob"`):
  each is the posterior median of one class’s probability, and the
  medians of a mean need not sum to 1 (each draw’s probabilities do). A
  note (`bayes_prob_medians`) gives their sums when some mean’s sum is
  more than 0.001 from 1 (0.96 to 0.98 in the brms examples of the
  tests) and says that the posterior means, which sum to 1, are the
  averages of the draws.

### Installation and speed

- predictmeans now needs R 4.4.0 or later (was 3.6.0): the current
  Matrix, mgcv and MASS, which it imports, need R 4.4, so the old
  minimum was never tested.

- glmmTMB moved from Imports to Suggests: installing predictmeans brings
  32 packages fewer (32 instead of 64, no TMB compilation on Linux), and
  [`library(predictmeans)`](https://dongwenluo.github.io/predictmeans/)
  loads in 1.6 s instead of 2.5 s. glmmTMB fits work as before, also
  when read with [`readRDS()`](https://rdrr.io/r/base/readRDS.html) in a
  session without glmmTMB loaded;
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  and glmmTMB fits ask for glmmTMB when it is not installed.
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  of a glmmTMB fit no longer needs glmmTMB attached.

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  of a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit with many means no longer builds the covariance of all pairs (1 GB
  at 150 means): 150 means take 4.3 s and 0.5 GB instead of 17.5 s and
  1.5 GB, with the same results. The full matrix is built only for
  `adj = "mvt"`.

- [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  curve tests and simultaneous bands (`contr`, `band = "simultaneous"`)
  compute one chi-square quantile per distinct df instead of one per
  point. When the points share their df (often so for generalized fits,
  as in the
  [`?semireg_tmb`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  example) the simulation takes about a tenth of the time. Results are
  unchanged.

- Permutation and bootstrap p-values of many pairs
  ([`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  or
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  with a `permlist` of refits): each refit’s SEs come from the variances
  only, not the full covariance of all pairs; with 50 means (1,225
  pairs) and 199 refits the call takes 0.7 s instead of 7.2 s. The joint
  F of the refits is computed only for `contrastmeans(joint = TRUE)`.
  Results are unchanged.

- Many means: the SEs of the pairs come from the rows of K V by index,
  and the rank of the pairs’ contrasts is computed only for
  `adj = "scheffe"`, the one method that uses it.
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  of 200 means (19,900 pairs) takes 0.3 s instead of 1.2 s. Results are
  unchanged (to 1e-14: sums in another order).

- `adj = "mvt"` makes the correlation of the pairs one family at a time
  (all the pairs, or those within a level of `atvar`) and checks the
  family size first: 200 means (19,900 pairs, more than the 1000 mvtnorm
  handles) stop in 0.5 s with a message that names the size and the
  alternatives, instead of after 50 s and 7 GB of memory; with `atvar`
  the memory falls by the share of pairs across levels. Results are
  unchanged.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits and refits ([`anova()`](https://rdrr.io/r/stats/anova.html),
  variance-component tests) put the smooth designs into Z in one step,
  not one copy of Z per smooth, and the effective df is summed over the
  nonzeros, not read from a full matrix product
  ([`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md),
  which does not use it, skips it):
  [`anova()`](https://rdrr.io/r/stats/anova.html) of a fit with six
  smooths takes 4.3 s instead of 6.0 s. Results are unchanged (the
  effective df to 1e-15).

### Bug fixes

- [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  on
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)/[`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits with an empty cell stopped with “NA subscripts” or “missing value
  where TRUE/FALSE needed”. The curves of observed cells now equal those
  of the same model without the empty cell, the empty cell’s curve is
  NA, marginal curves average the observed cells with a warning, and
  `contr` compares two curves on the cells both have (column `over`).
  With `deriv`, `mean_type = "overall"`, `boundary` or row-wise
  `bias_adjust` such a comparison stops with a message.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md):
  `s(x, by = f1:f2)` now stops with a message pointing to `s(x, f1:f2)`,
  `s(x, f1*f2)` or a combined factor (it failed later in
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md));
  a random curve written with `||` stops with “Write a random curve with
  ‘\|’”.

- With `average = "response"` the pairs’ ratios were headed “Ratio of
  the means”, but they are exp of the model-scale difference, not the
  ratio of the response means shown (which average the back-transformed
  cells). The column and plot labels now say “ratio of the model-scale
  means” (“odds ratio of the model-scale means”), and a note (advice
  `ratio_model_scale`) gives both numbers where they differ, which
  happens when the effect is not the same in every cell averaged over. A
  `cov_reduce` function is recorded in `settings$cov_reduce` by its
  code, not as “function”.

- gls and lme fits whose data changed after the fit (a column edited,
  rows added) gave other means without a word: these fits have no model
  frame to compare with. Their data are now checked against the fit (the
  fixed part rebuilt from them gives the fit’s fitted values, the
  response its fitted values plus residuals), and a mismatch stops with
  the possible causes. lme fits use the copy of the data they keep, so a
  later change does not matter. The `data` you give comes first for
  every class: a gls fit ignored it and an lmer fit with the right
  `data` stopped; data given that are not the fit’s now stop for lm, glm
  and lmer too; for gls and lme they may hold all rows or only those the
  fit used (row names renumbered or not), and are checked once per call.
  With `na.exclude`, the correlation groups of lme/gls fits (permutation
  whitening) lost as many rows again as there were missing values.

- The parametric bootstrap of
  `varcomp(test = TRUE, test_method = "bootstrap")` and
  [`anova()`](https://rdrr.io/r/stats/anova.html) of semireg fits gave p
  = 1 when every refit failed; the p-value is now missing, with a note
  (“all 30 bootstrap refits failed”). The test label counts failed draws
  (“parametric bootstrap (15 draws, 15 failed)”) and says “stopped
  early” only when the stopping rule stopped it (before, any failed draw
  was reported as stopping early). Numbers of draws are checked:
  `nboot`, `nperm`
  ([`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md),
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md))
  and `nsim`
  ([`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md),
  [`permindex()`](https://dongwenluo.github.io/predictmeans/reference/permindex.md),
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md))
  must be positive whole numbers (`heritability(nboot = 0)` stays
  allowed); `nboot = 0` gave p = 1 and `nboot = 2.5` ran 2 draws.

- `permmodels(exact = TRUE)` with `perms` holding every permutation (a
  complete enumeration) gave exact p-values in its own tables only:
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  with that permlist still counted the observed data once more ((b +
  1)/(B + 1)) in the unadjusted and max-\|t\| p-values (`adj = "tukey"`,
  `"mvt"`, `"westfall"`) and took the permutation limits from the k-th
  largest \|t\| of sampled permutations. They now use b/B and the
  (floor(alpha B) + 1)-th largest \|t\| (checked against a count over
  all 720 permutations of 6 observations). Permutation limits are taken
  from the statistics rounded as the p-values are, so they exclude 0
  exactly when p \<= alpha, also when a permuted \|t\| ties with the
  observed one (limits move by at most 5e-7 SE). A refit that fails
  makes the enumeration incomplete: then (b + 1)/(B + 1), with a
  warning.

- Permutation limits with a Freedman-Lane permlist (the
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  default for lm, gls, lme, lmer and GLMs): each pair’s p-value comes
  from the model with that pair alone set to 0, but its limits (also the
  `"bonferroni"` and `"sidak"` ones, the LSD and the comparison
  intervals) came from the permutations of the model with all pairs set
  to 0, so a pair could have p \<= alpha and limits that include 0 (1 of
  66 pairs in an Oats example). They now come from the same permuted
  statistics as its p-value. Max-\|t\| p-values and simultaneous limits
  (`"tukey"`, `"mvt"`, `"westfall"`) keep the joint distribution.

- Means the data do not identify, in gam and
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits: with a factor level aliased with a covariate (a covariate that
  takes one value per level) and the covariate held at another value, a
  gam gave the mean with mgcv’s zeroed (poisson) or split (gaussian)
  coefficients and a semireg fit ignored the covariate; both marked it
  estimable. Such means are now NA, with their non-estimable pairs, as
  for lm and lmer; by default each level takes its own value of such a
  covariate, as for other models.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  means: cells without data are left out of the means, as for other
  models; they showed a mean of 1 with SE 0 on the response scale, a
  vcov row of 0 and a df. A mean that cannot be estimated now has NA df
  too, in every class.

- `varcomp(test_method = "bootstrap")`,
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
  and
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  of GLMMs with `ncore > 1` on Windows asked every worker to load
  glmmTMB (now in Suggests) and left the workers running when that
  failed; workers now load only the fit’s package, and a package they
  cannot load stops with a clear message and closes them.

- Cox and survreg fits with `tt()`,
  [`pspline()`](https://rdrr.io/pkg/survival/man/pspline.html),
  [`ridge()`](https://rdrr.io/pkg/survival/man/ridge.html) or an
  interaction with
  [`strata()`](https://rdrr.io/pkg/survival/man/strata.html) stop naming
  the term before the data are read; with some survival versions a
  `tt()` term was reported as changed data.

- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md):
  the note on covariates read “Means at = , x at the value of each
  level.” when no covariate was held at one value; it now names only the
  level-wise ones.

- semireg means named the model scale “Predicted mean” for logits and
  logs, and a binomial or Poisson semireg fit with smooths only was
  labelled “the typical cluster (random effects at zero)”: the smooths
  are not clusters; it is the mean. Bayesian curves published “Limits:
  pointwise (normal reference distribution)” with an empty SE column;
  they now give posterior SDs and credible intervals.

- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  of Bayesian slopes
  ([`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  of an rstanarm or brms fit) gave a frequentist table: “z tests”, empty
  SE and p columns, “slopes of the mean” for link-scale slopes. It now
  gives the posterior median, posterior SD, credible limits and pd, says
  the slopes are on the link scale (e.g. “log(mean of cnt)”) and, with
  `adj`, that the limits are a simultaneous credible band. Bayesian
  curve differences say the response scale comes from the draws.

- [`print()`](https://rdrr.io/r/base/print.html) of semireg means used
  its own layout, which listed the pairs’ tests also without `adj`; it
  now uses the layout of every other
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  result (means, SED/LSD footer, back-transformation; pairs with
  [`summary()`](https://rdrr.io/r/base/summary.html)).

- A `trans` given for a response transformed in the model formula was
  used without a word, also when it is not that transformation’s
  inverse: `trans = exp` for `log(y + 2)` gave means 2 too high. It is
  still used, with a warning that names both (predictmeans,
  covariatemeans, semipred, Bayesian means), and the note no longer
  calls the result a median. `trans` is usually not needed: the exact
  inverse is found from the formula or the link; the help says so, and
  the message now reads “trans = I: no back-transformation”.

- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  (and [`plot()`](https://rdrr.io/r/graphics/plot.default.html))
  silently ignored an argument it does not take, so a misspelling such
  as `autoplot(pm, typr = "pairs")` drew the default means plot. Every
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  method now stops on it and names the closest argument (“unknown
  argument ‘typr’; did you mean ‘type’?”).

- Without `adj` (no comparisons asked for),
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) of
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  reported the pairs’ t tests (“276 pairwise comparisons; 92 with p \<
  0.05”). They now give the SED and LSD and say that `adj` compares the
  pairs; `settings$compare` records whether comparisons were asked for.
  The same for semireg means (which also gave letters); with only
  `equivalence`, the equivalence tests (`p.equiv`) are printed, no
  others.

- [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  stored the F, p and permutation p columns of its `ANOVA` table as text
  (the Residuals row was blanked with ““); they are numbers now, blank
  only when printed, as in
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  (whose Residuals row now prints blank instead of NA). The printed F
  values keep their trailing zeros (26.2510).

- [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  of a Cox or survreg fit labelled its hazard or time ratios
  `odds.ratio`; they are now `hazard.ratio` and `time.ratio`.

- coxme fits with
  [`strata()`](https://rdrr.io/pkg/survival/man/strata.html) work in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  (the stratum term is left out of the grid, as for coxph). coxme stores
  no contrasts, so the design is rebuilt and checked against the fit; if
  `options(contrasts = )` has changed since fitting, predictmeans now
  stops and says so instead of giving means on another coding.

- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  of `semipred(sm_term = )` names the smooths left out of the curves
  (`settings$sm_left_out`).

- [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  and
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  of Bayesian fits record the covariates held fixed
  (`settings$covariates`), so
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  names them too (“Curves at z = 5.086”).

- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  tables now say at which covariate values their numbers are (“Means at
  x = 5.5, z = 0.4895”): means, contrasts, curves and their differences;
  before, a table of means of `y ~ f*x` did not say that they were at
  the mean of x.
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  record the values in `settings$covariates`, as
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  did.

- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  of pairs with ratios (log and logit links): spanning headers “Model
  scale” and “Ratio” tell the two sets of limits apart.

- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  of
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md):
  readable component labels (`Block`, `Subject: pressure`,
  `Subject: cov((Intercept), pressure)`, `Residual`,
  `Correlation: Rho`);
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  keeps its row names and stores the labels in `attr(, "labels")`. With
  `test = TRUE` the table has the LRT and p-value columns and a note
  with each hypothesis and reference distribution (they were left out).

- [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  stops when `at` has more than one value; it returned unlabelled rows
  and mislabelled pairs.

### Documentation and wording

- The help pages
  [`?tidy_results`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  and `?predictmeans-defunct` have a usage section (an R-devel check
  NOTE).

- The DESCRIPTION title and text, the README and
  [`vignette("predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/predictmeans.md)
  now name all model classes covered (ordinal, survival, Bayesian
  `brms`, `rstanarm` and `MCMCglmm`) and the tables and figures for a
  paper. The vignette checks the model and reads
  [`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md)
  before the means, says what `adj` asks for, and lists the articles.
  [`vignette("checking")`](https://dongwenluo.github.io/predictmeans/articles/checking.md)
  and
  [`vignette("contrasts")`](https://dongwenluo.github.io/predictmeans/articles/contrasts.md)
  read more plainly, interpret the results they show (the negative
  binomial wool ratios, the equivalence test, the advice on unadjusted
  contrasts) and link to the related vignettes.
  [`vignette("response-scale")`](https://dongwenluo.github.io/predictmeans/articles/response-scale.md)
  no longer points to the removed `transOff` and `count` arguments (an
  offset goes inside `trans`), explains when response-scale limits are
  clipped or NA, and reads the ratios it shows;
  [`vignette("missing-cells")`](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md)
  adds a reporting rule for means with `over` and NA means.
  [`vignette("smooth")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md)
  gave the removed `level = 0.05` / `level = 0.1` for the band (now
  `conf_level`), and
  [`vignette("resampling")`](https://dongwenluo.github.io/predictmeans/articles/resampling.md)
  said
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  handles only lmer and glmer fits (it handles lm, glm, gls, lme,
  glmmTMB and clmm fits too); both now say what an NA p-value means, and
  no vignette points to files that are only in the package sources (the
  SAS, Genstat and migration checks are linked on GitHub instead).
  [`vignette("migrating")`](https://dongwenluo.github.io/predictmeans/articles/migrating.md)
  lists the lowercase letters and the R 4.4 requirement among the
  changed defaults, and advice, report tables and the new model classes
  under “New in 2.0”. The overview article links every vignette and
  article from its task table; the “other classes” article no longer
  says brms and MCMCglmm fits stop (they have their own code since
  2.0.1).

- Help pages: clearer titles for
  [`?predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`?contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  and
  [`?covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md);
  [`?contrastmeans`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  names the confidence-limit columns as returned (`adj.conf.low`,
  `adj.conf.high`, not the 1.x names) and says to use `adj = "mvt"` for
  Tukey-type contrasts; Bayesian mentions include MCMCglmm; files in the
  package sources are linked on GitHub; James Curran is listed among the
  authors.

- Advice says one fact per sentence (`singular_fit`, `variance_at_zero`,
  `nonestimable_means`, `pointwise_regions`, `bias_adjust`,
  `extrapolation`);
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  no longer print a separate message for a singular fit or for contrasts
  on common cells.

- The note under letters reads “no difference detected at the 5% level …
  (not evidence that they are equal)”. The survival advice says that a
  Cox model without a frailty gives marginal hazard ratios and that
  robust SEs by cluster change only their SEs. Printed results with
  `contr` say the limits include “0 (no difference)”.

- Help:
  [`?predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  (arguments `data`, `trans`, `average`, the `group` column),
  [`?permmodels`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  (NA p-values),
  [`?anova.lmerMod`](https://dongwenluo.github.io/predictmeans/reference/anova.lmerMod.md)
  (loading predictmeans changes
  [`anova()`](https://rdrr.io/r/stats/anova.html) of one lmer fit for
  the session), `contr_scale` of
  [`?covariatemeans`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)/[`?semipred`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  (a ratio or odds ratio on a log axis with the line at 1), `SE_contr`
  of
  [`?semipred`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  (equals `ses`).

- [`vignette("smooth")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md):
  the random curve reads `(s(x, k = 10) | g)` (a stray backslash before
  `|`); new sections and a
  [`?semipred`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  example on curves by two factors with an empty cell and on reading
  `contr` plots. The survival article shows the new advice wording.

- Internal checks (no change to results): two tests compared a column
  that does not exist and now compare `estimate`; the timing check of
  pull requests fails when a call that runs in the base branch fails,
  the CRAN build script checks the PDF and HTML manual and stops on
  check errors or warnings (and, for a release, notes), the
  reverse-dependency check fails when one gets worse, and CI lists the
  suggested packages installed and the tests skipped, and its R-devel
  and “as on CRAN” checks fail on a NOTE.

The 2.0.1 notes below are the CRAN release of 2026-12-03.

- [`?semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md):
  the comparison of two curves (`contr` with a simultaneous band) moved
  into `\donttest{}`, so the examples of
  [`?semireg`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`?semireg_tmb`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  each run in about 2 s (R CMD check notes examples over 5 s).

- Help pages, README, vignettes and articles show `summary(pm)` after
  each `pm <- predictmeans(...)`.

- The agent skill (`inst/skills/predictmeans`) now says how to choose
  the model before predictmeans (counts: Poisson, then negative binomial
  or quasi-Poisson when overdispersed; a baseline as a covariate;
  repeated units as random effects) and that “the mean of each
  treatment” is the model’s adjusted mean, not the raw average. An AI
  evaluation had found agents fitting `lm` to overdispersed counts and
  reporting raw means beside an ANCOVA.

- The skill has a new reference, `design.md`: the model for each design
  (experimental unit of each factor, split plots, pseudoreplication,
  repeated measures, crossovers, incomplete blocks, covariates, unequal
  numbers, overdispersion, zero inflation, log responses), with the
  common wrong model. SKILL.md starts from the design and asks for the
  reason the model fits; 1.x argument names are no longer shown anywhere
  in the skill.

- [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  is listed with the tools for a paper (README, package help, the help
  of
  [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  and
  [`pm_figure()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md),
  the skill’s `publishing.md`, which had no section on it); the README
  gives the pairs columns in their order (limits before the test).

## predictmeans 2.0.1

Changes since 2.0.0 (CRAN, 2026-11-24).

### Changes that affect results

- `gam` fits of non-gaussian families (binomial, Poisson, …): means,
  curves and comparisons now use the covariance corrected for the
  estimated smoothing parameters, `vcov(fit, unconditional = TRUE)`, as
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  does for
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits; standard errors are a few percent larger. `vcov = vcov(fit)` or
  `options(predictmeans.semi_unconditional = FALSE)` gives the earlier
  ones. Gaussian, [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) and
  multi-predictor (e.g. `gaulss`) fits are unchanged.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md):
  smooths written alike (two `bs = "user"` bases on the same covariates,
  `s(x) + s(x, k = 5)`) were merged into one random-effect block, so the
  fit silently held one smooth; each now has its own block and a tagged
  label (`"s(u,v)[b1]"`, the basis function’s name, else `"s(x)[2]"`),
  equal to [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) with the
  same bases. `sm_term` picks them by label, block or term as written.
  The smooth table shows each block’s label.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits user bases with dependent columns or with more columns than
  observations, e.g. the five PSANOVA blocks of SpATS or LVIS on a field
  grid with missing plots (before: refused). Checked against Genstat 24
  on a 150-plot grid: REML, treatment means and SEs equal to 1e-6. Bases
  defined only at the data’s points (a grid lookup) fit quietly;
  `semipred(deriv = )` says why slopes are not available.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  runs lme4’s convergence check (as
  [`lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) and
  [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) do; it was
  skipped), stores it in the fit (read by
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)),
  and a failed check gives an advice line (`not_converged`). Generalized
  fits now use the `bobyqa` optimizer unless `control` is given: with
  `nloptwrap` they often failed the check (one test fit stopped 6e-6
  short in logLik). GLMM results move slightly (about 1e-4 in the
  means). The check counts parameters as
  [`glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) does, and
  `control = glmerControl()` is accepted (it stopped with an error
  before). The advice names a remedy that fits the engine
  (`glmmTMBControl()` for
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md),
  rescaling for lme4’s “nearly unidentifiable”), and says nothing for a
  glmmTMB Hessian warning that comes from a variance at zero.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  keep the formula’s environment, as
  [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) do: a basis function
  or knots defined inside the function that made the formula were not
  found (“object not found”).

- A gaussian
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit saved with [`saveRDS()`](https://rdrr.io/r/base/readRDS.html) and
  read back failed in
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  `semipred(unconditional = TRUE)` and Satterthwaite df (“NULL value
  passed as symbol address”): the stored deviance function does not
  survive saving. It is now rebuilt from the fit’s data when needed; the
  results equal those before saving.

- [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  settings said “unconditional” when the smoothing-parameter correction
  was asked for but not available for the fit (the conditional
  covariance was used). They now record what was used, and an advice
  line (`inference_fallback`) says what fell back, also when
  Satterthwaite df could not be computed at some points (normal limits
  there; also named in `df_method`).

- [`update()`](https://rdrr.io/r/stats/update.html) of a gaussian
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fit’s `$semer` (a new random part, as
  [`lmerTest::ranova()`](https://rdrr.io/pkg/lmerTest/man/ranova.html);
  also used by `varcomp(test = TRUE)` on `fit$semer`) refitted without
  the prior weights and offset, and ignored `.` in the new formula. It
  now keeps both and the fit’s control, and `~ . - (1 | h)` works. A new
  response or fixed part, which
  [`update()`](https://rdrr.io/r/stats/update.html) cannot change, stops
  with a message instead of being ignored.

- Refits of
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits with an [`offset()`](https://rdrr.io/r/stats/offset.html) term in
  the formula (smooth tests of
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  `varcomp(test = TRUE)`,
  [`update()`](https://rdrr.io/r/stats/update.html)) counted that offset
  twice, so their likelihood-ratio tests were wrong. The offset is now
  counted once.

- Smooths on coordinates in small units (order 1e-5) lost a term of
  their fixed part (the x:w of a surface), a different model than the
  same data in other units; the check is now relative to each column.
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  also stops with a plain message for a smooth of a covariate with one
  value, a smooth block that is zero at every observation or has one
  coefficient, and coordinates far from 0 for their range (centre them).
  The penalties of `lvis`/`pspline2d` are stored sparse (0.1 MB instead
  of 69 MB on a 30 x 40 grid).

- `bias_adjust = TRUE` with a wide random variation (e.g. a logit with
  `sigma = 5`) could give probabilities below 0: when two quadrature
  rules disagreed, the second-order formula was used with a warning. The
  mean is now found by adaptive integration (equal to
  [`integrate()`](https://rdrr.io/r/stats/integrate.html) to 1e-10, also
  for a log with a wide SD), and it stops when no mean exists: the
  back-transformation has a pole (a reciprocal, however far from the
  mean) or leaves its domain within 38 SDs. The second-order formula is
  used only with `bias_adjust = "taylor"`. This affects
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  and
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md).

- `semireg(subset = )` with a smooth stopped with an internal error,
  because the smooth was built on all rows. The rows are now chosen once
  (subset, then complete cases), and the smooths, weights and offset are
  built from them. A weights or offset vector given outside the data
  follows the same rows.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md):
  a user basis with `xt = list(null = "constant")` also got the
  covariate’s slope as a fixed term (the line spans the constant). The
  smallest fixed part is now tried first, so it gets the constant only.

- `semipred(at = )`: named columns were ignored, so
  `cbind(v = .2, u = .8)` predicted at u = .2, v = .8. Named columns are
  now matched to `covariate` by name, a data frame is accepted, and
  missing, extra or repeated names stop with a message. An unnamed
  matrix is still taken in the order of `covariate`.

- `semipred(boundary = )`: the points outside the boundary were hidden
  from the tables but still entered the test of equal surfaces (`contr`)
  and `pred_df`, so the test could be driven by points not shown. They
  are now left out before anything is computed, so the bands, df, test
  and tables use the same points.

- `anova(<lmer fit>, type = "I")` now uses Kenward-Roger df and F, like
  Types II and III, and `ddf = "Satterthwaite"` gives the previous
  table; both equal SAS PROC MIXED `HTYPE=1`. Type III tests a nested
  term (`A + A:B`) within each level of the outer factor, as SAS (it had
  0 df), and the “empty cells” note no longer appears for nested factors
  or for factors that only have main effects.

### New features: Tests and degrees of freedom

- [`anova()`](https://rdrr.io/r/stats/anova.html) of `lmer` fits:
  `type1_basis = "fitted"` builds Type I hypotheses from the fitted
  model (X’V^-1X), as Genstat, instead of X’X (SAS, lmerTest; the
  default); `ddf = "KR-average"` gives Genstat’s d.d.f. with an
  unadjusted F. Together they reproduce Genstat’s Wald and F statistics;
  Genstat prints each term’s Type II d.d.f., here each test has the
  d.d.f. of its own hypothesis.

- Inner-outer df of aggregated binomial GLMMs (`cbind(y, m - y)`,
  `weights` = trials) and of `clmm` with case weights count the cases in
  the residual stratum, so aggregated data and one row per case get the
  same df (`settings$df_cases`; weights that are not whole numbers count
  rows). Counting rows rejected 0-2.6% of true null hypotheses at 5% in
  simulations, counting trials 3.7-4.3%;
  `options(predictmeans.inner_outer_count = "rows")` counts rows, as SAS
  GLIMMIX does (DDFM=CONTAIN; checked by a SAS run). Trials assume
  binomial variation within clusters (with overdispersion the model
  leaves out they gave 9.25%, rows 3.5%): the advice
  `overdispersion_trials` (a caution when the fit’s Pearson test gives p
  \< 0.05, a note when p \< 0.2) says to add an observation-level random
  effect or to count rows.

- Ordinal models:
  [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html) and
  [`ordinal::clm()`](https://rdrr.io/pkg/ordinal/man/clm.html) fits
  (location effects). Means on the latent scale (as emmeans’
  `mode = "latent"`), pairs as log odds ratios of a higher class, z
  tests; `mean_type = "prob"` adds the class probabilities at each mean
  and `mean_type = "mean_class"` the expected class, with delta-method
  SEs (over other factors: each cell’s probabilities averaged, as
  emmeans; advice `ordinal_cell_average` says so). Also
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) fits,
  for a typical subject (random effects at 0), with the inner-outer df
  of GLMMs (z tests rejected 11% of true nulls at 5% with 6 clusters).
  Checked against emmeans. Summaries say “z tests” when the df are
  infinite. [`VGAM::vglm()`](https://rdrr.io/pkg/VGAM/man/vglm.html)
  fits of the ordinal families `cumulative`, `propodds`, `acat`,
  `cratio` and `sratio` with `parallel = TRUE`: the same latent means,
  oriented so that a positive difference means higher classes, whatever
  the family and `reverse` (SEs from VGAM’s expected information). vglm
  fits of other families (e.g. `poissonff`), which gave link-scale means
  with t tests before, now stop with a message.
  [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html),
  [`VGAM::vglm()`](https://rdrr.io/pkg/VGAM/man/vglm.html) with
  [`multinomial()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  and ordinal vglm fits with non-parallel slopes: the class is a factor
  of the means, pairs within each class. `mean_type = "prob"` (default):
  class probabilities on the logit scale, back-transformed with limits
  inside 0-1, pairs as log odds ratios (with two classes the same as a
  binomial glm); `"prob_diff"`: differences of probabilities (as
  emmeans’ `mode = "prob"`); `"link"`: the model’s linear predictors;
  `"mean_class"` for ordinal families. Probabilities averaged over other
  factors on the probability scale; delta-method SEs, z tests; advice on
  separation (a class absent at some levels). Checked against emmeans;
  other functions stop for these fits. Where the cumulative curves of a
  non-parallel fit cross (negative probabilities), the means that use
  those points are NA with a caution.

- [`ordinal::clm()`](https://rdrr.io/pkg/ordinal/man/clm.html) fits with
  nominal or scale effects (`nominal =`, `scale =`), refused before:
  class probabilities as for non-parallel vglm fits (`"link"` only
  without scale effects); equal to `predict.clm()` with its SEs (logit,
  probit, cloglog, loglog links).

- [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html):
  `bias_adjust = TRUE` with `mean_type = "prob"` or `"mean_class"` gives
  population-average class probabilities (integrated over the random
  intercepts by adaptive numerical integration), with delta-method SEs
  that include the random-effect variances; checked against numerical
  integration and the probit closed form. Random slopes stop.

- [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  and
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  take [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html)
  fits (tests with few clusters): a parametric bootstrap of the Type II
  Wald tests under the global null (random intercepts), whose `permlist`
  gives bootstrap p-values of the latent pairs in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md);
  and re-randomisation of each variable applied to whole clusters,
  within strata (fixed blocks, other cluster-level variables, coarser
  random effects), exact (all allocations enumerated) when there are at
  most `nperm`, with a note on the smallest attainable p-value (6
  clusters split 3/3: 20 allocations, p at least 0.1). In simulations
  with 6-12 clusters the default inner-outer t tests (3.4-5.4% at 5%)
  and the bootstrap (3.7-5.1%) held the level, z tests did not (9-11%);
  the permutation was valid but weak.

- `weights = "proportional"` (and `"outer"`, `"cells"`, `"flat"`) count
  cases instead of rows where a row holds several: binomial and
  quasibinomial responses of any class (trials) and class responses
  (multinom, polr, clm, clmm, vglm with case weights). Aggregated data
  and one row per case then weight the factor combinations alike (as
  emmeans); covariates are still set from the rows.
  `settings$weights_by` says which. semireg means stop for weights other
  than `"equal"` (they were ignored).

- New article “Ordinal and categorical responses”: latent means of
  cumulative link models, class probabilities of multinomial and
  non-parallel fits, the scales and the checks.

- New
  [`corAR1xAR1()`](https://dongwenluo.github.io/predictmeans/reference/corAR1xAR1.md):
  the separable AR1 x AR1 correlation of row x column field trials (as
  Genstat’s `VSTRUCTURE AR,AR` and ASReml’s `ar1(row):ar1(col)`), with
  an optional nugget, for
  [`nlme::gls()`](https://rdrr.io/pkg/nlme/man/gls.html) and
  [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html); every predictmeans
  tool works with it (Kenward-Roger df, means, SEDs,
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)).
  On Genstat’s Slate Hall trial phi and the variances agree to Genstat’s
  printed digits, the 25 means and all 300 SEDs within 5e-6, and the
  variety test’s d.d.f. with `df_method = "KR-average"`. Kenward-Roger
  and Satterthwaite df for gls and lme now leave out variance components
  (and a nugget) estimated at 0, and a failed Kenward-Roger falls back
  to Satterthwaite; `na.exclude` fits no longer break them.
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
  advice now points to it (or to a smooth `t2(row, col)` trend). New
  article “Spatial analysis of a field trial” (Slate Hall: variogram,
  AR1 x AR1 with and without a nugget, the
  [`t2()`](https://paulbuerkner.com/brms/reference/s.html) trend).

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  of gaussian
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits: pairs (fixed-effect contrasts) get Kenward-Roger adjusted SEs
  and df, the same as the fit’s mixed model (`$semer`) gives (coverage
  of 95% limits in simulations 94.9%, unadjusted 94.2-94.5%); the means
  keep Satterthwaite df; `vcov_adjust = FALSE` for the unadjusted
  results. [`summary()`](https://rdrr.io/r/base/summary.html) of these
  results works (it failed: no `estimable` column); means of cells
  without data are NA with a message (they were NaN).
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  of semireg fits stops with a pointer to `predictmeans(fit, )` or
  `contrastmeans(fit$semer, )` (it gave unadjusted SEs with df Inf
  labelled “residual”).

- `corAR1xAR1(by_group = TRUE)` with `form = ~ row + col | trial`: a phi
  pair (and nugget) for each trial; with `trial / variety` and
  `varIdent(~ 1 | trial)` each trial gets the estimates, SEDs and
  Kenward-Roger df of its own fit (checked against separate fits).

- [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits with a `propto()` term (for example a spline plus an AR1 x AR1
  plot effect with supplied correlations):
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  gives Satterthwaite df (they were Inf, checked against lmerTest on the
  same model),
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  reports and tests the multiplier of the supplied matrix (it stopped),
  and the fit’s convergence caution is carried into
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md).
  `varcomp(fit$semer, test = TRUE)` on a
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fit stops with a pointer to `varcomp(fit, test = TRUE)` (its refits
  were another model).

- `lme` fits with `pdBlocked` random effects (e.g. rows and columns
  within replicates in one field-wide group, with
  [`corAR1xAR1()`](https://dongwenluo.github.io/predictmeans/reference/corAR1xAR1.md)):
  Kenward-Roger and
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  work (they failed: the joined formula dropped a level); equal to
  `lmer` on the same model. No more “contrast will be ignored” warnings
  for such fits.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  and
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  results draws their
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  (it failed).

- The article “Spatial analysis of a field trial” compares blocking and
  spatial models by AIC on a common fixed part (AR1 x AR1, SpATS, LVIS,
  thin-plate spline, with and without blocking, after Williams’ VSNi
  blog), draws the best model’s surface in 2-D and 3-D, and checks the
  models on a simulated trial with a known truth. The same models in
  Genstat 24 (`dev/genstat/spatial-slatehall.gen`) give the same
  deviances and SEDs (LVIS, SpATS, AR1 x AR1, blocks).

- [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  and
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
  of `gls` and `lme` fits with a grouped correlation: the normalized
  residuals were misplaced when the data were not sorted by the groups
  (nlme’s `residuals(type = "normalized")`, off by up to 2 standard
  deviations); they are now whitened group by group. For
  [`corAR1xAR1()`](https://dongwenluo.github.io/predictmeans/reference/corAR1xAR1.md)
  fits the plots are taken in row and column order, so the residuals do
  not depend on the order of the data.

### New features: Mixed models and variance components

- New
  [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md):
  line-mean (entry-mean) heritability from an `lmer` fit with random
  genotypes, in the standard form and the mixed-model forms of Cullis et
  al. (2006), Piepho and Möhring (2007) and Oakey et al. (2006), for
  unbalanced trials; `method = "all"` shows them side by side.
  `method = "family"` gives the narrow-sense heritability of a single
  plant from half-sib or full-sib families (`relationship`), and
  `"repeatability"` that of single records; `"reliability"` (mean
  reliability) and `"simulated"` (Piepho and Möhring’s simulated r2).
  Plot means: `within_variance`, `within_n` give the single-plant
  variance. SEs: delta method, or a parametric bootstrap (`nboot`).
  Works with weights, several genotype x environment terms, genotypes
  nested in a fixed factor (with a note) and boundary fits (genotypic
  variance 0). Reproduces every value of Schmidt et al. (2019, Figure 1)
  for the oats alpha design.
- [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  of 0/1 binomial models with a link other than logit, probit or cloglog
  (e.g. cauchit) uses the working variance; it reported a residual
  variance of 0 (R2 100%).

### New features: Semiparametric models

- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  has a `vcov` argument, as
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md):
  e.g. `vcov = vcov(fit, unconditional = TRUE)` for a `gam` fit,
  corrected for the estimated smoothing parameters.

- `s(x, bs = "user", xt = list(basis = f, penalty = S))` in
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)/[`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md):
  a basis from any package with a penalty of your own, e.g. a P-spline
  from a B-spline basis and a difference penalty (the same fit as
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)’s `bs = "ps"`).
  The penalty’s null space (e.g. the straight line) becomes the fixed
  part. Without `penalty` the coefficients stay iid, as before.

- An expression with an empty index in the formula
  (e.g. `cbind(...)[, -1]` in a user basis) no longer stops
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  with “argument”a” is missing”.

- Satterthwaite df of gaussian
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and `lmer` fits with one variance per random term use exact
  derivatives of the REML deviance instead of numerical ones where that
  is faster (smooth bases, crossed random effects): the same df (within
  1e-6), a 20 x 25 spatial grid 3.7 s -\> 0.1 s.

- [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  help: the smoothing-parameter correction is first-order (mgcv also
  adds a second-order term), and a simultaneous band holds over the
  predicted points only; their number is in `settings$band_points`.

- `bias_adjust = TRUE` now averages over random slopes and random curves
  (`glmer`, `glmmTMB`,
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)):
  each mean or curve point gets the variance of its own random part, z’
  Sigma z (before: a stop asking for `sigma`), also for slopes on
  `scale(x)`, `poly(x, 2)` or `ns(x)` (the fit’s centring, coefficients
  and knots). The SD used is in `settings$bias_adjust` of
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  and
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  (one per mean when it differs; then an advice line says the pairs’
  ratio is a typical cluster’s). Checked against closed forms,
  [`integrate()`](https://rdrr.io/r/stats/integrate.html) and lme4’s own
  random-effect design.

- [`predict()`](https://rdrr.io/r/stats/predict.html) for
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits: population predictions at new data (fixed effects and smooths,
  other random effects at zero), on the link or response scale, with SEs
  (the smoothing-parameter correction as in
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)),
  or the prediction matrix (`type = "lpmatrix"`). Equal to
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  at its points; for a gaussian fit equal to
  [`mgcv::predict.gam()`](https://rdrr.io/pkg/mgcv/man/predict.gam.html)
  of the same model.

- New spatial spline bases for
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  ([`?spatial_splines`](https://dongwenluo.github.io/predictmeans/reference/spatial_splines.md)):
  `s(col, row, bs = "lvis")` (linear variance with interaction splines:
  linear B-splines, first differences) and
  `s(col, row, bs = "pspline2d")` (cubic P-splines, second differences;
  product interaction as Genstat’s TENSORSPLINE, or
  `xt$interaction = "sum"` as SpATS’s PSANOVA). They have one variance
  per component or grouped (`xt$penalty`), and a declared field grid
  (`xt$grid`) keeps the knot spacing over missing plots. `lvis` (three
  variances or one) and `pspline2d` with the sum interaction match
  Genstat 24 fits of the same bases (REML, treatment means, SEs and the
  surface to about 1e-6). The product interaction is Genstat’s
  TENSORSPLINE with `xt$center = FALSE` (raw coordinates; checked
  against Genstat 24.2); the default centres the coordinates, so the fit
  does not depend on their origin. Each component is its own block,
  named by it (`s_col_row_smooth_col`, …). Slopes (`semipred(deriv = )`)
  are one-sided at the ends of the grid; `lvis` has none (piecewise
  linear).

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  stops for two smooths of the same covariates and `by`
  (`s(u) + s(u, k = 5)`), whose variances are not identified (mgcv only
  warns); user bases are exempt. It also stops for a smooth block with
  one independent column per observation (its variance is the
  residual’s), and keeps lme4’s checks of the model’s own random terms
  next to bases wider than the data. `subset` takes negative indices and
  row names, as [`lm()`](https://rdrr.io/r/stats/lm.html).

- [`anova()`](https://rdrr.io/r/stats/anova.html) of
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits with tests of smooth variances, and joint tests of all blocks of
  a smooth (a [`t2()`](https://paulbuerkner.com/brms/reference/s.html)
  term, `lvis`/`pspline2d` components, the levels of `s(x, by = f)`;
  `joint =` for own sets). Their p-values are conservative (simulation
  in
  [`?anova.semireg`](https://dongwenluo.github.io/predictmeans/reference/anova.semireg.md));
  near your level use `joint_method = "bootstrap"`.
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  on
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits.

- Fits print a short account of the smooth terms (a
  [`te()`](https://rdrr.io/pkg/mgcv/man/te.html) term is fitted as
  [`t2()`](https://paulbuerkner.com/brms/reference/s.html); both are
  shown, and kept in `attr(tidy(fit), "requested")`);
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and other
  methods work.

### New features: Plots

- One look for every plot: one colour set with 3:1 contrast on white
  (Okabe-Ito colours for groups, ordered so the first five pass),
  transparent bands and points, a lighter
  [`theme_bw()`](https://ggplot2.tidyverse.org/reference/ggtheme.html),
  and the 1.x dashed red reference line, now thicker, on every line of
  no difference.
- Bar charts (`autoplot(type = "bar")`) cut confidence and comparison
  intervals at the bars’ base 0 when all bars of a panel have the same
  sign; the caption says so, and the means table keeps the full limits.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) works on
  every result
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws: also Bayesian means,
  [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md),
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
  and
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  results.

### New features: Model checking and advice

- New
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md):
  the sample variogram of a model’s residuals over a row x column field
  layout or coordinates (also latitude/longitude, by direction), one per
  trial with `by`, with a global envelope from data simulated from the
  fitted model and a test of spatial pattern; advice suggests a spatial
  model when neighbouring plots are more alike than the model allows.
  The estimator reproduces Genstat’s `FVARIOGRAM` (Brooms Barn example).
  `pm_check(row = , col = )` adds the check. Rows or columns numbered
  within blocks stop with a message.

### New features: Results and extension

- [`pm_coef()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
  of an `aov` fit keeps its aliased coefficients as `NA`, as for `lm`
  and `glm`; every front end now reads a fit’s coefficients and
  covariance only through
  [`pm_coef()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
  and
  [`pm_vcov()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md).
- [`?pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
  says what a new model class gets: means and pairs need
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`terms()`](https://rdrr.io/r/stats/terms.html);
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  and
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  also [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) (else they
  stop and say so); the other functions list the classes they handle.
- `mmrm` fits (repeated measures) are supported: mmrm’s own df for every
  mean and pair
  ([`df_1d()`](https://openpharma.github.io/mmrm/latest-tag/reference/df_1d.html))
  and joint tests
  ([`df_md()`](https://openpharma.github.io/mmrm/latest-tag/reference/df_md.html),
  with the scaled Kenward-Roger F). They equal SAS PROC MIXED for an
  unstructured covariance and AR(1) with missing values (Satterthwaite;
  Kenward-Roger with `vcov = "Kenward-Roger-Linear"`); advice
  `mmrm_kr_parametrisation` when mmrm’s default Kenward-Roger covariance
  is used.
- `betareg` fits (proportions): the mean model with z tests, means
  back-transformed to proportions; equal to emmeans.
  [`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html) is tested
  against emmeans too.
- [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits with a `propto()` term whose glmmTMB Hessian is not positive
  definite gave an error in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  (“infinite or missing values”); they now get z tests, labelled
  “Satterthwaite not available”.
- `bias_adjust = TRUE` stops for models without random effects on a link
  scale (`glm`, `betareg`, …): the inverse link already gives the mean.
  Before, `sigma` was applied and the result was labelled a
  bias-adjusted mean.
- Survival models:
  [`survival::coxph`](https://rdrr.io/pkg/survival/man/coxph.html) (with
  strata, `cluster =` robust SEs and
  [`frailty()`](https://rdrr.io/pkg/survival/man/frailty.html) terms),
  [`coxme::coxme`](https://rdrr.io/pkg/coxme/man/coxme.html) and
  [`survival::survreg`](https://rdrr.io/pkg/survival/man/survreg.html),
  with Wald z tests; equal to SAS PROC PHREG and LIFEREG on the same
  data. The results say what the numbers are (log hazards relative to
  the data’s average linear predictor, the same for any coding of the
  factors, and hazard ratios; median, mean or characteristic survival
  time for `survreg`); terms that give no mean (`tt()`,
  [`pspline()`](https://rdrr.io/pkg/survival/man/pspline.html),
  [`ridge()`](https://rdrr.io/pkg/survival/man/ridge.html), interactions
  with [`strata()`](https://rdrr.io/pkg/survival/man/strata.html)) stop
  by name; an advice line says whether hazard ratios are conditional
  (frailty, random effect) or population-averaged (robust SEs). Before,
  `survreg` went through emmeans with t tests on the residual df.
- [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md):
  survival curves S(t) of each level of a term at a stated covariate
  pattern (stratified Cox models: the baseline of each stratum; no
  values past the last follow-up time), with pointwise limits and the
  median survival time (Cox:
  [`survfit()`](https://rdrr.io/pkg/survival/man/survfit.html);
  `survreg`: analytic with the delta method; checked against
  [`survfit()`](https://rdrr.io/pkg/survival/man/survfit.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`psurvreg()`](https://rdrr.io/pkg/survival/man/dsurvreg.html)), drawn
  by
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).
- `autoplot(type = "pairs")`: a forest plot of the pairwise comparisons
  for any model, with simultaneous limits when adjusted; ratios (hazard,
  time, odds ratios, ratios of means) on a log axis. Pairs of Cox models
  gain `hazard.ratio` columns, of `survreg` `time.ratio`.
- [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  and
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  of survival fits check what applies: deviance residuals, proportional
  hazards ([`cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html),
  a test per term and global, scaled Schoenfeld plots) for Cox models, a
  Cox-Snell plot for `survreg`; before, they tested Cox residuals for
  normality.
- Bayesian fits (`brmsfit`, `stanreg`):
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  summarise the posterior draws of every mean, difference and contrast
  through the same K matrix (posterior median, posterior SD,
  equal-tailed credible interval, probability of direction; no df, no
  p-values). Back-transformation per draw; `bias_adjust = TRUE` averages
  over the random effects of each draw. With `adj`, simultaneous bands
  (Besag et al. 1995) and letters; `equivalence` gives the posterior
  probability within the margins.
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md),
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  (Nakagawa, per draw),
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  (Rhat, ESS, divergences) and
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  (trace and density by chain) work on them; `autoplot(type = "draws")`
  draws the posterior of each mean or difference;
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  (curves and their differences) and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  work on them too;
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  gives the joint posterior region through 0 (contour probability
  (b + 1) / (S + 1)). brms
  [`cox()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
  [`cumulative()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  (class probabilities with `mean_type = "prob"`), zero-inflated and
  hurdle families (overall means with `mean_type = "overall"`: the
  response averaged over the cells, as brms’
  [`posterior_epred()`](https://mc-stan.org/rstantools/reference/posterior_epred.html),
  and their ratios); random slopes in `bias_adjust`,
  [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  and marginal survival curves. brms Weibull, log-normal and exponential
  models: time and hazard ratios per draw, and
  [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
  curves (`marginal = TRUE`: averaged over the random effects). brms
  [`categorical()`](https://paulbuerkner.com/brms/reference/brmsfamily.html):
  class probabilities as for `multinom` fits (with `bias_adjust = TRUE`,
  averaged over the random effects);
  [`mixture()`](https://paulbuerkner.com/brms/reference/mixture.html):
  the overall mean, and the means of ordered components. MCMCglmm:
  `us()` and `idh()` random structures, and ordinal fits (class
  probabilities of an observation).
  [`pm_draws()`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md)
  is the adapter generic for other Bayesian classes. Checked against
  emmeans’ draws, bayestestR, brms,
  [`survreg()`](https://rdrr.io/pkg/survival/man/survreg.html) and SAS’s
  Bayesian LIFEREG, PHREG and MCMC fits; new article.
- New article “Survival analysis of a clinical study”: Cox models and
  their checks, hazard ratios, forest plot and survival curves, ties,
  strata and robust SEs, frailty models and
  [`coxme()`](https://rdrr.io/pkg/coxme/man/coxme.html), accelerated
  failure time models with Cox-Snell plots, a Bayesian Weibull frailty
  model, and the comparison with SAS PROC PHREG and LIFEREG.
- Every main function was run on 27 model classes (a table in the
  other-classes article; checked by the tests): each works, or stops
  with a message that names the classes it handles. Fixed on the way:
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  of `vglm` fits when VGAM is not attached,
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  of `coxme` fits, and
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  of an unsupported class now says which classes it handles.
- Other model classes without an adapter (e.g. `rq`, `gee`) work in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  and
  [`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)
  through emmeans’ linear basis (with its df), else through the
  derivatives of marginaleffects’ link-scale predictions when they are
  exactly linear. Means equal emmeans’ for the same grid (offsets left
  out); `settings$source` and advice `foreign_basis` say which was used.

### Bug fixes

- `gam` fits with several linear predictors (`gaulss`, `gammals`,
  `twlss`, `ziplss`, `multinom`, `mvn`, …) gave wrong means: the other
  predictors (scale, shape, zero part) were added in. The means are now
  those of the first (location) predictor, as `predict.gam()[, 1]`, with
  a note saying so.

- Response-scale means of `gam` fits with `twlss` and `gammals` (the
  mean of the response, as `predict(type = "response")`), and of
  `ziplss` (hurdle Poisson) with `mean_type = "overall"`: the mean p
  lambda / (1 - exp(-lambda)), with delta-method SEs from both linear
  predictors, and ratios of these means.
  `covariatemeans(mean_type = "overall")` gives their curves.
  `mean_type = "lp2"`, `"lp3"`, … gives the means of another linear
  predictor (e.g. the standard deviation of `gaulss`, on mgcv’s “logb”
  scale) on its own scale.

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  of a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  or
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fit ignored `trans`, `bias_adjust` and `sigma` without a word. They
  are now used, as in
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md);
  `average = "response"` stops (not yet available for these fits).

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  of a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  or
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fit ignored `cov_reduce` (covariates were always at their means). It
  is now used for the fixed and smooth parts alike; with splines the
  mean at the mean covariate and the average of the curve over the data
  differ.

- A term whose basis is recomputed from the rows it is given (e.g. a
  function wrapping `ns()` or
  [`poly()`](https://rdrr.io/r/stats/poly.html) without
  [`makepredictcall()`](https://rdrr.io/r/stats/makepredictcall.html))
  now stops with advice: its means and curves were silently wrong (as is
  [`predict()`](https://rdrr.io/r/stats/predict.html) for such fits).
  Spline bases written in the formula (`bs()`, `ns()`, splines2) are
  checked against [`predict()`](https://rdrr.io/r/stats/predict.html).

- Estimability checks (means, their pairs, empty-cell contrasts, slopes)
  no longer depend on the units of a covariate: with a site mean in
  large units an aliased slope was reported as 0 with SE 0.

- [`anova()`](https://rdrr.io/r/stats/anova.html) of `lmer` fits: a
  factor nested in another only in the data (`y ~ G + T`) is tested
  within it in Type III, as with `G/T`, with a caution to write `G/T`;
  balanced nested designs are no longer called unbalanced; ML fits get
  Satterthwaite df with a message instead of a Kenward-Roger label; a
  failed Kenward-Roger adjustment in Types II and III falls back to
  Satterthwaite.

- [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  gives no pairs when the slopes are equal by the model (no covariate x
  term interaction).

- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  drew curves that the data do not identify (a covariate constant within
  the levels of a factor in the model, as a site mean with site; or a
  function of other factors). It now stops with a message pointing to
  `contr =` and
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
  which estimate the differences between curves; single points that
  cannot be estimated are NA, with advice.

- [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  gave a slope of 0 with SE 0 when the covariate is aliased with a
  factor (a site mean with site in the model). Such slopes are now NA,
  with advice; their differences are kept. The slopes table has an
  `estimable` column, as the means table.

### Documentation

- Tests now check
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  and
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  of [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) fits against
  [`predict.gam()`](https://rdrr.io/pkg/mgcv/man/predict.gam.html) for
  the common smooth types (thin-plate, cubic, cyclic, P-, B-, Duchon,
  adaptive, Gaussian-process, tensor, factor `by`, random-effect and
  factor smooths), and
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  with shrinkage and cyclic smooths (`bs = "ts"`, `"cc"`, `"cp"`)
  against [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html). The
  [`ti()`](https://rdrr.io/pkg/mgcv/man/te.html) error of
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  now says why and points to
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html).

- [`vignette("smooth")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md):
  which spline to use with which model, and a basis with a penalty of
  your own.

- [`vignette("predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/predictmeans.md)
  and the README say when to use predictmeans and when emmeans or
  marginaleffects.

- Examples are kept in one place each, with links from elsewhere: the R²
  vignette is a short start that links to the Piepho (2023) article; the
  overview article is a short tour with a table of where each task is
  shown, and its five semiparametric examples moved to a new article
  “Semiparametric regression: worked examples”.

- Vignettes reordered so each starts with what a reader needs first:
  [`vignette("predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/predictmeans.md)
  goes from the example to the comparison with emmeans and
  marginaleffects (now near the end, and no longer saying Bayesian fits
  are not handled);
  [`vignette("resampling")`](https://dongwenluo.github.io/predictmeans/articles/resampling.md)
  starts with the table of which test to use;
  [`vignette("missing-cells")`](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md)
  defines a cell before the first example. Worked examples of contrasts,
  permutation tests and survival models each have one home
  ([`vignette("contrasts")`](https://dongwenluo.github.io/predictmeans/articles/contrasts.md),
  [`vignette("resampling")`](https://dongwenluo.github.io/predictmeans/articles/resampling.md),
  the survival article); other pages link to it.

- New data sets `yates_missing`, `harvey_lsmeans` and `john_alpha`
  (copied from agridat, MIT licence, so no new dependency), each
  analysed in a vignette and checked against a SAS PROC MIXED `DDFM=KR`
  run:
  [`vignette("missing-cells")`](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md)
  has Yates’ NPK trial with 9 missing plots,
  [`vignette("sas")`](https://dongwenluo.github.io/predictmeans/articles/sas.md)
  Harvey’s LS-means example, and
  [`vignette("checking")`](https://dongwenluo.github.io/predictmeans/articles/checking.md)
  an alpha lattice.

- Article “Other model classes”: mmrm (Satterthwaite and Kenward-Roger
  df, joint tests, the SAS check), betareg, quantile regression through
  emmeans, survreg and coxph, and what stops and why.

## predictmeans 2.0.0

predictmeans 2.0.0 is a major release. Defaults changed where
simulations or the literature showed a more reliable method; each such
change names the argument that gives the 1.x result. Results are checked
in the tests against SAS PROC MIXED and Genstat runs, pbkrtest, nlme and
emmeans. Every removed argument or function stops with its 2.0 spelling,
the value given filled in; nothing is silently ignored.
[`vignette("migrating")`](https://dongwenluo.github.io/predictmeans/articles/migrating.md)
shows 1.1.1 and 2.0 code side by side.

### Breaking changes

#### Removed functions

| Removed | Use instead |
|----|----|
| [`smZ()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md), `smoothZ =` | smooths in the formula of [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md) / [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md), e.g. `s(x, bs = "os")` |
| [`permglmer()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md), [`permglmmTMB()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md) | [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md) (they were the same function) |
| [`permanova.lmer()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md) | `permmodels(model, type = )` (Freedman-Lane; other p-values) |
| [`R2_glmm()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md) | `R2_model(model)` (same values, as numbers) |
| [`ci_mcp()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md) | `predictmeans(..., letter_ci = TRUE)` |

#### Renamed arguments

- Dotted names are snake_case: `conf.level` -\> `conf_level`, `letterCI`
  -\> `letter_ci`, `as.is` -\> `as_is`, `test.statistic` -\>
  `test_statistic`, `max.degree` -\> `max_degree`, `drop.unused.levels`
  -\> `drop_unused_levels`. Result columns keep the broom names
  (`conf.low`, `std.error`, `p.value`).
- `level` (a significance level) -\> `conf_level = 1 - level` in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md),
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
  [`permstats()`](https://dongwenluo.github.io/predictmeans/reference/permstats.md),
  [`PMplot()`](https://dongwenluo.github.io/predictmeans/reference/PMplot.md).
  In
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  `level` was a confidence level already: `conf_level` with the same
  value.
- `Df` -\> `df_method = <number>`; `df_term(type = )` -\>
  `df_term(df_method = )`.
- `covariateV` -\> `at` in
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md),
  [`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md).
- `semipred(semireg = )` -\> `semipred(model = )`; `simultaneous = TRUE`
  -\> `band = "simultaneous"`.
- `permlmer(lmer0, lmer1)` -\> `permlmer(model0, model1)`.
- `residplot(level = )` -\> `re_level`; `CookD(idn = )` -\> `id`.
- `semireg(ngbinomial = TRUE)` -\>
  `semireg_tmb(family = glmmTMB::nbinom2)`.

#### Removed arguments

- Back-transformation: `transOff` (put the offset inside `trans`,
  e.g. `trans = function(x) exp(x) - 1`); `count` (Poisson and negative
  binomial means are detected); `responsen` (read from the model).
- Printing: `prtnum`, `ndecimal`, `prt`. Nothing is printed during a
  call; use `print(x)` or `print(x, digits = )`.
- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  plot arguments: `plot`, `plot_args`, `which.plots`, `mplot`,
  `barplot`, `pplot`, `bkplot`, `prtplt`, `plotord`, `lineplot`,
  `lsd_bar`, `jitterv`, `plottitle`, `plotxlab`, `plotylab`, `basesz`.
  `plot = FALSE` is still accepted.
- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  (`trellis`, `plotord`, `mtitle`, `ci`, `point`, `jitterv`) and
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  (`trellis`, `scales`, `plotord`, `ci`, `point`, `jitterv`, `threeD`):
  use
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  on the result; `plot_args = list(...)` still works (superseded).
- `newwd`
  ([`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
  [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md),
  [`PMplot()`](https://dongwenluo.github.io/predictmeans/reference/PMplot.md)),
  `residplot(ask)`, `PMplot(margin, legendx)`: ggplot2 draws in the
  current device.
- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md):
  `ncenter`, `nscale`, `resp_scale` (variables are used as they are);
  `predict_info` in
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  (always kept).
- `permmodels(fo = )`: the formula is read from the model.

#### Other changes to scripts

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  draws no plots. Use `autoplot(pm)` or `plot(pm)` with
  `type = "means"`, `"bar"`, `"ci"` (the 1.x back-transformed plot) or
  `"pvalue"`. The result has no `predictmeansPlot` or
  `predictmeansBarPlot`.
- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  and
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  draw only when asked: `plot = TRUE`,
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  or `options(predictmeans.plot = TRUE)`.
- `pairwise` defaults to `NULL`: comparisons are made when `adj`,
  `atvar`, `permlist`, `letter_ci` or `pairwise = TRUE` asks for them.
  `pairwise` only sets what is printed.
- The “Pairwise LSDs” matrix is no longer printed; each pair’s LSD is in
  `pairs$lsd`.
- `covariatemeans()$pltdf` is now `$pred_df` (as in
  [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md));
  `$pltdf` still works with a message.
- `semipred(threeD)` / `autoplot(type = "3d")` gives one plotly widget,
  not a list.
- [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  returns class `"contrastmeans"` with `adj.conf.low`/`adj.conf.high`
  columns;
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  column `slope` is now `estimate`.
- [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  returns a data frame (class `pm_ranef`);
  [`as.list()`](https://rdrr.io/r/base/list.html) gives the 1.x list of
  SE matrices.
- [`summary()`](https://rdrr.io/r/base/summary.html) of a
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  /
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fit returns a list with the mixed-model summary in `$model`.
- Results keep the data needed for plots, not the fitted model.
- `fit$knots_lst`, `range_lst`, `type_lst` and `smoothZ_call` are gone;
  refit models saved with
  [`smZ()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md).
- [`library(predictmeans)`](https://dongwenluo.github.io/predictmeans/)
  attaches lme4 and nlme only. glmmTMB moved to Imports and lmerTest to
  Suggests: call
  [`library(glmmTMB)`](https://github.com/glmmTMB/glmmTMB) or
  [`library(lmerTest)`](https://github.com/runehaubo/lmerTestR) when
  needed.
- car, pbkrtest, HRW, lmeInfo, lmeSplines, plotly and splines2 moved to
  Suggests; plyr is no longer used. mgcv moved to Imports.
- `ncore` defaults to 1 (was 3) in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
  and
  [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md).
- `residplot(id)` defaults to 3: the three largest residuals are
  labelled.

### Changes that affect results

- REML `lmer` fits use Kenward-Roger adjusted standard errors in
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
  [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  and
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md),
  as SAS `DDFM=KR` and emmeans. Unbalanced designs change slightly. 1.x:
  `vcov_adjust = FALSE`.
- Kenward-Roger uses the observed information of the variance
  parameters, as SAS; it stays valid with missing values. pbkrtest’s
  version: `df_method = "KR-expected"`.
- Degrees of freedom are chosen by model class (`df_method = "auto"`):
  Kenward-Roger for REML `lmer`, `lme` and `gls`; Satterthwaite for ML
  fits; inner-outer df for GLMMs; z tests for Poisson, binomial and
  negative binomial `glm`. Simulations showed the old df rejected too
  often (or too rarely for `glm`). 1.x: `df_method = "residual"` (or
  `"containment"` for `lme`/`gls`).
- [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  uses Freedman-Lane permutations (`method = "auto"`), so other terms
  keep their effects. 1.x: `method = "raw"`.
- Permutation tests of mixed models decorrelate residuals with the
  symmetric square root of their covariance; the 1.x Cholesky factor
  depended on the order of the data. Raw p-values for mixed models also
  differ.
- Permutation p-values are (b + 1)/(B + 1) unless `perms` holds a
  complete enumeration.
- [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
  with different fixed effects refits both models by ML, so the permuted
  statistic is the printed likelihood ratio.
- [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  defaults to the prediction error SE (`type = "prediction"`, SAS “Std
  Err Pred”), larger than 1.x. 1.x: `type = "conditional"`.
- Type III tests do not depend on the model’s contrasts (sum-to-zero
  hypotheses, as SAS Type 3).
- Means over empty cells keep the 1.x average of the observed cells, but
  their pairs are compared on the cells both means have; the 1.x
  comparison rejected too often in simulations.
- Means that depend on aliased coefficients are `NA`, with a message;
  estimable differences are shown.
- [`aov()`](https://rdrr.io/r/stats/aov.html) with `Error()` is analysed
  by strata, as Genstat, with missing values estimated as Genstat’s
  ANOVA. It was refitted as `lmer`. 1.x: fit the mixed model yourself.
- A response transformed in the formula (`log(y)`, `log(y + c)`,
  `sqrt(y)`, …) is back-transformed by default. `trans = I` keeps the
  model scale. A given `trans` is now used also for models with a link.
- `bias_adjust = TRUE` gives the mean exactly by quadrature. The
  1.x-style second-order formula: `bias_adjust = "taylor"`.
- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  with a log link or `trans = exp` draws the back-transformed fitted
  value; 1.x added half the SE.
- The printed LSD goes with the adjusted p-values (Tukey HSD,
  Bonferroni, Sidak, Scheffe, mvt critical values); with `atvar` it uses
  the pairs within each level. `adj = "none"` is unchanged.
- `letter_ci = TRUE` reads letters from comparison intervals at the
  comparisons’ level; drop a 1.x `level = 0.166`.
- [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  limits are two-sided at the stated level (1.x defaults gave 90%).
  Gaussian
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits get t limits with Satterthwaite df; generalized fits include
  smoothing-parameter uncertainty (`unconditional`).
- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  uses the `nloptwrap` optimizer. 1.x:
  `control = lmerControl(optimizer = "bobyqa")`.
- Gaussian
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  fits are REML, as documented (they were ML).
- `glmer` Poisson back-transformed means are counts, as for `glm` and
  `glmmTMB`.

### New features

#### Means and comparisons

- Stable result tables `means`, `pairs` and `settings` with fixed column
  names; [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`glance()`](https://generics.r-lib.org/reference/glance.html),
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) methods. The 1.x
  elements are kept.
- `weights = "equal"`, `"proportional"` (SAS `OM`), `"outer"`,
  `"cells"`, `"flat"` for averaging cells.
- Adjustments `"sidak"`, `"scheffe"` and `"mvt"`; adjusted confidence
  limits `adj.conf.low`/`adj.conf.high`.
- Comparison intervals: two means differ when their intervals do not
  overlap.
- [`contrast_family()`](https://dongwenluo.github.io/predictmeans/reference/contrast_family.md),
  [`specify_contrast()`](https://dongwenluo.github.io/predictmeans/reference/specify_contrast.md)
  (contrasts by level name),
  [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  (joint F tests and slices),
  [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  (slopes per level), `contrastmeans(joint = TRUE)`.
- Equivalence tests (`equivalence =`); robust covariances
  (`vcov = "HC0"` to `"HC3"`, `~ cluster`, or a matrix or function).
- Response-scale means with delta-method SEs, ratios and odds ratios;
  `average = "response"`;
  [`pm_boxcox()`](https://dongwenluo.github.io/predictmeans/reference/pm_boxcox.md)
  and
  [`pm_yeojohnson()`](https://dongwenluo.github.io/predictmeans/reference/pm_boxcox.md)
  for formulas.
- `mean_type = "overall"` for zero-inflated glmmTMB models.
- [`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)
  handles [`poly()`](https://rdrr.io/r/stats/poly.html), splines,
  transformations, `gam` smooths, covariates by name and combinations of
  factors that are not a model term; `cov_reduce` and `exclude`.
- Faster with many means and pairs; more than 100 means without
  comparisons skip the pair table.

#### Tests and degrees of freedom

- `df_method = "Kenward-Roger"`, `"KR-expected"`, `"KR-average"`
  (Genstat), `"Satterthwaite"`, `"containment"`, `"between-within"`,
  `"inner-outer"`, `"residual"` or a number, also for `lme` and `gls`.
- [`anova()`](https://rdrr.io/r/stats/anova.html) of `lmer` fits with
  Kenward-Roger or Satterthwaite F tests, Types I, II, III, without
  lmerTest.
- Kenward-Roger and Satterthwaite computed without n x n matrices; much
  faster.

#### Mixed models and variance components

- [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  for every model class, with observed-information SEs and Satterthwaite
  intervals; `test = TRUE` tests each component (likelihood ratio,
  boundary mixture or parametric bootstrap).
- [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  for `lmer`, `glmer`, `glmmTMB`, `lme` and `semireg` fits, with any
  covariance structure; checked against SAS PROC MIXED; `predict = TRUE`
  adds the fixed part to each BLUP.
- [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  with `method = "piepho"` or `"nakagawa"`, for every model class;
  reproduces Piepho (2023).

#### Permutation and bootstrap

- Freedman-Lane permutations for `lm`, `glm`, `lmer`, `lme`, `gls`,
  `glmer` and `glmmTMB`, with or without refits (`refit`).
- [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
  tests GLMMs on the working scale; `method = "quantile"` for 0/1
  responses.
- Permutation confidence limits, permutation Tukey and
  `adj = "westfall"`; `robust = TRUE` (HC3, sign flips).
- [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  for parametric bootstrap p-values, usable as `permlist`.
- [`permindex()`](https://dongwenluo.github.io/predictmeans/reference/permindex.md)
  and `perms` for restricted permutations;
  [`permstats()`](https://dongwenluo.github.io/predictmeans/reference/permstats.md);
  [`permcombine()`](https://dongwenluo.github.io/predictmeans/reference/permcombine.md).

#### Semiparametric models

- Smooths in the formula of
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  and
  [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md):
  mgcv bases, `by =`, `s(x, f)` and `s(x, f1*f2)` deviation curves,
  `bs = "os"`, `bs = "ztps"`, `bs = "user"`,
  [`t2()`](https://paulbuerkner.com/brms/reference/s.html) tensor
  products, random curves `(s(x) | g)`, glmmTMB covariance structures.
- [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md):
  simultaneous bands, `deriv = 1, 2`, curve differences with a test,
  `bias_adjust`, `boundary`;
  [`semiboundary()`](https://dongwenluo.github.io/predictmeans/reference/semiboundary.md)
  for two-dimensional data.
- [`anova()`](https://rdrr.io/r/stats/anova.html) of
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits with tests of smooth variances;
  [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  on
  [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  fits.
- Fits print a short account of the smooth terms;
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and other
  methods work.

#### Plots

- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  for every result: means, bars, confidence limits, p-value heat maps,
  curves, surfaces, 3-D, differences; `x`, `group`, `panel`, `interval`,
  `data`, `scales`.
- [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md),
  [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
  and
  [`PMplot()`](https://dongwenluo.github.io/predictmeans/reference/PMplot.md)
  are drawn with ggplot2 for every model class;
  `residplot(interactive = TRUE)` uses plotly. Many overlapping points
  are drawn as transparent open circles (or, with `dense = "bins"`, as
  shaded bins with the outstanding points on top); the Q-Q plot of many
  residuals keeps every tail point.

#### Model checking and advice

- [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md):
  a table of checks of a fitted model (outliers, influence, normality,
  equal variances, dispersion, separation, collinearity, …).
- Advice printed with results when the fit or data call for it;
  [`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md)
  returns it, `options(predictmeans.advice = FALSE)` hides it.

#### Results and extension

- Exported generics
  [`pm_coef()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md),
  [`pm_vcov()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md),
  [`pm_basis()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md),
  [`pm_data()`](https://dongwenluo.github.io/predictmeans/reference/pm_data.md),
  [`pm_df()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md),
  [`pm_linkinv()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
  for new model classes
  ([`?pm_coef`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)).
  The columns of the design are matched to the coefficients by name; a
  name without a column stops with a message, never a silent mismatch.
- New data sets, including `Caschool`, `DataExam5.2`, `copper` and M. P.
  Wand’s examples.

### Bug fixes

- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  of means by group with the data (`data = TRUE`) works with ggplot2
  3.4, as `DESCRIPTION` promises (it stopped: “position_jitterdodge()
  requires at least one aesthetic to dodge by”).

- Permutation tests,
  [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  and variance-component tests of `lmer`/`glmer` fits with missing
  values work with older lme4 (1.1-35 dropped the missing rows twice in
  [`refit()`](https://rdrr.io/pkg/lme4/man/refit.html)).

- A `glmmTMB` fit with aliased coefficients (e.g. combinations of levels
  without data) no longer stops every means function with “logical
  subscript too long”; the means equal those of the same `lmer` ML fit.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  with a deviation smooth `s(x, f1*f2)` no longer gives the warning
  “number of items to replace”.

- [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
  reports lme4 convergence warnings of the permuted refits once, as a
  count, instead of one warning per refit.

- Tukey p-values within `atvar` levels used the number of pairs instead
  of means.

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  failed for `lmer` models with a missing treatment combination, and for
  ML `lmer` fits.

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  with `permlist` and `atvar` failed; a user `Df` for `lmer` gave NA
  p-values.

- Factor levels containing `":"` broke the pairwise tables.

- Within-`atvar` adjusted p-values could be matched to the wrong pairs.

- [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  failed with any missing treatment combination.

- Kenward-Roger ignored prior weights and offsets of `lmer` fits.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  0/1 responses had SEs 15-25% too small; Gamma and inverse-Gaussian SEs
  were too small.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  gaussian fits had wrong
  [`anova()`](https://rdrr.io/r/stats/anova.html) df and
  [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  SEs.

- [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  negative binomial SEs were scaled by theta; zero-inflated bands were
  too narrow.

- `semipred(contr = )` bands of generalized models were wrong.

- [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  SEs for `glmer` and limits for `glmmTMB` were wrong.

- [`R2_glmm()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md)
  was wrong for some glmmTMB families, offsets and correlated random
  effects.

- [`permindex()`](https://dongwenluo.github.io/predictmeans/reference/permindex.md)
  with `block` or `group` returned indices for sorted data.

- [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  permuted only one column of
  [`cbind()`](https://rdrr.io/r/base/cbind.html) responses; type I
  `lmer` tables compared different statistics.

- [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  and
  [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
  could refit with a data set of the same name found elsewhere.

- [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
  failed for every `lmer` model.

### Documentation

- The help pages of [`anova()`](https://rdrr.io/r/stats/anova.html) for
  `lmer` and `semireg` fits and of
  [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  show their usage (CRAN pre-test: “Rd files without ”).
- New vignettes: “Migrating from predictmeans 1.x”, “Checking the
  model”, “Missing cells and non-estimable means”, “Smooth curves in
  mixed models”, “Permutation and bootstrap tests”, “Link and response
  scale”, “Contrasts, joint tests and slopes”, and “Matching SAS PROC
  MIXED” (the SAS and Genstat reference runs).
- [`vignette("predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/predictmeans.md)
  rewritten, with a table of default df by model class.
- Help pages written with roxygen2;
  [`?advice`](https://dongwenluo.github.io/predictmeans/reference/advice.md)
  lists every advice id.
- A pkgdown website with worked-example articles: an overview, tree
  improvement, and adjusted R² for GLMMs reproducing Piepho (2023).

The full development log of 2.0.0 is in the package source, file
`dev/NEWS-2.0-development.md`.
