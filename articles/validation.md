# How predictmeans is checked

Every method in predictmeans is checked in two ways. First, its numbers
are compared in the package tests with an outside reference: real SAS
and Genstat runs (the outputs are kept in the repository, never typed
in), or another R package that computes the same quantity. Second,
simulation studies check that a default holds its stated level, for
example that a 95% interval covers the truth in 95% of data sets.

## Outside references in the tests

Each row is a group of tests in `tests/testthat/`. The tolerance is the
main one of the file (relative differences). Reference values for mixed
models from SAS and Genstat are compared to 2e-3 or looser where the
optimizers of lme4 and nlme move them between versions. Values that
predictmeans computes by the same formula as another R package are
compared to 1e-6 or tighter.

| Method | Reference | Tolerance | Test file |
|----|----|----|----|
| Means, SEs and Kenward-Roger df of `lmer`, `lme`, `gls` | SAS PROC MIXED `DDFM=KR` (observed information) | 2e-3 | `test-kr-sas.R`, `test-sas-reference.R` |
| Kenward-Roger with the expected information | pbkrtest | 1e-10 | `test-kr.R` |
| Kenward-Roger F tests | SAS, pbkrtest `KRmodcomp()` | 2e-3, 1e-10 | `test-pm-joint.R`, `test-anova-lmer.R` |
| Satterthwaite df and F tests | lmerTest; SAS `DDFM=SATTERTHWAITE` (`lme`, `gls`) | 1e-8; 1e-3 | `test-satterthwaite.R`, `test-satt-nlme.R` |
| Containment and between-within df | SAS `DDFM=CONTAIN`, `DDFM=BETWITHIN` | 1e-6, 1e-4 | `test-containment.R`, `test-betwithin.R` |
| REML means, SEDs and variance components; average-information df | Genstat REML | 1e-3 | `test-genstat-reference.R`, `test-genstat-grid.R` |
| `aov` with `Error()`: stratum SEs, missing values estimated | Genstat ANOVA | 1e-8 | `test-aov-missing.R` |
| Empty cells | SAS, Genstat | 1e-6 | `test-anova-empty.R` |
| Spatial models (AR1 x AR1, variogram) | Genstat | 1e-4 | `test-genstat-spatial.R`, `test-cor-ar1xar1.R`, `test-variogram.R` |
| Agricultural field trials (agridat) | SAS PROC MIXED | 1e-3 | `test-sas-agridat.R` |
| Random-effect predictions and their SEs, variances taken as known (`vcov_adjust = FALSE`) | SAS (Std Err Pred) | 1e-6 | `test-se-ranef.R` |
| The same with the estimated variances allowed for (default): SEs, df | SAS `DDFM=KR` for the variance they add (SAS’s average over data; [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md) takes it at the data); closed form for a balanced trial; dense matrices with numerical derivatives (`lmer`, `lme` with AR(1)) | 1e-4 | `test-se-ranef.R` |
| Variance components and their tests | SAS, Genstat | 1e-4 | `test-varcomp.R`, `test-vc-test.R` |
| Heritability | Genstat REML; Henderson’s equations by hand; emmeans (Piepho’s form) | 1e-6 | `test-heritability.R` |
| Multiplicity adjustments (Tukey, Dunnett, Bonferroni, …) | SAS `ADJUST=`, emmeans | 1e-4, 1e-8 | `test-sas-adjust.R`, `test-p-adjust.R` |
| Means, pairs and contrasts of fixed-effect models, GLMs, GLMMs | emmeans | 1e-8 | `test-contrasts.R`, `test-pair-table.R`, `test-kmatrix.R`, `test-glmmtmb.R` |
| Families of contrasts, interaction contrasts, by groups | emmeans [`contrast()`](https://rvlenth.github.io/emmeans/reference/contrast.html) | 1e-10 | `test-contrast-family.R`, `test-contrast-families.R`, `test-interaction-contrasts.R` |
| Equivalence and non-inferiority | emmeans `test(delta =)` | 1e-10 | `test-equivalence.R`, `test-noninferiority.R` |
| Response scale, bias adjustment | emmeans `type = "response"`, `bias.adjust` | 1e-8 | `test-response-scale.R`, `test-bias-adjust.R`, `test-response-diff.R` |
| Weights (proportional, outer, cells, your own, rows) | emmeans, marginaleffects | 1e-8 | `test-user-weights.R`, `test-rows-average.R`, `test-survey-weights.R` |
| Slopes | emmeans [`emtrends()`](https://rvlenth.github.io/emmeans/reference/emtrends.html) | 1e-8 | `test-pm-slopes.R` |
| Robust and clustered SEs | sandwich, car | 1e-8 | `test-vcov.R` |
| Ordinal models (`clm`, `vglm`, `clmm`) | SAS (Newton and Fisher scoring; GLIMMIX Laplace for `clmm`), emmeans | 1e-6 | `test-ordinal-sas.R`, `test-ordinal.R` |
| Several responses, `lm(cbind())`, `vglm` and stacked `dwreml` | each response’s own fit; `lm(y1 - y2)`; [`manova()`](https://rdrr.io/r/stats/manova.html) (Hotelling); emmeans; `glm`, `glm.nb`, `betareg`; `dwreml` against `lm(cbind())` | 1e-8; `vglm`, `dwreml` 1e-5, `glm.nb` SEs 1e-3 | `test-multi-response.R` |
| Survival models | SAS PROC PHREG / LIFEREG, survival | 1e-8 | `test-survival.R` |
| mmrm and betareg | SAS `DDFM=KR`, emmeans | 1e-6 | `test-mmrm-betareg.R` |
| mmrm: covariance parameters of ten structures with SEs, R2, normalized residuals, Cook’s distance by patient | SAS PROC MIXED | 1e-4 | `test-sas-mmrm.R` |
| mmrm: the same, and refits | nlme [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html), [`mmrm()`](https://openpharma.github.io/mmrm/latest-tag/reference/mmrm.html) | 0.5% | `test-mmrm-parts.R` |
| `dwreml` | SAS `DDFM=KR(FIRSTORDER)` and `SATTERTHWAITE` for an AR(1) model with missing values; `lmer`, `gls` and `lme` for the models they can fit; several sites by hand | SAS as printed; 1e-4, df 1e-3 | `test-dwreml.R` |
| [`anova()`](https://rdrr.io/r/stats/anova.html) and residuals of `dwreml` fits | `lmer` (types I, II, III), `gls` and `lme` with AR(1); dwreml’s Wald statistics; AR1 x AR1 with a nugget by hand | 1e-4; 1e-6; 1e-7 | `test-dwreml-anova.R`, `test-dwreml-diag.R` |
| [`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md): loadings, OP, RMSD, effects by site and their SEs | dense matrices by hand (1 and 2 factors, missing plots, related genotypes); [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md) for 1 to 3 factors | 1e-6; 1e-14 | `test-dwreml-fa.R` |
| Other classes | emmeans’ basis, marginaleffects | 1e-8 | `test-foreign.R`, `test-model-classes.R` |
| Less common fits: `glmmPQL`; `glmmTMB` with `ordinal()`; interactions of [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) in [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md) | `summary(fit)`; [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html), `clm()`; the same model by [`lm()`](https://rdrr.io/r/stats/lm.html) | 1e-6; 1e-3; 1e-8 | `test-classes-3.R` |
| Smooth curves of [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md) | SAS PROC MIXED and GLIMMIX refitted from the design columns | 1e-4 | `test-semipred-sas.R` |
| [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md) fits | the maintainer’s `lme` scripts (golden examples); mgcv `gam(method = "REML")` | 1e-6 | `test-semireg-golden.R` |
| Several contrasts of curves (`semipred(contr = )`) | the two-curve calls, [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md); response limits by brute force | 1e-10, 1e-6; 1e-4 | `test-semipred-contrasts.R` |
| Contrasts and joint tests of [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md) means | `lmer` with Kenward-Roger where the smooths cancel; mgcv [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) estimate and SE | 1e-6; 1e-3 | `test-semireg-contrasts.R` |
| R-squared of mixed models | Piepho (2023); Nakagawa’s published sleepstudy values | 1e-3 | `test-r2-model.R` |
| Letters | multcompView `multcompLetters()`; the definition (two means share a letter exactly when they do not differ) | exact | `test-letters.R` |
| predictmeans 1.x numbers | predictmeans 1.1.1 | exact | `test-reference-v1.R` |

Where predictmeans differs from a reference on purpose (emmeans for
nested factors and missing cells, the expected information of pbkrtest,
the second-order bias adjustment), the tests check its own value and the
difference is explained in the [article for emmeans
users](https://dongwenluo.github.io/predictmeans/articles/emmeans.md).

## Simulation studies

The scripts and results are in the repository (`dev/sim-*.R`, results
next to each). With 1000 data sets a true 5% rejection rate lies between
3.2% and 6.8% (99% interval).

| Question | Finding | Script |
|----|----|----|
| Which df methods hold 5% in split plots and repeated measures? | Kenward-Roger holds 5% in the designs of the study when the variance components are not near 0 (see the split-plot table below for one at 0); the residual df of `gls` and normal (z) tests are liberal (F tests up to 26%) | `dev/sim-df.R` |
| Expected or observed information for Kenward-Roger with missing values? | Observed (SAS): 6% where the expected information gave 8.5% | `dev/sim-df-kr.R` |
| df of GLMMs | inner-outer df (the default) are the closest to 5%; with 4 clusters per treatment every df is liberal for a treatment applied to whole clusters (inner-outer 7.7%, z 13.7%), 6.4% with 8 clusters: check such tests with [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md) or [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md) | `dev/sim-df-glmm.R` |
| [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) with random effects as `s(., bs = "re")` | Satterthwaite df (the default) reject 4-6% of true nulls for treatments on whole plots with 4 blocks (means at a time, joint tests, curves, slopes, counts and proportions), the residual df 6-9%; with 6 blocks 3-6% against 4-9% | `dev/sim-gam-random-df/` |
| Means over empty cells | Comparing on the cells both means have holds 5%; the 1.x default (the cells present) rejected up to 78% of true nulls | `dev/sim-empty-cells.R` |
| Limits of differences of back-transformed means | Profile limits miss 2 to 3% on each side in nearly all cases (at most 4%); estimate ± t SE up to 8% on one side | `dev/sim-response-limits/` |
| Kenward-Roger for spatial and multi-site models (`dwreml`) | first-order Kenward-Roger covers 94.3-95.0% in AR1 x AR1 trials and 95.2-96.0% in trials of 4 sites; residual df with unadjusted SEs 91.7-94.2% in the latter | `dev/dwreml-probe/sim-ar1.R`, `sim-multisite.R` |
| Limits of [`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md) (allow for the estimated loadings) | 95% limits of effects by site cover 95-96%, of OP 94-95%, in trials of 5 to 12 sites and 15 to 60 genotypes; with the loadings taken as known 86-92% and 85-93% | `dev/dwreml-probe/sim-fa.R` |
| Permutation schemes with other terms in the model | Freedman-Lane holds 5% where permuting the response fails (high leverage) | `dev/sim-freedman-lane.R` |
| Permutation tests in mixed models (37 cases) | random effects ([`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)) 3.9-6.4%; fixed effects 5.2-5.3% once the residuals are whitened with the symmetric root of V (Cholesky whitening gave up to 8.4%); they fail with rare binary events (35.8%) and when the variance model is wrong (23-24%): permutation cannot fix a wrong model | `dev/sim-perm-*.R`, summary in `dev/permutation-plan.md` |

### Small split plots with a whole-plot variance near zero

Split plots of 4 blocks x 4 whole-plot treatments (A) x 3 subplot
treatments (B), `lmer(y ~ A * B + (1 | block) + (1 | block:A))`, block
and residual variances 1. With a whole-plot variance of 0.1 the estimate
is often 0; Kenward-Roger then leaves that component out of its
adjustment, as SAS does. Percent of true null hypotheses rejected at 5%
(1000 data sets each; `dev/sim-df.R`, cells `sp_4blk_wp_small` and
`sp_4blk_wp0`; bold: outside 3.2-6.8%):

| Test | KR, whole-plot variance 0.1 | KR, variance 0 | Satterthwaite, 0 | containment, 0 | z, 0 |
|----|----|----|----|----|----|
| t, A1 - A2 (whole plot) | 4.4 | 3.9 | 3.9 | **2.7** | 5.2 |
| t, B1 - B2 (subplot) | 4.7 | **7.0** | **7.0** | 6.7 | **7.8** |
| t, A1 - A2 within B1 | 5.2 | 5.3 | 5.3 | 5.2 | 6.3 |
| t, B1 - B2 within A1 | 5.3 | 5.7 | 5.7 | 5.5 | **6.8** |
| F, A | 4.5 | **2.6** | **2.6** | **0.9** | 5.5 |
| F, A x B | 5.2 | 5.4 | 5.4 | 4.8 | **10.2** |

Kenward-Roger (the default) holds 5% with a small whole-plot variance.
When the variance is truly 0, the F test of the whole-plot factor is
conservative (2.6%) and the subplot t test slightly liberal (7.0%). No
method holds 5% there: containment df give 6.7% for the subplot t but
0.9% for A, Satterthwaite the same as Kenward-Roger, normal tests 10.2%
for A x B.
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
and
[`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md)
say when a variance is estimated at 0.

## What is not checked against an outside reference

The methods predictmeans alone provides are checked by simulation only:
the max-\|t\| test of `semipred(contr = )`
(`dev/sim-curve-difference.R`; several contrasts at once:
`dev/sim-semipred-contrasts/`), the df of smooth curves
(`dev/sim-semipred-df.R`, `dev/sim-semireg-df.R`) and the advice on fit
health (`dev/sim-advice-health.R`).
