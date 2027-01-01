# Package index

## Predicted means and comparisons

Means of factor terms with their standard errors, intervals and pairwise
comparisons; contrasts, joint tests and slopes.

- [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  : Predicted Means, Pairwise Comparisons and LSDs
- [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  : Predicted Means along a Covariate (Curves)
- [`survmeans()`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
  [`autoplot(`*`<pm_survmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
  [`plot(`*`<pm_survmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/survmeans.md)
  : Survival Curves and Median Survival Times for the Levels of a Term
- [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
  : Tests of Contrasts among Predicted Means
- [`specify_contrast()`](https://dongwenluo.github.io/predictmeans/reference/specify_contrast.md)
  : Contrasts Written with Level Names
- [`contrast_family()`](https://dongwenluo.github.io/predictmeans/reference/contrast_family.md)
  : Families of Contrasts among Means
- [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
  : Joint F Tests of Contrasts among Means (Slices)
- [`pm_eff_size()`](https://dongwenluo.github.io/predictmeans/reference/pm_eff_size.md)
  : Standardised Differences (Effect Sizes) with an Explicit SD
- [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md)
  : Slopes of a Covariate by Group
- [`Kmatrix()`](https://dongwenluo.github.io/predictmeans/reference/Kmatrix.md)
  : Matrix of Coefficients in a Linear Model

## Results and plots

Stable tables (tidy, as.data.frame), plots drawn from results, and the
advice kept with every result.

- [`tidy(`*`<predictmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy.predictmeans.md)
  [`glance(`*`<predictmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy.predictmeans.md)
  [`as.data.frame(`*`<predictmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy.predictmeans.md)
  [`coef(`*`<predictmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy.predictmeans.md)
  [`vcov(`*`<predictmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy.predictmeans.md)
  : Predicted Means and Pairwise Comparisons as Data Frames
- [`tidy(`*`<pm_varcomp>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_heritability>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_check>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_joint>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_permmodels>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_permlmer>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_anova>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_semi_anova>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_survmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_r2>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_bayes_r2>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`tidy(`*`<pm_variogram>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`glance(`*`<semireg>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`glance(`*`<contrastmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`glance(`*`<pm_curves>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  [`glance(`*`<pm_slopes>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy_results.md)
  : Tidy Tables of predictmeans Results
- [`as.data.frame(`*`<pm_curves>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy.pm_curves.md)
  [`tidy(`*`<pm_curves>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy.pm_curves.md)
  [`print(`*`<pm_curves>`*`)`](https://dongwenluo.github.io/predictmeans/reference/tidy.pm_curves.md)
  : Curves and Their Differences as Data Frames
- [`autoplot(`*`<predictmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md)
  [`plot(`*`<predictmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md)
  [`plot(`*`<pm_bayesmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md)
  [`print(`*`<predictmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md)
  [`summary(`*`<predictmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md)
  [`print(`*`<summary.predictmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md)
  [`autoplot(`*`<pm_bayesmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md)
  : Plots and Summary of Predicted Means
- [`autoplot(`*`<contrastmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_forest.md)
  [`autoplot(`*`<pm_varcomp>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_forest.md)
  [`plot(`*`<contrastmeans>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_forest.md)
  [`plot(`*`<pm_varcomp>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_forest.md)
  [`autoplot(`*`<pm_slopes>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_forest.md)
  [`autoplot(`*`<pm_ranef>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_forest.md)
  [`plot(`*`<pm_slopes>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_forest.md)
  [`plot(`*`<pm_ranef>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_forest.md)
  : Forest Plots of Contrasts, Slopes, Random Effects and Variance
  Components
- [`autoplot(`*`<pm_permmodels>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_perm.md)
  [`autoplot(`*`<pm_permlmer>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_perm.md)
  [`plot(`*`<pm_permmodels>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_perm.md)
  [`plot(`*`<pm_permlmer>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot_perm.md)
  : Plots of Permutation and Bootstrap Tests
- [`autoplot(`*`<pm_fa>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.pm_fa.md)
  [`plot(`*`<pm_fa>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.pm_fa.md)
  : Plots of a Factor Analytic Summary
- [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md)
  : Tables for a Paper
- [`as_flextable(`*`<pm_publish>`*`)`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_views.md)
  [`knit_print(`*`<pm_publish>`*`)`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_views.md)
  [`format(`*`<pm_publish>`*`)`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_views.md)
  [`print(`*`<pm_publish>`*`)`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_views.md)
  : Draw a pm_publish Table
- [`pm_publish_header()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  [`pm_publish_note()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  [`pm_publish_caption()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  [`pm_publish_digits()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  [`pm_inline()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  [`pm_publish_merge()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  [`pm_publish_stack()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
  : Change, Quote and Combine Publication Tables
- [`pm_publish_style()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
  [`theme_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
  [`pm_figure()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
  [`pm_save()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)
  : Publication Style, Theme, Figure Size and Saving
- [`format(`*`<pm_equation>`*`)`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  [`print(`*`<pm_equation>`*`)`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  [`knit_print(`*`<pm_equation>`*`)`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md)
  : Model Equations for a Paper
- [`autoplot(`*`<pm_curves>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.pm_curves.md)
  : Plots of Curves, Surfaces and Their Differences
- [`PMplot()`](https://dongwenluo.github.io/predictmeans/reference/PMplot.md)
  : Level Plot of a Matrix of p-values
- [`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md)
  : Advice on a Result

## Degrees of freedom, tests and diagnostics

F tests with Kenward-Roger df, R-squared, variance components and model
checks.

- [`anova(`*`<dwreml>`*`)`](https://dongwenluo.github.io/predictmeans/reference/anova.lmerMod.md)
  [`anova(`*`<lmerMod>`*`)`](https://dongwenluo.github.io/predictmeans/reference/anova.lmerMod.md)
  : ANOVA Tables for lmer and dwreml Fits with Kenward-Roger or
  Satterthwaite df
- [`df_term()`](https://dongwenluo.github.io/predictmeans/reference/df_term.md)
  : Denominator Degrees of Freedom of the Means or Contrasts of an lmer,
  dwreml or mmrm Model
- [`R2_model()`](https://dongwenluo.github.io/predictmeans/reference/R2_model.md)
  : R-squared of a Model as Numbers
- [`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
  : Variance Components with Standard Errors and Confidence Intervals
- [`se_ranef()`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  [`print(`*`<pm_ranef>`*`)`](https://dongwenluo.github.io/predictmeans/reference/se_ranef.md)
  : Standard Errors of the Predicted Random Effects
- [`heritability()`](https://dongwenluo.github.io/predictmeans/reference/heritability.md)
  : Heritability on a Line-Mean (Entry-Mean) Basis
- [`pm_fa()`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md)
  [`print(`*`<pm_fa>`*`)`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md)
  [`tidy(`*`<pm_fa>`*`)`](https://dongwenluo.github.io/predictmeans/reference/pm_fa.md)
  : Factor Analytic Summary of a Genotype by Environment Model
- [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
  : Diagnostic Plots for a Fitted Model
- [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
  : Sample Variogram of the Residuals
- [`corAR1xAR1()`](https://dongwenluo.github.io/predictmeans/reference/corAR1xAR1.md)
  : Separable AR1 x AR1 Correlation for Field Trials
- [`autoplot(`*`<pm_variogram>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.pm_variogram.md)
  [`plot(`*`<pm_variogram>`*`)`](https://dongwenluo.github.io/predictmeans/reference/autoplot.pm_variogram.md)
  : Plot a Residual Variogram
- [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
  : Cook's Distances of a Linear (Mixed) Model
- [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  : Checks of a Fitted Model
- [`pm_boxcox()`](https://dongwenluo.github.io/predictmeans/reference/pm_boxcox.md)
  [`pm_yeojohnson()`](https://dongwenluo.github.io/predictmeans/reference/pm_boxcox.md)
  : Box-Cox and Yeo-Johnson Transformations of a Response

## Permutation and bootstrap tests

- [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md)
  : Permutation Tests of the Terms and Coefficients of a Model

- [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md)
  : Permutation Test of Random or Fixed Effects of Mixed Models

- [`permindex()`](https://dongwenluo.github.io/predictmeans/reference/permindex.md)
  : Permutation Index

- [`permstats()`](https://dongwenluo.github.io/predictmeans/reference/permstats.md)
  : Effect Sizes and Model Checks from Permutations

- [`permcombine()`](https://dongwenluo.github.io/predictmeans/reference/permcombine.md)
  : Combine Permutation Tests of Several Responses

- [`bootmodels()`](https://dongwenluo.github.io/predictmeans/reference/bootmodels.md)
  : Parametric Bootstrap Tests

- [`simulate(`*`<semireg>`*`)`](https://dongwenluo.github.io/predictmeans/reference/simulate.semireg.md)
  :

  Simulate Responses from a `semireg` Fit

## Semiparametric regression

Penalized splines and surfaces fitted as mixed models, with predictions,
differences and derivatives.

- [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
  : Semiparametric Mixed Models Fitted with lme4
- [`spatial_splines`](https://dongwenluo.github.io/predictmeans/reference/spatial_splines.md)
  [`lvis`](https://dongwenluo.github.io/predictmeans/reference/spatial_splines.md)
  [`pspline2d`](https://dongwenluo.github.io/predictmeans/reference/spatial_splines.md)
  : Spatial P-Spline Bases: LVIS and Cubic Tensor P-Splines
- [`semireg_tmb()`](https://dongwenluo.github.io/predictmeans/reference/semireg_tmb.md)
  : Semiparametric Mixed Models Fitted with glmmTMB
- [`anova(`*`<semireg>`*`)`](https://dongwenluo.github.io/predictmeans/reference/anova.semireg.md)
  : Tests for a Semi-Parametric Model
- [`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
  : Predicted Curves and Surfaces of a Semiparametric Model
- [`predict(`*`<semireg>`*`)`](https://dongwenluo.github.io/predictmeans/reference/predict.semireg.md)
  : Predictions from a semireg Fit
- [`semiboundary()`](https://dongwenluo.github.io/predictmeans/reference/semiboundary.md)
  : Boundary of the Region Covered by Two-Dimensional Data

## Extending to new model classes

- [`pm_coef()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
  [`pm_vcov()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
  [`pm_basis()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
  [`pm_df()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
  [`pm_linkinv()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
  [`pm_contrasts()`](https://dongwenluo.github.io/predictmeans/reference/pm_coef.md)
  : Supporting a New Model Class
- [`pm_data()`](https://dongwenluo.github.io/predictmeans/reference/pm_data.md)
  : Data of a Fitted Model, with the Response on Both Scales
- [`pm_draws()`](https://dongwenluo.github.io/predictmeans/reference/pm_draws.md)
  : Posterior Draws of the Coefficients of a Bayesian Fit

## Data

- [`ATP`](https://dongwenluo.github.io/predictmeans/reference/ATP.md) :
  ATP Content of Preserved Dog Hearts
- [`Body_length`](https://dongwenluo.github.io/predictmeans/reference/Body_length.md)
  : Body Length of Beetles (Simulated)
- [`Clinical`](https://dongwenluo.github.io/predictmeans/reference/Clinical.md)
  : Multicentre Clinical Trial of a Skin Treatment
- [`Caschool`](https://dongwenluo.github.io/predictmeans/reference/Caschool.md)
  : California Test Score Data
- [`copper`](https://dongwenluo.github.io/predictmeans/reference/copper.md)
  [`copperKnots`](https://dongwenluo.github.io/predictmeans/reference/copper.md)
  : Copper Grade at Sampling Points
- [`DataExam5.2`](https://dongwenluo.github.io/predictmeans/reference/DataExam5.2.md)
  : Heights of Trees: 37 Seedlots at 6 Sites
- [`Drug`](https://dongwenluo.github.io/predictmeans/reference/Drug.md)
  : Potency of Analgesic Drugs in Mice
- [`growthIndiana`](https://dongwenluo.github.io/predictmeans/reference/growthIndiana.md)
  : Growth of Indiana Children
- [`harvey_lsmeans`](https://dongwenluo.github.io/predictmeans/reference/harvey_lsmeans.md)
  : Average Daily Gain of Steers (Harvey's LS-Means Data)
- [`john_alpha`](https://dongwenluo.github.io/predictmeans/reference/john_alpha.md)
  : Alpha Lattice Trial of Spring Oats
- [`ozoneCalif`](https://dongwenluo.github.io/predictmeans/reference/ozoneCalif.md)
  : Ozone Concentration and Meteorology in California
- [`Poisson_ind`](https://dongwenluo.github.io/predictmeans/reference/Poisson_ind.md)
  : Egg Counts of Beetles (Simulated)
- [`SBMDfem`](https://dongwenluo.github.io/predictmeans/reference/SBMDfem.md)
  : Spinal Bone Mineral Density of Girls
- [`scallop`](https://dongwenluo.github.io/predictmeans/reference/scallop.md)
  [`scallopKnots`](https://dongwenluo.github.io/predictmeans/reference/scallop.md)
  [`scallopBdry`](https://dongwenluo.github.io/predictmeans/reference/scallop.md)
  : Scallop Abundance off Long Island
- [`wageTUnion`](https://dongwenluo.github.io/predictmeans/reference/wageTUnion.md)
  : Trade Union Membership and Wages
- [`yates_missing`](https://dongwenluo.github.io/predictmeans/reference/yates_missing.md)
  : Potato Infection in an NPK Trial with Missing Plots

## Package

- [`predictmeans-package`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-package.md)
  : Predicted Means for Linear and Semiparametric Models
- [`smZ()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md)
  [`permglmer()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md)
  [`permglmmTMB()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md)
  [`permanova.lmer()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md)
  [`ci_mcp()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md)
  [`R2_glmm()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans-defunct.md)
  : Functions Removed in predictmeans 2.0
