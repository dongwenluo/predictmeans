# Overview of predictmeans

Code

``` r

library(tidyverse)
library(predictmeans)
library(car)
library(DT)
library(gt)
library(knitr)


# an HTML table with a CSV download button (choose 'All' entries to download every row)
DT_df <- function(df){
  stopifnot(is.data.frame(df))
  
  df |>
    DT::datatable(
      extensions = 'Buttons',
      options = list(
        dom = 'Blfrtip', # set DOM
        buttons = c('csv'),
        lengthMenu = list(
          c(10, 20, -1), # declare values
          c(10, 20, "All") # declare titles
        ), # end of lengthMenu customization
        pageLength = 10
      ), rownames= FALSE)
}
```

## Why predictmeans

- **Mixed-effects models** are needed for split-plot experiments,
  repeated measurements, meta-analysis and many other designs. The
  packages that fit them (‘nlme’, ‘lme4’, ‘glmmTMB’) give the model
  coefficients and an ANOVA table, but not the inference a study usually
  reports: predicted means, their standard errors, confidence intervals
  and multiple comparisons.

- **Permutation tests** need no distributional assumption: they suit
  small samples and data that are not normal, where the assumptions of
  parametric tests are in doubt.

- **Semiparametric regression** combines parametric terms with smooth
  curves and surfaces, for relationships whose shape is not known in
  advance. It is used widely, from biology and medicine to economics.

- **predictmeans** provides diagnostics and inference for models fitted
  by `aov`, `lm`, `glm`, `gls`, `lme`, `lmer`, `glmer`, `glmmTMB` and
  `gam`, its own semiparametric models
  ([`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)),
  ordinal, survival and Bayesian models: predicted means with standard
  errors and confidence intervals, contrasts, multiple comparisons,
  permutation tests, variance components, adjusted R-squared, plots, and
  tables and figures for a paper. Its defaults are chosen on the
  statistical evidence (e.g. Kenward-Roger degrees of freedom for REML
  fits), its results are checked against SAS and Genstat in the package
  tests, and it adds a one-line note when this fit and data call for
  care
  ([`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md)).
  <https://CRAN.R-project.org/package=predictmeans>

## The workflow

![The workflow of predictmeans](../reference/figures/workflow.webp)

The workflow of predictmeans

## Where each task is shown

Each task has one worked home; this page links to it rather than
repeating it.

| Task | Where |
|----|----|
| One trial from the questions and the design to the table, figure and sentences of the report | [A designed experiment](https://dongwenluo.github.io/predictmeans/articles/designed-experiment.md) |
| Every plot, by the question it answers | [Plots by question](https://dongwenluo.github.io/predictmeans/articles/plot-gallery.md) |
| A split-plot mixed model: means, LSDs, letters, plots (Oats) | [Getting started](https://dongwenluo.github.io/predictmeans/articles/predictmeans.md) |
| Residual plots and [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md) | [Checking the model](https://dongwenluo.github.io/predictmeans/articles/checking.md) |
| Contrasts, joint tests, slopes | [Contrasts](https://dongwenluo.github.io/predictmeans/articles/contrasts.md) |
| Permutation tests of terms, pairs and contrasts | [Permutation and bootstrap tests](https://dongwenluo.github.io/predictmeans/articles/resampling.md) |
| Means on the response scale (GLM, GLMM, transformed responses) | [Link and response scale](https://dongwenluo.github.io/predictmeans/articles/response-scale.md) |
| Empty cells and non-estimable means | [Missing cells](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md) |
| Smooth curves and surfaces with [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md) | [Smooth curves](https://dongwenluo.github.io/predictmeans/articles/smooth.md) and [semiparametric worked examples](https://dongwenluo.github.io/predictmeans/articles/semireg-examples.md) |
| Adjusted R² for mixed models | [Adjusted R² for GLMMs](https://dongwenluo.github.io/predictmeans/articles/R2-GLMM.md) |
| Matching SAS PROC MIXED; changes from 1.x | [SAS](https://dongwenluo.github.io/predictmeans/articles/sas.md), [Migrating](https://dongwenluo.github.io/predictmeans/articles/migrating.md) |
| Ordinal and categorical responses | [Ordinal and categorical responses](https://dongwenluo.github.io/predictmeans/articles/ordinal.md) |
| Survival models (Cox, frailty, parametric, Bayesian) | [Survival analysis](https://dongwenluo.github.io/predictmeans/articles/survival.md) |
| Field trials with spatial trends | [Spatial analysis](https://dongwenluo.github.io/predictmeans/articles/spatial.md) |
| Complex variance structures (dwreml: AR1 x AR1 fields, several sites, traits, related lines) | [Variance structures](https://dongwenluo.github.io/predictmeans/articles/variance-structures.md) |
| Breeding trials: heritability, genetic values | [Tree improvement](https://dongwenluo.github.io/predictmeans/articles/tree-improvement.md) |
| Bayesian fits (brms, rstanarm, MCMCglmm) | [Bayesian fits](https://dongwenluo.github.io/predictmeans/articles/bayesian.md) |
| mmrm, betareg and other classes | [Other model classes](https://dongwenluo.github.io/predictmeans/articles/other-classes.md) |
| Tables, model equations and figures for a paper ([`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md), [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md), [`pm_figure()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)) | [Getting started](https://dongwenluo.github.io/predictmeans/articles/predictmeans.md) |

## Which call answers my question

| Question | Call | Shown in |
|----|----|----|
| What is the mean of each treatment, with its SE and interval? | `predictmeans(fit, "trt")$means` | [Getting started](https://dongwenluo.github.io/predictmeans/articles/predictmeans.html#predicted-means-and-pairwise-comparisons) |
| Which treatments differ from each other? | `predictmeans(fit, "trt", adj = "tukey")$pairs` | [Getting started](https://dongwenluo.github.io/predictmeans/articles/predictmeans.html#predicted-means-and-pairwise-comparisons) |
| Which treatment differs from the control? | `contrastmeans(fit, "trt", ctrmatrix = contrast_family(K, "trt.vs.ctrl"), adj = "mvt")` | [Contrasts](https://dongwenluo.github.io/predictmeans/articles/contrasts.html#families-of-contrasts) |
| Does the response rise with the dose (a trend)? | `contrast_family(K, "poly")` | [Contrasts](https://dongwenluo.github.io/predictmeans/articles/contrasts.html#families-of-contrasts) |
| Do the treatments differ within each site (a slice)? | `pm_joint(fit, "trt:site", by = "site")` | [Contrasts](https://dongwenluo.github.io/predictmeans/articles/contrasts.html#joint-tests-and-slices) |
| Does the trend differ between varieties (a comparison of comparisons)? | `contrast_family(K, interaction = c("poly", "pairwise"))` | [For emmeans users](https://dongwenluo.github.io/predictmeans/articles/emmeans.html#comparisons-with-a-control-and-trends) |
| Is the new treatment no worse than the standard by more than d? | `equivalence = c(-d, Inf)` | [Contrasts](https://dongwenluo.github.io/predictmeans/articles/contrasts.html#equivalence-tests) |
| How much does the response change per unit of a covariate, overall or in each group? | `pm_slopes(fit, "x")`, `pm_slopes(fit, "x", "trt")` | [Contrasts](https://dongwenluo.github.io/predictmeans/articles/contrasts.html#slopes-of-a-covariate) |
| What are the means as probabilities, counts or ratios? | the `response` columns of `$means`, `ratio` of `$pairs` | [Link and response scale](https://dongwenluo.github.io/predictmeans/articles/response-scale.md) |
| What would the mean be if every unit got each treatment (G-computation)? | `weights = "rows"`, `average = "response"` | [Getting started](https://dongwenluo.github.io/predictmeans/articles/predictmeans.html#averaging-over-other-factors) |
| How do two groups’ curves differ along a covariate? | [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md), `semipred(contr = )` | [Link and response scale](https://dongwenluo.github.io/predictmeans/articles/response-scale.html#comparing-two-lines-along-a-covariate), [Smooth curves](https://dongwenluo.github.io/predictmeans/articles/smooth.md) |
| Is the result valid without normality? | `permlist = permindex(...)`, [`permmodels()`](https://dongwenluo.github.io/predictmeans/reference/permmodels.md) | [Permutation and bootstrap tests](https://dongwenluo.github.io/predictmeans/articles/resampling.md) |
| Is a variance component zero? | `varcomp(fit, test = TRUE)`, [`permlmer()`](https://dongwenluo.github.io/predictmeans/reference/permlmer.md) | [Permutation and bootstrap tests](https://dongwenluo.github.io/predictmeans/articles/resampling.html#testing-random-effects) |
| Does the model fit the data? | [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md), [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md) | [Checking the model](https://dongwenluo.github.io/predictmeans/articles/checking.md) |
| Some treatment combinations were not observed: what can be estimated? | [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md) warns and says how | [Missing cells](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md) |
| Which plot shows it? | [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html) of any result | [Plots by question](https://dongwenluo.github.io/predictmeans/articles/plot-gallery.md) |
| A table, equation or figure for the paper? | [`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md), [`pm_equation()`](https://dongwenluo.github.io/predictmeans/reference/pm_equation.md), [`pm_figure()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md) | [Getting started](https://dongwenluo.github.io/predictmeans/articles/predictmeans.html#tables-and-figures-for-a-paper) |

`K` is `Kmatrix(fit, "trt")`; a saved
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
result can stand for the model in
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
and
[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md).

## Designed experiments, from the model check to the table

| Design | Model | Shown in |
|----|----|----|
| Randomised complete blocks | `lm(y ~ rep + variety)`, then a spatial model | [Spatial analysis](https://dongwenluo.github.io/predictmeans/articles/spatial.html#the-block-analysis-and-its-residual-variogram) |
| Split plot | `lmer(y ~ nitro * Variety + (1 \| Block/Variety))` | [Getting started](https://dongwenluo.github.io/predictmeans/articles/predictmeans.html#a-split-plot-experiment), [Checking](https://dongwenluo.github.io/predictmeans/articles/checking.html#a-split-plot-the-basic-checks) |
| Split plot with a quantitative factor (a trend), from plan to report | `lmer(angle ~ recipe * temperature + (1 \| replicate/recipe))` | [A designed experiment](https://dongwenluo.github.io/predictmeans/articles/designed-experiment.md) |
| Alpha lattice (incomplete blocks) | `lmer(y ~ rep + gen + (1 \| rep:block))` | [Checking](https://dongwenluo.github.io/predictmeans/articles/checking.html#incomplete-blocks-an-alpha-lattice) |
| Repeated measurements | `lmer(y ~ A * B * time + (1 \| heart))` | Example 1 below |
| Several sites, unequal entries per site | `lm(ht ~ site * seedlot)` on plot means | [Tree improvement, Example 5.1](https://dongwenluo.github.io/predictmeans/articles/tree-improvement.html#example-5.1-p.-68) |
| Field trial with a spatial trend | [`corAR1xAR1()`](https://dongwenluo.github.io/predictmeans/reference/corAR1xAR1.md), [`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md) surfaces | [Spatial analysis](https://dongwenluo.github.io/predictmeans/articles/spatial.md) |
| Several sites, each with its own spatial trend | `dwreml(..., residual = ~ dsum(~ ar1(Row):ar1(Col) \| Site))` | [Variance structures](https://dongwenluo.github.io/predictmeans/articles/variance-structures.html#sites) |

The two examples below are not covered elsewhere: repeated measurements
over time, and a GLM with a covariate.

## Example 1: repeated measurements (ATP data)

The ATP data come from an experiment on the effect of preserving liquids
on the enzyme content of dog hearts. Twenty-three hearts were assigned
to the combinations of two treatment factors, A and B, each with two
levels. ATP, as a percentage of the total enzyme in the heart, was
measured at one- and two-hour intervals over the twelve hours after
preservation.

### Data Info

- Structure
- Plot

Code

``` r

data(ATP, package="predictmeans")
ATP$time.v <- as.numeric(as.character(ATP$time))
str(ATP)
```

    ## 'data.frame':    230 obs. of  6 variables:
    ##  $ heart : Factor w/ 23 levels "1","2","3","4",..: 1 1 1 1 1 1 1 1 1 1 ...
    ##  $ time  : Factor w/ 10 levels "0","1","2","3",..: 1 2 3 4 5 6 7 8 9 10 ...
    ##  $ A     : Factor w/ 2 levels "1","2": 1 1 1 1 1 1 1 1 1 1 ...
    ##  $ B     : Factor w/ 2 levels "1","2": 1 1 1 1 1 1 1 1 1 1 ...
    ##  $ ATP   : num  85.5 74.6 84.2 84 78.4 ...
    ##  $ time.v: num  0 1 2 3 4 5 6 8 10 12 ...

Code

``` r

ATP %>% 
  ggplot(aes(x=time.v, y=ATP, col=A:B))+
  geom_point(size=2)+
  geom_line(linewidth=1)+
  facet_wrap(vars(heart))
```

![](overview_files/figure-html/unnamed-chunk-4-1.png)

Code

``` r

ATP %>% 
  ggplot(aes(x=time.v, y=ATP, col=A:B))+
  geom_point()+
  geom_smooth()+
  facet_grid(vars(A), vars(B))
```

![](overview_files/figure-html/unnamed-chunk-5-1.png)

### Modelling

- Model
- Residual Plot
- Test

Code

``` r

mod <- lmer(ATP^1.5 ~ A*B*time+(1| heart), ATP)
summary(mod)
```

    ## Linear mixed model fit by REML ['lmerMod']
    ## Formula: ATP^1.5 ~ A * B * time + (1 | heart)
    ##    Data: ATP
    ## 
    ## REML criterion at convergence: 2343.3
    ## 
    ## Scaled residuals: 
    ##     Min      1Q  Median      3Q     Max 
    ## -3.3597 -0.5614  0.0328  0.5417  2.2817 
    ## 
    ## Random effects:
    ##  Groups   Name        Variance Std.Dev.
    ##  heart    (Intercept) 3181     56.40   
    ##  Residual             7830     88.49   
    ## Number of obs: 230, groups:  heart, 23
    ## 
    ## Fixed effects:
    ##              Estimate Std. Error t value
    ## (Intercept)   683.499     42.840  15.955
    ## A2             62.365     60.584   1.029
    ## B2             88.640     63.541   1.395
    ## time1         -57.830     51.088  -1.132
    ## time2          24.225     51.088   0.474
    ## time3         -32.107     51.088  -0.628
    ## time4         -11.443     51.088  -0.224
    ## time5         -64.479     51.088  -1.262
    ## time6        -161.028     51.088  -3.152
    ## time8        -234.509     51.088  -4.590
    ## time10       -341.140     51.088  -6.678
    ## time12       -389.370     51.088  -7.622
    ## A2:B2         -87.113     87.795  -0.992
    ## A2:time1       87.231     72.249   1.207
    ## A2:time2      -75.813     72.249  -1.049
    ## A2:time3      -61.827     72.249  -0.856
    ## A2:time4      -80.532     72.249  -1.115
    ## A2:time5      -51.438     72.249  -0.712
    ## A2:time6      -25.510     72.249  -0.353
    ## A2:time8       61.754     72.249   0.855
    ## A2:time10      77.537     72.249   1.073
    ## A2:time12      72.968     72.249   1.010
    ## B2:time1       19.313     75.776   0.255
    ## B2:time2      -43.417     75.776  -0.573
    ## B2:time3      -23.798     75.776  -0.314
    ## B2:time4     -107.394     75.776  -1.417
    ## B2:time5      -97.768     75.776  -1.290
    ## B2:time6     -123.565     75.776  -1.631
    ## B2:time8     -205.764     75.776  -2.715
    ## B2:time10    -130.902     75.776  -1.727
    ## B2:time12    -125.918     75.776  -1.662
    ## A2:B2:time1   -54.138    104.699  -0.517
    ## A2:B2:time2     9.391    104.699   0.090
    ## A2:B2:time3    28.233    104.699   0.270
    ## A2:B2:time4    34.318    104.699   0.328
    ## A2:B2:time5   -48.078    104.699  -0.459
    ## A2:B2:time6    21.689    104.699   0.207
    ## A2:B2:time8    72.676    104.699   0.694
    ## A2:B2:time10   51.990    104.699   0.497
    ## A2:B2:time12   75.359    104.699   0.720

Code

``` r

residplot(mod, group = "A")
```

![](overview_files/figure-html/unnamed-chunk-7-1.png)

Code

``` r

pm_check(mod) |> 
  DT_df()
```

### ANOVA and $`R^2`$

- **ANOVA**

Code

``` r

kable(anova(mod))
```

|             |            F |  Df | Df.res |   Pr(\>F) |
|:------------|-------------:|----:|-------:|----------:|
| (Intercept) | 1896.3110913 |   1 |     19 | 0.0000000 |
| A           |    1.1970159 |   1 |     19 | 0.2875959 |
| B           |    1.2345088 |   1 |     19 | 0.2803950 |
| time        |   61.5620077 |   9 |    171 | 0.0000000 |
| A:B         |    1.6647138 |   1 |     19 | 0.2124504 |
| A:time      |    4.2542106 |   9 |    171 | 0.0000540 |
| B:time      |    2.3967463 |   9 |    171 | 0.0139325 |
| A:B:time    |    0.3603346 |   9 |    171 | 0.9522486 |

- **$`R^2`$**

Code

``` r

R2_model(mod)
```

| Component | R2 (%) |
|:----------|-------:|
| Total     |  74.28 |
| Fixed     |  64.23 |
| Random    |  10.04 |
| heart     |  10.04 |

Adjusted R2 for mixed models (Piepho). The percentage of the total
variance explained by the model and by each part of it.

### Predicted Means

#### Predicted Means for “A:time”

- Mean Table
- Mean Plot
- Pairwise Comparisons

Code

``` r

predm_out <- predictmeans(mod, "A:time", 
                          atvar="time", adj="BH", 
                          trans=function(x) x^(1/1.5))
summary(predm_out)
```

    ## Predicted means for 'A:time' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
    ## Confidence limits: 95%
    ## Each mean: for a typical heart (random effects at 0); averaged over B with equal weights.
    ## 
    ##  time A estimate std.error    df conf.low conf.high response response.std.error
    ##     0 1    727.8     31.77 108.5    664.8     790.8    80.91              2.355
    ##     0 2    746.6     30.29 108.5    686.6     806.7    82.30              2.226
    ##     1 1    679.6     31.77 108.5    616.7     742.6    77.30              2.409
    ##     1 2    758.6     30.29 108.5    698.6     818.7    83.18              2.214
    ##     2 1    730.3     31.77 108.5    667.4     793.3    81.10              2.352
    ##     2 2    678.0     30.29 108.5    618.0     738.1    77.18              2.299
    ##     3 1    683.8     31.77 108.5    620.8     746.8    77.62              2.404
    ##     3 2    654.9     30.29 108.5    594.9     715.0    75.41              2.325
    ##     4 1    662.7     31.77 108.5    599.7     725.7    76.01              2.429
    ##     4 2    618.1     30.29 108.5    558.1     678.2    72.56              2.371
    ##     5 1    614.5     31.77 108.5    551.5     677.4    72.28              2.491
    ##     5 2    557.8     30.29 108.5    497.7     617.8    67.76              2.453
    ##     6 1    505.0     31.77 108.5    442.0     568.0    63.42              2.660
    ##     6 2    509.2     30.29 108.5    449.1     569.2    63.76              2.529
    ##     8 1    390.4     31.77 108.5    327.5     453.4    53.42              2.898
    ##     8 2    507.3     30.29 108.5    447.3     567.4    63.61              2.532
    ##    10 1    321.2     31.77 108.5    258.3     384.2    46.90              3.093
    ##    10 2    443.6     30.29 108.5    383.5     503.6    58.16              2.648
    ##    12 1    275.5     31.77 108.5    212.5     338.5    42.34              3.255
    ##    12 2    404.9     30.29 108.5    344.9     465.0    54.74              2.730
    ##  response.conf.low response.conf.high group
    ##              76.18              85.51    a 
    ##              77.83              86.66    a 
    ##              72.45              82.01    a 
    ##              78.73              87.51    a 
    ##              76.37              85.70    a 
    ##              72.55              81.67    a 
    ##              72.78              82.31    a 
    ##              70.73              79.96    a 
    ##              71.11              80.75    a 
    ##              67.78              77.19    a 
    ##              67.25              77.13    a 
    ##              62.81              72.54    a 
    ##              58.03              68.58    a 
    ##              58.65              68.68    a 
    ##              47.51              59.02    a 
    ##              58.49              68.53     b
    ##              40.55              52.85    a 
    ##              52.79              63.30     b
    ##              35.61              48.57    a 
    ##              49.18              60.02     b
    ## 
    ## 10 pairwise comparisons within each level of time; 3 with adjusted p < 0.05.
    ##  by contrast estimate std.error    df conf.low conf.high statistic  p.value
    ##   0    1 - 2  -18.808      43.9 108.5  -105.82    68.199  -0.42846   0.6692
    ##   1    1 - 2  -78.970      43.9 108.5  -165.98     8.038  -1.79897   0.0748
    ##   2    1 - 2   52.309      43.9 108.5   -34.70   139.317   1.19162    0.236
    ##   3    1 - 2   28.902      43.9 108.5   -58.11   115.909   0.65839   0.5117
    ##   4    1 - 2   44.564      43.9 108.5   -42.44   131.572   1.01519   0.3123
    ##   5    1 - 2   56.669      43.9 108.5   -30.34   143.676   1.29093   0.1995
    ##   6    1 - 2   -4.143      43.9 108.5   -91.15    82.865  -0.09439    0.925
    ##   8    1 - 2 -116.901      43.9 108.5  -203.91   -29.893  -2.66304 0.008923
    ##  10    1 - 2 -122.341      43.9 108.5  -209.35   -35.333  -2.78696 0.006283
    ##  12    1 - 2 -129.457      43.9 108.5  -216.46   -42.449  -2.94907 0.003904
    ##     p.adj response
    ##    0.6692  -1.3880
    ##    0.0748  -5.8776
    ##     0.236   3.9201
    ##    0.5117   2.2027
    ##    0.3123   3.4471
    ##    0.1995   4.5151
    ##     0.925  -0.3464
    ##  0.008923 -10.1914
    ##  0.006283 -11.2583
    ##  0.003904 -12.3963
    ## 
    ## SED: 43.9 (equal for all pairs)
    ## LSD (5%, not adjusted): 87.01 (equal for all pairs)
    ## 'BH' is step-wise: no LSD goes with its adjusted p-values; compare the means by them.
    ## p-values: t tests, adjusted by 'BH'.
    ## Means sharing a letter: no difference detected at the 5% level within each level of time (not evidence that they are equal).
    ## Back-transformed by trans: 'response' is the median of ATP for one observation; bias_adjust = TRUE gives the mean. Over B: the cells are averaged on the ATP^1.5 scale, then back-transformed (average = "response" averages the back-transformed cells).
    ## 
    ## Advice:
    ## i 'response' is the median of the response for one observation (also the
    ##   geometric mean for a log), not the mean. If the mean on the original
    ##   scale is wanted (totals, averages to report), use bias_adjust = TRUE.

Code

``` r

gt(predm_out$mean_table$Table, 
   caption = "Within each time, means sharing a letter are not significantly different (BH-adjusted p-values, 5% level)")
```

| time | A | Mean | SE | Df | LL(95%) | UL(95%) | Bk_Mean | Bk_LL(95%) | Bk_UL(95%) | LetterGrp |
|----|----|----|----|----|----|----|----|----|----|----|
| 0 | 1 | 727.8193 | 31.77063 | 108.49 | 664.8476 | 790.7910 | 80.9125 | 76.1754 | 85.5148 | a |
| 0 | 2 | 746.6278 | 30.29210 | 108.49 | 686.5867 | 806.6689 | 82.3006 | 77.8270 | 86.6557 | a |
| 1 | 1 | 679.6465 | 31.77063 | 108.49 | 616.6748 | 742.6181 | 77.3016 | 72.4498 | 82.0056 | a |
| 1 | 2 | 758.6166 | 30.29210 | 108.49 | 698.5755 | 818.6577 | 83.1792 | 78.7304 | 87.5121 | a |
| 2 | 1 | 730.3360 | 31.77063 | 108.49 | 667.3643 | 793.3077 | 81.0989 | 76.3675 | 85.6961 | a |
| 2 | 2 | 678.0270 | 30.29210 | 108.49 | 617.9859 | 738.0681 | 77.1788 | 72.5525 | 81.6703 | a |
| 3 | 1 | 683.8131 | 31.77063 | 108.49 | 620.8414 | 746.7848 | 77.6173 | 72.7758 | 82.3121 | a |
| 3 | 2 | 654.9116 | 30.29210 | 108.49 | 594.8705 | 714.9527 | 75.4145 | 70.7318 | 79.9561 | a |
| 4 | 1 | 662.6791 | 31.77063 | 108.49 | 599.7074 | 725.6508 | 76.0097 | 71.1147 | 80.7517 | a |
| 4 | 2 | 618.1147 | 30.29210 | 108.49 | 558.0736 | 678.1559 | 72.5626 | 67.7841 | 77.1886 | a |
| 5 | 1 | 614.4566 | 31.77063 | 108.49 | 551.4849 | 677.4282 | 72.2760 | 67.2495 | 77.1333 | a |
| 5 | 2 | 557.7880 | 30.29210 | 108.49 | 497.7469 | 617.8292 | 67.7609 | 62.8067 | 72.5402 | a |
| 6 | 1 | 505.0087 | 31.77063 | 108.49 | 442.0370 | 567.9804 | 63.4161 | 58.0282 | 68.5839 | a |
| 6 | 2 | 509.1520 | 30.29210 | 108.49 | 449.1108 | 569.1931 | 63.7624 | 58.6456 | 68.6815 | a |
| 8 | 1 | 390.4279 | 31.77063 | 108.49 | 327.4562 | 453.3996 | 53.4188 | 47.5082 | 59.0184 | a |
| 8 | 2 | 507.3286 | 30.29210 | 108.49 | 447.2875 | 567.3697 | 63.6101 | 58.4868 | 68.5347 | b |
| 10 | 1 | 321.2284 | 31.77063 | 108.49 | 258.2568 | 384.2001 | 46.9039 | 40.5541 | 52.8492 | a |
| 10 | 2 | 443.5690 | 30.29210 | 108.49 | 383.5278 | 503.6101 | 58.1622 | 52.7875 | 63.2989 | b |
| 12 | 1 | 275.4907 | 31.77063 | 108.49 | 212.5190 | 338.4623 | 42.3387 | 35.6122 | 48.5669 | a |
| 12 | 2 | 404.9472 | 30.29210 | 108.49 | 344.9061 | 464.9884 | 54.7351 | 49.1814 | 60.0198 | b |

Within each time, means sharing a letter are not significantly different
(BH-adjusted p-values, 5% level) {.table .gt_table
quarto-disable-processing="false" quarto-bootstrap="false"}

Code

``` r

autoplot(predm_out, x="time")
```

![](overview_files/figure-html/unnamed-chunk-12-1.png)

Code

``` r

autoplot(predm_out, type = "ci", data = TRUE, panel =NULL)
```

![](overview_files/figure-html/unnamed-chunk-12-2.png)

Code

``` r

autoplot(predm_out, type = "bar", x="time", interval = "comparison")
```

![](overview_files/figure-html/unnamed-chunk-12-3.png)

The pairwise comparisons within each time, one row per pair (`by` is the
time; `p.adj` is BH-adjusted within each time):

Code

``` r

as.data.frame(predm_out, what = "pairs") %>%
  select(by, level1, level2, estimate, std.error, df, p.value, p.adj) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  DT_df()
```

#### Predicted Means for “B:time”

- Mean Table
- Mean Plot
- Pairwise Comparisons

Code

``` r

predm_out <- predictmeans(mod, "B:time", 
                          atvar="time", adj="BH", 
                          trans=function(x) x^(1/1.5))
summary(predm_out)
```

    ## Predicted means for 'B:time' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
    ## Confidence limits: 95%
    ## Each mean: for a typical heart (random effects at 0); averaged over A with equal weights.
    ## 
    ##  time B estimate std.error    df conf.low conf.high response response.std.error
    ##     0 1    714.7     30.29 108.5    654.6     774.7    79.94              2.259
    ##     0 2    759.8     31.77 108.5    696.8     822.7    83.26              2.321
    ##     1 1    700.5     30.29 108.5    640.4     760.5    78.87              2.274
    ##     1 2    737.8     31.77 108.5    674.8     800.8    81.65              2.344
    ##     2 1    701.0     30.29 108.5    641.0     761.0    78.91              2.273
    ##     2 2    707.4     31.77 108.5    644.4     770.3    79.39              2.377
    ##     3 1    651.7     30.29 108.5    591.6     711.7    75.16              2.329
    ##     3 2    687.1     31.77 108.5    624.1     750.0    77.86              2.400
    ##     4 1    663.0     30.29 108.5    602.9     723.0    76.03              2.316
    ##     4 2    617.8     31.77 108.5    554.9     680.8    72.54              2.487
    ##     5 1    624.5     30.29 108.5    564.4     684.5    73.06              2.363
    ##     5 2    547.8     31.77 108.5    484.8     610.7    66.95              2.589
    ##     6 1    540.9     30.29 108.5    480.9     600.9    66.39              2.479
    ##     6 2    473.3     31.77 108.5    410.3     536.2    60.73              2.718
    ##     8 1    511.1     30.29 108.5    451.0     571.1    63.92              2.526
    ##     8 2    386.7     31.77 108.5    323.7     449.7    53.08              2.907
    ##    10 1    412.3     30.29 108.5    352.3     472.4    55.40              2.713
    ##    10 2    352.5     31.77 108.5    289.5     415.5    49.90              2.998
    ##    12 1    361.8     30.29 108.5    301.8     421.8    50.77              2.834
    ##    12 2    318.6     31.77 108.5    255.7     381.6    46.65              3.101
    ##  response.conf.low response.conf.high group
    ##              75.39              84.35    a 
    ##              78.60              87.80    a 
    ##              74.30              83.32    a 
    ##              76.94              86.23    a 
    ##              74.34              83.36    a 
    ##              74.60              84.03    a 
    ##              70.47              79.71    a 
    ##              73.03              82.55    a 
    ##              71.37              80.56    a 
    ##              67.52              77.39    a 
    ##              68.30              77.67    a 
    ##              61.71              71.98    a 
    ##              61.38              71.21    a 
    ##              55.22              66.00    a 
    ##              58.81              68.83    a 
    ##              47.15              58.70     b
    ##              49.88              60.65    a 
    ##              43.76              55.68    a 
    ##              44.99              56.25    a 
    ##              40.28              52.61    a 
    ## 
    ## 10 pairwise comparisons within each level of time; 1 with adjusted p < 0.05.
    ##  by contrast estimate std.error    df conf.low conf.high statistic  p.value
    ##   0    1 - 2  -45.084      43.9 108.5  -132.09     41.92   -1.0270   0.3067
    ##   1    1 - 2  -37.328      43.9 108.5  -124.34     49.68   -0.8503    0.397
    ##   2    1 - 2   -6.362      43.9 108.5   -93.37     80.65   -0.1449    0.885
    ##   3    1 - 2  -35.403      43.9 108.5  -122.41     51.61   -0.8065   0.4217
    ##   4    1 - 2   45.151      43.9 108.5   -41.86    132.16    1.0286    0.306
    ##   5    1 - 2   76.723      43.9 108.5   -10.29    163.73    1.7478  0.08333
    ##   6    1 - 2   67.636      43.9 108.5   -19.37    154.64    1.5408   0.1263
    ##   8    1 - 2  124.343      43.9 108.5    37.33    211.35    2.8326 0.005506
    ##  10    1 - 2   59.823      43.9 108.5   -27.18    146.83    1.3628   0.1758
    ##  12    1 - 2   43.155      43.9 108.5   -43.85    130.16    0.9831   0.3278
    ##     p.adj response
    ##    0.3067  -3.3273
    ##     0.397  -2.7778
    ##     0.885  -0.4767
    ##    0.4217  -2.6982
    ##     0.306   3.4925
    ##   0.08333   6.1138
    ##    0.1263   5.6564
    ##  0.005506  10.8419
    ##    0.1758   5.4972
    ##    0.3278   4.1224
    ## 
    ## SED: 43.9 (equal for all pairs)
    ## LSD (5%, not adjusted): 87.01 (equal for all pairs)
    ## 'BH' is step-wise: no LSD goes with its adjusted p-values; compare the means by them.
    ## p-values: t tests, adjusted by 'BH'.
    ## Means sharing a letter: no difference detected at the 5% level within each level of time (not evidence that they are equal).
    ## Back-transformed by trans: 'response' is the median of ATP for one observation; bias_adjust = TRUE gives the mean. Over A: the cells are averaged on the ATP^1.5 scale, then back-transformed (average = "response" averages the back-transformed cells).
    ## 
    ## Advice:
    ## i 'response' is the median of the response for one observation (also the
    ##   geometric mean for a log), not the mean. If the mean on the original
    ##   scale is wanted (totals, averages to report), use bias_adjust = TRUE.

Code

``` r

gt(predm_out$mean_table$Table, 
   caption = "Within each time, means sharing a letter are not significantly different (BH-adjusted p-values, 5% level)")
```

| time | B | Mean | SE | Df | LL(95%) | UL(95%) | Bk_Mean | Bk_LL(95%) | Bk_UL(95%) | LetterGrp |
|----|----|----|----|----|----|----|----|----|----|----|
| 0 | 1 | 714.6817 | 30.29210 | 108.49 | 654.6406 | 774.7228 | 79.9359 | 75.3937 | 84.3524 | a |
| 0 | 2 | 759.7654 | 31.77063 | 108.49 | 696.7938 | 822.7371 | 83.2632 | 78.5964 | 87.8026 | a |
| 1 | 1 | 700.4676 | 30.29210 | 108.49 | 640.4265 | 760.5087 | 78.8725 | 74.2984 | 83.3175 | a |
| 1 | 2 | 737.7955 | 31.77063 | 108.49 | 674.8238 | 800.7672 | 81.6502 | 76.9355 | 86.2325 | a |
| 2 | 1 | 701.0004 | 30.29210 | 108.49 | 640.9593 | 761.0416 | 78.9124 | 74.3396 | 83.3564 | a |
| 2 | 2 | 707.3625 | 31.77063 | 108.49 | 644.3909 | 770.3342 | 79.3892 | 74.6047 | 84.0336 | a |
| 3 | 1 | 651.6610 | 30.29210 | 108.49 | 591.6199 | 711.7022 | 75.1648 | 70.4739 | 79.7136 | a |
| 3 | 2 | 687.0637 | 31.77063 | 108.49 | 624.0920 | 750.0353 | 77.8630 | 73.0296 | 82.5508 | a |
| 4 | 1 | 662.9725 | 30.29210 | 108.49 | 602.9314 | 723.0137 | 76.0321 | 71.3694 | 80.5560 | a |
| 4 | 2 | 617.8213 | 31.77063 | 108.49 | 554.8497 | 680.7930 | 72.5396 | 67.5228 | 77.3886 | a |
| 5 | 1 | 624.4836 | 30.29210 | 108.49 | 564.4425 | 684.5248 | 73.0602 | 68.2988 | 77.6711 | a |
| 5 | 2 | 547.7609 | 31.77063 | 108.49 | 484.7893 | 610.7326 | 66.9464 | 61.7119 | 71.9837 | a |
| 6 | 1 | 540.8985 | 30.29210 | 108.49 | 480.8574 | 600.9396 | 66.3861 | 61.3777 | 71.2121 | a |
| 6 | 2 | 473.2621 | 31.77063 | 108.49 | 410.2905 | 536.2338 | 60.7297 | 55.2155 | 66.0039 | a |
| 8 | 1 | 511.0495 | 30.29210 | 108.49 | 451.0084 | 571.0907 | 63.9208 | 58.8107 | 68.8341 | a |
| 8 | 2 | 386.7070 | 31.77063 | 108.49 | 323.7353 | 449.6787 | 53.0788 | 47.1477 | 58.6951 | b |
| 10 | 1 | 412.3104 | 30.29210 | 108.49 | 352.2692 | 472.3515 | 55.3966 | 49.8789 | 60.6518 | a |
| 10 | 2 | 352.4870 | 31.77063 | 108.49 | 289.5154 | 415.4587 | 49.8994 | 43.7637 | 55.6782 | a |
| 12 | 1 | 361.7963 | 30.29210 | 108.49 | 301.7552 | 421.8375 | 50.7742 | 44.9887 | 56.2467 | a |
| 12 | 2 | 318.6416 | 31.77063 | 108.49 | 255.6699 | 381.6132 | 46.6518 | 40.2828 | 52.6117 | a |

Within each time, means sharing a letter are not significantly different
(BH-adjusted p-values, 5% level) {.table .gt_table
quarto-disable-processing="false" quarto-bootstrap="false"}

Code

``` r

autoplot(predm_out, x="time")
```

![](overview_files/figure-html/unnamed-chunk-15-1.png)

Code

``` r

autoplot(predm_out, type = "ci", data = TRUE)
```

![](overview_files/figure-html/unnamed-chunk-15-2.png)

Code

``` r

autoplot(predm_out, type = "bar", x="time", interval = "comparison")
```

![](overview_files/figure-html/unnamed-chunk-15-3.png)

The pairwise comparisons within each time, one row per pair (`by` is the
time; `p.adj` is BH-adjusted within each time):

Code

``` r

as.data.frame(predm_out, what = "pairs") %>%
  select(by, level1, level2, estimate, std.error, df, p.value, p.adj) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  DT_df()
```

#### Predicted Means for “A:B:time”

- Mean Table
- Mean Plot
- Pairwise Comparisons
- p-value Plot

Code

``` r

predm_out <- predictmeans(mod, "A:B:time", 
                          atvar="time", adj="BH", 
                          trans=function(x) x^(1/1.5))
summary(predm_out)
```

    ## Predicted means for 'A:B:time' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
    ## Confidence limits: 95%
    ## Each mean: for a typical heart (random effects at 0).
    ## 
    ##  time A B estimate std.error    df conf.low conf.high response
    ##     0 1 1    683.5     42.84 108.5    598.6     768.4    77.59
    ##     0 1 2    772.1     46.93 108.5    679.1     865.2    84.16
    ##     0 2 1    745.9     42.84 108.5    661.0     830.8    82.24
    ##     0 2 2    747.4     42.84 108.5    662.5     832.3    82.36
    ##     1 1 1    625.7     42.84 108.5    540.8     710.6    73.15
    ##     1 1 2    733.6     46.93 108.5    640.6     826.6    81.34
    ##     1 2 1    775.3     42.84 108.5    690.4     860.2    84.39
    ##     1 2 2    742.0     42.84 108.5    657.1     826.9    81.96
    ##     2 1 1    707.7     42.84 108.5    622.8     792.6    79.42
    ##     2 1 2    752.9     46.93 108.5    659.9     846.0    82.76
    ##     2 2 1    694.3     42.84 108.5    609.4     779.2    78.41
    ##     2 2 2    661.8     42.84 108.5    576.9     746.7    75.94
    ##     3 1 1    651.4     42.84 108.5    566.5     736.3    75.14
    ##     3 1 2    716.2     46.93 108.5    623.2     809.2    80.05
    ##     3 2 1    651.9     42.84 108.5    567.0     736.8    75.19
    ##     3 2 2    657.9     42.84 108.5    573.0     742.8    75.64
    ##     4 1 1    672.1     42.84 108.5    587.1     757.0    76.72
    ##     4 1 2    653.3     46.93 108.5    560.3     746.3    75.29
    ##     4 2 1    653.9     42.84 108.5    569.0     738.8    75.34
    ##     4 2 2    582.3     42.84 108.5    497.4     667.3    69.74
    ##     5 1 1    619.0     42.84 108.5    534.1     703.9    72.63
    ##     5 1 2    609.9     46.93 108.5    516.9     702.9    71.92
    ##     5 2 1    629.9     42.84 108.5    545.0     714.9    73.49
    ##     5 2 2    485.6     42.84 108.5    400.7     570.5    61.78
    ##     6 1 1    522.5     42.84 108.5    437.6     607.4    64.87
    ##     6 1 2    487.5     46.93 108.5    394.5     580.6    61.95
    ##     6 2 1    559.3     42.84 108.5    474.4     644.2    67.89
    ##     6 2 2    459.0     42.84 108.5    374.1     543.9    59.50
    ##     8 1 1    449.0     42.84 108.5    364.1     533.9    58.64
    ##     8 1 2    331.9     46.93 108.5    238.8     424.9    47.93
    ##     8 2 1    573.1     42.84 108.5    488.2     658.0    69.00
    ##     8 2 2    441.5     42.84 108.5    356.6     526.5    57.99
    ##    10 1 1    342.4     42.84 108.5    257.4     427.3    48.94
    ##    10 1 2    300.1     46.93 108.5    207.1     393.1    44.82
    ##    10 2 1    482.3     42.84 108.5    397.4     567.2    61.50
    ##    10 2 2    404.9     42.84 108.5    320.0     489.8    54.73
    ##    12 1 1    294.1     42.84 108.5    209.2     379.0    44.23
    ##    12 1 2    256.9     46.93 108.5    163.8     349.9    40.41
    ##    12 2 1    429.5     42.84 108.5    344.6     514.4    56.92
    ##    12 2 2    380.4     42.84 108.5    295.5     465.3    52.50
    ##  response.std.error response.conf.low response.conf.high group
    ##               3.242             71.03              83.89    a 
    ##               3.410             77.26              90.80    a 
    ##               3.149             75.88              88.37    a 
    ##               3.147             75.99              88.48    a 
    ##               3.339             66.37              79.63    a 
    ##               3.469             74.31              88.08    a 
    ##               3.109             78.11              90.45    a 
    ##               3.155             75.58              88.10    a 
    ##               3.205             72.93              85.65    a 
    ##               3.439             75.80              89.45    a 
    ##               3.225             71.88              84.68    a 
    ##               3.277             69.30              82.31    a 
    ##               3.295             68.46              81.54    a 
    ##               3.497             72.96              86.84    a 
    ##               3.294             68.51              81.58    a 
    ##               3.284             68.99              82.02    a 
    ##               3.260             70.12              83.06    a 
    ##               3.606             67.96              82.28    a 
    ##               3.290             68.66              81.72    a 
    ##               3.420             62.78              76.36    a 
    ##               3.351             65.83              79.13    a 
    ##               3.689             64.41              79.06    a 
    ##               3.332             66.72              79.95    a 
    ##               3.633             54.35              68.79    a 
    ##               3.546             57.64              71.72    a 
    ##               3.975             53.79              69.59    a 
    ##               3.466             60.83              74.59    a 
    ##               3.702             51.92              66.63    a 
    ##               3.730             50.99              65.81    ab
    ##               4.519             38.50              56.52    a 
    ##               3.438             62.00              75.65     b
    ##               3.751             50.29              65.20    ab
    ##               4.082             40.47              56.73    ab
    ##               4.673             35.00              53.66    a 
    ##               3.642             54.05              68.52     b
    ##               3.861             46.78              62.14    ab
    ##               4.294             35.24              52.38    ab
    ##               4.922             29.94              49.65    a 
    ##               3.785             49.15              64.20     b
    ##               3.942             44.37              60.05    ab
    ## 
    ## 60 pairwise comparisons within each level of time; 3 with adjusted p < 0.05.
    ##  by  contrast  estimate std.error    df conf.low conf.high statistic   p.value
    ##   0 1:1 - 1:2  -88.6400     63.54 108.5 -214.583    37.303 -1.395000    0.1659
    ##   0 1:1 - 2:1  -62.3648     60.58 108.5 -182.447    57.717 -1.029390    0.3056
    ##   0 1:1 - 2:2  -63.8922     60.58 108.5 -183.974    56.190 -1.054602     0.294
    ##   0 1:2 - 2:1   26.2752     63.54 108.5  -99.668   152.219  0.413514      0.68
    ##   0 1:2 - 2:2   24.7478     63.54 108.5 -101.196   150.691  0.389476    0.6977
    ##   0 2:1 - 2:2   -1.5274     60.58 108.5 -121.610   118.555 -0.025211    0.9799
    ##   1 1:1 - 1:2 -107.9534     63.54 108.5 -233.897    17.990 -1.698950   0.09219
    ##   1 1:1 - 2:1 -149.5956     60.58 108.5 -269.678   -29.513 -2.469218    0.0151
    ##   1 1:1 - 2:2 -116.2980     60.58 108.5 -236.380     3.784 -1.919610   0.05753
    ##   1 1:2 - 2:1  -41.6422     63.54 108.5 -167.586    84.301 -0.655357    0.5136
    ##   1 1:2 - 2:2   -8.3446     63.54 108.5 -134.288   117.599 -0.131326    0.8958
    ##   1 2:1 - 2:2   33.2976     60.58 108.5  -86.785   153.380  0.549609    0.5837
    ##   2 1:1 - 1:2  -45.2230     63.54 108.5 -171.166    80.720 -0.711711    0.4782
    ##   2 1:1 - 2:1   13.4481     60.58 108.5 -106.634   133.530  0.221974    0.8248
    ##   2 1:1 - 2:2   45.9469     60.58 108.5  -74.135   166.029  0.758397    0.4499
    ##   2 1:2 - 2:1   58.6711     63.54 108.5  -67.272   184.614  0.923355    0.3579
    ##   2 1:2 - 2:2   91.1699     63.54 108.5  -34.773   217.113  1.434814    0.1542
    ##   2 2:1 - 2:2   32.4988     60.58 108.5  -87.583   152.581  0.536423    0.5928
    ##   3 1:1 - 1:2  -64.8423     63.54 108.5 -190.786    61.101 -1.020476    0.3098
    ##   3 1:1 - 2:1   -0.5382     60.58 108.5 -120.620   119.544 -0.008883    0.9929
    ##   3 1:1 - 2:2   -6.5011     60.58 108.5 -126.583   113.581 -0.107307    0.9147
    ##   3 1:2 - 2:1   64.3041     63.54 108.5  -61.639   190.247  1.012006    0.3138
    ##   3 1:2 - 2:2   58.3412     63.54 108.5  -67.602   184.285  0.918163    0.3606
    ##   3 2:1 - 2:2   -5.9629     60.58 108.5 -126.045   114.119 -0.098423    0.9218
    ##   4 1:1 - 1:2   18.7539     63.54 108.5 -107.189   144.697  0.295146    0.7684
    ##   4 1:1 - 2:1   18.1671     60.58 108.5 -101.915   138.249  0.299866    0.7649
    ##   4 1:1 - 2:2   89.7156     60.58 108.5  -30.367   209.798  1.480841    0.1415
    ##   4 1:2 - 2:1   -0.5868     63.54 108.5 -126.530   125.357 -0.009235    0.9926
    ##   4 1:2 - 2:2   70.9616     63.54 108.5  -54.982   196.905  1.116781    0.2666
    ##   4 2:1 - 2:2   71.5485     60.58 108.5  -48.534   191.631  1.180975    0.2402
    ##   5 1:1 - 1:2    9.1275     63.54 108.5 -116.816   135.071  0.143647     0.886
    ##   5 1:1 - 2:1  -10.9267     60.58 108.5 -131.009   109.156 -0.180355    0.8572
    ##   5 1:1 - 2:2  133.3912     60.58 108.5   13.309   253.473  2.201749    0.0298
    ##   5 1:2 - 2:1  -20.0542     63.54 108.5 -145.997   105.889 -0.315609    0.7529
    ##   5 1:2 - 2:2  124.2637     63.54 108.5   -1.680   250.207  1.955639   0.05308
    ##   5 2:1 - 2:2  144.3179     60.58 108.5   24.236   264.400  2.382105   0.01895
    ##   6 1:1 - 1:2   34.9246     63.54 108.5  -91.019   160.868  0.549636    0.5837
    ##   6 1:1 - 2:1  -36.8551     60.58 108.5 -156.937    83.227 -0.608328    0.5442
    ##   6 1:1 - 2:2   63.4931     60.58 108.5  -56.589   183.575  1.048014     0.297
    ##   6 1:2 - 2:1  -71.7796     63.54 108.5 -197.723    54.164 -1.129654    0.2611
    ##   6 1:2 - 2:2   28.5686     63.54 108.5  -97.375   154.512  0.449606    0.6539
    ##   6 2:1 - 2:2  100.3482     60.58 108.5  -19.734   220.430  1.656343    0.1005
    ##   8 1:1 - 1:2  117.1243     63.54 108.5   -8.819   243.068  1.843279   0.06802
    ##   8 1:1 - 2:1 -124.1190     60.58 108.5 -244.201    -4.037 -2.048702    0.0429
    ##   8 1:1 - 2:2    7.4418     60.58 108.5 -112.640   127.524  0.122835    0.9025
    ##   8 1:2 - 2:1 -241.2432     63.54 108.5 -367.187  -115.300 -3.796640 0.0002421
    ##   8 1:2 - 2:2 -109.6824     63.54 108.5 -235.626    16.261 -1.726161   0.08717
    ##   8 2:1 - 2:2  131.5608     60.58 108.5   11.479   251.643  2.171536   0.03207
    ##  10 1:1 - 1:2   42.2622     63.54 108.5  -83.681   168.206  0.665115    0.5074
    ##  10 1:1 - 2:1 -139.9016     60.58 108.5 -259.984   -19.819 -2.309210   0.02283
    ##     p.adj  response
    ##    0.6112  -6.57128
    ##    0.6112  -4.65092
    ##    0.6112  -4.76316
    ##    0.8372   1.92037
    ##    0.8372   1.80812
    ##    0.9799  -0.11224
    ##    0.1844  -8.18944
    ##    0.0906 -11.23914
    ##    0.1726  -8.80509
    ##    0.7005  -3.04971
    ##    0.8958  -0.61566
    ##    0.7005   2.43405
    ##    0.7113  -3.34805
    ##    0.8248   1.00925
    ##    0.7113   3.47555
    ##    0.7113   4.35730
    ##    0.7113   6.82360
    ##    0.7113   2.46630
    ##    0.7211  -4.90750
    ##    0.9929  -0.04138
    ##    0.9929  -0.49915
    ##    0.7211   4.86612
    ##    0.7211   4.40836
    ##    0.9929  -0.45776
    ##    0.9221   1.43408
    ##    0.9221   1.38900
    ##    0.5331   6.98994
    ##    0.9926  -0.04508
    ##    0.5331   5.55586
    ##    0.5331   5.60093
    ##     0.886   0.71576
    ##     0.886  -0.85223
    ##    0.0894  10.85032
    ##     0.886  -1.56799
    ##    0.1062  10.13457
    ##    0.0894  11.70256
    ##    0.6539   2.92401
    ##    0.6539  -3.01582
    ##    0.5939   5.36815
    ##    0.5939  -5.93982
    ##    0.6539   2.44414
    ##    0.5939   8.38396
    ##     0.102  10.70134
    ##   0.08581 -10.36103
    ##    0.9025   0.64971
    ##  0.001453 -21.06237
    ##    0.1046 -10.05164
    ##   0.08581  11.01073
    ##    0.5074   4.11524
    ##   0.06848 -12.55815
    ## ... 10 more rows: the pairs element (tidy(x, "pairs")) has them all.
    ## 
    ## SED: min 60.58, mean 62.06, max 63.54
    ## LSD (5%, not adjusted): min 120.1, mean 123, max 125.9 (they differ: use each pair's p-value or LSD)
    ## 'BH' is step-wise: no LSD goes with its adjusted p-values; compare the means by them.
    ## p-values: t tests, adjusted by 'BH'.
    ## Means sharing a letter: no difference detected at the 5% level within each level of time (not evidence that they are equal).
    ## Back-transformed by trans: 'response' is the median of ATP for one observation; bias_adjust = TRUE gives the mean.
    ## 
    ## Advice:
    ## i 'response' is the median of the response for one observation (also the
    ##   geometric mean for a log), not the mean. If the mean on the original
    ##   scale is wanted (totals, averages to report), use bias_adjust = TRUE.
    ## i 2 of 60 pairs are judged differently by the average LSD than by their own
    ##   unadjusted LSD (LSDs 120 to 126): use the p-values or pairs$lsd.

Code

``` r

gt(predm_out$mean_table$Table, 
   caption = "Within each time, means sharing a letter are not significantly different (BH-adjusted p-values, 5% level)")
```

| time | A | B | Mean | SE | Df | LL(95%) | UL(95%) | Bk_Mean | Bk_LL(95%) | Bk_UL(95%) | LetterGrp |
|----|----|----|----|----|----|----|----|----|----|----|----|
| 0 | 1 | 1 | 683.4993 | 42.83950 | 108.49 | 598.5883 | 768.4103 | 77.5935 | 71.0262 | 83.8936 | a |
| 0 | 1 | 2 | 772.1393 | 46.92832 | 108.49 | 679.1240 | 865.1546 | 84.1648 | 77.2620 | 90.7951 | a |
| 0 | 2 | 1 | 745.8641 | 42.83950 | 108.49 | 660.9531 | 830.7751 | 82.2444 | 75.8776 | 88.3736 | a |
| 0 | 2 | 2 | 747.3915 | 42.83950 | 108.49 | 662.4805 | 832.3025 | 82.3567 | 75.9945 | 88.4818 | a |
| 1 | 1 | 1 | 625.6698 | 42.83950 | 108.49 | 540.7588 | 710.5808 | 73.1527 | 66.3747 | 79.6298 | a |
| 1 | 1 | 2 | 733.6232 | 46.92832 | 108.49 | 640.6079 | 826.6385 | 81.3421 | 74.3124 | 88.0800 | a |
| 1 | 2 | 1 | 775.2654 | 42.83950 | 108.49 | 690.3544 | 860.1764 | 84.3918 | 78.1115 | 90.4465 | a |
| 1 | 2 | 2 | 741.9678 | 42.83950 | 108.49 | 657.0568 | 826.8788 | 81.9578 | 75.5791 | 88.0970 | a |
| 2 | 1 | 1 | 707.7245 | 42.83950 | 108.49 | 622.8135 | 792.6355 | 79.4163 | 72.9299 | 85.6477 | a |
| 2 | 1 | 2 | 752.9475 | 46.92832 | 108.49 | 659.9322 | 845.9628 | 82.7643 | 75.7995 | 89.4474 | a |
| 2 | 2 | 1 | 694.2764 | 42.83950 | 108.49 | 609.3654 | 779.1874 | 78.4070 | 71.8762 | 84.6762 | a |
| 2 | 2 | 2 | 661.7776 | 42.83950 | 108.49 | 576.8666 | 746.6886 | 75.9407 | 69.2974 | 82.3050 | a |
| 3 | 1 | 1 | 651.3920 | 42.83950 | 108.49 | 566.4810 | 736.3029 | 75.1441 | 68.4632 | 81.5401 | a |
| 3 | 1 | 2 | 716.2343 | 46.92832 | 108.49 | 623.2190 | 809.2496 | 80.0516 | 72.9615 | 86.8404 | a |
| 3 | 2 | 1 | 651.9301 | 42.83950 | 108.49 | 567.0192 | 736.8411 | 75.1855 | 68.5065 | 81.5798 | a |
| 3 | 2 | 2 | 657.8931 | 42.83950 | 108.49 | 572.9821 | 742.8040 | 75.6433 | 68.9860 | 82.0193 | a |
| 4 | 1 | 1 | 672.0561 | 42.83950 | 108.49 | 587.1451 | 756.9671 | 76.7250 | 70.1181 | 83.0586 | a |
| 4 | 1 | 2 | 653.3022 | 46.92832 | 108.49 | 560.2868 | 746.3175 | 75.2909 | 67.9632 | 82.2777 | a |
| 4 | 2 | 1 | 653.8890 | 42.83950 | 108.49 | 568.9780 | 738.7999 | 75.3360 | 68.6642 | 81.7243 | a |
| 4 | 2 | 2 | 582.3405 | 42.83950 | 108.49 | 497.4295 | 667.2515 | 69.7351 | 62.7800 | 76.3589 | a |
| 5 | 1 | 1 | 619.0203 | 42.83950 | 108.49 | 534.1093 | 703.9313 | 72.6334 | 65.8294 | 79.1323 | a |
| 5 | 1 | 2 | 609.8928 | 46.92832 | 108.49 | 516.8775 | 702.9081 | 71.9177 | 64.4058 | 79.0556 | a |
| 5 | 2 | 1 | 629.9470 | 42.83950 | 108.49 | 545.0360 | 714.8580 | 73.4857 | 66.7242 | 79.9490 | a |
| 5 | 2 | 2 | 485.6291 | 42.83950 | 108.49 | 400.7181 | 570.5401 | 61.7831 | 54.3533 | 68.7898 | a |
| 6 | 1 | 1 | 522.4710 | 42.83950 | 108.49 | 437.5600 | 607.3819 | 64.8696 | 57.6357 | 71.7202 | a |
| 6 | 1 | 2 | 487.5464 | 46.92832 | 108.49 | 394.5311 | 580.5617 | 61.9456 | 53.7924 | 69.5930 | a |
| 6 | 2 | 1 | 559.3260 | 42.83950 | 108.49 | 474.4151 | 644.2370 | 67.8854 | 60.8283 | 74.5928 | a |
| 6 | 2 | 2 | 458.9779 | 42.83950 | 108.49 | 374.0669 | 543.8888 | 59.5015 | 51.9158 | 66.6306 | a |
| 8 | 1 | 1 | 448.9900 | 42.83950 | 108.49 | 364.0791 | 533.9010 | 58.6351 | 50.9875 | 65.8123 | ab |
| 8 | 1 | 2 | 331.8658 | 46.92832 | 108.49 | 238.8504 | 424.8811 | 47.9338 | 38.4962 | 56.5169 | a |
| 8 | 2 | 1 | 573.1090 | 42.83950 | 108.49 | 488.1980 | 658.0200 | 68.9961 | 62.0008 | 75.6530 | b |
| 8 | 2 | 2 | 441.5482 | 42.83950 | 108.49 | 356.6372 | 526.4592 | 57.9854 | 50.2903 | 65.1993 | ab |
| 10 | 1 | 1 | 342.3595 | 42.83950 | 108.49 | 257.4486 | 427.2705 | 48.9390 | 40.4694 | 56.7286 | ab |
| 10 | 1 | 2 | 300.0973 | 46.92832 | 108.49 | 207.0820 | 393.1126 | 44.8237 | 35.0022 | 53.6634 | a |
| 10 | 2 | 1 | 482.2612 | 42.83950 | 108.49 | 397.3502 | 567.1722 | 61.4971 | 54.0483 | 68.5188 | b |
| 10 | 2 | 2 | 404.8767 | 42.83950 | 108.49 | 319.9657 | 489.7877 | 54.7287 | 46.7809 | 62.1353 | ab |
| 12 | 1 | 1 | 294.1297 | 42.83950 | 108.49 | 209.2187 | 379.0407 | 44.2275 | 35.2425 | 52.3750 | ab |
| 12 | 1 | 2 | 256.8516 | 46.92832 | 108.49 | 163.8363 | 349.8669 | 40.4068 | 29.9415 | 49.6518 | a |
| 12 | 2 | 1 | 429.4629 | 42.83950 | 108.49 | 344.5520 | 514.3739 | 56.9225 | 49.1477 | 64.1977 | b |
| 12 | 2 | 2 | 380.4315 | 42.83950 | 108.49 | 295.5205 | 465.3425 | 52.5030 | 44.3668 | 60.0503 | ab |

Within each time, means sharing a letter are not significantly different
(BH-adjusted p-values, 5% level) {.table .gt_table
quarto-disable-processing="false" quarto-bootstrap="false"}

Code

``` r

autoplot(predm_out, x="time", panel="A")
```

![](overview_files/figure-html/unnamed-chunk-18-1.png)

Code

``` r

autoplot(predm_out, type = "ci", data = TRUE)
```

![](overview_files/figure-html/unnamed-chunk-18-2.png)

The pairwise comparisons within each time, one row per pair (`by` is the
time; `p.adj` is BH-adjusted within each time):

Code

``` r

as.data.frame(predm_out, what = "pairs") %>%
  select(by, level1, level2, estimate, std.error, df, p.value, p.adj) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  DT_df()
```

Code

``` r

PMplot(predm_out$p_valueMatrix)
```

![](overview_files/figure-html/unnamed-chunk-20-1.png)

#### Notes

Options of
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md):

- `atvar = "time"` compares the means only within each time, and the
  p-values are adjusted within each time. It also arranges `mean_table`
  and the plots by time (one panel per time). Giving `atvar` turns the
  comparisons on. Try `atvar = c("A", "B")` or `atvar = c("B", "A")`
  with `"A:B:time"` to see the effect.

- `trans = function(x) x^(1/1.5)` back-transforms the means of the
  transformed response `ATP^1.5` to the ATP scale (e.g. `trans = exp`
  after [`log()`](https://rdrr.io/r/base/Log.html),
  `trans = function(x) x^2` after
  [`sqrt()`](https://rdrr.io/r/base/MathFun.html)). For a response
  transformed in the model formula, such as `log(y)` or `sqrt(y)`, and
  for any GLM, the back-transformation is found automatically.

## Example 2: a GLM with a covariate (Drug data)

The effectiveness of three analgesic drugs was compared with that of a
standard drug, morphine (Finney, *Probit Analysis*, 3rd edition, 1971,
p. 103). Fourteen groups of mice were given the drugs at a range of
doses; `N` is the number of mice in each group and `R` the number that
responded.

### Data Info

- Structure
- Summary

Code

``` r

data(Drug, package="predictmeans")
str(Drug)
```

    ## 'data.frame':    14 obs. of  5 variables:
    ##  $ Drug     : Factor w/ 4 levels "Morphine","Amidone",..: 1 1 1 2 2 2 3 3 3 4 ...
    ##  $ Dose     : num  1.5 3 6 1.5 3 6 0.75 1.5 3 5 ...
    ##  $ N        : int  103 120 123 60 110 100 90 80 90 60 ...
    ##  $ R        : int  19 53 83 14 54 81 31 54 80 13 ...
    ##  $ log10Dose: num  0.176 0.477 0.778 0.176 0.477 ...

Code

``` r

summary(Drug)
```

    ##           Drug        Dose              N                R        
    ##  Morphine   :3   Min.   : 0.750   Min.   : 60.00   Min.   :13.00  
    ##  Amidone    :3   1st Qu.: 1.875   1st Qu.: 65.00   1st Qu.:28.00  
    ##  Phenadoxone:3   Median : 4.000   Median : 90.00   Median :48.50  
    ##  Pethidine  :5   Mean   : 5.982   Mean   : 87.93   Mean   :45.71  
    ##                  3rd Qu.: 7.125   3rd Qu.:102.25   3rd Qu.:54.75  
    ##                  Max.   :20.000   Max.   :123.00   Max.   :83.00  
    ##    log10Dose      
    ##  Min.   :-0.1249  
    ##  1st Qu.: 0.2513  
    ##  Median : 0.5880  
    ##  Mean   : 0.6030  
    ##  3rd Qu.: 0.8508  
    ##  Max.   : 1.3010

### Modelling

- Model
- Model Check
- Residual Plot

Code

``` r

mod <- glm(cbind(R, N-R) ~ log10Dose*Drug, 
           family=binomial(link = "probit"), 
           data=Drug)
summary(mod)
```

    ## 
    ## Call:
    ## glm(formula = cbind(R, N - R) ~ log10Dose * Drug, family = binomial(link = "probit"), 
    ##     data = Drug)
    ## 
    ## Coefficients:
    ##                            Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)               -1.254871   0.170986  -7.339 2.15e-13 ***
    ## log10Dose                  2.225955   0.304133   7.319 2.50e-13 ***
    ## DrugAmidone               -0.005815   0.271686  -0.021  0.98292    
    ## DrugPhenadoxone            1.204624   0.197057   6.113 9.77e-10 ***
    ## DrugPethidine             -1.193860   0.401933  -2.970  0.00298 ** 
    ## log10Dose:DrugAmidone      0.474973   0.485376   0.979  0.32779    
    ## log10Dose:DrugPhenadoxone  0.479825   0.475453   1.009  0.31288    
    ## log10Dose:DrugPethidine    0.134316   0.463691   0.290  0.77207    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## (Dispersion parameter for binomial family taken to be 1)
    ## 
    ##     Null deviance: 249.9579  on 13  degrees of freedom
    ## Residual deviance:   2.3344  on  6  degrees of freedom
    ## AIC: 83.556
    ## 
    ## Number of Fisher Scoring iterations: 3

Code

``` r

pm_check(mod) |> 
  DT_df()
```

Code

``` r

residplot(mod) 
```

![](overview_files/figure-html/unnamed-chunk-25-1.png)

### ANOVA

Code

``` r

kable(car::Anova(mod))
```

|                |   LR Chisq |  Df | Pr(\>Chisq) |
|:---------------|-----------:|----:|------------:|
| log10Dose      | 221.822660 |   1 |   0.0000000 |
| Drug           | 206.682057 |   3 |   0.0000000 |
| log10Dose:Drug |   1.533629 |   3 |   0.6745307 |

### Covariate Means

#### Predicted Probabilities for “Drug”

- Mean Table
- Mean Plot

Code

``` r

covariate_out <- covariatemeans(model=mod, modelterm="Drug", covariate="log10Dose")
as.data.frame(covariate_out) %>%
  select(Drug, log10Dose, response, std.error, response.conf.low, response.conf.high) %>% 
  mutate_if(is.numeric, round, digits = 4) %>% 
  rename(Probability=response, LL=response.conf.low, UL=response.conf.high) %>% 
  arrange(log10Dose, Drug) %>% 
  DT_df()
```

Letters for the drugs at a single dose come from comparison intervals,
whose overlap agrees with the pairwise tests (the overlap of 95% or
83.4% confidence intervals does not; Cave, 2021):

Code

``` r

predictmeans(mod, "Drug", covariate = c(log10Dose = 1), adj = "none", letter_ci = TRUE)$mean_table
```

    ## $Table
    ##          Drug    Mean      SE  Df LL(86.5%) UL(86.5%) Bk_Mean Bk_LL(86.5%)
    ## 1    Morphine  0.9711 0.16486 Inf    0.7246    1.2176  0.8342       0.7657
    ## 2     Amidone  1.4402 0.20103 Inf    1.1397    1.7408  0.9251       0.8728
    ## 3 Phenadoxone  2.6555 0.33079 Inf    2.1610    3.1501  0.9960       0.9847
    ## 4   Pethidine -0.0885 0.06973 Inf   -0.1927    0.0158  0.4648       0.4236
    ##   Bk_UL(86.5%) LetterGrp
    ## 1       0.8883       a  
    ## 2       0.9591       a  
    ## 3       0.9992        b 
    ## 4       0.5063         c
    ## 
    ## $Note
    ## [1] "Letter-based representation of pairwise comparisons by overlap of the comparison intervals (LL, UL: mean +/- 1.495 SE, 86.5% intervals): two means differ at significant level '0.05' when their intervals do not overlap (the LSDs differ: approximate, but every pair here agrees with its test)"

Code

``` r

# one panel per drug (the default)
autoplot(covariate_out)
```

![](overview_files/figure-html/unnamed-chunk-29-1.png)

Code

``` r

# all drugs in one panel
autoplot(covariate_out, panel = character(0))
```

![](overview_files/figure-html/unnamed-chunk-29-2.png)

Code

``` r

# on the probit (model) scale, without the bands
autoplot(covariate_out, scale = "model", panel = character(0), interval = "none")
```

![](overview_files/figure-html/unnamed-chunk-29-3.png)

### Notes

Options of
[`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md):

- The plots are drawn from the result by
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html):
  `panel` and `group` choose which factor makes the panels and which the
  colours, `scale = "model"` shows the probit scale, and
  `interval = "none"` drops the bands.

- The confidence bands are for each line on its own: whether two bands
  overlap is not a test of the two drugs.
  `predictmeans(mod, "Drug", covariate = c(log10Dose = ), letter_ci = TRUE)`
  gives letters at a dose that agree with the pairwise tests, and
  `contr = c("Morphine", "Amidone")` in
  [`covariatemeans()`](https://dongwenluo.github.io/predictmeans/reference/covariatemeans.md)
  gives the difference of two drugs along the dose with its band.

`DT_df()` (defined at the top of this article) shows a data frame as an
HTML table with a CSV download button; choose ‘All’ entries to download
every row.

## References

- Benjamini, Y., and Hochberg, Y. (1995). Controlling the false
  discovery rate: a practical and powerful approach to multiple testing.
  Journal of the Royal Statistical Society Series B, 57, 289–300.
  <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>.
  <https://www.jstor.org/stable/2346101>.

- Cave, V. (2021). Confidence tricks: the 83.4% confidence interval for
  comparing means.
  <https://vsni.co.uk/confidence-tricks-the-83-4-confidence-interval-for-comparing-means/>.

- Douglas Bates, Martin Maechler, Ben Bolker, Steve Walker (2015).
  Fitting Linear Mixed-Effects Models Using lme4. Journal of Statistical
  Software, 67(1), 1-48. <https://doi.org/10.18637/jss.v067.i01>.

- Harezlak J., Ruppert, D. & Wand, M.P. (2018). Semiparametric
  Regression with R. Springer; ISBN: 978-1-4939-8851-8.

- Kenward, M. G., and Roger, J. H. (1997). Small sample inference for
  fixed effects from restricted maximum likelihood. Biometrics, 53,
  983-997. <https://doi.org/10.2307/2533558>.

- Luo, D., Ganesh, S., Koolaard, J. and Curran, J. predictmeans:
  predicted means for linear, mixed and semiparametric models. R
  package. <https://CRAN.R-project.org/package=predictmeans>.

- Piepho, H.-P. (2023). An adjusted coefficient of determination (R2)
  for generalized linear mixed models in one go. Biometrical Journal,
  65(7), e2200290. <https://doi.org/10.1002/bimj.202200290>.

- R Core Team (2025). R: A language and environment for statistical
  computing. R Foundation for Statistical Computing, Vienna, Austria.
  URL <https://www.R-project.org/>.
