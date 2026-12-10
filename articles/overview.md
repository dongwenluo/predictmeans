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
| Breeding trials: heritability, genetic values | [Tree improvement](https://dongwenluo.github.io/predictmeans/articles/tree-improvement.md) |
| Bayesian fits (brms, rstanarm, MCMCglmm) | [Bayesian fits](https://dongwenluo.github.io/predictmeans/articles/bayesian.md) |
| mmrm, betareg and other classes | [Other model classes](https://dongwenluo.github.io/predictmeans/articles/other-classes.md) |
| Tables and figures for a paper ([`pm_publish()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish.md), [`pm_figure()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_style.md)) | [Getting started](https://dongwenluo.github.io/predictmeans/articles/predictmeans.md) |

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

    ## # Adjusted R2 for mixed models (Piepho)
    ##  Total  Fixed Random  heart 
    ## 74.28% 64.23% 10.04% 10.04%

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
predm_out
```

    ## $`Predicted Means`
    ##      A        1        2
    ## time                    
    ## 0      727.8193 746.6278
    ## 1      679.6465 758.6166
    ## 2      730.3360 678.0270
    ## 3      683.8131 654.9116
    ## 4      662.6791 618.1147
    ## 5      614.4566 557.7880
    ## 6      505.0087 509.1520
    ## 8      390.4279 507.3286
    ## 10     321.2284 443.5690
    ## 12     275.4907 404.9472
    ## 
    ## $`Standard Error of Means`
    ##      A        1        2
    ## time                    
    ## 0      31.77063 30.29210
    ## 1      31.77063 30.29210
    ## 2      31.77063 30.29210
    ## 3      31.77063 30.29210
    ## 4      31.77063 30.29210
    ## 5      31.77063 30.29210
    ## 6      31.77063 30.29210
    ## 8      31.77063 30.29210
    ## 10     31.77063 30.29210
    ## 12     31.77063 30.29210
    ## 
    ## $`Standard Error of Differences`
    ##  Max.SED  Min.SED Aveg.SED 
    ## 43.89743 36.12460 40.63316 
    ## attr(,"For the Same Level of Factor")
    ##                A     time
    ## Aveg.SED 37.0062 43.89743
    ## Min.SED  36.1246 43.89743
    ## Max.SED  37.8878 43.89743
    ## 
    ## $LSD
    ##  Max.LSD  Min.LSD Aveg.LSD 
    ## 87.00785 87.00785 87.00785 
    ## attr(,"Significant level")
    ## [1] 0.05
    ## attr(,"Degree of freedom")
    ## [1] 108.49
    ## attr(,"Note")
    ## [1] "These LSDs are not adjusted: 'BH' is a step-wise method and has no critical value for all pairs. Use the adjusted p-values for the comparisons."
    ## attr(,"Within levels of atvar")
    ##    by pairs  min.SED  max.SED     crit  min.LSD aveg.LSD  max.LSD
    ## 1   0     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 2   1     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 3   2     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 4   3     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 5   4     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 6   5     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 7   6     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 8   8     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 9  10     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 10 12     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## attr(,"equal")
    ## [1] TRUE
    ## 
    ## $`Pairwise comparison p-value (adjusted by 'BH' method)`
    ## [1] "For variable 'A' at each level of 'time'"
    ## 
    ## $`0`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.6692 1 a    
    ## 
    ## $`1`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.0748 1 a    
    ## 
    ## $`2`
    ##   1     2 Group
    ## 1 1       a    
    ## 2 0.236 1 a    
    ## 
    ## $`3`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.5117 1 a    
    ## 
    ## $`4`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.3123 1 a    
    ## 
    ## $`5`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.1995 1 a    
    ## 
    ## $`6`
    ##   1     2 Group
    ## 1 1       a    
    ## 2 0.925 1 a    
    ## 
    ## $`8`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.0089 1  b   
    ## 
    ## $`10`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.0063 1  b   
    ## 
    ## $`12`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.0039 1  b   
    ## 
    ## $mean_table
    ## $mean_table$Table
    ##    time A     Mean       SE     Df  LL(95%)  UL(95%) Bk_Mean Bk_LL(95%)
    ## 1     0 1 727.8193 31.77063 108.49 664.8476 790.7910 80.9125    76.1754
    ## 11    0 2 746.6278 30.29210 108.49 686.5867 806.6689 82.3006    77.8270
    ## 2     1 1 679.6465 31.77063 108.49 616.6748 742.6181 77.3016    72.4498
    ## 12    1 2 758.6166 30.29210 108.49 698.5755 818.6577 83.1792    78.7304
    ## 3     2 1 730.3360 31.77063 108.49 667.3643 793.3077 81.0989    76.3675
    ## 13    2 2 678.0270 30.29210 108.49 617.9859 738.0681 77.1788    72.5525
    ## 4     3 1 683.8131 31.77063 108.49 620.8414 746.7848 77.6173    72.7758
    ## 14    3 2 654.9116 30.29210 108.49 594.8705 714.9527 75.4145    70.7318
    ## 5     4 1 662.6791 31.77063 108.49 599.7074 725.6508 76.0097    71.1147
    ## 15    4 2 618.1147 30.29210 108.49 558.0736 678.1559 72.5626    67.7841
    ## 6     5 1 614.4566 31.77063 108.49 551.4849 677.4282 72.2760    67.2495
    ## 16    5 2 557.7880 30.29210 108.49 497.7469 617.8292 67.7609    62.8067
    ## 7     6 1 505.0087 31.77063 108.49 442.0370 567.9804 63.4161    58.0282
    ## 17    6 2 509.1520 30.29210 108.49 449.1108 569.1931 63.7624    58.6456
    ## 8     8 1 390.4279 31.77063 108.49 327.4562 453.3996 53.4188    47.5082
    ## 18    8 2 507.3286 30.29210 108.49 447.2875 567.3697 63.6101    58.4868
    ## 9    10 1 321.2284 31.77063 108.49 258.2568 384.2001 46.9039    40.5541
    ## 19   10 2 443.5690 30.29210 108.49 383.5278 503.6101 58.1622    52.7875
    ## 10   12 1 275.4907 31.77063 108.49 212.5190 338.4623 42.3387    35.6122
    ## 20   12 2 404.9472 30.29210 108.49 344.9061 464.9884 54.7351    49.1814
    ##    Bk_UL(95%) LetterGrp
    ## 1     85.5148         a
    ## 11    86.6557         a
    ## 2     82.0056         a
    ## 12    87.5121         a
    ## 3     85.6961         a
    ## 13    81.6703         a
    ## 4     82.3121         a
    ## 14    79.9561         a
    ## 5     80.7517         a
    ## 15    77.1886         a
    ## 6     77.1333         a
    ## 16    72.5402         a
    ## 7     68.5839         a
    ## 17    68.6815         a
    ## 8     59.0184        a 
    ## 18    68.5347         b
    ## 9     52.8492        a 
    ## 19    63.2989         b
    ## 10    48.5669        a 
    ## 20    60.0198         b
    ## 
    ## $mean_table$Note
    ## [1] "Letter-based representation of pairwise comparisons at significant level '0.05' at each level of time"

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
predm_out
```

    ## $`Predicted Means`
    ##      B        1        2
    ## time                    
    ## 0      714.6817 759.7654
    ## 1      700.4676 737.7955
    ## 2      701.0004 707.3625
    ## 3      651.6610 687.0637
    ## 4      662.9725 617.8213
    ## 5      624.4836 547.7609
    ## 6      540.8985 473.2621
    ## 8      511.0495 386.7070
    ## 10     412.3104 352.4870
    ## 12     361.7963 318.6416
    ## 
    ## $`Standard Error of Means`
    ##      B        1        2
    ## time                    
    ## 0      30.29210 31.77063
    ## 1      30.29210 31.77063
    ## 2      30.29210 31.77063
    ## 3      30.29210 31.77063
    ## 4      30.29210 31.77063
    ## 5      30.29210 31.77063
    ## 6      30.29210 31.77063
    ## 8      30.29210 31.77063
    ## 10     30.29210 31.77063
    ## 12     30.29210 31.77063
    ## 
    ## $`Standard Error of Differences`
    ##  Max.SED  Min.SED Aveg.SED 
    ## 43.89743 36.12460 40.63316 
    ## attr(,"For the Same Level of Factor")
    ##                B     time
    ## Aveg.SED 37.0062 43.89743
    ## Min.SED  36.1246 43.89743
    ## Max.SED  37.8878 43.89743
    ## 
    ## $LSD
    ##  Max.LSD  Min.LSD Aveg.LSD 
    ## 87.00785 87.00785 87.00785 
    ## attr(,"Significant level")
    ## [1] 0.05
    ## attr(,"Degree of freedom")
    ## [1] 108.49
    ## attr(,"Note")
    ## [1] "These LSDs are not adjusted: 'BH' is a step-wise method and has no critical value for all pairs. Use the adjusted p-values for the comparisons."
    ## attr(,"Within levels of atvar")
    ##    by pairs  min.SED  max.SED     crit  min.LSD aveg.LSD  max.LSD
    ## 1   0     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 2   1     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 3   2     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 4   3     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 5   4     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 6   5     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 7   6     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 8   8     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 9  10     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## 10 12     1 43.89743 43.89743 1.982072 87.00785 87.00785 87.00785
    ## attr(,"equal")
    ## [1] TRUE
    ## 
    ## $`Pairwise comparison p-value (adjusted by 'BH' method)`
    ## [1] "For variable 'B' at each level of 'time'"
    ## 
    ## $`0`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.3067 1 a    
    ## 
    ## $`1`
    ##   1     2 Group
    ## 1 1       a    
    ## 2 0.397 1 a    
    ## 
    ## $`2`
    ##   1     2 Group
    ## 1 1       a    
    ## 2 0.885 1 a    
    ## 
    ## $`3`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.4217 1 a    
    ## 
    ## $`4`
    ##   1     2 Group
    ## 1 1       a    
    ## 2 0.306 1 a    
    ## 
    ## $`5`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.0833 1 a    
    ## 
    ## $`6`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.1263 1 a    
    ## 
    ## $`8`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.0055 1  b   
    ## 
    ## $`10`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.1758 1 a    
    ## 
    ## $`12`
    ##   1      2 Group
    ## 1 1        a    
    ## 2 0.3278 1 a    
    ## 
    ## $mean_table
    ## $mean_table$Table
    ##    time B     Mean       SE     Df  LL(95%)  UL(95%) Bk_Mean Bk_LL(95%)
    ## 1     0 1 714.6817 30.29210 108.49 654.6406 774.7228 79.9359    75.3937
    ## 11    0 2 759.7654 31.77063 108.49 696.7938 822.7371 83.2632    78.5964
    ## 2     1 1 700.4676 30.29210 108.49 640.4265 760.5087 78.8725    74.2984
    ## 12    1 2 737.7955 31.77063 108.49 674.8238 800.7672 81.6502    76.9355
    ## 3     2 1 701.0004 30.29210 108.49 640.9593 761.0416 78.9124    74.3396
    ## 13    2 2 707.3625 31.77063 108.49 644.3909 770.3342 79.3892    74.6047
    ## 4     3 1 651.6610 30.29210 108.49 591.6199 711.7022 75.1648    70.4739
    ## 14    3 2 687.0637 31.77063 108.49 624.0920 750.0353 77.8630    73.0296
    ## 5     4 1 662.9725 30.29210 108.49 602.9314 723.0137 76.0321    71.3694
    ## 15    4 2 617.8213 31.77063 108.49 554.8497 680.7930 72.5396    67.5228
    ## 6     5 1 624.4836 30.29210 108.49 564.4425 684.5248 73.0602    68.2988
    ## 16    5 2 547.7609 31.77063 108.49 484.7893 610.7326 66.9464    61.7119
    ## 7     6 1 540.8985 30.29210 108.49 480.8574 600.9396 66.3861    61.3777
    ## 17    6 2 473.2621 31.77063 108.49 410.2905 536.2338 60.7297    55.2155
    ## 8     8 1 511.0495 30.29210 108.49 451.0084 571.0907 63.9208    58.8107
    ## 18    8 2 386.7070 31.77063 108.49 323.7353 449.6787 53.0788    47.1477
    ## 9    10 1 412.3104 30.29210 108.49 352.2692 472.3515 55.3966    49.8789
    ## 19   10 2 352.4870 31.77063 108.49 289.5154 415.4587 49.8994    43.7637
    ## 10   12 1 361.7963 30.29210 108.49 301.7552 421.8375 50.7742    44.9887
    ## 20   12 2 318.6416 31.77063 108.49 255.6699 381.6132 46.6518    40.2828
    ##    Bk_UL(95%) LetterGrp
    ## 1     84.3524         a
    ## 11    87.8026         a
    ## 2     83.3175         a
    ## 12    86.2325         a
    ## 3     83.3564         a
    ## 13    84.0336         a
    ## 4     79.7136         a
    ## 14    82.5508         a
    ## 5     80.5560         a
    ## 15    77.3886         a
    ## 6     77.6711         a
    ## 16    71.9837         a
    ## 7     71.2121         a
    ## 17    66.0039         a
    ## 8     68.8341        a 
    ## 18    58.6951         b
    ## 9     60.6518         a
    ## 19    55.6782         a
    ## 10    56.2467         a
    ## 20    52.6117         a
    ## 
    ## $mean_table$Note
    ## [1] "Letter-based representation of pairwise comparisons at significant level '0.05' at each level of time"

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
predm_out
```

    ## $`Predicted Means`
    ##      A        1                 2         
    ##      B        1        2        1        2
    ## time                                      
    ## 0      683.4993 772.1393 745.8641 747.3915
    ## 1      625.6698 733.6232 775.2654 741.9678
    ## 2      707.7245 752.9475 694.2764 661.7776
    ## 3      651.3920 716.2343 651.9301 657.8931
    ## 4      672.0561 653.3022 653.8890 582.3405
    ## 5      619.0203 609.8928 629.9470 485.6291
    ## 6      522.4710 487.5464 559.3260 458.9779
    ## 8      448.9900 331.8658 573.1090 441.5482
    ## 10     342.3595 300.0973 482.2612 404.8767
    ## 12     294.1297 256.8516 429.4629 380.4315
    ## 
    ## $`Standard Error of Means`
    ##      A        1                 2         
    ##      B        1        2        1        2
    ## time                                      
    ## 0      42.83950 46.92832 42.83950 42.83950
    ## 1      42.83950 46.92832 42.83950 42.83950
    ## 2      42.83950 46.92832 42.83950 42.83950
    ## 3      42.83950 46.92832 42.83950 42.83950
    ## 4      42.83950 46.92832 42.83950 42.83950
    ## 5      42.83950 46.92832 42.83950 42.83950
    ## 6      42.83950 46.92832 42.83950 42.83950
    ## 8      42.83950 46.92832 42.83950 42.83950
    ## 10     42.83950 46.92832 42.83950 42.83950
    ## 12     42.83950 46.92832 42.83950 42.83950
    ## 
    ## $`Standard Error of Differences`
    ##  Max.SED  Min.SED Aveg.SED 
    ## 63.54125 51.08791 59.81139 
    ## attr(,"For the Same Level of Factor")
    ##                 A        B     time
    ## Aveg.SED 57.44156 57.44156 62.06273
    ## Min.SED  51.08791 51.08791 60.58421
    ## Max.SED  63.54125 63.54125 63.54125
    ## 
    ## $LSD
    ##  Max.LSD  Min.LSD Aveg.LSD 
    ## 125.9433 120.0822 123.0128 
    ## attr(,"Significant level")
    ## [1] 0.05
    ## attr(,"Degree of freedom")
    ## [1] 108.49
    ## attr(,"Note")
    ## [1] "These LSDs are not adjusted: 'BH' is a step-wise method and has no critical value for all pairs. Use the adjusted p-values for the comparisons. The LSDs differ between pairs (120.1 to 125.9): no single LSD tests every pair; use the p-values, or each pair's LSD (pairs$lsd)."
    ## attr(,"Within levels of atvar")
    ##    by pairs  min.SED  max.SED     crit  min.LSD aveg.LSD  max.LSD
    ## 1   0     6 60.58421 63.54125 1.982072 120.0822 123.0128 125.9433
    ## 2   1     6 60.58421 63.54125 1.982072 120.0822 123.0128 125.9433
    ## 3   2     6 60.58421 63.54125 1.982072 120.0822 123.0128 125.9433
    ## 4   3     6 60.58421 63.54125 1.982072 120.0822 123.0128 125.9433
    ## 5   4     6 60.58421 63.54125 1.982072 120.0822 123.0128 125.9433
    ## 6   5     6 60.58421 63.54125 1.982072 120.0822 123.0128 125.9433
    ## 7   6     6 60.58421 63.54125 1.982072 120.0822 123.0128 125.9433
    ## 8   8     6 60.58421 63.54125 1.982072 120.0822 123.0128 125.9433
    ## 9  10     6 60.58421 63.54125 1.982072 120.0822 123.0128 125.9433
    ## 10 12     6 60.58421 63.54125 1.982072 120.0822 123.0128 125.9433
    ## attr(,"equal")
    ## [1] FALSE
    ## 
    ## $`Pairwise comparison p-value (adjusted by 'BH' method)`
    ## [1] "For variable 'A and B' at each level of 'time'"
    ## 
    ## $`0`
    ##       1 : 1  1 : 2  2 : 1  2 : 2 Group
    ## 1 : 1 1                          a    
    ## 1 : 2 0.6112 1                   a    
    ## 2 : 1 0.6112 0.8372 1            a    
    ## 2 : 2 0.6112 0.8372 0.9799 1     a    
    ## 
    ## $`1`
    ##       1 : 1  1 : 2  2 : 1  2 : 2 Group
    ## 1 : 1 1                          a    
    ## 1 : 2 0.1844 1                   a    
    ## 2 : 1 0.0906 0.7005 1            a    
    ## 2 : 2 0.1726 0.8958 0.7005 1     a    
    ## 
    ## $`2`
    ##       1 : 1  1 : 2  2 : 1  2 : 2 Group
    ## 1 : 1 1                          a    
    ## 1 : 2 0.7113 1                   a    
    ## 2 : 1 0.8248 0.7113 1            a    
    ## 2 : 2 0.7113 0.7113 0.7113 1     a    
    ## 
    ## $`3`
    ##       1 : 1  1 : 2  2 : 1  2 : 2 Group
    ## 1 : 1 1                          a    
    ## 1 : 2 0.7211 1                   a    
    ## 2 : 1 0.9929 0.7211 1            a    
    ## 2 : 2 0.9929 0.7211 0.9929 1     a    
    ## 
    ## $`4`
    ##       1 : 1  1 : 2  2 : 1  2 : 2 Group
    ## 1 : 1 1                          a    
    ## 1 : 2 0.9221 1                   a    
    ## 2 : 1 0.9221 0.9926 1            a    
    ## 2 : 2 0.5331 0.5331 0.5331 1     a    
    ## 
    ## $`5`
    ##       1 : 1  1 : 2  2 : 1  2 : 2 Group
    ## 1 : 1 1                          a    
    ## 1 : 2 0.886  1                   a    
    ## 2 : 1 0.886  0.886  1            a    
    ## 2 : 2 0.0894 0.1062 0.0894 1     a    
    ## 
    ## $`6`
    ##       1 : 1  1 : 2  2 : 1  2 : 2 Group
    ## 1 : 1 1                          a    
    ## 1 : 2 0.6539 1                   a    
    ## 2 : 1 0.6539 0.5939 1            a    
    ## 2 : 2 0.5939 0.6539 0.5939 1     a    
    ## 
    ## $`8`
    ##       1 : 1  1 : 2  2 : 1  2 : 2 Group
    ## 1 : 1 1                          ab   
    ## 1 : 2 0.102  1                   a    
    ## 2 : 1 0.0858 0.0015 1             b   
    ## 2 : 2 0.9025 0.1046 0.0858 1     ab   
    ## 
    ## $`10`
    ##       1 : 1  1 : 2  2 : 1  2 : 2 Group
    ## 1 : 1 1                          ab   
    ## 1 : 2 0.5074 1                   a    
    ## 2 : 1 0.0685 0.0299 1             b   
    ## 2 : 2 0.3653 0.2041 0.3063 1     ab   
    ## 
    ## $`12`
    ##       1 : 1  1 : 2  2 : 1  2 : 2 Group
    ## 1 : 1 1                          ab   
    ## 1 : 2 0.5586 1                   a    
    ## 2 : 1 0.0826 0.0461 1             b   
    ## 2 : 2 0.2358 0.1088 0.5041 1     ab   
    ## 
    ## $mean_table
    ## $mean_table$Table
    ##    time A B     Mean       SE     Df  LL(95%)  UL(95%) Bk_Mean Bk_LL(95%)
    ## 1     0 1 1 683.4993 42.83950 108.49 598.5883 768.4103 77.5935    71.0262
    ## 11    0 1 2 772.1393 46.92832 108.49 679.1240 865.1546 84.1648    77.2620
    ## 21    0 2 1 745.8641 42.83950 108.49 660.9531 830.7751 82.2444    75.8776
    ## 31    0 2 2 747.3915 42.83950 108.49 662.4805 832.3025 82.3567    75.9945
    ## 2     1 1 1 625.6698 42.83950 108.49 540.7588 710.5808 73.1527    66.3747
    ## 12    1 1 2 733.6232 46.92832 108.49 640.6079 826.6385 81.3421    74.3124
    ## 22    1 2 1 775.2654 42.83950 108.49 690.3544 860.1764 84.3918    78.1115
    ## 32    1 2 2 741.9678 42.83950 108.49 657.0568 826.8788 81.9578    75.5791
    ## 3     2 1 1 707.7245 42.83950 108.49 622.8135 792.6355 79.4163    72.9299
    ## 13    2 1 2 752.9475 46.92832 108.49 659.9322 845.9628 82.7643    75.7995
    ## 23    2 2 1 694.2764 42.83950 108.49 609.3654 779.1874 78.4070    71.8762
    ## 33    2 2 2 661.7776 42.83950 108.49 576.8666 746.6886 75.9407    69.2974
    ## 4     3 1 1 651.3920 42.83950 108.49 566.4810 736.3029 75.1441    68.4632
    ## 14    3 1 2 716.2343 46.92832 108.49 623.2190 809.2496 80.0516    72.9615
    ## 24    3 2 1 651.9301 42.83950 108.49 567.0192 736.8411 75.1855    68.5065
    ## 34    3 2 2 657.8931 42.83950 108.49 572.9821 742.8040 75.6433    68.9860
    ## 5     4 1 1 672.0561 42.83950 108.49 587.1451 756.9671 76.7250    70.1181
    ## 15    4 1 2 653.3022 46.92832 108.49 560.2868 746.3175 75.2909    67.9632
    ## 25    4 2 1 653.8890 42.83950 108.49 568.9780 738.7999 75.3360    68.6642
    ## 35    4 2 2 582.3405 42.83950 108.49 497.4295 667.2515 69.7351    62.7800
    ## 6     5 1 1 619.0203 42.83950 108.49 534.1093 703.9313 72.6334    65.8294
    ## 16    5 1 2 609.8928 46.92832 108.49 516.8775 702.9081 71.9177    64.4058
    ## 26    5 2 1 629.9470 42.83950 108.49 545.0360 714.8580 73.4857    66.7242
    ## 36    5 2 2 485.6291 42.83950 108.49 400.7181 570.5401 61.7831    54.3533
    ## 7     6 1 1 522.4710 42.83950 108.49 437.5600 607.3819 64.8696    57.6357
    ## 17    6 1 2 487.5464 46.92832 108.49 394.5311 580.5617 61.9456    53.7924
    ## 27    6 2 1 559.3260 42.83950 108.49 474.4151 644.2370 67.8854    60.8283
    ## 37    6 2 2 458.9779 42.83950 108.49 374.0669 543.8888 59.5015    51.9158
    ## 8     8 1 1 448.9900 42.83950 108.49 364.0791 533.9010 58.6351    50.9875
    ## 18    8 1 2 331.8658 46.92832 108.49 238.8504 424.8811 47.9338    38.4962
    ## 28    8 2 1 573.1090 42.83950 108.49 488.1980 658.0200 68.9961    62.0008
    ## 38    8 2 2 441.5482 42.83950 108.49 356.6372 526.4592 57.9854    50.2903
    ## 9    10 1 1 342.3595 42.83950 108.49 257.4486 427.2705 48.9390    40.4694
    ## 19   10 1 2 300.0973 46.92832 108.49 207.0820 393.1126 44.8237    35.0022
    ## 29   10 2 1 482.2612 42.83950 108.49 397.3502 567.1722 61.4971    54.0483
    ## 39   10 2 2 404.8767 42.83950 108.49 319.9657 489.7877 54.7287    46.7809
    ## 10   12 1 1 294.1297 42.83950 108.49 209.2187 379.0407 44.2275    35.2425
    ## 20   12 1 2 256.8516 46.92832 108.49 163.8363 349.8669 40.4068    29.9415
    ## 30   12 2 1 429.4629 42.83950 108.49 344.5520 514.3739 56.9225    49.1477
    ## 40   12 2 2 380.4315 42.83950 108.49 295.5205 465.3425 52.5030    44.3668
    ##    Bk_UL(95%) LetterGrp
    ## 1     83.8936         a
    ## 11    90.7951         a
    ## 21    88.3736         a
    ## 31    88.4818         a
    ## 2     79.6298         a
    ## 12    88.0800         a
    ## 22    90.4465         a
    ## 32    88.0970         a
    ## 3     85.6477         a
    ## 13    89.4474         a
    ## 23    84.6762         a
    ## 33    82.3050         a
    ## 4     81.5401         a
    ## 14    86.8404         a
    ## 24    81.5798         a
    ## 34    82.0193         a
    ## 5     83.0586         a
    ## 15    82.2777         a
    ## 25    81.7243         a
    ## 35    76.3589         a
    ## 6     79.1323         a
    ## 16    79.0556         a
    ## 26    79.9490         a
    ## 36    68.7898         a
    ## 7     71.7202         a
    ## 17    69.5930         a
    ## 27    74.5928         a
    ## 37    66.6306         a
    ## 8     65.8123        ab
    ## 18    56.5169        a 
    ## 28    75.6530         b
    ## 38    65.1993        ab
    ## 9     56.7286        ab
    ## 19    53.6634        a 
    ## 29    68.5188         b
    ## 39    62.1353        ab
    ## 10    52.3750        ab
    ## 20    49.6518        a 
    ## 30    64.1977         b
    ## 40    60.0503        ab
    ## 
    ## $mean_table$Note
    ## [1] "Letter-based representation of pairwise comparisons at significant level '0.05' at each level of time"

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
    ## [1] "Letter-based representation of pairwise comparisons by overlap of the comparison intervals (LL, UL: mean +/- 1.495 SE, 86.5% intervals): two means differ at significant level '0.05' when their intervals do not overlap (the SEDs differ: approximate, but every pair here agrees with its test)"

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
