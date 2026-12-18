# Spinal Bone Mineral Density of Girls

Repeated measurements of spinal bone mineral density of 230 girls and
young women aged 9 to 26 of four ethnic groups, from a study of bone
mineral acquisition (Bachrach et al. 1999); the data of M. P. Wand's
additive mixed model example (`gamm()`).
[`HRW::femSBMD`](https://rdrr.io/pkg/HRW/man/femSBMD.html) is a larger
version (1003 measurements).

## Usage

``` r
data(SBMDfem)
```

## Format

A data frame with 547 rows and 7 columns:

- idnum:

  identification number of the subject.

- spnbmd:

  spinal bone mineral density (g/cm\\^2\\).

- age:

  age (years).

- ethnicity:

  factor: Asian, Black, Hispanic, White.

- black, hispanic, white:

  indicators (1 = yes) of the ethnic groups other than Asian.

## Source

Bachrach, L. K., Hastie, T., Wang, M.-C., Narasimhan, B. and Marcus, R.
(1999). Bone mineral acquisition in healthy Asian, Hispanic, Black, and
Caucasian youth: a longitudinal study. *Journal of Clinical
Endocrinology and Metabolism*, 84, 4702-4712.

## Examples

``` r
data(SBMDfem)
SBMDfem$idnum <- factor(SBMDfem$idnum)
# a curve over age, ethnicity as a fixed effect, a random intercept per girl
fit <- semireg(spnbmd ~ s(age, bs = "os", k = 15) + ethnicity + (1 | idnum), data = SBMDfem)
anova(fit)       # ethnicity: F test with Kenward-Roger df; the smooth: likelihood ratio test
#> Analysis of Deviance Table (Type III Wald F tests with Kenward-Roger df)
#> 
#> Response: spnbmd
#>                 F Df Df.res   Pr(>F)    
#> (Intercept) 823.2  1  529.6  < 2e-16 ***
#> ethnicity    11.3  3  227.0 6.19e-07 ***
#> age         398.1  1  531.8  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Smooth terms: likelihood ratio tests of variance = 0 (the curve is its straight-line part);
#> reference: exact restricted LRT for the only random effect of a gaussian fit, otherwise 0.5 chi2(0) + 0.5 chi2(1)
#>   term variance logLik logLik.without   LRT p.value                      test
#>  s_age 0.003928  700.3          532.3 335.9  <2e-16 0.5 chi2(0) + 0.5 chi2(1)
# the ethnic groups at age 15, compared in pairs
predictmeans(fit, "ethnicity", covariate = c(age = 15), adj = "tukey")$pairs
#>           contrast   level1   level2    estimate  std.error       df  statistic
#> 1    Asian - Black    Asian    Black -0.10617850 0.02065963 228.7580 -5.1394206
#> 2 Asian - Hispanic    Asian Hispanic -0.01316308 0.02164785 228.2603 -0.6080549
#> 3 Black - Hispanic    Black Hispanic  0.09301542 0.02051113 231.5556  4.5348744
#> 4    Asian - White    Asian    White -0.02606166 0.02163702 223.5764 -1.2044938
#> 5    Black - White    Black    White  0.08011684 0.02041289 223.5667  3.9248168
#> 6 Hispanic - White Hispanic    White -0.01289857 0.02149392 225.9151 -0.6001033
#>        p.value        p.adj    conf.low   conf.high adj.conf.low adj.conf.high
#> 1 5.905943e-07 3.515293e-06 -0.14688599 -0.06547102  -0.15964592   -0.05271109
#> 2 5.437556e-01 9.294473e-01 -0.05581826  0.02949209  -0.06918895    0.04286278
#> 3 9.249967e-06 5.446513e-05  0.05260311  0.13342772   0.03993703    0.14609381
#> 4 2.296723e-01 6.246379e-01 -0.06870024  0.01657693  -0.08206815    0.02994484
#> 5 1.155726e-04 6.642631e-04  0.03989056  0.12034313   0.02727894    0.13295475
#> 6 5.490389e-01 9.319377e-01 -0.05525278  0.02945564  -0.06853032    0.04273318
#>          lsd p.method
#> 1 0.04070748    tukey
#> 2 0.04265518    tukey
#> 3 0.04041230    tukey
#> 4 0.04263859    tukey
#> 5 0.04022628    tukey
#> 6 0.04235421    tukey
# growth of bone density: where is the curve rising?
attr(semipred(fit, "age", "age", deriv = 1)$pred_df, "significant")
#>   level from   to direction
#> 1        8.9 16.4       > 0
```
