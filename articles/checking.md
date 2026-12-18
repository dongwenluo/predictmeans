# Checking the model

Predicted means, their standard errors and the tests are only as good as
the model behind them. Check the model before reading them, with two
functions:

- [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md):
  a table of checks (outliers, influence, normality, equal variances,
  overdispersion, interactions, straight lines, estimability), each with
  a plain note;
- [`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md):
  four diagnostic plots, drawn with ggplot2.

Both work for `lm`, `aov` (also with `Error()`), `glm`, `gls`, `lme`,
`lmer`, `glmer`, `glmmTMB` and `gam` fits. For Bayesian fits
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
checks the sampler (Rhat, effective sample sizes, divergent transitions)
and
[`residplot()`](https://dongwenluo.github.io/predictmeans/reference/residplot.md)
draws trace plots.

## A split plot: the basic checks

Yates’ oats: varieties on whole plots within blocks, nitrogen rates on
sub-plots.

``` r

library(predictmeans)
Oats <- as.data.frame(nlme::Oats)
Oats$nitro <- factor(Oats$nitro)
fm <- lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = Oats)
pm_check(fm)
#> Checks of a lmerMod model (72 observations)
#> 
#> Fit
#>   OK Fit                                         no warnings                   
#> 
#> Residuals
#>   OK Outliers (|residual| > 3)                   0 of 72 (expected 0.2)        
#>   OK Normality of residuals                      Shapiro-Wilk           0.26981
#>   OK Normality of random effects: Variety:Block  Shapiro-Wilk, 18 le... 0.56438
#>   OK Normality of random effects: Block          Shapiro-Wilk, 6 levels 0.03081
#> 
#> Variance
#>   OK Equal variances: nitro                      SD ratio 1.32 (0.4 ... 0.33950
#>   OK Equal variances: Variety                    SD ratio 1.37 (Gold... 0.05983
#>   OK Spread vs fitted values                     Spearman rho 0.04      0.75105
#> 
#> Design
#>   OK Balance of cells                            balanced (6 per cell)         
#> 
#> Terms
#>   OK Interaction: nitro:Variety                  Type III test          0.93220
#>   OK Straight line in nitro                      curvature, 2 df        0.26528
#> 
#> Notes
#> - Normality of random effects: Variety:Block: Shapiro-Wilk, 18 levels.
#> - Normality of random effects: Block: Few levels: little power.
#> - Equal variances: nitro: SD ratio 1.32 (0.4 / 0).
#> - Equal variances: Variety: SD ratio 1.37 (Golden Rain / Marvellous).
#> - Interaction: nitro:Variety: No evidence of interaction; keep the term if
#>     the design calls for it.
#> - Straight line in nitro: The means of nitro are near a straight line:
#>     nitro could also enter as a number (a response line); as a factor it
#>     compares the levels.
#> 
#> Nothing flagged.
#> (! worth a look, i information, OK no concern.) Checks inform, they do not decide; see residplot().
```

Rows marked `!` are worth a look; here none are. The notes say what each
row means for the analysis:

- the normality test of the block effects gives p = 0.03, but six values
  say little about the shape of a distribution, and in this balanced
  design the block effects cancel from every comparison of treatments;
- there is no evidence of an interaction, but the design calls for the
  term, so it stays in the model;
- the nitrogen means are close to a straight line (the test of curvature
  uses the actual spacing of the rates 0, 0.2, 0.4 and 0.6), so nitrogen
  could also enter the model as a number.

``` r

residplot(fm)
```

![Four diagnostic plots of the split-plot
model](checking_files/figure-html/unnamed-chunk-3-1.png)

The four panels:

1.  **Residuals against fitted values**, with a smooth: a trend points
    to a missing term or a wrong link, and a funnel to a variance that
    changes with the mean.
2.  **Normal Q–Q plot of the residuals**: the points should lie near the
    line.
3.  **Q–Q plot of the random effects** of one term (`level` chooses
    which: here 1, the whole plots `Variety:Block`; `level = 2` gives
    the blocks).
4.  **Fitted against observed values.**

The three most extreme points are labelled with their row names (`id`
changes how many).

For other classes, panels 3 and 4 differ:

| Model | Panel 3 | Panel 4 |
|----|----|----|
| `lmer`, `lme`, `glmer`, `glmmTMB` | Q–Q plot of the random effects | fitted against observed |
| `gls` | autocorrelation of the normalized residuals | fitted against observed |
| `lm`, `aov`, `glm` | scale-location (√\|residual\| against fitted) | Cook’s distances |
| 0/1 responses | as above | calibration: observed proportions against fitted probabilities |

The residuals are those that should look normal when the model is right:
standardized for `lm`, normalized (the correlation removed) for `gls`
and `lme`, and **randomized quantile residuals** (Dunn and Smyth 1996)
for Poisson, binomial and negative binomial models. Raw or Pearson
residuals of counts are not normal even for a correct model, while
quantile residuals are exactly normal, so the plots read the same way as
for a normal model.

## Incomplete blocks: an alpha lattice

24 oat genotypes in 3 replicates, each of 6 incomplete blocks of 4 plots
(`data(john_alpha)`, from the agridat package; John and Williams 1995,
*Cyclic and Computer Generated Designs*, Chapman & Hall). A block holds
only 4 of the 24 genotypes, so the blocks are random and the genotype
means borrow information between blocks:

``` r

data(john_alpha)
fa <- lmer(yield ~ rep + gen + (1 | rep:block), data = john_alpha)
pm_check(fa)
#> Checks of a lmerMod model (72 observations)
#> 
#> Fit
#>   OK Fit                                     no warnings                       
#> 
#> Residuals
#>   OK Outliers (|residual| > 3)               0 of 72 (expected 0.2)            
#>   OK Normality of residuals                  Shapiro-Wilk               0.01274
#>   OK Normality of random effects: rep:block  Shapiro-Wilk, 18 levels    0.25299
#> 
#> Variance
#>   OK Equal variances: rep                    SD ratio 1.93 (R1 / R3)    0.18680
#>   OK Equal variances: gen                    SD ratio 18.79 (G05 / G07) 0.83715
#>   OK Spread vs fitted values                 Spearman rho 0.01          0.93206
#> 
#> Design
#>   OK Balance of cells                        balanced (1 per cell)             
#>   OK Collinearity (GVIF^(1/(2 df)))          largest 1.00 (gen)                
#> 
#> Nothing flagged.
#> (! worth a look, i information, OK no concern.) Checks inform, they do not decide; see residplot().
```

Nothing is flagged. The normality test of the residuals gives p = 0.013,
but with 72 residuals the Q–Q plot is the better guide: two or three
large positive residuals in the upper tail, not a skewed distribution.
“Equal variances: gen” reports an SD ratio of 18.8, but with 3 plots per
genotype these SDs are each from 3 values, and the test (p = 0.84) finds
no evidence against equal variances.

``` r

residplot(fa)
```

![Four diagnostic plots of the alpha-lattice
model](checking_files/figure-html/unnamed-chunk-5-1.png)

Block R2:B1 has the lowest predicted block effect, labelled in panel 3.
Because genotypes are compared within blocks, the standard error of a
difference depends on whether the two genotypes met in a block: it
ranges from 0.262 to 0.277 (mean 0.271, as SAS PROC MIXED with
`DDFM=KR`):

``` r

pa <- predictmeans(fa, "gen", adj = "none")
summary(pa)
#> Predicted means for 'gen' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>  gen estimate std.error    df conf.low conf.high    group
#>  G01    5.108    0.1995 44.10    4.706     5.510 a       
#>  G02    4.479    0.1995 44.10    4.076     4.881 bcdef   
#>  G03    3.499    0.1995 44.10    3.097     3.901 g       
#>  G04    4.490    0.1995 44.10    4.088     4.892 bcdef   
#>  G05    5.037    0.1994 44.05    4.635     5.439 a      h
#>  G06    4.537    0.1994 44.05    4.135     4.939 bcdef h 
#>  G07    4.111    0.1995 44.10    3.709     4.513 b  e    
#>  G08    4.528    0.1995 44.10    4.126     4.930 bcdef h 
#>  G09    3.502    0.1994 44.05    3.100     3.904 g i     
#>  G10    4.373    0.1995 44.10    3.971     4.775 bcde    
#>  G11    4.283    0.1995 44.10    3.881     4.685 bc e    
#>  G12    4.755    0.1995 44.10    4.353     5.157 a cd f h
#>  G13    4.758    0.1994 44.05    4.356     5.160 a cd f h
#>  G14    4.776    0.1994 44.05    4.374     5.178 a cd f h
#>  G15    4.969    0.1994 44.05    4.567     5.371 a    f h
#>  G16    4.730    0.1995 44.10    4.328     5.132 a cd f h
#>  G17    4.603    0.1994 44.05    4.201     5.004 abcd f h
#>  G18    4.362    0.1995 44.10    3.960     4.764 bcde    
#>  G19    4.840    0.1994 44.05    4.438     5.242 a  d f h
#>  G20    4.040    0.1994 44.05    3.638     4.442 e   i   
#>  G21    4.795    0.1994 44.05    4.393     5.197 a cd f h
#>  G22    4.528    0.1994 44.05    4.126     4.929 bcdef h 
#>  G23    4.252    0.1994 44.05    3.851     4.654 bc e    
#>  G24    4.154    0.1995 44.10    3.752     4.556 b  e    
#> 
#> 276 pairwise comparisons; 92 with p < 0.05.
#>   contrast  estimate std.error    df statistic   p.value conf.low conf.high
#>  G01 - G02  0.629167    0.2763 38.23   2.27725   0.02845  0.06997  1.188365
#>  G01 - G03  1.608500    0.2749 37.65   5.85118   < 1e-04  1.05182  2.165178
#>  G02 - G03  0.979332    0.2749 37.65   3.56248  0.001017  0.42265  1.536011
#>  G01 - G04  0.617605    0.2749 37.65   2.24664   0.03061  0.06093  1.174283
#>  G02 - G04 -0.011562    0.2752 37.82  -0.04202    0.9667 -0.56872  0.545596
#>  G03 - G04 -0.990895    0.2763 38.23  -3.58651 0.0009374 -1.55009 -0.431697
#>  G01 - G05  0.070489    0.2619 34.81   0.26919    0.7894 -0.46121  0.602187
#>  G02 - G05 -0.558678    0.2749 37.67  -2.03218   0.04923 -1.11538 -0.001979
#>  G03 - G05 -1.538011    0.2641 35.73  -5.82402   < 1e-04 -2.07373 -1.002292
#>  G04 - G05 -0.547116    0.2631 35.33  -2.07985   0.04486 -1.08097 -0.013263
#>  G01 - G06  0.571037    0.2749 37.67   2.07714   0.04466  0.01434  1.127737
#>  G02 - G06 -0.058130    0.2771 38.50  -0.20977     0.835 -0.61888  0.502622
#>  G03 - G06 -1.037462    0.2761 38.11  -3.75813  0.000573 -1.59626 -0.478665
#>  G04 - G06 -0.046568    0.2641 35.73  -0.17634     0.861 -0.58229  0.489151
#>  G05 - G06  0.500548    0.2760 38.10   1.81329   0.07767 -0.05823  1.059325
#>  G01 - G07  0.996563    0.2619 34.81   3.80578 0.0005486  0.46487  1.528260
#>  G02 - G07  0.367396    0.2773 38.57   1.32509    0.1929 -0.19362  0.928409
#>  G03 - G07 -0.611937    0.2621 34.98  -2.33455   0.02543 -1.14408 -0.079792
#>  G04 - G07  0.378958    0.2750 37.70   1.37812    0.1763 -0.17786  0.935775
#>  G05 - G07  0.926074    0.2630 35.28   3.52158  0.001206  0.39236  1.459783
#>  G06 - G07  0.425526    0.2631 35.34   1.61755    0.1147 -0.10835  0.959399
#>  G01 - G08  0.580066    0.2750 37.70   2.10947    0.0416  0.02325  1.136883
#>  G02 - G08 -0.049102    0.2621 34.98  -0.18732    0.8525 -0.58125  0.483043
#>  G03 - G08 -1.028434    0.2619 34.81  -3.92749 0.0003873 -1.56013 -0.496737
#>  G04 - G08 -0.037539    0.2643 35.85  -0.14205    0.8878 -0.57357  0.498488
#>  G05 - G08  0.509577    0.2747 37.56   1.85475   0.07149 -0.04682  1.065974
#>  G06 - G08  0.009028    0.2763 38.24   0.03268    0.9741 -0.55019  0.568246
#>  G07 - G08 -0.416498    0.2749 37.65  -1.51508    0.1381 -0.97318  0.140180
#>  G01 - G09  1.605518    0.2631 35.34   6.10303   < 1e-04  1.07165  2.139391
#>  G02 - G09  0.976351    0.2630 35.28   3.71277 0.0007047  0.44264  1.510060
#>  G03 - G09 -0.002981    0.2747 37.56  -0.01085    0.9914 -0.55938  0.553416
#>  G04 - G09  0.987913    0.2763 38.24   3.57555  0.000967  0.42870  1.547131
#>  G05 - G09  1.535029    0.2639 35.64   5.81637   < 1e-04  0.99959  2.070465
#>  G06 - G09  1.034481    0.2643 35.85   3.91459 0.0003884  0.49845  1.570508
#>  G07 - G09  0.608955    0.2749 37.67   2.21506   0.03288  0.05226  1.165654
#>  G08 - G09  1.025453    0.2641 35.73   3.88311  0.000427  0.48973  1.561171
#>  G01 - G10  0.734500    0.2643 35.85   2.77943  0.008616  0.19847  1.270527
#>  G02 - G10  0.105333    0.2619 34.81   0.40225      0.69 -0.42636  0.637029
#>  G03 - G10 -0.874000    0.2750 37.70  -3.17840  0.002955 -1.43082 -0.317183
#>  G04 - G10  0.116895    0.2770 38.45   0.42195    0.6754 -0.44372  0.677509
#>  G05 - G10  0.664011    0.2631 35.34   2.52409   0.01624  0.13014  1.197884
#>  G06 - G10  0.163463    0.2771 38.49   0.58990    0.5587 -0.39727  0.724195
#>  G07 - G10 -0.262063    0.2763 38.23  -0.94853    0.3488 -0.82126  0.297134
#>  G08 - G10  0.154434    0.2749 37.65   0.56178    0.5776 -0.40224  0.711112
#>  G09 - G10 -0.871018    0.2619 34.81  -3.32633  0.002084 -1.40272 -0.339321
#>  G01 - G11  0.824435    0.2621 34.98   3.14524  0.003379  0.29229  1.356580
#>  G02 - G11  0.195268    0.2770 38.45   0.70484    0.4852 -0.36535  0.755882
#>  G03 - G11 -0.784065    0.2773 38.57  -2.82789  0.007392 -1.34508 -0.223051
#>  G04 - G11  0.206830    0.2619 34.81   0.78987     0.435 -0.32487  0.738527
#>  G05 - G11  0.753946    0.2629 35.24   2.86779  0.006936  0.22036  1.287534
#> ... 226 more rows: the pairs element (tidy(x, "pairs")) has them all.
#> 
#> SED: min 0.2618, mean 0.2708, max 0.2773
#> LSD (5%): min 0.5316, mean 0.5487, max 0.561 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Comparison intervals: mean +/- 1.376 SE (82.4% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: 2 of 276 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
#> 
#> Advice:
#> i 2 of 276 pairs are judged differently by the average LSD than by their
#>   own test (LSDs 0.532 to 0.561): use the p-values or pairs$lsd.
#> i 276 pairs tested without adjustment: some will be significant by chance.
#>   If they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all
#>   pairs).
summary(pa$pairs$std.error)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.2618  0.2631  0.2748  0.2708  0.2761  0.2773
```

## Counts: overdispersion

The number of warp breaks per loom, for two wools and three tensions, as
a Poisson model:

``` r

gm <- glm(breaks ~ wool * tension, family = poisson, data = warpbreaks)
pm_check(gm)
#> Checks of a glm model (54 observations)
#> 
#> Fit
#>   OK Fit                                   no warnings                         
#> 
#> Residuals
#>   !  Outliers (|residual| > 3)             6 of 54 (expected 0.1): 5...        
#>   OK Influence (Cook's distance)           largest 0.341 (5)                   
#>   OK Normality of residuals (quantile)     Shapiro-Wilk                 0.29606
#> 
#> Variance
#>   OK Equal variances: wool                 SD ratio 1.41 (A / B)        0.02269
#>   OK Equal variances: tension              SD ratio 1.42 (L / H)        0.17055
#> 
#> Distribution
#>   !  Dispersion (Pearson chi-square / df)  3.76 on 48 df                < 1e-04
#> 
#> Design
#>   OK Balance of cells                      balanced (9 per cell)               
#> 
#> Terms
#>   OK Interaction: wool:tension             Type III test                < 1e-04
#> 
#> Notes
#> ! Outliers (|residual| > 3): 6 of 54 (expected 0.1): 5 (3.6), 24 (3.4), 4
#>     (-3.2), .... Check these observations (data entry, unusual units)
#>     before anything else.
#> ! Dispersion (Pearson chi-square / df): Overdispersion: more variation than
#>     the poisson distribution allows, so SEs are too small and tests too
#>     liberal. Consider a negative binomial model, an observation-level
#>     random effect, or a quasi family (glm).
#> - Interaction: wool:tension: The effect of one factor depends on the other:
#>     compare the levels of one within each level of the other (atvar or
#>     pm_joint(by = ...)).
#> 
#> 2 worth a look: Outliers (|residual| > 3); Dispersion (Pearson chi-square / df).
#> (! worth a look, i information, OK no concern.) Checks inform, they do not decide; see residplot().
```

Two rows are flagged. Six residuals are beyond 3 where 0.1 are expected,
and the Pearson chi-square is 3.8 times its df: the counts vary more
than a Poisson distribution allows, so its standard errors are too small
and its tests too liberal. The plots show the same:

``` r

residplot(gm)
```

![Diagnostic plots of the Poisson
model](checking_files/figure-html/unnamed-chunk-8-1.png)

A negative binomial model lets the variance grow faster than the mean:

``` r

nb <- MASS::glm.nb(breaks ~ wool * tension, data = warpbreaks)
pm_check(nb)
#> Checks of a negbin model (54 observations)
#> 
#> Fit
#>   OK Fit                                   no warnings                         
#> 
#> Residuals
#>   OK Outliers (|residual| > 3)             0 of 54 (expected 0.1)              
#>   OK Influence (Cook's distance)           largest 0.107 (24)                  
#>   OK Normality of residuals (quantile)     Shapiro-Wilk                 0.22937
#> 
#> Variance
#>   OK Equal variances: wool                 SD ratio 1.32 (A / B)        0.04361
#>   OK Equal variances: tension              SD ratio 1.19 (L / H)        0.53075
#> 
#> Distribution
#>   OK Dispersion (Pearson chi-square / df)  1.08 on 48 df                0.32725
#> 
#> Design
#>   OK Balance of cells                      balanced (9 per cell)               
#> 
#> Terms
#>   OK Interaction: wool:tension             Type III test                0.01652
#> 
#> Notes
#> - Interaction: wool:tension: The effect of one factor depends on the other:
#>     compare the levels of one within each level of the other (atvar or
#>     pm_joint(by = ...)).
#> 
#> Nothing flagged.
#> (! worth a look, i information, OK no concern.) Checks inform, they do not decide; see residplot().
```

No outliers remain and the dispersion is 1.08. The interaction is still
there (p = 0.017), so compare the wools within each tension:

``` r

pm_nb <- predictmeans(nb, "wool:tension", atvar = "tension", adj = "none")
summary(pm_nb)
#> Predicted means for 'wool:tension' (negbin model; df: asymptotic (z))
#> Confidence limits: 95%
#> 
#>  tension wool estimate std.error  df conf.low conf.high response
#>        L    A    3.797    0.1081 Inf    3.585     4.009    44.56
#>        L    B    3.340    0.1146 Inf    3.115     3.565    28.22
#>        M    A    3.178    0.1176 Inf    2.948     3.409    24.00
#>        M    B    3.360    0.1143 Inf    3.136     3.584    28.78
#>        H    A    3.201    0.1171 Inf    2.971     3.431    24.56
#>        H    B    2.933    0.1229 Inf    2.692     3.174    18.78
#>  response.std.error response.conf.low response.conf.high group
#>               4.817             36.05              55.07    a 
#>               3.234             22.54              35.33     b
#>               2.822             19.06              30.22    a 
#>               3.288             23.00              36.00    a 
#>               2.876             19.52              30.89    a 
#>               2.308             14.76              23.89    a 
#> 
#> 3 pairwise comparisons within each level of tension; 1 with p < 0.05.
#>  by contrast estimate std.error  df statistic  p.value conf.low conf.high ratio
#>   L    A - B   0.4566    0.1576 Inf     2.898 0.003753  0.14783    0.7654 1.579
#>   M    A - B  -0.1815    0.1640 Inf    -1.107   0.2682 -0.50291    0.1398 0.834
#>   H    A - B   0.2683    0.1698 Inf     1.580   0.1142 -0.06455    0.6011 1.308
#> 
#> SED: min 0.1576, mean 0.1638, max 0.1698
#> LSD (5%): min 0.3088, mean 0.321, max 0.3328 (they differ: use each pair's p-value or LSD)
#> p-values: z tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level within each level of tension (not evidence that they are equal).
#> Comparison intervals: mean +/- 1.386 SE (83.4% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: approximate, but every pair here agrees with its test). The 95% confidence limits are not for comparing means.
#> Back-transformed by the inverse link: 'response' is the mean.
pm_nb$pairs[!is.na(pm_nb$pairs$by), c("level1", "level2", "ratio", "ratio.conf.low",
                                      "ratio.conf.high", "p.value")]
#>   level1 level2     ratio ratio.conf.low ratio.conf.high     p.value
#> 1    A:L    B:L 1.5787402      1.1593116        2.149914 0.003752862
#> 2    A:M    B:M 0.8339768      0.6047698        1.150053 0.268175808
#> 3    A:H    B:H 1.3076923      0.9374866        1.824089 0.114150116
```

For a Poisson, binomial or negative binomial model, the tests are z
tests: the dispersion is known, so the residual df do not apply
(`settings$df_method` is `"asymptotic (z)"`). Wool A had 1.58 times as
many breaks as wool B at low tension (95% limits 1.16 to 2.15); at
medium and high tension the data do not show a difference.

## Interactive plots

With `interactive = TRUE` the plots are drawn with plotly, if it is
installed. Hovering over a point shows its row of the data, which helps
find an outlier in a large data set:

``` r

residplot(fm, interactive = TRUE)
```

`group` colours the points by a variable, for example
`residplot(fm, group = "Block")`. `pm_check(fm, plot = TRUE)` draws the
plots as well as giving the table.

## What the checks do not do

The checks inform; they do not decide.

- **Keep the terms the design calls for.** Blocks, whole plots and the
  treatment structure stay in the model whether or not their tests are
  significant. Dropping a term after looking at its test makes the later
  tests and intervals too optimistic.
- **Tests and sample size.** Tests of normality and of equal variances
  reject small departures in large data sets and miss large ones in
  small data sets. The plots show how large a departure is; the SD
  ratios in
  [`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
  say it in numbers.
- **Influence.** Cook’s distances are given for `lm`, `aov` and `glm`.
  For mixed models,
  [`CookD()`](https://dongwenluo.github.io/predictmeans/reference/CookD.md)
  finds the observations or groups that change the estimates most.
- **Spatial trends.** In field trials, neighbouring plots can be more
  alike than the model allows;
  [`residvariogram()`](https://dongwenluo.github.io/predictmeans/reference/residvariogram.md)
  checks this (article [Spatial analysis of a field
  trial](https://dongwenluo.github.io/predictmeans/articles/spatial.html)).

When a check fails, the usual remedies are a transformation (`trans` in
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
then back-transforms the means;
[`vignette("response-scale", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/response-scale.md)),
a variance structure (`gls` or `lme` with `weights`), a different
distribution (negative binomial, `glmmTMB`), or a robust or permutation
analysis (`vcov = "HC3"` in
[`vignette("contrasts", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/contrasts.md);
[`vignette("resampling", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/resampling.md)).
The results of
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
also carry advice from the fit and the data: read it with
[`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md).
