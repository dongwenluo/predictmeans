# Missing cells and non-estimable means

A predicted mean is a linear combination of the model’s coefficients.
When some treatment combinations have no data, or two factors are
confounded, some of these combinations cannot be estimated from the
data: emmeans prints them as `nonEst` and SAS as `Non-est`. This
vignette shows what predictmeans does in these cases and how to get
means and comparisons that are estimable.

In short:

- **Cell means** of combinations with no data are not shown.
- **A mean that averages over an empty cell** (e.g. the mean of a
  nitrogen level over the varieties when one variety lacks that level)
  keeps the rule of predictmeans 1.x: it is the average of the observed
  cells, with a warning naming it.
- **Its comparisons** with other means are made on the cells both means
  have (column `over` of `pairs`), not as the difference of two averages
  over different cells.
- **The table says so**: column `over` of `means` names the cells such a
  mean averages. Nothing read off the means can contradict the pair
  tests: when its pairs are not the differences of the shown means, such
  a mean has no comparison interval, `letter_ci` takes the letters from
  the p-values, and
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws no comparison or half-LSD bar for it (an open point marks every
  such mean).
- **A cell** is a combination of the factors of one interaction term of
  the model. Factors that do not interact do not make cells together: a
  combination of them without data is not an empty cell, because an
  additive model can estimate it.
- **Confounded factors** (two factors that do not interact in the model
  and do not occur in all combinations, so that their effects cannot be
  told apart): the mean over all their combinations does not exist. The
  means average over the combinations that exist, with a warning that
  names the two factors and says how to state the structure in the
  model.
- **Means that still cannot be estimated** are `NA`, with a message.
  Their pairwise differences are given when they can be estimated, and
  letters among those.
- The `means` table has an `estimable` column and the number of
  observations, `n`.

``` r

library(predictmeans)
```

## What counts as a cell

A cell is a combination of the factors of one interaction term. In
`y ~ date/farm + date*trt` the cells are date × farm and date ×
treatment; farm and treatment do not interact. Suppose treatment B has
no data on farm F2 at date d2:

``` r

set.seed(11)
dft <- expand.grid(rep = 1:3, trt = factor(c("A", "B")), farm = factor(c("F1", "F2")),
                   date = factor(c("d1", "d2")))
dft <- dft[!(dft$date == "d2" & dft$farm == "F2" & dft$trt == "B"), ]
dft$y <- 5 + as.integer(dft$farm) * as.integer(dft$date) + 0.5 * (dft$trt == "B") +
  rnorm(nrow(dft), 0, 0.3)
fd <- lm(y ~ date/farm + date*trt, data = dft)
predictmeans(fd, "date:trt")$means[, c("date", "trt", "estimate", "n")]
#>   date trt estimate n
#> 1   d1   A 6.491091 6
#> 2   d1   B 6.835039 6
#> 3   d2   A 7.756290 6
#> 4   d2   B 8.618384 3
```

Every date × farm and every date × treatment cell has data, and the
model says the treatment effect is the same on both farms, so the mean
of B at d2 over both farms can be estimated: no empty cell, no warning.
(An average over farm F1 only would make B look worse than A just
because F1 is the poorer farm.) With a farm × treatment interaction in
the model (`date/farm*trt`) the same combination is an empty cell, and
the rule of the next section applies.

## Missing plots without an empty cell

Real trials lose plots. In Yates’ 2³ NPK potato trial
(`data(yates_missing)`, from the agridat package), 9 of the 80 plots are
missing, but every n × p × k combination still has data, so there is no
empty cell: all means are estimable, nothing is averaged over a subset,
and no warning is given. The missing plots only make the design
unbalanced, so the means have different standard errors and the
Kenward–Roger df differ from pair to pair:

``` r

data(yates_missing)
ym <- yates_missing
with(ym[!is.na(ym$y), ], table(n, p, k))
#> , , k = 0
#> 
#>    p
#> n    0  1
#>   0  8  9
#>   1  9 10
#> 
#> , , k = 1
#> 
#>    p
#> n    0  1
#>   0  8  9
#>   1  9  9
fy <- lmer(y ~ n * p * k + (1 | block), data = ym)
pm_np <- predictmeans(fy, "n:p", adj = "none")
summary(pm_np)
#> Predicted means for 'n:p' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>  p estimate std.error    df conf.low conf.high group
#>  0    3.180    0.1711 34.61    2.832     3.527     a
#>  1    2.979    0.1638 30.99    2.645     3.313     a
#>  0    3.324    0.1638 30.98    2.990     3.658     a
#>  1    3.184    0.1607 29.50    2.856     3.512     a
#> 
#> 6 pairwise comparisons; 0 with p < 0.05.
#>   contrast  estimate std.error    df statistic p.value conf.low conf.high
#>  0:0 - 0:1  0.200582    0.1982 54.46   1.01200   0.316  -0.1967   0.59788
#>  0:0 - 1:0 -0.144243    0.1975 54.09  -0.73044  0.4683  -0.5401   0.25165
#>  0:1 - 1:0 -0.344826    0.1924 54.52  -1.79259 0.07859  -0.7304   0.04075
#>  0:0 - 1:1 -0.004341    0.1961 54.57  -0.02214  0.9824  -0.3974   0.38872
#>  0:1 - 1:1 -0.204923    0.1895 54.29  -1.08115  0.2844  -0.5849   0.17504
#>  1:0 - 1:1  0.139902    0.1896 54.31   0.73799  0.4637  -0.2401   0.51992
#> 
#> SED: min 0.1895, mean 0.1939, max 0.1982
#> LSD (5%): min 0.38, mean 0.3886, max 0.3973 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Comparison intervals: mean +/- 1.179 SE (75.3% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: approximate, but every pair here agrees with its test). The 95% confidence limits are not for comparing means.
#> 
#> Advice:
#> i 6 pairs tested without adjustment: some will be significant by chance. If
#>   they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all
#>   pairs).
pm_np$means[, c("n", "p", "estimate", "std.error", "df", "n")]
#>    n p estimate std.error       df n.1
#> 1 16 0 3.179596 0.1711402 34.60857  16
#> 2 18 1 2.979014 0.1638002 30.99225  18
#> 3 18 0 3.323840 0.1638246 30.97986  18
#> 4 19 1 3.183937 0.1607008 29.49587  19
pm_np$pairs[, c("level1", "level2", "estimate", "std.error", "df", "p.value")]
#>   level1 level2     estimate std.error       df    p.value
#> 1    0:0    0:1  0.200582471 0.1982042 54.45540 0.31601404
#> 2    0:0    1:0 -0.144243179 0.1974750 54.09403 0.46827452
#> 3    0:1    1:0 -0.344825650 0.1923619 54.51820 0.07858773
#> 4    0:0    1:1 -0.004340693 0.1960976 54.57129 0.98242071
#> 5    0:1    1:1 -0.204923164 0.1895423 54.28522 0.28441126
#> 6    1:0    1:1  0.139902486 0.1895726 54.31343 0.46369790
```

These are the values of SAS PROC MIXED with `DDFM=KR` (checked in the
package tests). Losing plots is a cause for care only when a whole cell
goes, as below.

## An empty cell

Suppose the plots of Victory at the highest nitrogen level were lost in
the oats split plot:

``` r

Oats <- as.data.frame(nlme::Oats)
Oats$N <- factor(Oats$nitro)
Om <- subset(Oats, !(Variety == "Victory" & N == "0.6"))
with(Om, table(Variety, N))
#>              N
#> Variety       0 0.2 0.4 0.6
#>   Golden Rain 6   6   6   6
#>   Marvellous  6   6   6   6
#>   Victory     6   6   6   0
fm <- lmer(yield ~ N * Variety + (1 | Block/Variety), data = Om)
#> fixed-effect model matrix is rank deficient so dropping 1 column / coefficient
```

The model with the interaction has one coefficient fewer (lme4 drops
it). The cell means are those of the 11 combinations with data:

``` r

pm_cells <- predictmeans(fm, "N:Variety")
summary(pm_cells)
#> Predicted means for 'N:Variety' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>    N     Variety estimate std.error    df conf.low conf.high
#>    0 Golden Rain    80.00     8.801 15.97    61.34     98.66
#>    0  Marvellous    86.67     8.801 15.97    68.01    105.33
#>    0     Victory    71.50     8.801 15.97    52.84     90.16
#>  0.2 Golden Rain    98.50     8.801 15.97    79.84    117.16
#>  0.2  Marvellous   108.50     8.801 15.97    89.84    127.16
#>  0.2     Victory    89.67     8.801 15.97    71.01    108.33
#>  0.4 Golden Rain   114.67     8.801 15.97    96.01    133.33
#>  0.4  Marvellous   117.17     8.801 15.97    98.51    135.83
#>  0.4     Victory   110.83     8.801 15.97    92.17    129.49
#>  0.6 Golden Rain   124.83     8.801 15.97   106.17    143.49
#>  0.6  Marvellous   126.83     8.801 15.97   108.17    145.49
#> 
#> 55 pairwise comparisons; 30 with p < 0.05.
#>                           contrast estimate std.error    df statistic   p.value
#>       0:Golden Rain - 0:Marvellous   -6.667     9.303 32.42   -0.7166    0.4787
#>          0:Golden Rain - 0:Victory    8.500     9.303 32.42    0.9137    0.3676
#>           0:Marvellous - 0:Victory   15.167     9.303 32.42    1.6303    0.1127
#>    0:Golden Rain - 0.2:Golden Rain  -18.500     7.742 40.06   -2.3897   0.02166
#>     0:Marvellous - 0.2:Golden Rain  -11.833     9.303 32.42   -1.2720    0.2124
#>        0:Victory - 0.2:Golden Rain  -27.000     9.303 32.42   -2.9023  0.006612
#>     0:Golden Rain - 0.2:Marvellous  -28.500     9.303 32.42   -3.0635   0.00438
#>      0:Marvellous - 0.2:Marvellous  -21.833     7.742 40.06   -2.8202  0.007427
#>         0:Victory - 0.2:Marvellous  -37.000     9.303 32.42   -3.9772 0.0003672
#>   0.2:Golden Rain - 0.2:Marvellous  -10.000     9.303 32.42   -1.0749    0.2903
#>        0:Golden Rain - 0.2:Victory   -9.667     9.303 32.42   -1.0391    0.3065
#>         0:Marvellous - 0.2:Victory   -3.000     9.303 32.42   -0.3225    0.7492
#>            0:Victory - 0.2:Victory  -18.167     7.742 40.06   -2.3466   0.02398
#>      0.2:Golden Rain - 0.2:Victory    8.833     9.303 32.42    0.9495    0.3494
#>       0.2:Marvellous - 0.2:Victory   18.833     9.303 32.42    2.0244   0.05123
#>    0:Golden Rain - 0.4:Golden Rain  -34.667     7.742 40.06   -4.4780   < 1e-04
#>     0:Marvellous - 0.4:Golden Rain  -28.000     9.303 32.42   -3.0098   0.00503
#>        0:Victory - 0.4:Golden Rain  -43.167     9.303 32.42   -4.6401   < 1e-04
#>  0.2:Golden Rain - 0.4:Golden Rain  -16.167     7.742 40.06   -2.0883   0.04317
#>   0.2:Marvellous - 0.4:Golden Rain   -6.167     9.303 32.42   -0.6629    0.5121
#>      0.2:Victory - 0.4:Golden Rain  -25.000     9.303 32.42   -2.6873   0.01127
#>     0:Golden Rain - 0.4:Marvellous  -37.167     9.303 32.42   -3.9951 0.0003491
#>      0:Marvellous - 0.4:Marvellous  -30.500     7.742 40.06   -3.9397 0.0003181
#>         0:Victory - 0.4:Marvellous  -45.667     9.303 32.42   -4.9088   < 1e-04
#>   0.2:Golden Rain - 0.4:Marvellous  -18.667     9.303 32.42   -2.0065    0.0532
#>    0.2:Marvellous - 0.4:Marvellous   -8.667     7.742 40.06   -1.1195    0.2696
#>       0.2:Victory - 0.4:Marvellous  -27.500     9.303 32.42   -2.9560   0.00577
#>   0.4:Golden Rain - 0.4:Marvellous   -2.500     9.303 32.42   -0.2687    0.7898
#>        0:Golden Rain - 0.4:Victory  -30.833     9.303 32.42   -3.3143  0.002268
#>         0:Marvellous - 0.4:Victory  -24.167     9.303 32.42   -2.5977     0.014
#>            0:Victory - 0.4:Victory  -39.333     7.742 40.06   -5.0808   < 1e-04
#>      0.2:Golden Rain - 0.4:Victory  -12.333     9.303 32.42   -1.3257    0.1942
#>       0.2:Marvellous - 0.4:Victory   -2.333     9.303 32.42   -0.2508    0.8035
#>          0.2:Victory - 0.4:Victory  -21.167     7.742 40.06   -2.7341  0.009268
#>      0.4:Golden Rain - 0.4:Victory    3.833     9.303 32.42    0.4121     0.683
#>       0.4:Marvellous - 0.4:Victory    6.333     9.303 32.42    0.6808    0.5008
#>    0:Golden Rain - 0.6:Golden Rain  -44.833     7.742 40.06   -5.7912   < 1e-04
#>     0:Marvellous - 0.6:Golden Rain  -38.167     9.303 32.42   -4.1026 0.0002575
#>        0:Victory - 0.6:Golden Rain  -53.333     9.303 32.42   -5.7329   < 1e-04
#>  0.2:Golden Rain - 0.6:Golden Rain  -26.333     7.742 40.06   -3.4015  0.001531
#>   0.2:Marvellous - 0.6:Golden Rain  -16.333     9.303 32.42   -1.7557   0.08858
#>      0.2:Victory - 0.6:Golden Rain  -35.167     9.303 32.42   -3.7801 0.0006375
#>  0.4:Golden Rain - 0.6:Golden Rain  -10.167     7.742 40.06   -1.3132    0.1966
#>   0.4:Marvellous - 0.6:Golden Rain   -7.667     9.303 32.42   -0.8241    0.4159
#>      0.4:Victory - 0.6:Golden Rain  -14.000     9.303 32.42   -1.5049     0.142
#>     0:Golden Rain - 0.6:Marvellous  -46.833     9.303 32.42   -5.0342   < 1e-04
#>      0:Marvellous - 0.6:Marvellous  -40.167     7.742 40.06   -5.1884   < 1e-04
#>         0:Victory - 0.6:Marvellous  -55.333     9.303 32.42   -5.9479   < 1e-04
#>   0.2:Golden Rain - 0.6:Marvellous  -28.333     9.303 32.42   -3.0456  0.004587
#>    0.2:Marvellous - 0.6:Marvellous  -18.333     7.742 40.06   -2.3681   0.02279
#>  conf.low conf.high
#>  -25.6067   12.2733
#>  -10.4400   27.4400
#>   -3.7733   34.1067
#>  -34.1457   -2.8543
#>  -30.7733    7.1067
#>  -45.9400   -8.0600
#>  -47.4400   -9.5600
#>  -37.4790   -6.1877
#>  -55.9400  -18.0600
#>  -28.9400    8.9400
#>  -28.6067    9.2733
#>  -21.9400   15.9400
#>  -33.8123   -2.5210
#>  -10.1067   27.7733
#>   -0.1067   37.7733
#>  -50.3123  -19.0210
#>  -46.9400   -9.0600
#>  -62.1067  -24.2267
#>  -31.8123   -0.5210
#>  -25.1067   12.7733
#>  -43.9400   -6.0600
#>  -56.1067  -18.2267
#>  -46.1457  -14.8543
#>  -64.6067  -26.7267
#>  -37.6067    0.2733
#>  -24.3123    6.9790
#>  -46.4400   -8.5600
#>  -21.4400   16.4400
#>  -49.7733  -11.8933
#>  -43.1067   -5.2267
#>  -54.9790  -23.6877
#>  -31.2733    6.6067
#>  -21.2733   16.6067
#>  -36.8123   -5.5210
#>  -15.1067   22.7733
#>  -12.6067   25.2733
#>  -60.4790  -29.1877
#>  -57.1067  -19.2267
#>  -72.2733  -34.3933
#>  -41.9790  -10.6877
#>  -35.2733    2.6067
#>  -54.1067  -16.2267
#>  -25.8123    5.4790
#>  -26.6067   11.2733
#>  -32.9400    4.9400
#>  -65.7733  -27.8933
#>  -55.8123  -24.5210
#>  -74.2733  -36.3933
#>  -47.2733   -9.3933
#>  -33.9790   -2.6877
#> ... 5 more rows: the pairs element (tidy(x, "pairs")) has them all.
#> 
#> SED: min 7.742, mean 8.877, max 9.303
#> LSD (5%): min 15.65, mean 18.04, max 18.94 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Comparison intervals: mean +/- 1.025 SE (67.9% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: 3 of 55 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
nrow(pm_cells$means)
#> [1] 11
```

The nitrogen means average over the varieties. For N = 0.6 only two
varieties have data, so its mean is their average, and predictmeans
warns:

``` r

pm_n <- predictmeans(fm, "N")
#> Warning: No data for N:Variety 0.6:Victory. The mean of N = 0.6 averages only
#> its observed cells; its pairs use the cells both means have (column 'over').
#> See vignette("missing-cells").
summary(pm_n)
#> Predicted means for 'N' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>    N                            over estimate std.error    df conf.low
#>    0                            <NA>    79.39     6.972 6.880    62.84
#>  0.2                            <NA>    98.89     6.972 6.880    82.34
#>  0.4                            <NA>   114.22     6.972 6.880    97.68
#>  0.6 Variety Golden Rain, Marvellous   125.83     7.472 8.988   108.93
#>  conf.high
#>      95.93
#>     115.43
#>     130.77
#>     142.74
#> 
#> 6 pairwise comparisons; 5 with p < 0.05.
#>                             over  contrast estimate std.error    df statistic
#>                             <NA>   0 - 0.2  -19.500     4.470 40.06    -4.363
#>                             <NA>   0 - 0.4  -34.833     4.470 40.06    -7.793
#>                             <NA> 0.2 - 0.4  -15.333     4.470 40.06    -3.431
#>  Variety Golden Rain, Marvellous   0 - 0.6  -42.500     5.474 40.06    -7.764
#>  Variety Golden Rain, Marvellous 0.2 - 0.6  -22.333     5.474 40.06    -4.080
#>  Variety Golden Rain, Marvellous 0.4 - 0.6   -9.917     5.474 40.06    -1.812
#>    p.value conf.low conf.high
#>    < 1e-04   -28.53   -10.467
#>    < 1e-04   -43.87   -25.800
#>    0.00141   -24.37    -6.300
#>    < 1e-04   -53.56   -31.437
#>  0.0002085   -33.40   -11.270
#>    0.07756   -20.98     1.146
#> 
#> SED: min 4.47, mean 4.972, max 5.474
#> LSD (5%): min 9.033, mean 10.05, max 11.06 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Comparison intervals: mean +/- 0.6478 SE (46.3% intervals); means differ at the 5% level when these do not overlap (none for 0.6 (means over empty cells: see the pairs)). The 95% confidence limits are not for comparing means.
#> 
#> Advice:
#> ! Some means average over the observed cells only (empty cells): 0.6. They
#>   are not comparable with the others as averages; their pairs are compared
#>   on common cells (column 'over').
pm_n$means[, c("N", "over", "estimate", "std.error", "n")]
#>     N                            over  estimate std.error  n
#> 1   0                            <NA>  79.38889  6.972348 18
#> 2 0.2                            <NA>  98.88889  6.972348 18
#> 3 0.4                            <NA> 114.22222  6.972348 18
#> 4 0.6 Variety Golden Rain, Marvellous 125.83333  7.471667 12
```

That mean leaves out Victory, the lowest-yielding variety at the other
nitrogen levels, so it is too high compared with the others; emmeans
calls it non-estimable. The difference 125.8 − 79.4 = 46.4 would mix the
nitrogen effect with the variety effect (Victory is in the mean of N = 0
but not in that of 0.6). So predictmeans compares N = 0.6 with each
other level on the varieties both have, Golden Rain and Marvellous
(column `over`): 0.6 − 0 is the average of their two differences, 42.5.
Pairs among the complete levels are the differences of the means as
usual:

``` r

pm_n2 <- suppressWarnings(predictmeans(fm, "N", adj = "none"))
pm_n2$pairs[, c("level1", "level2", "over", "estimate", "std.error", "p.value")]
#>   level1 level2                            over   estimate std.error
#> 1      0    0.2                            <NA> -19.500000  4.469636
#> 2      0    0.4                            <NA> -34.833333  4.469636
#> 3    0.2    0.4                            <NA> -15.333333  4.469636
#> 4      0    0.6 Variety Golden Rain, Marvellous -42.500000  5.474164
#> 5    0.2    0.6 Variety Golden Rain, Marvellous -22.333333  5.474164
#> 6    0.4    0.6 Variety Golden Rain, Marvellous  -9.916667  5.474164
#>        p.value
#> 1 8.760703e-05
#> 2 1.494073e-09
#> 3 1.409747e-03
#> 4 1.639811e-09
#> 5 2.085466e-04
#> 6 7.755869e-02
```

Comparing the two averages instead would wrongly call 0.6 and 0.4
different here (p = 0.03 against 0.08 on the common varieties). In
simulations, comparing averages over different cells rejected 8–78% of
true null hypotheses when the other factor had an effect; comparing on
the common cells 4–6%. When two means have no cell in common their
difference is NA (`over = "none"`).
[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
tests a term on the cells common to all its means, and
[`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md)
compares on the cells the means of each contrast have in common.
[`anova()`](https://rdrr.io/r/stats/anova.html) does the same for its
Type III tests: the interaction keeps the contrasts that use no empty
cell (5 df here, not 6), and the main effects are the
[`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md)
tests:

``` r

anova(fm)
#> Analysis of Deviance Table (Type III Wald F tests with Kenward-Roger df)
#> 
#> Response: yield
#> 
#> Empty cells: each term is tested on the cells with data (see ?anova.lmerMod)
#>                F Df Df.res   Pr(>F)    
#> N         22.391  3  40.06 1.12e-08 ***
#> Variety    1.941  2  11.84    0.187    
#> N:Variety  0.330  5  40.06    0.892    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Advice:
#> ! Empty cells: no type of test answers the question of a main effect over
#>   all cells. Type III tests use the cells with data; better, state the
#>   comparisons of interest on the cell means (pm_joint(), predictmeans(adj =
#>   'none')).
#> i Unbalanced data: Type III tests compare equally weighted cell means
#>   (contrasts as sum-to-zero), meaningful with an interaction present. With
#>   no interaction, Type II tests of main effects are more powerful.
```

The mean of N = 0.6 stays in the table, labelled by `over`, because it
is the honest estimate of its own quantity (the average over the
varieties that have it). A table of means over the cells common to all
levels would not be better: it would change the means of complete levels
whenever another level loses a cell, and with scattered empty cells the
cells common to all can shrink to one or none. Readings that treat the
means as comparable are switched off for it instead: no comparison
interval (its pairs are on common cells), letters from the p-values with
`letter_ci = TRUE`, an open point in
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html):

``` r

ggplot2::autoplot(pm_n2, interval = "comparison")
```

![](missing-cells_files/figure-html/unnamed-chunk-10-1.png)

Other comparisons that stay within the observed cells are sound too,
e.g. nitrogen levels within each variety:

``` r

pm_v <- predictmeans(fm, "N:Variety", atvar = "Variety", adj = "tukey")
summary(pm_v)
#> Predicted means for 'N:Variety' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>      Variety   N estimate std.error    df conf.low conf.high group
#>  Golden Rain   0    80.00     8.801 15.97    61.34     98.66   a  
#>  Golden Rain 0.2    98.50     8.801 15.97    79.84    117.16   ab 
#>  Golden Rain 0.4   114.67     8.801 15.97    96.01    133.33    bc
#>  Golden Rain 0.6   124.83     8.801 15.97   106.17    143.49     c
#>   Marvellous   0    86.67     8.801 15.97    68.01    105.33   a  
#>   Marvellous 0.2   108.50     8.801 15.97    89.84    127.16    b 
#>   Marvellous 0.4   117.17     8.801 15.97    98.51    135.83    b 
#>   Marvellous 0.6   126.83     8.801 15.97   108.17    145.49    b 
#>      Victory   0    71.50     8.801 15.97    52.84     90.16   a  
#>      Victory 0.2    89.67     8.801 15.97    71.01    108.33   a  
#>      Victory 0.4   110.83     8.801 15.97    92.17    129.49    b 
#> 
#> 15 pairwise comparisons within each level of Variety; 8 with adjusted p < 0.05.
#>           by  contrast estimate std.error    df statistic   p.value     p.adj
#>  Golden Rain   0 - 0.2  -18.500     7.742 40.06    -2.390   0.02166   0.09545
#>  Golden Rain   0 - 0.4  -34.667     7.742 40.06    -4.478   < 1e-04 0.0003454
#>  Golden Rain   0 - 0.6  -44.833     7.742 40.06    -5.791   < 1e-04   < 1e-04
#>  Golden Rain 0.2 - 0.4  -16.167     7.742 40.06    -2.088   0.04317    0.1744
#>  Golden Rain 0.2 - 0.6  -26.333     7.742 40.06    -3.402  0.001531  0.008012
#>  Golden Rain 0.4 - 0.6  -10.167     7.742 40.06    -1.313    0.1966    0.5601
#>   Marvellous   0 - 0.2  -21.833     7.742 40.06    -2.820  0.007427   0.03587
#>   Marvellous   0 - 0.4  -30.500     7.742 40.06    -3.940 0.0003181  0.001743
#>   Marvellous   0 - 0.6  -40.167     7.742 40.06    -5.188   < 1e-04   < 1e-04
#>   Marvellous 0.2 - 0.4   -8.667     7.742 40.06    -1.119    0.2696    0.6798
#>   Marvellous 0.2 - 0.6  -18.333     7.742 40.06    -2.368   0.02279   0.09988
#>   Marvellous 0.4 - 0.6   -9.667     7.742 40.06    -1.249     0.219    0.6002
#>      Victory   0 - 0.2  -18.167     7.742 40.06    -2.347   0.02398   0.06077
#>      Victory   0 - 0.4  -39.333     7.742 40.06    -5.081   < 1e-04   < 1e-04
#>      Victory 0.2 - 0.4  -21.167     7.742 40.06    -2.734  0.009268    0.0246
#>  adj.conf.low adj.conf.high
#>        -39.25        2.2494
#>        -55.42      -13.9172
#>        -65.58      -24.0839
#>        -36.92        4.5828
#>        -47.08       -5.5839
#>        -30.92       10.5828
#>        -42.58       -1.0839
#>        -51.25       -9.7506
#>        -60.92      -19.4172
#>        -29.42       12.0828
#>        -39.08        2.4161
#>        -30.42       11.0828
#>        -37.01        0.6747
#>        -58.17      -20.4920
#>        -40.01       -2.3253
#> 
#> SED: 7.742 (equal for all pairs)
#> LSD (5%, tukey): min 18.84, mean 20.37, max 20.75 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, adjusted by 'tukey'.
#> Means sharing a letter: no difference detected at the 5% level within each level of Variety (not evidence that they are equal).
#> Comparison intervals: mean +/- 1.157 SE (73.6% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: approximate, but every pair here agrees with its test). The 95% confidence limits are not for comparing means.
within <- subset(pm_v$pairs, !is.na(by))
head(within[, c("level1", "level2", "by", "estimate", "p.adj")])
#>            level1          level2          by  estimate        p.adj
#> 1   0:Golden Rain 0.2:Golden Rain Golden Rain -18.50000 9.544574e-02
#> 2   0:Golden Rain 0.4:Golden Rain Golden Rain -34.66667 3.454196e-04
#> 3   0:Golden Rain 0.6:Golden Rain Golden Rain -44.83333 5.393277e-06
#> 4 0.2:Golden Rain 0.4:Golden Rain Golden Rain -16.16667 1.743691e-01
#> 5 0.2:Golden Rain 0.6:Golden Rain Golden Rain -26.33333 8.011642e-03
#> 6 0.4:Golden Rain 0.6:Golden Rain Golden Rain -10.16667 5.601008e-01
```

or contrasts written with
[`specify_contrast()`](https://dongwenluo.github.io/predictmeans/reference/specify_contrast.md),
which refuses means that cannot be estimated:

``` r

cm <- specify_contrast(Kmatrix(fm, "N:Variety"),
  N_effect_GR_and_M = (`0.6:Golden Rain` + `0.6:Marvellous`)/2 - (`0:Golden Rain` + `0:Marvellous`)/2)
contrastmeans(fm, "N:Variety", ctrmatrix = cm)[[1]]
#>                   Estimate Std. Error t value      df Pr(>|t|) lower.CL
#> N_effect_GR_and_M     42.5     5.4742  7.7637 40.0636        0  31.4368
#>                   upper.CL
#> N_effect_GR_and_M  53.5632
#> attr(,"Note")
#> [1] "The p-value is adjusted by 'none' method, if p-value = 0 means p-value < 0.0001."
```

## Confounded factors

In this spray trial the highest spray volume was used only with fine
droplets, and the other two volumes only with medium droplets:

``` r

set.seed(3)
spray <- data.frame(
  droplet = factor(rep(c("medium", "fine"), c(40, 10)), levels = c("medium", "fine")),
  vol = factor(c(rep(c("130", "200"), 20), rep("400", 10))),
  conc = factor(rep(c("none", "half"), 25)))
spray$y <- 5 + 0.3 * (spray$conc == "half") - 0.4 * (spray$droplet == "fine") +
  rnorm(50, sd = 0.2)
with(spray, table(droplet, vol))
#>         vol
#> droplet  130 200 400
#>   medium  20  20   0
#>   fine     0   0  10
```

In a model with `droplet` and `vol` as separate factors, the effect of
volume 400 cannot be told apart from that of fine droplets. A volume
mean averaged over both droplet sizes needs both, so it cannot be
estimated.
[`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
then averages over the droplet–volume combinations that exist and says
so:

``` r

fs <- lm(y ~ droplet + conc + vol, data = spray)
pv <- predictmeans(fs, "vol", adj = "none")
#> Warning: 'droplet' and 'vol' are confounded in the data: the means average over
#> the combinations that exist (to say so: droplet/vol in the formula, leave one
#> factor out, or weights = "cells"). No data for droplet:vol fine:130, fine:200,
#> medium:400. The means of vol = 130, 200, 400 average only their observed cells;
#> their pairs use the cells both means have (column 'over'). See
#> vignette("missing-cells").
summary(pv)
#> Predicted means for 'vol' (lm model; df: residual)
#> Confidence limits: 95%
#> 
#>  vol           over estimate std.error df conf.low conf.high group
#>  130 droplet medium    5.030   0.06845 46    4.893     5.168    a 
#>  200 droplet medium    5.247   0.06845 46    5.109     5.385    a 
#>  400   droplet fine    4.732   0.05589 46    4.619     4.844     b
#> 
#> 3 pairwise comparisons; 2 with p < 0.05.
#>   contrast estimate std.error df statistic  p.value conf.low conf.high
#>  130 - 200  -0.2166   0.12496 46    -1.734  0.08967  -0.4682   0.03489
#>  130 - 400   0.2988   0.08836 46     3.381 0.001481   0.1209   0.47663
#>  200 - 400   0.5154   0.08836 46     5.833  < 1e-04   0.3375   0.69328
#> 
#> SED: min 0.08836, mean 0.1006, max 0.125
#> LSD (5%): min 0.1779, mean 0.2024, max 0.2515 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Comparison intervals: mean +/- 1.566 SE (87.6% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: 1 of 3 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
#> 
#> Advice:
#> ! Some means average over the observed cells only (empty cells): 130, 200,
#>   400. They are not comparable with the others as averages; their pairs are
#>   compared on common cells (column 'over').
#> i Coefficient(s) not estimable (aliased, dropped by the fit): vol400. The
#>   factors named in the warning on empty cells are confounded in the data.
#>   Means and pairs that need them are NA or compared on common cells (column
#>   'over').
#> i 1 of 3 pairs are judged differently by the average LSD than by their own
#>   test (LSDs 0.178 to 0.252): use the p-values or pairs$lsd.
pv$means[, c("vol", "estimate", "std.error", "n", "group")]
#>   vol estimate  std.error  n group
#> 1 130 5.030309 0.06844537 20     a
#> 2 200 5.246957 0.06844537 20     a
#> 3 400 4.731546 0.05588541 10     b
```

Read these means with the warning in mind: “volume 400” is “volume 400
with fine droplets”, and its difference from volume 130 is also a
difference between droplet sizes. The data cannot separate the two.

### Three ways to say what you want

The warning names three ways to get the means without relying on the
fallback. They are not the same mean:

| Way | What the mean is |
|----|----|
| Write the nesting in the formula (`droplet/vol`) | equal-weight average over the combinations that exist; the same numbers as the fallback, without the warning about confounding |
| Leave out the factor that adds nothing (when one factor is determined by the other, as a farm by its pastures) | equal-weight average over the levels that remain; the same numbers again |
| `weights = "cells"` | average over the observed combinations weighted by their numbers of observations; depends on how the data are spread over the other factors |

The first two change the formula, not the fit: the fitted values and the
likelihood are the same. Stating the structure in the model is the
better record of the design:

``` r

fs2 <- lm(y ~ conc + droplet/vol, data = spray)
pn <- predictmeans(fs2, "vol")
#> 'vol' is not a term of the model: its factors do not interact there, so these means are the sums of their effects (the differences between the levels of one factor are the same at every level of the others).
summary(pn)
#> Predicted means for 'vol' (lm model; df: residual)
#> Confidence limits: 95%
#> 
#>  vol estimate std.error df conf.low conf.high
#>  130    5.030   0.06845 46    4.893     5.168
#>  200    5.247   0.06845 46    5.109     5.385
#>  400    4.732   0.05589 46    4.619     4.844
#> 
#> 3 pairwise comparisons; 2 with p < 0.05.
#>   contrast estimate std.error df statistic  p.value conf.low conf.high
#>  130 - 200  -0.2166   0.12496 46    -1.734  0.08967  -0.4682   0.03489
#>  130 - 400   0.2988   0.08836 46     3.381 0.001481   0.1209   0.47663
#>  200 - 400   0.5154   0.08836 46     5.833  < 1e-04   0.3375   0.69328
#> 
#> SED: min 0.08836, mean 0.1006, max 0.125
#> LSD (5%): min 0.1779, mean 0.2024, max 0.2515 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Comparison intervals: mean +/- 1.566 SE (87.6% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: 1 of 3 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
#> 
#> Advice:
#> i Coefficient(s) not estimable (aliased, dropped by the fit):
#>   dropletfine:vol200, dropletmedium:vol400, dropletfine:vol400. 'conc' and
#>   'vol' are confounded in the data: the means average over the combinations
#>   that exist (to say so: conc/vol in the formula, leave one factor out, or
#>   weights = "cells"). Means and pairs that need them are NA or compared on
#>   common cells (column 'over').
cbind(pn$means[, c("vol", "estimate")], fallback = pv$means$estimate,
      cells = predictmeans(fs, "vol", weights = "cells")$means$estimate)
#>   vol estimate fallback    cells
#> 1 130 5.030309 5.030309 4.987406
#> 2 200 5.246957 5.246957 5.289860
#> 3 400 4.731546 4.731546 4.731546
```

### Confounded within another factor

Confounding is not always nesting over the whole data set. In a grazing
trial sampled on several dates, each pasture type is on one farm at a
date, but a pasture type can be on another farm at a later date:

``` r

set.seed(5)
past <- rbind(expand.grid(date = c("d1", "d2"), pasture = c("P1", "P2", "P3", "P4"),
                          trt = c("A", "B"), rep = 1:3),
              expand.grid(date = "d3", pasture = c("P1", "P4"), trt = c("A", "B"), rep = 1:3))
past$farm <- ifelse(past$date == "d3", ifelse(past$pasture == "P1", "F3", "F4"),
                    ifelse(past$pasture == "P4", "F2", "F1"))
for (v in c("date", "pasture", "trt", "farm")) past[[v]] <- factor(past[[v]])
past$y <- as.integer(past$date) + as.integer(past$pasture)/2 + 0.5*(past$trt == "B") +
  rnorm(nrow(past), 0, 0.3)
fp <- lm(y ~ date/farm + date/(trt + pasture)^2, data = past)
pp <- predictmeans(fp, "date:trt")
#> Warning: 'farm' and 'pasture' are confounded in the data: the means average
#> over the combinations that exist (to say so: farm/pasture in the formula, leave
#> one factor out, or weights = "cells"). No data for date:farm d3:F1, d3:F2,
#> d1:F3, d2:F3, d1:F4, d2:F4; date:trt:pasture d3:A:P2, d3:B:P2, d3:A:P3,
#> d3:B:P3; farm:pasture F2:P1, F4:P1, F2:P2, F3:P2, F4:P2, F2:P3, .... The means
#> of date:trt = d1:A, d1:B, d2:A, d2:B, d3:A, d3:B average only their observed
#> cells; their pairs use the cells both means have (column 'over'). See
#> vignette("missing-cells").
summary(pp)
#> Predicted means for 'date:trt' (lm model; df: residual)
#> Confidence limits: 95%
#> 
#>  date trt                      over estimate std.error df conf.low conf.high
#>    d1   A               farm F1, F2    2.302   0.09555 40    2.109     2.495
#>    d1   B               farm F1, F2    2.770   0.09555 40    2.577     2.964
#>    d2   A               farm F1, F2    3.236   0.09555 40    3.043     3.429
#>    d2   B               farm F1, F2    3.792   0.09555 40    3.599     3.986
#>    d3   A farm:pasture F3:P1, F4:P4    4.264   0.13513 40    3.991     4.537
#>    d3   B farm:pasture F3:P1, F4:P4    4.789   0.13513 40    4.516     5.062
#> 
#> 15 pairwise comparisons; 15 with p < 0.05.
#>                                     over    contrast estimate std.error df
#>  farm:pasture F1:P1, F1:P2, F1:P3, F2:P4 d1:A - d1:B  -0.4685    0.1351 40
#>                                     <NA> d1:A - d2:A  -0.9342    0.1351 40
#>                                     <NA> d1:B - d2:A  -0.4657    0.1351 40
#>                                     <NA> d1:A - d2:B  -1.4905    0.1351 40
#>                                     <NA> d1:B - d2:B  -1.0220    0.1351 40
#>  farm:pasture F1:P1, F1:P2, F1:P3, F2:P4 d2:A - d2:B  -0.5563    0.1351 40
#>                                     <NA> d1:A - d3:A  -1.9619    0.1655 40
#>                                     <NA> d1:B - d3:A  -1.4934    0.1655 40
#>                                     <NA> d2:A - d3:A  -1.0277    0.1655 40
#>                                     <NA> d2:B - d3:A  -0.4714    0.1655 40
#>                                     <NA> d1:A - d3:B  -2.4872    0.1655 40
#>                                     <NA> d1:B - d3:B  -2.0187    0.1655 40
#>                                     <NA> d2:A - d3:B  -1.5530    0.1655 40
#>                                     <NA> d2:B - d3:B  -0.9967    0.1655 40
#>                farm:pasture F3:P1, F4:P4 d3:A - d3:B  -0.5253    0.1911 40
#>  statistic   p.value conf.low conf.high
#>     -3.467  0.001272  -0.7416   -0.1954
#>     -6.914   < 1e-04  -1.2073   -0.6611
#>     -3.447  0.001349  -0.7388   -0.1926
#>    -11.030   < 1e-04  -1.7636   -1.2174
#>     -7.563   < 1e-04  -1.2951   -0.7489
#>     -4.116 0.0001869  -0.8294   -0.2831
#>    -11.855   < 1e-04  -2.2964   -1.6274
#>     -9.024   < 1e-04  -1.8279   -1.1589
#>     -6.210   < 1e-04  -1.3622   -0.6932
#>     -2.849  0.006904  -0.8059   -0.1370
#>    -15.029   < 1e-04  -2.8217   -2.1527
#>    -12.198   < 1e-04  -2.3532   -1.6842
#>     -9.384   < 1e-04  -1.8875   -1.2185
#>     -6.023   < 1e-04  -1.3312   -0.6622
#>     -2.749  0.008933  -0.9115   -0.1391
#> 
#> SED: min 0.1351, mean 0.1551, max 0.1911
#> LSD (5%): min 0.2731, mean 0.3134, max 0.3862 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Comparison intervals: mean +/- 1.44 SE (84.2% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: approximate, but every pair here agrees with its test). The 95% confidence limits are not for comparing means.
#> 
#> Advice:
#> ! Some means average over the observed cells only (empty cells): d1:A,
#>   d1:B, d2:A, d2:B, d3:A, .... They are not comparable with the others as
#>   averages; their pairs are compared on common cells (column 'over').
#> i Coefficient(s) not estimable (aliased, dropped by the fit):
#>   dated3:farmF2, dated1:farmF3, dated2:farmF3, dated1:farmF4, .... The
#>   factors named in the warning on empty cells are confounded in the data.
#>   Means and pairs that need them are NA or compared on common cells (column
#>   'over').
```

Farm and pasture do not interact in the model, and at each date the farm
is known from the pasture: the farm terms add nothing to the fit (their
coefficients are aliased). The package finds the pair of factors by
trying: it leaves out the combinations without data of one pair at a
time (first pairs among the factors averaged over) and keeps the first
choice with which every mean can be estimated. The means equal those of
the model without `farm`:

``` r

fp0 <- lm(y ~ date/(trt + pasture)^2, data = past)
p0 <- suppressWarnings(predictmeans(fp0, "date:trt"))
cbind(pp$means[, c("date", "trt", "estimate")], without_farm = p0$means$estimate)
#>   date trt estimate without_farm
#> 1   d1   A 2.301947     2.301947
#> 2   d1   B 2.770451     2.770451
#> 3   d2   A 3.236178     3.236178
#> 4   d2   B 3.792431     3.792431
#> 5   d3   A 4.263867     4.263867
#> 6   d3   B 4.789150     4.789150
```

(The remaining warning for `fp0` is about date d3, where two pasture
types were not sampled: an ordinary empty cell.)

In predictmeans 1.x such means were the same averages, without a warning
that said why; early 2.0 development versions gave `NA`.

## Checklist

- Look at the `n` and `estimable` columns of the `means` table, and at
  warnings, messages and
  [`advice()`](https://dongwenluo.github.io/predictmeans/reference/advice.md).
- Compare means that average over the same cells; use `atvar` or
  contrasts within the observed cells when some are empty.
- Report a mean with `over` as the average over the cells it names, and
  a mean that is `NA` as not estimable from this design; do not fill it
  in.
- When the warning says two factors are confounded, the means are over
  the combinations that exist. Write the structure into the model
  (nesting, or leave out the factor that adds nothing) so that the model
  says what the means are; `weights = "cells"` gives a different,
  frequency-weighted mean.

Curves along a covariate with an empty cell
([`semipred()`](https://dongwenluo.github.io/predictmeans/reference/semipred.md)
of
[`semireg()`](https://dongwenluo.github.io/predictmeans/reference/semireg.md)
fits) follow the same rules:
[`vignette("smooth", package = "predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/smooth.md).
