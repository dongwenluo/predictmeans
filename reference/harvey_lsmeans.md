# Average Daily Gain of Steers (Harvey's LS-Means Data)

Average daily gain of 65 Hereford steers by 9 sires in 3 lines, with the
age class of the dam, weaning age and initial weight; unbalanced
throughout. Harvey (1960) used these data to introduce least-squares
means. Used in
[`vignette("sas")`](https://dongwenluo.github.io/predictmeans/articles/sas.md).

## Usage

``` r
data(harvey_lsmeans)
```

## Format

A data frame with 65 rows and 7 columns:

- line:

  factor, line of the dam (3 levels).

- sire:

  factor, sire (9 levels, each within one line).

- damage:

  factor, age class of the dam (A3, A4, A5).

- calf:

  factor, calf (65 levels).

- weanage:

  calf age at weaning (days).

- weight:

  calf weight at the start of feeding (pounds).

- adg:

  average daily gain (pounds per day).

## Source

Copied from `harvey.lsmeans` of the agridat package 1.27 (Kevin Wright,
MIT licence). Harvey, W. R. (1960). *Least-squares Analysis of Data with
Unequal Subclass Numbers*. Technical Report ARS 20-8, USDA Agricultural
Research Service, pp. 101–102.

## Examples

``` r
data(harvey_lsmeans)
fm <- lmer(adg ~ line + damage + weanage + (1 | line:sire), data = harvey_lsmeans)
predictmeans(fm, "line")$means
#>   line  weanage estimate  std.error       df conf.low conf.high comparison.low
#> 1   L1 176.6462 2.435966 0.08922062 6.663217 2.222812  2.649120       2.285593
#> 2   L2 176.6462 2.497607 0.11207502 7.366029 2.235238  2.759976       2.308715
#> 3   L3 176.6462 2.402903 0.07891465 7.128694 2.216980  2.588826       2.269900
#>   comparison.high  n estimable
#> 1        2.586339 21      TRUE
#> 2        2.686499 15      TRUE
#> 3        2.535906 29      TRUE
```
