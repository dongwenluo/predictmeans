# Potato Infection in an NPK Trial with Missing Plots

Yates' (1933) \\2^3\\ factorial of nitrogen, phosphorus and potassium on
potatoes in 10 randomized blocks of 8 plots; 9 of the 80 plots are
missing, but every treatment has data. The response is the intensity of
infection of tubers inoculated with *Phytophthora erythroseptica*. Used
in
[`vignette("missing-cells")`](https://dongwenluo.github.io/predictmeans/articles/missing-cells.md).

## Usage

``` r
data(yates_missing)
```

## Format

A data frame with 80 rows and 6 columns:

- trt:

  factor, treatment combination (8 levels).

- block:

  factor, block (10 levels).

- y:

  infection intensity; `NA` for the 9 missing plots.

- n, p, k:

  factors, nitrogen, phosphorus and potassium (levels 0, 1).

## Source

Copied from `yates.missing` of the agridat package 1.27 (Kevin Wright,
MIT licence), with `n`, `p` and `k` as factors. Yates, F. (1933). The
analysis of replicated experiments when the field results are
incomplete. *Empire Journal of Experimental Agriculture*, 1, 129–142.

## Examples

``` r
data(yates_missing)
fm <- lmer(y ~ n * p * k + (1 | block), data = yates_missing)
predictmeans(fm, "n:p")$means
#>    n p estimate std.error       df conf.low conf.high comparison.low
#> 1 16 0 3.179596 0.1711402 34.60857 2.832023  3.527170       2.977897
#> 2 18 1 2.979014 0.1638002 30.99225 2.644938  3.313090       2.785965
#> 3 18 0 3.323840 0.1638246 30.97986 2.989708  3.657971       3.130762
#> 4 19 1 3.183937 0.1607008 29.49587 2.855507  3.512367       2.994541
#>   comparison.high estimable
#> 1        3.381296      TRUE
#> 2        3.172063      TRUE
#> 3        3.516917      TRUE
#> 4        3.373333      TRUE
```
