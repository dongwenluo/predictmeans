# Alpha Lattice Trial of Spring Oats

Dry matter yield of 24 oat varieties in a resolvable alpha design at
Craibstone, near Aberdeen: 3 replicates, each of 6 incomplete blocks of
4 plots. The plots were laid out in a single line. Used in
[`vignette("checking")`](https://dongwenluo.github.io/predictmeans/articles/checking.md).

## Usage

``` r
data(john_alpha)
```

## Format

A data frame with 72 rows and 7 columns:

- plot:

  plot number.

- rep:

  factor, replicate (3 levels).

- block:

  factor, incomplete block within replicate (6 levels).

- gen:

  factor, genotype (24 levels).

- yield:

  dry matter yield (tonnes/ha).

- row, col:

  plot coordinates.

## Source

Copied from `john.alpha` of the agridat package 1.27 (Kevin Wright, MIT
licence). John, J. A. and Williams, E. R. (1995). *Cyclic and Computer
Generated Designs*. Chapman and Hall, London, p. 146.

## Examples

``` r
data(john_alpha)
fm <- lmer(yield ~ rep + gen + (1 | rep:block), data = john_alpha)
head(predictmeans(fm, "gen")$means)
#>   gen estimate std.error       df conf.low conf.high comparison.low
#> 1 G01 5.107700 0.1995087 44.09545 4.705641  5.509758       4.833262
#> 2 G02 4.478532 0.1995087 44.09545 4.076473  4.880591       4.204095
#> 3 G03 3.499200 0.1995087 44.09545 3.097141  3.901259       3.224762
#> 4 G04 4.490095 0.1995087 44.09545 4.088036  4.892153       4.215657
#> 5 G05 5.037210 0.1993983 44.04748 4.635362  5.439059       4.762925
#> 6 G06 4.536662 0.1993983 44.04748 4.134814  4.938511       4.262377
#>   comparison.high n estimable
#> 1        5.382137 3      TRUE
#> 2        4.752969 3      TRUE
#> 3        3.773637 3      TRUE
#> 4        4.764532 3      TRUE
#> 5        5.311496 3      TRUE
#> 6        4.810948 3      TRUE
```
