# Level Plot of a Matrix of p-values

Plots the p-values of pairwise comparisons as a square grid of tiles,
one for each pair of levels, like a correlation plot: the lower triangle
only, the tiles coloured by the size of the p-value.

## Usage

``` r
PMplot(pmatrix, conf_level=0.95, mtitle=NULL, xylabel=NULL, values=FALSE, basesz=12, ...)
```

## Arguments

- pmatrix:

  A matrix with p-values from pairwise comparisons (the lower triangle
  is used), or a list of such matrices (e.g. `p_valueMatrix` of
  [`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md)
  with `atvar`), which are drawn as one square panel each, titled by the
  list's names (the levels of `atvar`).

- conf_level:

  The p-values below `1 - conf_level` are highlighted (`level = 0.05`
  before 2.0). With the default 0.95 the tiles show four bands (up to
  0.01, 0.05, 0.1 and above); with any other value two (up to
  `1 - conf_level` and above).

- mtitle:

  The main title in the graph.

- xylabel:

  The x and y labels in the graph: one for each row of the matrix (or of
  the list's matrices together). The default uses the row names of the
  matrix, else the row numbers.

- ...:

  Not used: `level`, `margin`, `legendx`, `newwd` (before 2.0) stop with
  their 2.0 spelling. (ggplot2 sizes the margins. The legend always
  lists every band, in the order of the p-values; it sits in the empty
  upper triangle of a single matrix of 6 or more rows, otherwise to the
  right of the plot.)

- values:

  Whether to print each p-value on its tile (the default is `FALSE`).
  Useful for up to about 15 levels.

- basesz:

  The base font size. The default is 12.

## Value

A `ggplot` object (invisibly `NULL` when the matrix has no pair of
levels). Printing it draws the plot; it can be changed with the usual
ggplot2 functions. Before 2.0 the plot was drawn with base graphics and
nothing was returned: inside a function or a loop, wrap the call in
[`print()`](https://rdrr.io/r/base/print.html).

## See also

[`predictmeans`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md),
[`autoplot.predictmeans`](https://dongwenluo.github.io/predictmeans/reference/autoplot.predictmeans.md)

## Author

Dongwen Luo, Siva Ganesh, John Koolaard and James Curran

## Examples

``` r
  library(predictmeans)
  set.seed(2013)
  pvalues <- runif(28)
  pmatrix <- matrix(0,8,8)
  pmatrix[lower.tri(pmatrix)] <- pvalues
  round(pmatrix, 4)
#>        [,1]   [,2]   [,3]   [,4]   [,5]   [,6]   [,7] [,8]
#> [1,] 0.0000 0.0000 0.0000 0.0000 0.0000 0.0000 0.0000    0
#> [2,] 0.4633 0.0000 0.0000 0.0000 0.0000 0.0000 0.0000    0
#> [3,] 0.9523 0.7986 0.0000 0.0000 0.0000 0.0000 0.0000    0
#> [4,] 0.7849 0.9342 0.8579 0.0000 0.0000 0.0000 0.0000    0
#> [5,] 0.7635 0.8197 0.6238 0.0773 0.0000 0.0000 0.0000    0
#> [6,] 0.2522 0.0046 0.7151 0.3296 0.0745 0.0000 0.0000    0
#> [7,] 0.7263 0.2472 0.9783 0.5498 0.8099 0.4634 0.0000    0
#> [8,] 0.9132 0.7540 0.9412 0.0451 0.2713 0.1563 0.6729    0
  PMplot(pmatrix)

  PMplot(pmatrix, values = TRUE)


  Oats$nitro <- factor(Oats$nitro)
  fm <- lmer(yield ~ nitro*Variety+(1|Block/Variety), data=Oats)
  predictout <- predictmeans(fm, "nitro:Variety", atvar="Variety", adj="BH")
  summary(predictout)
#> Predicted means for 'nitro:Variety' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>      Variety nitro estimate std.error    df conf.low conf.high group
#>  Golden Rain     0    80.00     9.107 16.08    60.70      99.3   a  
#>  Golden Rain   0.2    98.50     9.107 16.08    79.20     117.8    b 
#>  Golden Rain   0.4   114.67     9.107 16.08    95.37     134.0     c
#>  Golden Rain   0.6   124.83     9.107 16.08   105.53     144.1     c
#>   Marvellous     0    86.67     9.107 16.08    67.37     106.0   a  
#>   Marvellous   0.2   108.50     9.107 16.08    89.20     127.8    b 
#>   Marvellous   0.4   117.17     9.107 16.08    97.87     136.5    bc
#>   Marvellous   0.6   126.83     9.107 16.08   107.53     146.1     c
#>      Victory     0    71.50     9.107 16.08    52.20      90.8   a  
#>      Victory   0.2    89.67     9.107 16.08    70.37     109.0    b 
#>      Victory   0.4   110.83     9.107 16.08    91.54     130.1     c
#>      Victory   0.6   118.50     9.107 16.08    99.20     137.8     c
#> 
#> 18 pairwise comparisons within each level of Variety; 14 with adjusted p < 0.05.
#>           by  contrast estimate std.error df conf.low conf.high statistic
#>  Golden Rain   0 - 0.2  -18.500     7.683 45   -33.97   -3.0257   -2.4079
#>  Golden Rain   0 - 0.4  -34.667     7.683 45   -50.14  -19.1924   -4.5122
#>  Golden Rain   0 - 0.6  -44.833     7.683 45   -60.31  -29.3591   -5.8354
#>  Golden Rain 0.2 - 0.4  -16.167     7.683 45   -31.64   -0.6924   -2.1042
#>  Golden Rain 0.2 - 0.6  -26.333     7.683 45   -41.81  -10.8591   -3.4275
#>  Golden Rain 0.4 - 0.6  -10.167     7.683 45   -25.64    5.3076   -1.3233
#>   Marvellous   0 - 0.2  -21.833     7.683 45   -37.31   -6.3591   -2.8418
#>   Marvellous   0 - 0.4  -30.500     7.683 45   -45.97  -15.0257   -3.9698
#>   Marvellous   0 - 0.6  -40.167     7.683 45   -55.64  -24.6924   -5.2280
#>   Marvellous 0.2 - 0.4   -8.667     7.683 45   -24.14    6.8076   -1.1280
#>   Marvellous 0.2 - 0.6  -18.333     7.683 45   -33.81   -2.8591   -2.3862
#>   Marvellous 0.4 - 0.6   -9.667     7.683 45   -25.14    5.8076   -1.2582
#>      Victory   0 - 0.2  -18.167     7.683 45   -33.64   -2.6924   -2.3645
#>      Victory   0 - 0.4  -39.333     7.683 45   -54.81  -23.8591   -5.1196
#>      Victory   0 - 0.6  -47.000     7.683 45   -62.47  -31.5257   -6.1174
#>      Victory 0.2 - 0.4  -21.167     7.683 45   -36.64   -5.6924   -2.7550
#>      Victory 0.2 - 0.6  -28.833     7.683 45   -44.31  -13.3591   -3.7529
#>      Victory 0.4 - 0.6   -7.667     7.683 45   -23.14    7.8076   -0.9979
#>    p.value     p.adj
#>     0.0202   0.03031
#>    < 1e-04 0.0001373
#>    < 1e-04   < 1e-04
#>    0.04098   0.04917
#>   0.001313  0.002625
#>     0.1924    0.1924
#>   0.006719   0.01344
#>  0.0002562 0.0007686
#>    < 1e-04   < 1e-04
#>     0.2653    0.2653
#>    0.02129   0.03193
#>     0.2148    0.2578
#>    0.02243   0.02691
#>    < 1e-04   < 1e-04
#>    < 1e-04   < 1e-04
#>   0.008441   0.01266
#>  0.0004985  0.000997
#>     0.3237    0.3237
#> 
#> SED: 7.683 (equal for all pairs)
#> LSD (5%, not adjusted): 15.47 (equal for all pairs)
#> 'BH' is step-wise: no LSD goes with its adjusted p-values; compare the means by them.
#> p-values: t tests, adjusted by 'BH'.
#> Means sharing a letter: no difference detected at the 5% level within each level of Variety (not evidence that they are equal).
  PMplot(predictout$p_valueMatrix)
```
