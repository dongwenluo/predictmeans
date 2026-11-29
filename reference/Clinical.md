# Multicentre Clinical Trial of a Skin Treatment

Favourable responses in a multicentre randomized clinical trial of a
topical drug against a control (Beitler & Landis 1985, Biometrics).

## Usage

``` r
data(Clinical)
```

## Format

A data frame with 16 rows and 4 columns:

- Clinic:

  factor, 8 centres.

- Treatment:

  factor, `control` or `drug`.

- Favorable:

  number of patients with a favourable response.

- Total:

  number of patients in the clinic and treatment group.

## Source

Beitler, P. J. and Landis, J. R. (1985). A mixed-effects model for
categorical data. *Biometrics*, 41, 991-1000.

## Examples

``` r
data(Clinical)
gm <- glmer(cbind(Favorable, Total - Favorable) ~ Treatment + (1|Clinic),
            family = binomial, data = Clinical)
predictmeans(gm, "Treatment")$means   # probability scale
#>   Treatment   estimate std.error  df  conf.low  conf.high comparison.low
#> 1   control -1.1964721 0.5528792 264 -2.285086 -0.1078581     -1.4937142
#> 2      drug -0.4582679 0.5472385 264 -1.535775  0.6192395     -0.7524775
#>   comparison.high  response response.std.error response.conf.low
#> 1      -0.8992299 0.2321034         0.09854045        0.09236569
#> 2      -0.1640583 0.3873968         0.12987093        0.17715025
#>   response.conf.high n estimable
#> 1          0.4730616 8      TRUE
#> 2          0.6500456 8      TRUE
```
