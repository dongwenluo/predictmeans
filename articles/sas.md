# 

NOTE: “Estimated G matrix is not positivedefinite” \| advice
`singular_fit` (`advice(pm)`);`settings` \|—

title: “Matching SAS PROC MIXED” output: rmarkdown::html_vignette
vignette: \> % % % —

predictmeans can give the numbers SAS PROC MIXED gives for the same
model; its defaults are chosen on evidence, not to match SAS. This page
shows which arguments correspond to which SAS options, and what has been
checked.

## Options

| SAS PROC MIXED | predictmeans |
|----|----|
| `METHOD=REML` | `lmer(..., REML = TRUE)`, [`lme()`](https://rdrr.io/pkg/nlme/man/lme.html), [`gls()`](https://rdrr.io/pkg/nlme/man/gls.html) (the defaults) |
| `LSMEANS / DIFF CL` | [`predictmeans()`](https://dongwenluo.github.io/predictmeans/reference/predictmeans.md): `$means`, `$pairs` |
| `LSMEANS / OM` | `weights = "proportional"` |
| `LSMEANS / ADJUST=TUKEY ADJDFE=ROW`, `SIMULATE` | `adj = "tukey"`, `"mvt"` (each pair’s own df; SAS’s default `ADJDFE=SOURCE` uses the term’s F-test df) |
| NOTE: “Estimated G matrix is not positive definite” | a message about a singular fit; `settings$singular` |
| `ESTIMATE`, `CONTRAST` | [`contrastmeans()`](https://dongwenluo.github.io/predictmeans/reference/contrastmeans.md), [`pm_joint()`](https://dongwenluo.github.io/predictmeans/reference/pm_joint.md) |
| `DDFM=CONTAIN` | `df_method = "containment"` |
| `DDFM=BETWITHIN` | `df_method = "between-within"` (`lmer`, `lme`, `gls`) |
| `DDFM=SATTERTHWAITE` | `df_method = "Satterthwaite"` (`lmer`, `lme`, `gls`) |
| `DDFM=KR` | `df_method = "Kenward-Roger"` (`lmer`, `lme`, `gls`; the default for REML `lmer`) |
| `REPEATED / TYPE=UN SUBJECT=` | `gls(..., correlation = corSymm(), weights = varIdent())` |
| `EMPIRICAL` | `vcov = "HC0"` (or `"HC3"`, `~ cluster`; `lm`/`glm`) |

`df_method = "Kenward-Roger"` (the default for REML `lmer` fits) is
Kenward–Roger as SAS computes it, with the *observed* information of the
variance parameters; pbkrtest and emmeans use the *expected* information
(`df_method = "KR-expected"`). They agree in balanced designs. With
missing data they can differ: for the split plot below with one whole
plot missing, the Kenward–Roger df of a whole-plot comparison are 8.35
with `"Kenward-Roger"` (and in SAS) and 9.25 with `"KR-expected"`.
predictmeans uses the observed information because it stays valid with
missing values (Kenward and Molenberghs 1998); in simulations it kept
the 5% level where the expected information rejected 8.5% of true
hypotheses.

``` r

library(predictmeans)
Oats <- as.data.frame(nlme::Oats)
Oats$nitro <- factor(Oats$nitro)
oats_wp <- droplevels(subset(Oats, !(Block == "I" & Variety == "Golden Rain")))
fm <- lmer(yield ~ Variety * nitro + (1 | Block/Variety), data = oats_wp)
dfs <- sapply(c("containment", "between-within", "Satterthwaite", "Kenward-Roger", "KR-expected"),
              function(m) predictmeans(fm, "Variety", df_method = m)$pairs$df)
rownames(dfs) <- c("Golden Rain - Marvellous", "Golden Rain - Victory", "Marvellous - Victory")
round(dfs, 2)
#>                          containment between-within Satterthwaite Kenward-Roger
#> Golden Rain - Marvellous           9              9          8.35          8.35
#> Golden Rain - Victory              9              9          8.35          8.35
#> Marvellous - Victory               9              9          8.10          8.10
#>                          KR-expected
#> Golden Rain - Marvellous        9.25
#> Golden Rain - Victory           9.25
#> Marvellous - Victory            9.01
```

The SAS values for these pairs are, in the same order: containment 9, 9,
9; between-within 9, 9, 9; Satterthwaite 8.35, 8.35, 8.10 (as here);
Kenward–Roger 8.35, 8.35, 8.10.

## Harvey’s LS-means example

Harvey’s steer data (`data(harvey_lsmeans)`, from the agridat package)
are the classic example of least-squares means: average daily gain of 65
steers from 9 sires in 3 lines, with age of dam (3 classes) and weaning
age as a covariate. Nothing is balanced: sires have 3 to 13 steers, and
lines and age-of-dam classes are crossed unevenly. The SAS program is

    proc mixed method=reml;
      class line sire damage;
      model adg = line damage weanage / ddfm=kr;
      random sire(line);
      lsmeans line damage / cl diff;

``` r

data(harvey_lsmeans)
fh <- lmer(adg ~ line + damage + weanage + (1 | line:sire), data = harvey_lsmeans)
anova(fh)
#> Analysis of Deviance Table (Type III Wald F tests with Kenward-Roger df)
#> 
#> Response: adg
#>                  F Df Df.res  Pr(>F)    
#> (Intercept) 43.052  1  58.91 1.5e-08 ***
#> line         0.224  2   6.90  0.8051    
#> damage       1.024  2  55.83  0.3658    
#> weanage      2.999  1  59.00  0.0885 .  
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Advice:
#> i Unbalanced data: Type III tests compare equally weighted cell means
#>   (contrasts as sum-to-zero), meaningful with an interaction present. With
#>   no interaction, Type II tests of main effects are more powerful.
ph <- predictmeans(fh, "line", adj = "none")
summary(ph)
#> Predicted means for 'line' (lmerMod model; df: Kenward-Roger, Kenward-Roger adjusted SEs)
#> Confidence limits: 95%
#> 
#>  line weanage estimate std.error    df conf.low conf.high group
#>    L1   176.6    2.436   0.08922 6.663    2.223     2.649     a
#>    L2   176.6    2.498   0.11207 7.366    2.235     2.760     a
#>    L3   176.6    2.403   0.07891 7.129    2.217     2.589     a
#> 
#> 3 pairwise comparisons; 0 with p < 0.05.
#>  contrast estimate std.error    df statistic p.value conf.low conf.high
#>   L1 - L2 -0.06164    0.1420 6.895   -0.4341  0.6775  -0.3984    0.2752
#>   L1 - L3  0.03306    0.1163 6.229    0.2844  0.7853  -0.2489    0.3150
#>   L2 - L3  0.09470    0.1416 8.086    0.6690  0.5221  -0.2311    0.4205
#> 
#> SED: min 0.1163, mean 0.1333, max 0.142
#> LSD (5%): min 0.282, mean 0.3149, max 0.3368 (they differ: use each pair's p-value or LSD)
#> p-values: t tests, not adjusted.
#> Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
#> Comparison intervals: mean +/- 1.685 SE (86.5% intervals); means differ at the 5% level when these do not overlap (the LSDs differ: approximate, but every pair here agrees with its test). The 95% confidence limits are not for comparing means.
#> Covariates fixed at: weanage = 176.6
ph$means[, c("line", "weanage", "estimate", "std.error", "df")]
#>   line  weanage estimate  std.error       df
#> 1   L1 176.6462 2.435966 0.08922062 6.663217
#> 2   L2 176.6462 2.497607 0.11207502 7.366029
#> 3   L3 176.6462 2.402903 0.07891465 7.128694
ph$pairs[, c("level1", "level2", "estimate", "std.error", "df", "p.value")]
#>   level1 level2    estimate std.error       df   p.value
#> 1     L1     L2 -0.06164155 0.1419981 6.895377 0.6774736
#> 2     L1     L3  0.03306276 0.1162595 6.229064 0.7853319
#> 3     L2     L3  0.09470431 0.1415601 8.085918 0.5221313
```

The covariate is held at its mean (176.6 days), as in SAS’s `LSMEANS`.
Line means are compared with the sires as the error: about 7 df from 9
sires in 3 lines, not the 59 residual df. The F tests, LS-means,
differences and their Kenward–Roger df are those of SAS (SAS gives line
means 2.4360, 2.4976, 2.4029 with 6.67, 7.37, 7.13 df; program
[pm-reference-agridat.sas](https://github.com/dongwenluo/predictmeans/blob/main/dev/sas/pm-reference-agridat.sas)),
checked in the package tests together with `yates_missing` (missing
plots) and `john_alpha` (an alpha lattice).

## What was checked

The SAS program
[pm-reference.sas](https://github.com/dongwenluo/predictmeans/blob/main/dev/sas/pm-reference.sas)
fits four data sets — Yates’ oats split plot, the same with one sub-plot
missing, with one whole plot missing, and a repeated-measures trial with
an unstructured covariance — with the four `DDFM` methods: 16 PROC MIXED
runs. Their output was compared with predictmeans value by value
([compare-sas.R](https://github.com/dongwenluo/predictmeans/blob/main/dev/sas/compare-sas.R)):
every variance component, LS-mean, difference (estimate, SE, df, limits)
and Type 3 F test with its df agrees with what SAS prints, to its last
digit, except LS-mean SEs that differ by about 2e-5 (relative) where the
two programs stop their REML iterations.

Other real SAS runs ([programs and
output](https://github.com/dongwenluo/predictmeans/tree/main/dev/sas))
check Tukey–Kramer adjusted p-values and limits with `ADJDFE=ROW`,
Kenward–Roger for AR(1) with missing values (`DDFM=KR(FIRSTORDER)`),
covariance parameters and `COVTEST` standard errors, and Type III tests
with an empty cell. Each comparison is a test of the package
([tests](https://github.com/dongwenluo/predictmeans/tree/main/tests/testthat),
files `test-sas-*.R`, `test-anova-empty.R`).

## Genstat

Genstat 23.1 runs ([programs and
output](https://github.com/dongwenluo/predictmeans/tree/main/dev/genstat))
are the reference for REML with `df_method = "KR-average"` (variance
components, Wald tests and their df, means and SEDs), for
[`varcomp()`](https://dongwenluo.github.io/predictmeans/reference/varcomp.md)
standard errors, for the means over an empty cell, and for `aov` models
with `Error()` and missing values (Genstat’s estimated missing values,
stratum mean squares and means), checked in `test-genstat-reference.R`
and `test-aov-missing.R`.
