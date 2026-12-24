# A designed experiment, from the plan to the report

One trial, in the order the work is done: the questions and the design
come first, the model follows from the design, and the table, figure and
sentences of the report come from the saved results, so no number is
typed.

## 1. The trial and its questions

The data are [`lme4::cake`](https://rdrr.io/pkg/lme4/man/cake.html)
(Cook 1938; Cochran and Cox 1957, p. 300): the angle at which chocolate
cakes broke, for three recipes and six baking temperatures (175 to 225
°F). In each of 15 replicates, one batch of batter was mixed for each
recipe and divided into six cakes, one per temperature.

Write down the questions, and the quantity that answers each, before
looking at the data:

| Question | Quantity | Call |
|----|----|----|
| Does the angle change with temperature, and is the change a straight line? | the polynomial contrasts of temperature, and the slope | `contrast_family(K, "poly")`, [`pm_slopes()`](https://dongwenluo.github.io/predictmeans/reference/pm_slopes.md) |
| Is the trend the same for the three recipes? | the recipe x temperature interaction | [`anova()`](https://rdrr.io/r/stats/anova.html) |
| Are the recipes the same for practical purposes? | the differences between recipes, against a margin of 5 degrees | `equivalence = 5` |

The margin of 5 degrees is an assumption of this example. In a real
trial it is set by what matters in use, before the data are seen.

## 2. From the design to the model

Recipes were allocated to batches and temperatures to the cakes of a
batch, so a batch is the experimental unit of the recipes and a cake
that of the temperatures: a split plot. Each kind of unit that got its
own treatment is a random term:

| Unit | Number | Treatment on it | In the model |
|----|----|----|----|
| replicate (one after another in time) | 15 | none: a block | `(1 \| replicate)` |
| batch, within replicate | 45 | recipe | `(1 \| replicate:recipe)` |
| cake, within batch | 270 | temperature | the residual |

``` r

library(predictmeans)
library(ggplot2)
cake <- transform(lme4::cake, temperature = factor(as.character(temperature)))
fm <- lmer(angle ~ recipe * temperature + (1 | replicate/recipe), data = cake)
```

These terms come from how the trial was run, not from a test: a term of
the design stays in the model whatever its variance.

## 3. Check the model

``` r

pm_check(fm)
```

    ## Checks of a lmerMod model (270 observations)
    ## 
    ## Fit
    ##   OK Fit                                         no warnings                   
    ## 
    ## Residuals
    ##   OK Outliers (|residual| > 3)                   1 of 270 (expected...         
    ##   OK Normality of residuals                      Shapiro-Wilk          0.186918
    ##   OK Normality of random effects: recipe:rep...  Shapiro-Wilk, 45 l... 0.677944
    ##   !  Normality of random effects: replicate      Shapiro-Wilk, 15 l... 0.001656
    ## 
    ## Variance
    ##   OK Equal variances: recipe                     SD ratio 1.09 (A / C) 0.659182
    ##   !  Equal variances: temperature                SD ratio 1.86 (225... 0.004869
    ##   OK Spread vs fitted values                     Spearman rho 0.19     0.001648
    ## 
    ## Design
    ##   OK Balance of cells                            balanced (15 per c...         
    ## 
    ## Terms
    ##   OK Interaction: recipe:temperature             Type III test         0.439269
    ##   OK Straight line in temperature                curvature, 4 df       0.167508
    ## 
    ## Notes
    ## - Outliers (|residual| > 3): 1 of 270 (expected 0.7): 20 (-3.1). Check
    ##     these observations (data entry, unusual units) before anything else.
    ## - Normality of random effects: recipe:replicate: Shapiro-Wilk, 45 levels.
    ## ! Normality of random effects: replicate: Shapiro-Wilk, 15 levels.
    ## ! Equal variances: temperature: SD ratio 1.86 (225 / 175). The spread
    ##     differs between levels of temperature: consider a variance model (nlme:
    ##     weights = varIdent(form = ~ 1 | temperature)) or a transformation.
    ## - Balance of cells: balanced (15 per cell).
    ## - Interaction: recipe:temperature: No evidence of interaction; keep the
    ##     term if the design calls for it.
    ## - Straight line in temperature: The means of temperature are near a
    ##     straight line: temperature could also enter as a number (a response
    ##     line); as a factor it compares the levels.
    ## 
    ## 2 worth a look: Normality of random effects: replicate; Equal variances: temperature.
    ## (! worth a look, i information, OK no concern.) Checks inform, they do not decide; see residplot().

``` r

residplot(fm, group = "temperature")
```

![](designed-experiment_files/figure-html/unnamed-chunk-4-1.png)

One row needs a decision: the cakes baked at 225 °F vary more than those
at 175 °F. (The other marked row is about the 15 replicate effects. They
cancel from every comparison, because each replicate has all the
treatments.) Give each temperature its own variance and see whether the
answers change:

``` r

f0 <- nlme::lme(angle ~ recipe * temperature, random = ~ 1 | replicate/recipe, data = cake)
fv <- update(f0, weights = nlme::varIdent(form = ~ 1 | temperature))
AIC(f0, fv)
```

    ##    df      AIC
    ## f0 21 1637.346
    ## fv 26 1627.233

``` r

trend <- function(fit) contrastmeans(fit, "temperature", contrast_family(Kmatrix(fit, "temperature"), "poly"))
rbind(equal = trend(f0)$contrasts[1, 1:6], by_temperature = trend(fv)$contrasts[1, 1:6])
```

    ##                contrast estimate std.error        df conf.low conf.high
    ## equal            linear 55.31111  5.643015 209.99999 44.18690  66.43533
    ## by_temperature   linear 55.31111  5.991938  86.78894 43.40108  67.22115

The AIC prefers the separate variances, but the answer is the same: the
trend is estimated as before, with a standard error 6% larger. The
analysis goes on with the simpler model, and the report says that this
was checked. If the aim were to compare pairs of temperatures, `fv`
would be the model to use: every call below takes it as it is.

## 4. The tests of the design

``` r

anova(fm)
```

    ## Analysis of Deviance Table (Type III Wald F tests with Kenward-Roger df)
    ## 
    ## Response: angle
    ##                          F Df Df.res   Pr(>F)    
    ## (Intercept)        382.228  1     14 1.46e-11 ***
    ## recipe               1.578  2     28    0.224    
    ## temperature         20.520  5    210  < 2e-16 ***
    ## recipe:temperature   1.006 10    210    0.439    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

The denominator degrees of freedom show that the model knows the design:
recipes are tested with 28 df (the batches), temperature and the
interaction with 210 (the cakes). There is no evidence that the effect
of temperature depends on the recipe (p = 0.44), so the two factors are
reported one at a time, each averaged over the other.

## 5. The answers

**Temperature.** Six ordered levels ask for a trend, not for 15 pairwise
tests:

``` r

tr <- trend(fm)
tr
```

| Contrast  | Estimate |    SE |    df | Lower 95% | Upper 95% |       p |
|:----------|---------:|------:|------:|----------:|----------:|--------:|
| linear    |    55.31 |  5.64 | 210.0 |     44.19 |     66.44 | \<0.001 |
| quadratic |    -3.53 |  6.18 | 210.0 |    -15.72 |      8.65 |   0.568 |
| cubic     |    -7.36 |  9.05 | 210.0 |    -25.19 |     10.48 |   0.417 |
| quartic   |    -6.87 |  3.57 | 210.0 |    -13.90 |      0.17 |   0.056 |
| degree 5  |   -14.51 | 10.71 | 210.0 |    -35.62 |      6.60 |   0.177 |

Degrees of freedom: Kenward-Roger.

The angle rises with temperature, and there is no evidence of curvature
(the four curved terms together: p = 0.17 in
[`pm_check()`](https://dongwenluo.github.io/predictmeans/reference/pm_check.md)
above). The slope, with temperature as a number:

``` r

fs <- lmer(angle ~ recipe * temp + (1 | replicate/recipe), data = cake)
sl <- pm_slopes(fs, "temp")
sl
```

| Covariate | Slope |   SE |    df | Lower 95% | Upper 95% |       p |
|:----------|------:|-----:|------:|----------:|----------:|--------:|
| temp      |  0.16 | 0.02 | 222.0 |      0.13 |      0.19 | \<0.001 |

Slopes of angle per unit of temp, at temp = 200.  
Degrees of freedom: Kenward-Roger.  
Note: In this model the slope of temp differs between the levels of
recipe (an interaction): this slope is an average over them;
pm_slopes(fit, “temp”, “recipe”) gives one per level.

**Recipes.** A large p-value does not show that the recipes are the
same. The interval of each difference says how large it can be, and the
equivalence test asks whether it lies within the margin:

``` r

pr <- predictmeans(fm, "recipe", adj = "tukey", equivalence = 5)
pr
```

| recipe |      Mean |   SE | Lower 95% | Upper 95% |
|:-------|----------:|-----:|----------:|----------:|
| A      | 33.12^(a) | 1.74 |     29.46 |     36.78 |
| B      | 31.64^(a) | 1.74 |     27.99 |     35.30 |
| C      | 31.60^(a) | 1.74 |     27.94 |     35.26 |

Each mean: averaged over temperature with equal weights.  
Degrees of freedom of the means (Kenward-Roger): 17.4; of the pairs:
28.0.  
SEs: Kenward-Roger adjusted.  
Means sharing a letter: no difference detected at the 5% level, p
adjusted by ‘tukey’ (not evidence that they are equal).  
Equivalence (two one-sided tests, margins -5 to 5): 3 of 3 pairs
equivalent at the 5% level (not adjusted).  
SED: 0.98; LSD (5%, tukey): 2.41.

``` r

ggplot2::autoplot(pr, type = "pairs")
```

![](designed-experiment_files/figure-html/unnamed-chunk-9-1.png)

No difference is found, and all three differences are shown to be
smaller than 5 degrees.

## 6. The table, the figure and the equation

``` r

pt <- predictmeans(fm, "temperature")
pm_publish(pt, caption = "Mean breakage angle (degrees) of chocolate cakes by baking temperature.")
```

| temperature |  Mean |   SE | Lower 95% | Upper 95% |
|:------------|------:|-----:|----------:|----------:|
| 175         | 27.98 | 1.75 |     24.29 |     31.66 |
| 185         | 29.96 | 1.75 |     26.27 |     33.64 |
| 195         | 31.42 | 1.75 |     27.74 |     35.11 |
| 205         | 32.18 | 1.75 |     28.49 |     35.86 |
| 215         | 35.84 | 1.75 |     32.16 |     39.53 |
| 225         | 35.36 | 1.75 |     31.67 |     39.04 |

Mean breakage angle (degrees) of chocolate cakes by baking temperature.
{.table}

Each mean: averaged over recipe with equal weights.  
Degrees of freedom of the means (Kenward-Roger): 18.2; of the pairs:
210.0.  
SEs: Kenward-Roger adjusted.  
SED: 0.95; LSD (5%): 1.88.

No letters are shown: the question was the trend, so no comparisons were
asked for. The figure shows that trend with its confidence band and the
six means:

``` r

cv <- covariatemeans(fs, covariate = "temp")
means <- transform(as.data.frame(pt), temp = as.numeric(as.character(temperature)))
fig <- autoplot(cv, data = FALSE) + geom_point(aes(temp, estimate), data = means, inherit.aes = FALSE) +
  labs(x = "Baking temperature (°F)", y = "Breakage angle (degrees)")
pm_figure(fig, width = "single")
```

![](designed-experiment_files/figure-html/unnamed-chunk-11-1.png)

The band is that of the mean angle, so most of its width is the
variation between replicates. It does not say how well the trend is
known: that is the interval of the slope above.

For the methods section:

``` r

pm_equation(fm)
```

``` math
\begin{aligned}
\text{angle}_{ijk} &= \mu + \alpha_{i} + \gamma_{j} + (\alpha\gamma)_{ij} + u_{k} + v_{ik} + \epsilon_{ijk} \\
u_{k} &\sim \mathrm{N}(0, \sigma_{\text{replicate}}^{2}) \\
v_{ik} &\sim \mathrm{N}(0, \sigma_{\text{recipe:replicate}}^{2}) \\
\epsilon_{ijk} &\sim \mathrm{N}(0, \sigma^{2})
\end{aligned}
```

$`i`$ = 1, …, 3: the levels of recipe (A, B, C).  
$`j`$ = 1, …, 6: the levels of temperature (175, 185, 195, 205, 215,
225).  
$`k`$ = 1, …, 15: the levels of replicate (1, 2, 3, 4, 5, …, 15).  
$`\mu`$: the overall constant; $`\alpha_{i}`$: the effect of recipe;
$`\gamma_{j}`$: the effect of temperature; $`(\alpha\gamma)_{ij}`$: the
interaction of recipe and temperature.  
$`u_{k}`$: the random effects of replicate, independent between
levels.  
$`v_{ik}`$: the random effects of recipe:replicate, independent between
levels.  
$`\epsilon_{ijk}`$: independent errors; random effects and errors are
independent.

The effects are identified by the contrasts of the fit: recipe,
temperature: contr.treatment (the first level’s effects are 0).

## 7. The sentences

[`pm_inline()`](https://dongwenluo.github.io/predictmeans/reference/pm_publish_verbs.md)
quotes a number from a saved result as the tables write it. In the text
of an R Markdown or Quarto file, `` `r pm_inline(sl, "temp")` `` becomes
the numbers, so the text follows the data when they change:

> The breakage angle rose by 0.158 degrees per °F (95% CI 0.126 to
> 0.190), with no evidence of curvature or of a different trend between
> recipes. The recipes did not differ (Tukey-adjusted p \> 0.27), and
> their differences were equivalent within 5 degrees (two one-sided
> tests, largest p \<0.001).

The rest of the methods paragraph is in the results too: `pr$settings`
keeps the degrees of freedom method, the adjustment, the level and the
package version.

## 8. The next trial

The variance components say what limits the precision, and so where more
work pays:

``` r

vc <- varcomp(fm)
vc
```

| Component        | Estimate |    SE | 2.5 % | 97.5 % |
|:-----------------|---------:|------:|------:|-------:|
| recipe:replicate |     3.72 |  1.94 |  1.66 |  14.64 |
| replicate        |    38.12 | 15.32 | 19.77 | 101.86 |
| Residual         |    20.47 |  2.00 | 17.06 |  25.03 |

Limits of the variances by the Satterthwaite method.

``` r

s2 <- setNames(vc$vcov, rownames(vc))
sed <- function(r, t = 6) sqrt(2*(s2[["recipe:replicate.(Intercept)"]]/r + s2[["residual"]]/(r*t)))
data.frame(replicates = c(6, 10, 15, 20), SED_recipe = round(sapply(c(6, 10, 15, 20), sed), 2))
```

    ##   replicates SED_recipe
    ## 1          6       1.54
    ## 2         10       1.19
    ## 3         15       0.98
    ## 4         20       0.84

With 15 replicates this is the SED of the analysis above (0.98). The
replicates themselves vary most, and blocking has removed that variation
from every comparison: that is what the design was for.

## The report as a file

Put the calls above in an R Markdown file, and the tables, equations and
figures are written in the form of the output (HTML, Word or PDF):

    ---
    title: "Baking temperature and recipe of chocolate cakes"
    output: word_document
    ---

    ```{r, echo = FALSE}
    library(predictmeans)
    pm_publish(pt)
    ```

[`vignette("predictmeans")`](https://dongwenluo.github.io/predictmeans/articles/predictmeans.md)
shows the labels, notes and widths that can be changed, and [Which call
answers my
question](https://dongwenluo.github.io/predictmeans/articles/overview.html#which-call-answers-my-question)
lists the calls for other questions.
