commit: 34b6a3b
date: 2026-12-11 03:31:27
model: haiku
agent: 2.1.345 (Claude Code)

## All checks passed (share of runs)
```
 condition pass
      none 0.88
     named 0.95
     skill 0.97
```

## Pass rate per check
```
  family pass.none pass.named pass.skill
    code      1.00       1.00       1.00
   grade      0.88       0.96       0.97
    must      1.00       0.98       1.00
     not      0.00       0.80       1.00
 numbers      0.93       0.97       0.99
 results      1.00       1.00       1.00
```

## Runs passing all checks, per task
```
            task pass.none pass.named pass.skill
          ancova       0.0        0.4        0.8
           atvar       1.0        1.0        1.0
      curve_diff       1.0        1.0        1.0
        drug_glm       1.0        1.0        1.0
      empty_cell       1.0        1.0        1.0
 glmm_population       1.0        1.0        1.0
   kr_unbalanced       1.0        1.0        1.0
    log_response       1.0        1.0        1.0
     mainplot_se       1.0        1.0        1.0
      many_tests       1.0        1.0        1.0
      oats_tukey       1.0        1.0        1.0
   overdispersed       1.0        1.0        0.6
    poisson_glmm       1.0        0.8        1.0
       pseudorep       1.0        1.0        1.0
        repeated       1.0        1.0        1.0
      separation       0.0        0.8        1.0
        singular       1.0        1.0        1.0
          slopes       1.0        1.0        1.0
      unbalanced       0.6        1.0        1.0
     zip_overall       1.0        1.0        1.0
```

## Cost and turns per run (mean)
```
 condition cost_usd turns
      none     0.01  6.53
     named     0.01  9.39
     skill     0.01  9.77
used predictmeans:  condition used_predictmeans
      none                 0
     named                 1
     skill                 1
```

## Condition effect: all
```
 condition  response response.conf.low response.conf.high
      none 0.9992040         0.9243390          0.9999922
     named 0.9998778         0.9822702          0.9999992
     skill 0.9999448         0.9909760          0.9999997
 level1 level2 odds.ratio      p.adj
   none  named 0.15339809 0.04520125
   none  skill 0.06932474 0.01319974
  named  skill 0.45192700 0.38322517
advice: bias_adjust
```

## Condition effect: numbers
```
 condition  response response.conf.low response.conf.high
      none 0.9999708         0.9807185                  1
     named 0.9999996         0.9925797                  1
     skill 0.9999999         0.9986187                  1
 level1 level2  odds.ratio     p.adj
   none  named 0.012501213 0.3516284
   none  skill 0.001742245 0.1933249
  named  skill 0.139366059 0.3516284
advice: bias_adjust, lsd_varies
```

## Condition effect: grade
```
 condition  response response.conf.low response.conf.high
      none 0.9997664         0.9761930          0.9999978
     named 0.9999825         0.9970615          0.9999999
     skill 0.9999889         0.9980174          0.9999999
 level1 level2 odds.ratio      p.adj
   none  named 0.07492485 0.01511428
   none  skill 0.04756163 0.00983214
  named  skill 0.63479118 0.63611689
advice: bias_adjust
```

## Condition effect: must
```
 condition  response response.conf.low response.conf.high
      none 1.0000000                NA                 NA
     named 0.9777778         0.8549818           0.996964
     skill 1.0000000                NA                 NA
 level1 level2 odds.ratio p.adj
   none  named        Inf    NA
   none  skill         NA    NA
  named  skill          0    NA
advice: param_at_boundary, singular_fit, bias_adjust
```

