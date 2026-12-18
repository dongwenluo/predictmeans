# with a permlist the limits of the means are the model's t limits at conf_level (not +- 2 SE)

    Code
      print(summary(predictmeans(fm, "nitro", permlist = pl)))
    Output
      Predicted means for 'nitro' (lm model; df: permutation)
      Confidence limits: 95% (the model's t limits of each mean; the permutation tests are of the comparisons)
      
       nitro estimate std.error df conf.low conf.high group
           0    79.39     3.767 NA    71.86     86.92     a
         0.2    98.89     3.767 NA    91.36    106.42     a
         0.4   114.22     3.767 NA   106.69    121.75     a
         0.6   123.39     3.767 NA   115.86    130.92     a
      
      6 pairwise comparisons; 0 with p < 0.05.
        contrast estimate std.error df statistic p.value p.adj conf.low conf.high
         0 - 0.2  -19.500     5.327 NA    -3.661    0.05  0.05   -29.72    -9.276
         0 - 0.4  -34.833     5.327 NA    -6.539    0.05  0.05   -41.90   -27.768
       0.2 - 0.4  -15.333     5.327 NA    -2.878    0.05  0.05   -23.18    -7.485
         0 - 0.6  -44.000     5.327 NA    -8.260    0.05  0.05   -52.65   -35.350
       0.2 - 0.6  -24.500     5.327 NA    -4.599    0.05  0.05   -32.24   -16.759
       0.4 - 0.6   -9.167     5.327 NA    -1.721     0.1   0.1   -20.14     1.802
      
      SED: 5.327 (equal for all pairs)
      LSD (5%): min 7.066, mean 8.75, max 10.97 (they differ: use each pair's p-value or LSD)
      p-values: permutation (19 permutations), not adjusted.
      Means sharing a letter: no difference detected at the 5% level (not evidence that they are equal).
      Comparison intervals: mean +/- 1.161 SE (75.5% intervals); means differ at the 5% level when these do not overlap (the SEDs differ: 1 of 6 pairs are judged differently by their own test). The 95% confidence limits are not for comparing means.
      
      Advice:
      i 6 pairs tested without adjustment: some will be significant by chance. If
        they are a family, use adj = "holm" (any design) or "tukey"/"mvt" (all
        pairs).

