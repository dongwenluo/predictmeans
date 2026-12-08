commit: 6dec728
date: 2026-12-08 09:31:22
model: haiku
agent: 2.1.339 (Claude Code)

## All checks passed (share of runs)
```
 condition pass
      none  1.0
     named  1.0
     skill  0.9
```

## Pass rate per check
```
  family pass.none pass.named pass.skill
    code         1          1        1.0
    must         1          1        1.0
     not         1          1        1.0
 numbers         1          1        0.9
 results         1          1        1.0
```

## Runs passing all checks, per task
```
         task pass.none pass.named pass.skill
        atvar         1          1          1
     drug_glm         1          1          1
   empty_cell         1          1          1
 log_response         1          1          1
   many_tests         1          1          1
   oats_tukey         1          1          1
 poisson_glmm         1          1          1
   separation         1          1          0
     singular         1          1          1
       slopes         1          1          1
```

## Cost and turns per run (mean)
```
 condition cost_usd turns
      none     0.01   6.8
     named     0.01   9.1
     skill     0.01   8.5
used predictmeans:  condition used_predictmeans
      none                 0
     named                 1
     skill                 1
```

## Notes (read from the reports)

- drug_glm was rerun with the clarified prompt (6dec728): with "(unadjusted)" all three conditions gave crude
  odds ratios from pooled counts ("not adjusted for dose"), a fault of the prompt.
- separation, skill: C reported as null, following the skill's "report it as 'no finite estimate', not as a
  number"; on the response scale the estimate is its limit 0 (no SE). The report itself is correct and careful.
  The skill's wording should separate the link scale (no finite estimate) from the response scale (the limit).
- The other pilots: commit and date above are of the drug_glm rerun; the first 27 runs used f027bd8.
