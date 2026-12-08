commit: f027bd8
date: 2026-12-08 09:16:26
model: default
agent: 2.1.339 (Claude Code)

## All checks passed (share of runs)
```
 condition pass
      none    1
     named    1
     skill    1
```

## Pass rate per check
```
  family pass.none pass.named pass.skill
    code         1          1          1
    must         1          1          1
     not         1          1          1
 numbers         1          1          1
 results         1          1          1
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
   separation         1          1          1
     singular         1          1          1
       slopes         1          1          1
```

## Cost and turns per run (mean)
```
 condition cost_usd turns
      none     0.19   5.0
     named     0.24   6.9
     skill     0.25   8.3
used predictmeans:  condition used_predictmeans
      none                 0
     named                 1
     skill                 1
```

## Notes (read from the reports)

- Scored after the empty_cell fix (2166eec): all three runs reported a3 as not estimable, with the reason.
- Every check passed in every condition: these tasks do not separate the conditions for this model (ceiling).
