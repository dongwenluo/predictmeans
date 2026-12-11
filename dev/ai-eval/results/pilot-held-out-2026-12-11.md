# Pilots of harder held-out tasks, 2026-12-11

Aim: tasks that about half of the runs fail with either skill version, so that versions can be told apart.
Claude Code 2.1.345, `model=haiku`, condition `skill`, old skill (before `f8a07aa`) and new skill, graded.

| task | trap | old | new |
|---|---|---|---|
| post_covariate | covariate measured after treatment | 10/10 | 10/10 |
| reused_labels (with the nesting hint) | plot 1-4 in every block | 10/10 | 10/10 |
| arithmetic_mean | log analysis, arithmetic means needed | 10/10 | 10/10 |
| split_split | three error strata | 10/10 | 10/10 |
| ratio_unequal | ratio CI with unequal variances | 10/10 | 9/10 |
| pen_units | treatment on pens, shown only in the data | 6/6 | 6/6 |
| reused_labels (hint removed) | as above, structure only in the data | 6/6 | 6/6 |
| unequal_var | pooled Tukey with one wild group | 6/6 | 6/6 |
| censored | medians with censoring | 6/6 | 6/6 |

All but one of 148 runs passed. With either skill, Haiku handles textbook design and distribution traps,
even when the structure shows only in the data. Such tasks cannot rank skill versions; what the skill adds is
more likely in the use of predictmeans itself and in long tasks. Scores: `pilot-hard*-{old,new}-2026-12-11.csv`.
