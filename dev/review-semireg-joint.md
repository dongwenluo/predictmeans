# semireg block 5: joint tests of smooth components, and speed (design note, 2026-11-29)

Block 5 of `dev/review-semireg-2.md`: "Joint tests of several smooth components (`anova.semireg` with a set of
blocks). Covariance solves restricted to the needed rows (benchmarks first)."

## 1. Joint tests of several smooth components

**Now.** `anova(fit)` tests each smooth block on its own: a refit without the block, a likelihood ratio, and a
p-value from the variance-component engine (`pm_vc_test()`, `R/vc-test.R`):
- the exact restricted LRT for one variance of an `lmer` REML fit;
- otherwise a 50:50 mixture of chi-squares, or the parametric bootstrap on request.

Several smooths split into blocks, each with its own variance:
- `t2(x, z)`: the x, z and x:z parts;
- `lvis` and `pspline2d`: row, column and interaction components;
- `s(x, by = f)`: one block per level.

The question users ask is often about the whole term: is there any surface, any interaction, any difference
between the curves? No single-block row answers that, and several single-block rows at 0.05 do not make a test
at 0.05.

**Proposal.**
- **Rows:** `anova(fit)` adds one joint row for each smooth with more than one block, e.g. "t2(x,z): all 3
  blocks". A new argument `joint = list(name = c(blocks))` tests any other set (e.g. the interaction components of
  a `pspline2d`).
- **Statistic:** the LRT of the fit against the refit without all blocks of the set (`pm_sr_refit(drop = )`,
  already there).
- **Null distribution.** With k variances on the boundary, the LRT is a chi-bar-square mixture whose weights
  depend on the information matrix (Self and Liang 1987). They are binomial(k, 1/2) only when the components are
  orthogonal, and smooth blocks of one term are not. The candidates:
  1. binomial weights (fast; exact only for orthogonal blocks);
  2. the parametric bootstrap (`pm_vc_boot()`, already there for single rows; slow, exact up to Monte Carlo);
  3. mixture weights from the observed information of the variance parameters (the chi-bar-square weights for a
     cone, by simulation of the projection; fast, asymptotic).
- **Decision by simulation, as for the single-block tests** (`dev/sim-vc-test.R`):
  - size at 0.05 and power for `t2(x, z)`, `pspline2d` (5 components) and `s(x, by = f)` (3 levels);
  - gaussian and Poisson;
  - 500 data sets each.

  The default is the most reliable method on that evidence. The other methods stay available through
  `method =`, as in `varcomp(test = TRUE)`.

## 2. Speed

**Measured** (20 x 25 grid, `y ~ trt + s(col, row, bs = "pspline2d")`, 139 random columns):

| Part | Time |
|---|---|
| fit | 3.6 s (lme4's optimiser 2.2 s) |
| `semipred()` at 2 points | 4.6 s |
| of which the Satterthwaite df | 4.3 s |
| of which the numerical Hessian over the variance parameters (`pm_lmer_varpar()`, `numDeriv::hessian()`) | 4.2 s |
| covariance solves (`pm_sr_info()`) | 0.5 s |

The block's plan ("covariance solves restricted to the needed rows") targets the 0.5 s. The cost is in the
numerical derivatives.

**Proposal.**
- Compute the Hessian of the REML deviance in the variance parameters analytically.
  - The package already has the observed information of an `lmer` fit's variance parameters for Kenward-Roger
    (`pm_vcov_kr()`, `R/kr.R`: y'P G_r P G_s P y - tr(P G_r P G_s)/2).
  - First check, before any change: does it equal the numerical Hessian, mapped to the same parameters, to 1e-6
    on smooth fits (one block, several blocks, wide bases, weights)?
  - If so, Satterthwaite uses it, with `numDeriv` kept as the fallback. The df stay the same and the time falls.
  - Benchmarks before and after go into `dev/benchmarks.R`.
- Leave the restricted covariance solves until a benchmark shows them to matter.
- Large grids: the KR information uses n x n matrices.
  - Its cost and memory need measuring on a 30 x 40 grid (n = 1200).
  - If too large, the information can be formed from the sparse q x q system (Z'WZ + Lambda^-2 forms) instead.

## 3. Steps (one per message; each with tests, NEWS, O16)

1. Joint rows in `anova.semireg()` (statistic, interface, the three null distributions behind `method =`).
2. The size and power simulation; choose the default; record it in the help and in `dev/`.
3. The analytic Hessian: compare with the numerical one, then use it for Satterthwaite (benchmarks).
4. The block's Rule no. 1 review (high effort), then R CMD check and one pull request with block 4.

## Questions for an outside check

1. Check: when k variance components of a linear mixed model are tested at the boundary together, are the
   chi-bar-square weights binomial(k, 1/2) only when their information matrix is diagonal?
2. Check: does testing each of several smooth blocks at 0.05 give a familywise level above 0.05 for "is there
   any smooth effect"?
3. Check: is the parametric bootstrap of the LRT for variance components consistent when the true variances are
   on the boundary?
4. Check: does the observed information of REML variance parameters, y'P G_r P G_s P y - tr(P G_r P G_s)/2,
   equal the Hessian of half the REML deviance in the same parameters?
5. Check: is the Satterthwaite df unchanged when the Hessian of the deviance is replaced by an exact one at the
   same parameter values?

## Done (2026-11-29)

- Step 1: joint rows in `anova.semireg()` (`joint =`, `joint_method = c("mixture", "bootstrap")`).
- Step 2 (`dev/sim-semireg-joint.R`, results in its header): the binomial mixture never rejected above the level
  (0.4-2.6% at 5%), conservative most for Poisson fits, whose Laplace ML fits put the curves at their straight lines
  in 48-92% of null data sets (as `gam(method = "ML")`). The bootstrap held its level (4-7%) with a little more power
  (0.92 against 0.87). The mixture stays the default; advice `joint_mixture` points to the bootstrap when a mixture
  p is in (0.05, 0.2] (a mixture p of 0.1-0.2 was the 5% point of the gaussian fits). Information-based weights
  were not added: they would not change the Poisson shrinkage, the main source of conservatism.
- Step 3: exact Hessian and Jacobian (`pm_lmer_varpar_exact()`), equal to numDeriv to 1e-6; 3.7 s -> 0.09 s.
- Rule no. 1 review (2026-11-30): 12 findings, all fixed (dev/NEWS-2.0-development.md). The exact path is now used
  only where it is cheaper than numDeriv (lme4's factor L at least 5% filled, or q <= 200); the advice range comes
  from the simulated 5% points (gaussian 0.1-0.2, Poisson 0.2-0.6).
