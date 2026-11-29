# semireg bases: block 4 of `dev/review-semireg-2.md` (design note, 2026-11-29)

Items J, O and K of the semireg review. Blocks 1–3 already did part of this work. This note records what is
done, what is left, and what is proposed for each item.

## 1. State

| Item | Plan (review-semireg-2) | State now |
|---|---|---|
| J | Allow rank-deficient user bases; keep the check against the fixed part | **Done in block 1.** `pm_user_basis_check()` (`R/semireg-smooth.R`) allows dependent columns and bases wider than the data; the fixed-part check stays. Test: `test-semireg-user.R`. |
| O | Structured user basis: named blocks, an explicit null space, `id` for shared variances, derivative functions | **Mostly covered.** Built-in `lvis` and `pspline2d` bases (several named blocks with their own variances, explicit null space; Genstat 24 reruns). `id` already shares one variance across smooths (block 1, A). Not available: a *user* basis made of several blocks; a null space given as a function; derivative functions. |
| K | Record the requested and fitted smooth terms (te → t2) | **Not done.** `te()` is fitted as `t2()` with a message; the fit's smooth table shows only `t2(...)`. |

## 2. Checks made for this note

- **Rank-deficient user basis:**
  - A basis with one extra column (b1 + b2) fits.
  - It matches `mgcv::gam()` with the same `bs = "user"` basis and REML to 2e-4 in the fitted values. Both are at the REML optimum; the gap is the optimisers.
  - The extra column is **not harmless**. The iid coefficients give the curve the covariance σ²(BB' + cc'), so the penalty changes. The fitted values moved by 0.002 against the basis without it.
  - The fit is defined, but it is a different model; mgcv behaves the same. The help should say this.
- **Wrong advice in the fixed-part check (a bug):** a straight-line column in a rank-deficient basis is reported as "the constant", with the remedy `null = "none"`, which does not help. The test compares `rank(cbind(1, B))` with `ncol(B) + 1`; with dependent columns it must compare with `rank(B) + 1`.

## 3. Proposal (one step per message; each with tests, NEWS, O16)

1. **J, finish.**
   - Fix the check above, so the message names the column that is really in the span.
   - Add one line to `?semireg` (bs = "user"): dependent columns are allowed, but they change the penalty.
   - Add a reference test against `mgcv::gam()` with the same user basis (fitted values and residual variance, to 1e-3).
2. **K.**
   - Keep the requested term in the smooth's record (`fit$smooths`) and show it in `print(fit)` and `tidy(fit)` as `requested` beside `term`, e.g. `te(x, z)` beside `t2(x, z)`.
   - The message stays.
   - Test: a `te()` fit records both terms; a `t2()` fit has `requested` equal to `term`.
3. **O, multi-block user basis (optional).** `xt = list(basis = function(x) list(a = Ba, b = Bb))`:
   - Each named matrix becomes its own random block with its own variance, named `<smooth>_<name>`, as the pspline components are now.
   - Prediction, derivatives and `semipred(sm_term =)` work per block through the existing maps.
   - Reference: the same model built from two separate `bs = "user"` smooths, which must agree to 1e-8.
   - Do this only if the maintainer has a use. The built-in `lvis` and `pspline2d` bases cover the spatial cases that motivated O.
4. **Not proposed:**
   - **A null space given as a function** (e.g. `log(x)` columns). The fixed part is written as formula terms, which `Kmatrix()`, the reference grid and `anova()` use. Arbitrary columns would need derived data columns in every front end, and that is too much risk for the gain. `null = "linear"/"constant"/"none"`, plus fixed terms written in the formula (`y ~ log(x) + s(x, bs = "user", xt = list(basis = f, null = "none"))`), already give any fixed part.
   - **Derivative functions.** `semipred(deriv =)` differences the whole design, accurate to 1e-8 for smooth bases (checked against `ZOSull(drv =)`). The only gain would be for bases defined only at the data points (grid lookups), and there a slope has no meaning.

Then the block ends with the Rule no. 1 review (high effort if step 3 is done, else medium: steps 1–2 are a check fix
and a record), R CMD check, the pkgdown index check and one pull request.

## Questions for an outside check

1. Check: does adding a column that is a linear combination of the others change the fitted curve of an iid random-effect (ridge) penalty? (Expected: yes.)
2. Check: can every fixed part a user needs be written as formula terms beside `s(x, bs = "user", xt = list(null = "none"))`?
3. Check: does `mgcv::te()` have overlapping penalties that independent Gaussian random effects cannot represent, while `t2()` does not?
4. Check: with REML, do a smooth's random-effect fit in lme4 and `mgcv::gam()` with the same basis and penalty reach the same optimum?
5. Check: is a central difference with step h of a cubic B-spline design accurate to O(h^2) for slopes between its knots (so a small h gives about 1e-8)?

## Done (2026-11-29)

Step 1 (J) and step 2 (K) done. After the block's Rule no. 1 review:
- K keeps the smooth table in one layout and holds the requested terms in `attr(tidy(fit), "requested")`, with the call fitted (`t2(x, z, k = 4, by = f)`).
- The span message names "a linear function of x; the constant is not".
- The gam reference shares predictmeans' basis constructor, so a direct REML fit is added as a second reference at 1e-6. Step 3 not done (the maintainer has no use for it); step 4 items stay out.
