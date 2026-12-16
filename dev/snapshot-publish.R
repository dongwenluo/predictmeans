## Snapshot of pm_publish() tables, for refactors that must not change output (dev/review-equations.md, part B).
## Each table: its model (rows, cols, cells, notes) and its text, LaTeX and Markdown views.
##   Rscript dev/snapshot-publish.R before.rds        (source of the working tree, loaded with pkgload)
##   ... after the change:  Rscript dev/snapshot-publish.R after.rds
##   all.equal(readRDS("before.rds"), readRDS("after.rds"), tolerance = 0)
out <- commandArgs(TRUE)[1]
stopifnot(!is.na(out))
suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(1)
oats <- as.data.frame(nlme::Oats)
oats$nitro <- factor(oats$nitro)
oats$Block <- factor(oats$Block, ordered = FALSE)
fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = oats)
fl <- lm(yield ~ nitro * Variety + Block, data = oats)
g <- glm(count ~ spray, family = poisson, data = InsectSprays)
gb <- glm(cbind(ncases, ncontrols) ~ agegp + alcgp, data = esoph, family = binomial)
d <- data.frame(x = rep(1:10, 3), z = stats::runif(30), f = factor(rep(c("a", "b", "c"), each = 10)))
d$y <- 1 + as.integer(d$f) * d$x + d$z + stats::rnorm(30)
d$pos <- exp(d$y / 10)
fz <- lm(y ~ f * x + z, data = d)
fe <- lm(yield ~ nitro * Variety, data = oats[!(oats$nitro == "0.6" & oats$Variety == "Victory"), ])
po <- MASS::polr(Sat ~ Infl + Type, weights = Freq, data = MASS::housing, Hess = TRUE)
data(Dialyzer, package = "nlme")
sr <- semireg(rate ~ s(pressure, by = QB, bs = "os", k = 4) + (pressure | Subject), data = Dialyzer)
q <- function(e) suppressWarnings(suppressMessages(e))
tabs <- q(list(
  one = pm_publish(predictmeans(fm, "nitro", adj = "tukey")),
  wide = pm_publish(predictmeans(fm, "nitro:Variety", adj = "tukey")),
  nested = pm_publish(predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "tukey")),
  long = pm_publish(predictmeans(fm, "nitro:Variety", adj = "tukey"), layout = "long", digits = 1),
  pairs = pm_publish(predictmeans(fl, "nitro", adj = "tukey"), table = "pairs"),
  pairs_atvar = pm_publish(predictmeans(fl, "nitro:Variety", atvar = "Variety", adj = "holm"), table = "pairs"),
  glm_means = pm_publish(predictmeans(g, "spray", adj = "tukey")),
  glm_pairs = pm_publish(predictmeans(g, "spray", adj = "tukey"), table = "pairs"),
  logy = pm_publish(predictmeans(lm(log(pos) ~ f, data = d), "f", bias_adjust = TRUE)),
  cov = pm_publish(predictmeans(fz, "f")),
  empty = pm_publish(predictmeans(fe, "nitro:Variety")),
  probs = pm_publish(predictmeans(po, "Infl", mean_type = "prob"), table = "probs"),
  contrast = pm_publish(contrastmeans(fl, "nitro", ctrmatrix = rbind(lin = c(-3, -1, 1, 3), c0 = c(-3, 1, 1, 1) / 3),
                                      adj = "holm")),
  contrast_glm = pm_publish(contrastmeans(gb, "agegp", ctrmatrix = rbind(a = c(-1, 1, 0, 0, 0, 0)))),
  curves = pm_publish(covariatemeans(fz, "f", "x", at = c(2, 5, 8))),
  curve_pairs = pm_publish(covariatemeans(fz, "f", "x", at = c(2, 8), contr = c("a", "b")), table = "pairs"),
  curve_slopes = pm_publish(semipred(sr, "QB", "pressure", deriv = 1), "slopes",
                            at = unique(semipred(sr, "QB", "pressure", deriv = 1)$slopes$pressure)[c(1, 10)]),
  anova_lm = pm_publish(anova(fl)),
  anova_lmer = pm_publish(anova(fm)),
  anova_sr_fixed = pm_publish(anova(sr)),
  anova_sr_smooth = pm_publish(anova(sr), "smooth"),
  varcomp = pm_publish(varcomp(fm)),
  varcomp_test = pm_publish(varcomp(fm, test = TRUE)),
  styled = pm_publish_note(pm_publish_header(pm_publish_digits(pm_publish(predictmeans(fm, "nitro", adj = "tukey"),
                                                                          caption = "Yield"), p.value = 4),
                                             est = "Mean yield"), "A user note."),
  merged = pm_publish_merge(list(A = pm_publish(predictmeans(fl, "nitro")), B = pm_publish(predictmeans(fm, "nitro")))),
  stacked = pm_publish_stack(list(A = pm_publish(predictmeans(fl, "nitro")), B = pm_publish(predictmeans(fm, "nitro")))),
  slopes = pm_publish(pm_slopes(fz, "x", "f")),
  slope_pairs = pm_publish(pm_slopes(fz, "x", "f", adj = "tukey"), "pairs"),
  ranef = pm_publish(se_ranef(fm)),
  ranef_pred = pm_publish(se_ranef(lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy), predict = TRUE)),
  joint = pm_publish(pm_joint(fm, "nitro:Variety", by = "Variety")),
  perm_anova = pm_publish(permmodels(fl, nperm = 19, ncore = 1, seed = 1)),
  perm_coef = pm_publish(permmodels(fl, nperm = 19, ncore = 1, seed = 1), "coefficients")
))
views <- lapply(tabs, function(t) list(
  model = t[c("rows", "head", "cols", "cells", "digits", "notes", "note_values", "caption", "type", "styling")],
  text = format(t), latex = format(t, "latex"), markdown = format(t, "markdown"),
  column = format(t, letters = "column", ci = "joined")))
views$inline <- pm_inline(tabs$one, "0.6")
saveRDS(views, out)
cat(length(tabs), "tables saved to", out, "\n")
