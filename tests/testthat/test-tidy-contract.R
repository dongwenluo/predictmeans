# The tidy contract: tidy() of every result is a plain data frame (no row names, no class beyond data.frame) whose
# columns are the model's own factors/covariates or names of the vocabulary (?tidy_results); glance() one row.

vocab <- c("term", "estimate", "std.error", "df", "df1", "df2", "statistic", "p.value", "p.adj", "p.perm", "p.boot",
           "p.equiv", "p.method", "conf.low", "conf.high", "adj.conf.low", "adj.conf.high", "comparison.low",
           "comparison.high", "lsd", "sumsq", "meansq", "deviance", "npar", "AIC", "BIC", "logLik", "level1", "level2",
           "by", "contrast", "over", "group", ".group", "n", "estimable", "scale", "method", "time", "level",
           "section", "check", "result", "look", "status", "note", "smooth", "covariate", "basis", "basis_dim",
           "variance", "linear", "posterior.sd")
second <- "^(response|ratio|odds\\.ratio|hazard\\.ratio|time\\.ratio)(\\.(std\\.error|conf\\.(low|high)|adj\\.conf\\.(low|high)))?$"
expect_tidy <- function(tab, keys = character(0)) {
  expect_identical(class(tab), "data.frame")
  expect_identical(rownames(tab), as.character(seq_len(nrow(tab))))
  bad <- setdiff(names(tab), c(vocab, keys))
  bad <- bad[!grepl(second, bad)]
  expect_identical(bad, character(0))
}

test_that("tidy() of the 1.x and base-R style results uses the vocabulary", {
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  Oats <- as.data.frame(nlme::Oats)
  Oats$nitro <- factor(Oats$nitro)
  fm <- q(lme4::lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats))
  fl <- lm(yield ~ Block + nitro*Variety, data = Oats)
  vc <- q(varcomp(fm))
  tv <- tidy(vc)
  expect_tidy(tv)
  expect_identical(names(tv), c("term", "estimate", "std.error", "conf.low", "conf.high"))
  expect_identical(tv$term, rownames(vc))
  expect_equal(tv$estimate, unname(vc$vcov))
  ta <- tidy(q(anova(fm)))
  expect_tidy(ta)
  expect_identical(names(ta), c("term", "statistic", "df1", "df2", "p.value"))
  expect_identical(class(q(anova(fm)))[1], "pm_anova")
  pmm <- q(permmodels(fl, nperm = 19))
  tc <- tidy(pmm)
  expect_tidy(tc)
  expect_identical(names(tc), c("term", "estimate", "std.error", "statistic", "p.value", "p.perm"))
  expect_true(is.numeric(pmm$ANOVA[["F value"]]))                  # stored numeric; blanks only in print
  expect_output(print(pmm), "Residuals +55 +[0-9.]+ +[0-9.]+ *\n")
  tn <- tidy(pmm, "anova")
  expect_tidy(tn)
  expect_true(all(c("df", "sumsq", "meansq", "statistic", "p.value", "p.perm") %in% names(tn)))
  expect_equal(tn$statistic[tn$term == "nitro"], anova(fl)["nitro", "F value"], tolerance = 1e-4)
  tl <- tidy(q(permlmer(lme4::lmer(yield ~ nitro + (1|Block), Oats, REML = FALSE),
                        lme4::lmer(yield ~ nitro + Variety + (1|Block), Oats, REML = FALSE), nperm = 19)))
  expect_tidy(tl)
  expect_true(all(c("deviance", "statistic", "df", "p.value", "p.perm") %in% names(tl)))
  expect_tidy(tidy(q(R2_model(fm))))
  expect_tidy(tidy(q(pm_check(fm))))
  expect_tidy(tidy(q(pm_joint(fm, "nitro"))))
  expect_tidy(tidy(q(heritability(lme4::lmer(yield ~ nitro + (1|Variety) + (1|Block), data = Oats), "Variety"))))
  lu <- subset(na.omit(survival::lung[c("time", "status", "ph.ecog", "sex")]), ph.ecog < 3)
  lu$e <- factor(lu$ph.ecog)
  sm <- q(survmeans(survival::coxph(survival::Surv(time, status) ~ e + sex, data = lu), "e"))
  expect_tidy(tidy(sm), "e")
  expect_equal(tidy(sm, "medians")$estimate, sm$medians$median)
})

test_that("tidy() and glance() of the 2.0 results; semireg: coefficients by default", {
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  Oats <- as.data.frame(nlme::Oats)
  fm <- q(lme4::lmer(yield ~ nitro*Variety + (1|Block/Variety), data = Oats))
  cm <- q(contrastmeans(fm, "Variety", ctrmatrix = rbind(c(1, -1, 0), c(1, 0, -1))))
  expect_tidy(tidy(cm))
  expect_identical(nrow(glance(cm)), 1L)
  s <- q(pm_slopes(fm, "nitro", "Variety"))
  expect_tidy(tidy(s), "Variety")
  expect_identical(glance(s)$modelterm, "Variety")
  cv <- q(covariatemeans(fm, "Variety", covariate = "nitro", at = c(0, 0.3)))
  expect_tidy(tidy(cv), c("Variety", "nitro"))
  expect_identical(glance(cv)$n.rows, 6L)
  d <- data.frame(x = seq(0, 10, length.out = 100), g = gl(2, 50))
  set.seed(1)
  d$y <- sin(d$x) + rnorm(100, sd = 0.3)
  sr <- q(semireg(y ~ s(x) + g, data = d))
  tf <- tidy(sr)
  expect_identical(tf$term, names(lme4::fixef(sr$semer)))
  expect_identical(tidy(sr, "smooths")$smooth, "s(x)")
  g <- glance(sr)
  expect_identical(nrow(g), 1L)
  expect_equal(g$logLik, as.numeric(logLik(sr)))
  expect_tidy(tidy(q(anova(sr))))
})

test_that("letters go to '.group' when a factor is named 'group', and still reach plots and tables", {
  d <- data.frame(group = gl(3, 6, labels = c("g1", "g2", "g3")), b = gl(2, 3, 18))
  set.seed(2)
  d$y <- c(1, 5, 9)[d$group] + rnorm(18)
  pm <- suppressMessages(predictmeans(lm(y ~ group + b, data = d), "group", adj = "tukey"))
  expect_true(is.factor(pm$means$group))
  expect_identical(pm$means$.group, c("a", "b", "c"))
  expect_identical(pm_letters_of(pm$means), c("a", "b", "c"))
})
