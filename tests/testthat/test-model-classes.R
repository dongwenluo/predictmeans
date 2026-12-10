## The conformance matrix (helper-conformance.R; dev/review-classes-2.md, Step D): every main function on every
## model class, native or through emmeans. A function either works, or refuses the class with a message that names
## what it handles (pm_conf_refused). Added 2026-11-17 for 13 classes, a matrix of 27 classes since 2026-12-01.
test_that("every main function works on every model class, or refuses it with a clear message", {
  skip_on_cran()
  q <- function(e) suppressWarnings(suppressMessages(e))
  mods <- pm_conf_fits()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (f in names(pm_conf_functions)) for (nm in names(mods)) {
    r <- tryCatch(q(utils::capture.output(pm_conf_functions[[f]](mods[[nm]]))), error = function(e) e)
    key <- paste(f, nm, sep = ":")
    msg <- pm_conf_expect(f, nm)
    if (!is.na(msg)) {
      expect_s3_class(r, "error")
      if (inherits(r, "error")) expect_match(conditionMessage(r), msg, label = key)
    } else {
      expect_false(inherits(r, "error"), label = paste(key, if (inherits(r, "error")) conditionMessage(r)))
    }
  }
})

## Outside reference: the means and SEs of every class emmeans supports equal emmeans' (1e-6; the 2% mixed-model
## rule for mixed models, whose df and SE adjustments differ by design). df are not compared: predictmeans' df
## methods differ from emmeans' by design (inner-outer for GLMMs, z for survreg, KR for lme/gls).
test_that("means and pairwise differences equal emmeans for every class it supports", {
  skip_on_cran()
  skip_if_not_installed("emmeans")
  q <- function(e) suppressWarnings(suppressMessages(e))
  mods <- pm_conf_fits()
  for (nm in names(mods)) {
    k <- pm_conf_classes[[nm]]
    if (!is.null(k$ref) && is.na(k$ref)) next
    tol <- if (isTRUE(k$mixed)) 0.02 else 1e-6
    p <- q(predictmeans(mods[[nm]], "A", adj = "none"))
    e <- q(if (is.null(k$emm)) emmeans::emmeans(mods[[nm]], ~ A, data = d) else
      emmeans::emmeans(mods[[nm]], ~ A, mode = k$emm, data = d))
    es <- summary(e)
    pr <- summary(emmeans::contrast(e, "pairwise", reverse = TRUE))
    pa <- p$pairs[order(p$pairs$level2, p$pairs$level1), ]           # (a2-a1, a3-a1, a3-a2: emmeans' order)
    expect_equal(pa$estimate, pr$estimate, tolerance = tol, label = paste(nm, "differences"))
    expect_equal(pa$std.error, pr$SE, tolerance = tol, label = paste(nm, "SEs of the differences"))
    if (is.null(k$ref) || k$ref == "means") {
      expect_equal(p$means$estimate, es$emmean, tolerance = tol, label = paste(nm, "means"))
      expect_equal(p$means$std.error, es$SE, tolerance = tol, label = paste(nm, "SEs"))
    }
  }
})

test_that("a new class's coefficients are matched to the design by name, or the call stops", {
  # an empty cell aliases A2:B2; the made-up class lists its coefficients in
  # reverse order, the aliased one as NA (as lm() does)
  d <- expand.grid(A = factor(1:3), B = factor(1:2), r = 1:4)
  d <- d[!(d$A == "2" & d$B == "2"), ]
  d$y <- c(10, 12, 15)[d$A] + 2 * (d$B == "2") + sin(seq_len(nrow(d)))
  fl <- lm(y ~ A * B, d)
  rev_fit <- structure(list(fit = fl, call = quote(lm(y ~ A * B, d))), class = "pm_revmodel")
  registerS3method("coef", "pm_revmodel", function(object, ...) rev(coef(object$fit)))
  registerS3method("vcov", "pm_revmodel", function(object, ...) { v <- vcov(object$fit); v[rev(rownames(v)), rev(colnames(v))] })
  registerS3method("terms", "pm_revmodel", function(x, ...) terms(x$fit))
  registerS3method("df.residual", "pm_revmodel", function(object, ...) object$fit$df.residual)
  registerS3method("model.frame", "pm_revmodel", function(formula, ...) model.frame(formula$fit))
  q <- function(e) suppressWarnings(suppressMessages(e))
  a <- q(predictmeans(rev_fit, "A:B", adj = "none", data = d))
  b <- q(predictmeans(fl, "A:B", adj = "none"))
  expect_equal(a$means$estimate, b$means$estimate, tolerance = 1e-10)
  expect_length(a$means$estimate, 5)
  expect_equal(a$means$std.error, b$means$std.error, tolerance = 1e-10)
  expect_equal(a$pairs$estimate, b$pairs$estimate, tolerance = 1e-10)
  # coefficient names that are not columns of the design: stop, never guess
  bad_fit <- structure(list(fit = fl, call = quote(lm(y ~ A * B, d))), class = "pm_badmodel")
  registerS3method("coef", "pm_badmodel", function(object, ...) { b <- coef(object$fit); names(b) <- paste0("b", seq_along(b)); b })
  registerS3method("vcov", "pm_badmodel", function(object, ...) { v <- vcov(object$fit); dimnames(v) <- list(paste0("b", 1:6), paste0("b", 1:6)); v })
  registerS3method("terms", "pm_badmodel", function(x, ...) terms(x$fit))
  registerS3method("df.residual", "pm_badmodel", function(object, ...) object$fit$df.residual)
  registerS3method("model.frame", "pm_badmodel", function(formula, ...) model.frame(formula$fit))
  expect_error(q(predictmeans(bad_fit, "A", data = d)), "b1, b2, b3, b4, b5, ... have no column in the design", fixed = TRUE)
})
