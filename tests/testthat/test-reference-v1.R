test_that("results match predictmeans 1.1.1 for everything 1.1.1 supported", {
  skip_on_cran()
  skip_if_not_installed("HRW")
  skip_if_not_installed("glmmTMB")      # (reference_cases() fits glmmTMB models)
  ref <- readRDS(test_path("_data", "reference-v1.1.1.rds"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  # (1.1.1's letters are uppercase; lowercase is the default since 2.0.1)
  op <- options(predictmeans.letters = "upper")
  on.exit(options(op), add = TRUE)
  new <- reference_cases()
  expect_setequal(names(new), names(ref))
  # Cases where 1.1.1 itself stopped with an error have nothing to reproduce;
  # their fixes are tested in test-fixes.R.
  failed_in_ref <- vapply(ref, function(r) is.character(r) && length(r) == 1 && grepl("^ERROR", r), logical(1))
  expect_identical(names(ref)[failed_in_ref], c("r2_lmer_od", "r2_tmb"))
  # 1.1.1 refitted this lme model on nlme::Oats instead of the local copy
  # (bug B12), so its frozen result is wrong; see test-fixes.R.
  wrong_in_ref <- "perm_lme"
  # Results from iterative mixed-model fits (lme4, nlme, glmmTMB, permutation
  # refits) depend on those packages' optimizers, which change between
  # versions (e.g. lme4 2.x moves a glmer SE by 0.5%, which moves a
  # confidence limit near zero by 1.4% of the vector); they are compared to
  # 2%. Everything else (lm, glm, K matrices) must match to 1e-6.
  mixed <- grepl("lmer|lme_|_lme|glmer|clin|tmb|miss_lmer|atp|semi|perm|r2_|varcomp|contr_", names(ref)) &
    !grepl("_K($|_)", names(ref)) & !grepl("^perm_lm", names(ref))
  names(mixed) <- names(ref)
  # Since 2.0 permmodels() whitens mixed-model residuals with an
  # order-invariant square root instead of the Cholesky factor (NEWS), so the
  # permutation p-values and refits of these cases differ from 1.1.1; their
  # other parts (estimates, SEs, ANOVA tables) are still compared.
  rewhitened <- c("perm_lmer", "perm_lmer_III")
  strip_perm <- function(x) {
    # (since 2.0 the result also has the notes print() shows under its tables, and the permuted statistics 'dist')
    x <- x[setdiff(names(x), c("permlist", "notes", "dist"))]
    lapply(x, function(tab) tab[, setdiff(colnames(tab), "Perm_p_value"), drop = FALSE])
  }
  # Since 2.0 contrastmeans() tables also have confidence limits; the 1.1.1
  # columns are compared.
  strip_ci <- function(x) {
    if (is.list(x) && !is.null(x[["The t tests of the specified contrasts"]])) {
      tab <- x[["The t tests of the specified contrasts"]]
      x[["The t tests of the specified contrasts"]] <-
        structure(tab[, setdiff(colnames(tab), c("lower.CL", "upper.CL")), drop = FALSE], Note = attr(tab, "Note"))
    }
    x
  }
  # Since 2.0 Type III tests do not depend on the contrasts (sum-to-zero
  # coding, as SAS Type 3); 1.1.1 tested each main effect at the first level
  # of the other factors under treatment contrasts (test-anova.R). The
  # interaction is the same either way.
  type3 <- "perm_lmer_III"
  # Since 2.0 varcomp() has one layout for every class and Satterthwaite's
  # intervals (1.1.1: profile intervals for lmer, nlme's for lme, a matrix for
  # lme); the estimates and SEs are compared.
  vc_cases <- c("varcomp_lmer", "varcomp_lme")
  vc_core <- function(x) { x <- as.matrix(x); unname(cbind(as.numeric(x[, 1]), as.numeric(x[, 2]))) }
  # Since 2.0 the printed LSDs take the critical value that goes with 'adj'
  # and say so in a note; 1.1.1 used t for every method but bonferroni (and
  # for bonferroni with 'atvar' all the pairs). They are equal for the
  # step-wise methods; for the others they must be one multiple of 1.1.1's
  # (the rule itself is tested in test-stages.R).
  lsd_core <- function(a, b, nm) {
    if (!is.list(a) || is.null(a$LSD) || is.null(attr(a$LSD, "Note")) || !is.null(attr(b$LSD, "Note"))) return(a)
    adjusted <- !grepl("not adjusted", attr(a$LSD, "Note"))
    attr(a$LSD, "Note") <- NULL
    if (adjusted) {
      ratio <- as.vector(a$LSD)/as.vector(b$LSD)
      expect_true(all(abs(ratio/ratio[1] - 1) < 1e-4), label = paste(nm, "LSDs a multiple of 1.1.1's"))
      a$LSD <- b$LSD
      if (!is.null(b[["Pairwise LSDs"]])) a[["Pairwise LSDs"]] <- b[["Pairwise LSDs"]]
    }
    a
  }
  for (nm in setdiff(names(ref)[!failed_in_ref], wrong_in_ref)) {
    a <- strip_ci(new[[nm]]); b <- ref[[nm]]
    a <- lsd_core(a, b, nm)
    # 2.0 predictmeans() review (NEWS): the 'Pairwise LSDs' matrix is no
    # longer printed (pairs$lsd); the LSD says whether it is one value
    # (attr 'equal'); with atvar the LSD is that of the pairs within each
    # level of atvar (attr 'Within levels of atvar'), not of all pairs; with
    # a permlist the limits of the means are the model's t limits at
    # conf_level, not mean +- 2 SE. The rest of these results is compared.
    if (is.list(a) && !is.null(a$LSD)) {
      a[["Pairwise LSDs"]] <- b[["Pairwise LSDs"]] <- NULL
      # (2.0 names the p-value matrices by the levels of atvar)
      if (is.list(a$p_valueMatrix) && is.null(names(b$p_valueMatrix))) names(a$p_valueMatrix) <- NULL
      attr(a$LSD, "equal") <- NULL
      if (!is.null(attr(a$LSD, "Within levels of atvar"))) a$LSD <- b$LSD
      # since 2.0.1 the LSDs are those of the pairs, each with its own df (Kenward-Roger, Satterthwaite;
      # test-atvar.R): 1.1.1 used one df for all the pairs
      if (length(attr(a$LSD, "Degree of freedom")) > 1) a$LSD <- b$LSD
      if (!is.null(attr(b$LSD, "Degree of freedom"))) attr(b$LSD, "Degree of freedom") <- unname(attr(b$LSD, "Degree of freedom"))
    }
    if (nm == "perm_pm_lmer") {
      for (x in c("a", "b")) {
        tb <- get(x)$mean_table$Table
        if (!is.null(tb)) { tb <- tb[, !grepl("^(LL|UL)\\(", names(tb)), drop = FALSE]
          y <- get(x); y$mean_table$Table <- tb; assign(x, y) }
      }
    }
    if (nm %in% rewhitened) { a <- strip_perm(a); b <- strip_perm(b) }
    # Since 2.0 semipred(contr = ) also has indicator columns and the
    # significant ranges; the 1.1.1 columns are compared.
    if (nm == "semi_2_contr") {
      a <- a[setdiff(names(a), c("includes0", "significant"))]
      attr(a, "significant") <- NULL
    }
    # Since 2.0 semipred() limits of gaussian fits are t limits with
    # Satterthwaite df (column df); 1.1.1's normal limits (level 0.1 in
    # these cases) are rebuilt from the SE, the rest is compared as it is.
    if (grepl("^semi_", nm) && is.data.frame(a) && !is.null(a$df)) {
      se <- if (!is.null(a$SE)) a$SE else a$SE_contr
      a$LL <- a$areaPerMzloty - qnorm(0.95)*se
      a$UL <- a$areaPerMzloty + qnorm(0.95)*se
      a$df <- NULL
    }
    if (nm %in% vc_cases) { a <- vc_core(a); b <- vc_core(b) }
    # (since 2.0.1.9000 permlmer() keeps its permuted statistics for autoplot(): class pm_permlmer, attr perm_dist)
    if (inherits(a, "pm_permlmer")) { class(a) <- setdiff(class(a), "pm_permlmer"); attr(a, "perm_dist") <- NULL }
    if (nm %in% type3) {
      a$ANOVA <- a$ANOVA[grepl(":", rownames(a$ANOVA)), , drop = FALSE]
      b$ANOVA <- b$ANOVA[grepl(":", rownames(b$ANOVA)), , drop = FALSE]
    }
    expect_equal(clean_reference(a), clean_reference(b),
                 tolerance = if (mixed[[nm]]) 2e-2 else 1e-6, label = nm)
  }
})
