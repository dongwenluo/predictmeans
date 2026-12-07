## SAS reference for semireg()/semipred(): writes dev/sas/semireg-reference.sas (data inline) and
## dev/sas/semireg-reference-predictmeans.csv (the values to compare).
##
## A semireg fit is a mixed model with known design: the fixed columns X and, per smooth block, basis columns Z
## with iid random coefficients and one variance. PROC MIXED / GLIMMIX refit exactly that model from the exported
## columns (RANDOM z1-zq / TYPE=TOEP(1): iid, one variance per block), and ESTIMATE statements with the rows of
## semipred()'s design (fixed | random coefficients) give the curves and the difference of two curves.
## Expected agreement: variance components; curve estimates and SEs (conditional on the variances,
## unconditional = FALSE); gaussian df by Satterthwaite (semipred: smooth variances held, DDFM=SATTERTHWAITE
## frees them: df may differ, estimates and SEs must not). Poisson by Laplace (lme4 = GLIMMIX METHOD=LAPLACE).
##
## Usage, from the package root: Rscript dev/semireg-sas-export.R
pkgload::load_all(".", quiet = TRUE)
options(warnPartialMatchDollar = FALSE)

## the model's columns: X (kept fixed columns), Z per block, and the design rows of the curves
export_fit <- function(fit, modelterm, covariate, at, contr_rows = NULL) {
  s <- fit$semer
  X <- as.matrix(lme4::getME(s, "X"))
  Z <- as.matrix(lme4::getME(s, "Z"))
  ci <- fit$Cov_ind
  nb <- ci[["beta"]]
  blocks <- names(ci)[-1]
  cols <- stats::setNames(lapply(seq_along(blocks), function(i) (ci[i] - nb + 1):(ci[i + 1] - nb)), blocks)
  sm <- intersect(blocks, names(fit$smooths$maps))
  pr <- semipred(fit, modelterm, covariate, at = at, unconditional = FALSE)
  ds <- pm_semi_design(fit, modelterm, covariate, at, NULL, fit$data)
  D <- as.matrix(ds$D_mx)
  list(X = X, Z = Z, cols = cols, sm = sm, other = setdiff(blocks, sm), D = D, pred = pr$pred_df,
       ds = ds, fit = fit)
}

sas_names <- function(e) {
  xn <- paste0("x", seq_len(ncol(e$X)))
  zn <- unlist(lapply(e$sm, function(b) paste0(gsub("[^A-Za-z0-9]", "", b), "_", seq_along(e$cols[[b]]))))
  list(x = xn, z = zn)
}

sas_program <- function(e, name, y, id, glimmix = FALSE, contr = NULL) {
  nm <- sas_names(e)
  zcols <- unlist(e$cols[e$sm])
  dat <- data.frame(y = y, id = as.integer(id), e$X, e$Z[, zcols, drop = FALSE])
  names(dat) <- c("y", "id", nm$x, nm$z)
  fmt <- function(v) formatC(v, digits = 12, format = "g")
  lines <- apply(dat, 1, function(r) paste(c(fmt(r[1]), r[2], fmt(r[-(1:2)])), collapse = " "))
  est <- function(lab, row) {
    fx <- row[seq_along(nm$x)]
    rz <- row[-seq_along(nm$x)]
    paste0("  ESTIMATE '", lab, "' ", paste(nm$x, fmt(fx), collapse = " "), " | ",
           paste(nm$z, fmt(rz), collapse = " "), if (glimmix) " / CL;" else " / CL;")
  }
  # the rows of D: fixed columns, then the smooth blocks in the order of nm$z
  labs <- do.call(paste, c(e$pred[setdiff(names(e$pred), c("SE", "SE_mu", "df", "y", "LL", "UL"))], sep = " "))
  rows <- lapply(seq_len(nrow(e$D)), function(i) e$D[i, ])
  ests <- c(mapply(est, labs, rows),
            if (!is.null(contr)) mapply(est, names(contr), contr))
  rnd <- c(vapply(e$sm, function(b) {
    z <- nm$z[startsWith(nm$z, paste0(gsub("[^A-Za-z0-9]", "", b), "_"))]
    paste0("  RANDOM ", paste(z, collapse = " "), " / TYPE=TOEP(1);   * block ", b, ": iid, one variance;")
  }, ""), "  RANDOM INTERCEPT / SUBJECT=id;")
  proc <- if (glimmix) c(paste0("PROC GLIMMIX DATA=", name, " METHOD=LAPLACE;"), "  CLASS id;",
                         paste0("  MODEL y = ", paste(nm$x, collapse = " "), " / NOINT DIST=POISSON LINK=LOG SOLUTION;"))
          else c(paste0("PROC MIXED DATA=", name, " METHOD=REML;"), "  CLASS id;",
                 paste0("  MODEL y = ", paste(nm$x, collapse = " "), " / NOINT SOLUTION DDFM=SATTERTHWAITE;"))
  c(paste0("DATA ", name, ";"), paste0("  INPUT y id ", paste(c(nm$x, nm$z), collapse = " "), ";"), "DATALINES;",
    lines, ";", "RUN;", "", paste0("ODS OUTPUT CovParms=", name, "_cov Estimates=", name, "_est;"), proc, rnd,
    ests, "RUN;", "",
    # printed in full precision (no file access needed: SAS Studio servers often refuse PROC EXPORT)
    paste0("PROC PRINT DATA=", name, "_cov NOOBS; FORMAT _NUMERIC_ BEST16.; TITLE 'covariance parameters ", name, "'; RUN;"),
    paste0("PROC PRINT DATA=", name, "_est NOOBS; FORMAT _NUMERIC_ BEST16.; TITLE 'estimates ", name, "'; RUN;"), "")
}

## 1. gaussian: a curve per level of A, random intercept per id
set.seed(812)
dg <- data.frame(x = runif(240, -2, 2), A = gl(2, 120, labels = c("a", "b")), id = gl(12, 20))
dg$y <- sin(dg$x) * (dg$A == "b") + 0.3 * dg$x + rnorm(12, 0, 0.3)[dg$id] + rnorm(240, sd = 0.3)
fg <- semireg(y ~ s(x, by = A, bs = "os", k = 6) + (1 | id), data = dg)
eg <- export_fit(fg, "A", "x", c(-1, 0, 1))
Dg <- eg$D
cg <- list(`b - a at x=-1` = Dg[4, ] - Dg[1, ], `b - a at x=0` = Dg[5, ] - Dg[2, ], `b - a at x=1` = Dg[6, ] - Dg[3, ])

## 2. Poisson, s(x, A:B) with no data for the cell a:v; every variance well above 0 (seed 1000 of a search: an
## example with variances at the boundary gives a flat likelihood on which SAS and lme4 stop at different places)
set.seed(1000)
d2 <- data.frame(x = runif(600, -2, 2), A = gl(2, 300, labels = c("a", "b")),
                 B = factor(sample(c("u", "v"), 600, TRUE)), id = gl(30, 20))
eta <- 1 + 0.8*sin(1.5*d2$x)*(d2$A == "b") + 0.8*cos(2*d2$x)*(d2$B == "v") + 0.6*sin(d2$x)*(d2$A == "a")*(d2$B == "u")
d2$y <- rpois(600, exp(eta + rnorm(30, 0, 0.3)[d2$id]))
d2 <- subset(d2, !(A == "a" & B == "v"))
fp <- suppressMessages(suppressWarnings(semireg(y ~ s(x, A:B, bs = "os", k = 6) + (1 | id), family = poisson, data = d2)))
ep <- suppressWarnings(export_fit(fp, "A:B", "x", c(-1, 0, 1)))
ep$pred <- ep$pred[!is.na(ep$pred$y), ]
ok <- stats::complete.cases(ep$D)
ep$D <- ep$D[ok, ]
lab <- paste(ep$pred$A, ep$pred$B)
Dp <- ep$D
cp <- stats::setNames(lapply(c(-1, 0, 1), function(v) Dp[lab == "a u" & ep$pred$x == v, ] - Dp[lab == "b u" & ep$pred$x == v, ]),
                      paste0("a - b at B=u, x=", c(-1, 0, 1)))

sas <- c("* predictmeans: semireg()/semipred() reference (generated by dev/semireg-sas-export.R, do not edit);",
         "* Model 1: gaussian, y ~ s(x, by = A, bs = 'os', k = 6) + (1 | id);",
         sas_program(eg, "semi_gauss", dg$y, dg$id, contr = cg),
         "* Model 2: Poisson, y ~ s(x, A:B, bs = 'os', k = 6) + (1 | id), no data for the cell a:v;",
         sas_program(ep, "semi_pois", d2$y, d2$id, glimmix = TRUE, contr = cp))
writeLines(sas, "dev/sas/semireg-reference.sas")

## the values to compare: variance components (of the blocks as scaled in the fit) and the estimates
vc <- function(f) {
  v <- as.data.frame(lme4::VarCorr(f$semer))
  data.frame(model = NA, quantity = paste("variance", v$grp), estimate = v$vcov, std.error = NA, df = NA)
}
est <- function(e, contr, model) {
  V <- as.matrix(e$ds$sm_Cov) * e$ds$sig.epsHat^2
  b <- e$ds$beta_u
  rows <- c(lapply(seq_len(nrow(e$D)), function(i) e$D[i, ]), contr)
  labs <- c(do.call(paste, c(e$pred[setdiff(names(e$pred), c("SE", "SE_mu", "df", "y", "LL", "UL"))], sep = " ")),
            names(contr))
  data.frame(model = model, quantity = labs,
             estimate = vapply(rows, function(r) sum(r * b), 0),
             std.error = vapply(rows, function(r) sqrt(drop(t(r) %*% V %*% r)), 0), df = NA)
}
v1 <- vc(fg); v1$model <- "semi_gauss"
v2 <- vc(fp); v2$model <- "semi_pois"
res <- rbind(v1, est(eg, cg, "semi_gauss"), v2, est(ep, cp, "semi_pois"))
utils::write.csv(res, "dev/sas/semireg-reference-predictmeans.csv", row.names = FALSE)
cat("wrote dev/sas/semireg-reference.sas (", length(sas), " lines) and dev/sas/semireg-reference-predictmeans.csv\n",
    sep = "")
