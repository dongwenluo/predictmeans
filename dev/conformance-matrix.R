## The conformance matrix as a markdown table for vignettes/articles/other-classes.Rmd: which main function works on
## which model class. The classes, functions and refusals are defined once, in
## tests/testthat/helper-conformance.R, and checked by tests/testthat/test-model-classes.R (each refusal stops with a
## message that names what the function handles). Run from the package root:
##   Rscript dev/conformance-matrix.R
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("tests/testthat/helper-conformance.R")
fns <- c("predictmeans", "covariatemeans", "contrastmeans", "pm_joint", "pm_slopes", "varcomp", "R2_model",
         "residplot", "CookD", "permmodels", "bootmodels")
cls <- names(pm_conf_classes)
cell <- function(f, k) if (is.na(pm_conf_expect(f, k))) "yes" else "-"
tab <- t(sapply(cls, function(k) vapply(fns, cell, "", k = k)))
cat("| class |", paste(fns, collapse = " | "), "|\n|", paste(rep("---", length(fns) + 1), collapse = "|"), "|\n")
for (k in cls) cat("|", k, "|", paste(tab[k, ], collapse = " | "), "|\n")
