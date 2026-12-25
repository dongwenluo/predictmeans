## Knit the vignettes and articles whose code is too slow, or needs packages that are not available, where
## they are built.
##
## Vignettes (resampling, smooth): too slow for CRAN's check time limit (CRAN pre-test 2026-11-24: overall check
## time 21 min > 10 min). The source is vignettes/<name>.Rmd.orig (left out of the package by .Rbuildignore); this
## script writes vignettes/<name>.Rmd with the results and figures in it, so the package's vignette build runs no
## model code.
##
## Articles: bayesian and survival fit Stan models (rstanarm, brms), which the website build on GitHub does not install
## (no binaries for its runner: compiling them took 25 minutes and failed once); variance-structures needs dwreml, which
## is not on CRAN. The source is
## vignettes/articles/<name>.Rmd.orig; this script writes vignettes/articles/<name>.Rmd with the results, and
## the figures in vignettes/articles/figures/<name>-*.png.
##
## Their code is still run: re-run this script after any change to the package that can change their output, and
## commit the .Rmd and the figure files. Never edit the generated .Rmd files by hand.
## Usage, from the package root: Rscript dev/precompute-vignettes.R
## Optional argument: the names to knit, e.g. Rscript dev/precompute-vignettes.R bayesian survival
pkgload::load_all(".", quiet = TRUE)   # the development version, not an installed one

vignettes <- c("resampling", "smooth")
articles <- list(bayesian = c("rstanarm", "lme4"), survival = c("brms", "coxme", "survival"),
                 `variance-structures` = c("dwreml", "agridat"))
want <- commandArgs(trailingOnly = TRUE)
if (length(want)) {
  vignettes <- intersect(vignettes, want)
  articles <- articles[intersect(names(articles), want)]
}

# the packages an article needs, and a Stan backend for brms (cmdstanr or rstan)
for (a in names(articles)) {
  missing <- articles[[a]][!vapply(articles[[a]], requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("article '", a, "' needs: ", paste(missing, collapse = ", "), call. = FALSE)
  if ("brms" %in% articles[[a]] && !any(vapply(c("cmdstanr", "rstan"), requireNamespace, logical(1), quietly = TRUE)))
    stop("article '", a, "' needs a Stan backend for brms: cmdstanr or rstan", call. = FALSE)
}

knit_one <- function(dir, name, fig_dir) {
  old <- setwd(dir); on.exit(setwd(old))
  unlink(Sys.glob(paste0(fig_dir, name, "-[0-9a-z]*.png")))
  knitr::opts_chunk$set(fig.path = paste0(fig_dir, name, "-"), dpi = 96, error = FALSE)      # (an error stops here)
  knitr::knit(paste0(name, ".Rmd.orig"), paste0(name, ".Rmd"), quiet = TRUE, envir = new.env())
  knitr::opts_chunk$restore()
  cat(name, ":", length(Sys.glob(paste0(fig_dir, name, "-*.png"))), "figures\n")
}
for (v in vignettes) knit_one("vignettes", v, "")
for (a in names(articles)) knit_one("vignettes/articles", a, "figures/")
