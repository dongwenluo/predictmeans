## Build the CRAN tarball of predictmeans from a git commit, without the saved brms test fits and the Genstat grid fixture.
##
## The repository carries files CRAN does not need. Most are left out by .Rbuildignore (dev/, docs/, .github/,
## the articles, *.Rmd.orig, AGENTS.md, CLAUDE.md, HANDOVER.md). The saved brms fits
## (tests/testthat/_data/brms-*.rds, about 14 MB) are not: GitHub CI builds the package too, and with them in its
## tarball it runs the Bayesian tests. For CRAN they are dropped here; the tests that read them skip when a fit is
## absent (read_fit() in tests/testthat/test-bayes.R). Without them (and the 0.7 MB Genstat grid fixture, whose tests skip) the tarball is about 4.3 MB.
##
## What it does, never touching the working tree:
##   1. takes the committed tree of 'ref' (default HEAD) with `git archive` (tracked files only, exactly as
##      committed: no uncommitted edits, no untracked files);
##   2. unpacks it into a temporary folder and removes the brms fits;
##   3. builds predictmeans_<version>.tar.gz (vignettes included) into 'out' and prints its size and largest files;
##   4. with check = TRUE runs R CMD check --as-cran on that tarball, as CRAN does (NOT_CRAN = false, PDF and HTML
##      manual included); an error or warning stops it, and so does a NOTE for a release version (CRAN's automatic
##      pre-test rejects a NOTE). R-devel adds checks first: CI's R-devel job fails on a NOTE.
##
## Usage, from the package root:
##   Rscript dev/build-cran.R                 # HEAD -> c:/Work 2022/predictmeans-cran
##   Rscript dev/build-cran.R main            # a branch, tag or commit
##   Rscript dev/build-cran.R main check      # and R CMD check --as-cran
## or in R: source("dev/build-cran.R") with options(pm.ref = , pm.out = , pm.check = ) set first.
## cran-comments.md for the submission: keep it in 'out' and paste it into the comment box of the CRAN web form
## (https://cran.r-project.org/submit.html), where the tarball is uploaded. Release steps: HANDOVER.md.

build_cran <- function(ref = "HEAD", out = "c:/Work 2022/predictmeans-cran", check = FALSE, repo = ".") {
repo <- normalizePath(repo, winslash = "/")

git <- function(...) {
  res <- suppressWarnings(system2("git", c("-C", shQuote(repo), "-c", "core.quotepath=off", ...),
                                  stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(res, "status"))) stop("git ", paste(c(...), collapse = " "), " failed:\n",
                                          paste(res, collapse = "\n"), call. = FALSE)
  res
}

if (!file.exists(file.path(repo, "DESCRIPTION")) || !dir.exists(file.path(repo, ".git"))) {
  stop("run from the root of the predictmeans git repository (or set options(pm.repo = ))", call. = FALSE)
}
# A branch name means the branch on GitHub, not a local copy that may be behind (the 2.0.2 build from a stale local
# 'main' built 2.0.1.9000): fetch, and use origin/<ref> when it exists. Tags, commits and HEAD are used as given.
if (!identical(ref, "HEAD") && !grepl("^[0-9a-f]{7,40}$", ref)) {
  tryCatch(invisible(git("fetch", "--quiet", "origin")),
           error = function(e) message("Note: git fetch failed; using the refs this clone has."))
  remote <- paste0("origin/", ref)
  remote_commit <- tryCatch(git("rev-parse", "--verify", "--quiet", paste0(remote, "^{commit}")),
                            error = function(e) character())
  if (length(remote_commit)) {
    local_commit <- tryCatch(git("rev-parse", paste0(ref, "^{commit}")), error = function(e) character())
    if (length(local_commit) && !identical(local_commit, remote_commit)) {
      message("Note: local '", ref, "' (", substr(local_commit, 1, 7), ") differs from ", remote, " (",
              substr(remote_commit, 1, 7), "): building from ", remote, ".")
    }
    ref <- remote
  }
}
commit <- git("rev-parse", "--short", paste0(ref, "^{commit}"))
branch <- sub("^origin/", "", tryCatch(git("rev-parse", "--abbrev-ref", ref), error = function(e) ref))
dirty <- git("status", "--porcelain", "--untracked-files=no")
if (identical(ref, "HEAD") && length(dirty)) {
  message("Note: uncommitted changes in the working tree are NOT in the tarball (it is built from ", commit, "):\n  ",
          paste(dirty, collapse = "\n  "))
}

# 1-2. the committed tree, unpacked in a temporary folder, without the brms fits
tmp <- tempfile("pm-cran-")
dir.create(tmp)
tmp <- normalizePath(tmp, winslash = "/")
on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
tarfile <- file.path(tmp, "src.tar")
# (git writes the archive to stdout; R saves it, so git itself writes nothing outside the repository)
st <- system2("git", c("-C", shQuote(repo), "archive", "--format=tar", commit), stdout = tarfile, stderr = "")
if (!identical(as.integer(st), 0L) || !file.exists(tarfile) || file.size(tarfile) == 0) {
  stop("git archive failed for ", commit, call. = FALSE)
}
src <- file.path(tmp, "predictmeans")
dir.create(src)
utils::untar(tarfile, exdir = src)
unlink(tarfile)
fits <- list.files(file.path(src, "tests", "testthat", "_data"), "^brms-.*\\.rds$", full.names = TRUE)
unlink(fits)
# the 0.7 MB Genstat grid fixture is dropped too (pm_grid_fixture() in helper-genstat-grid.R skips without it)
grid <- file.path(src, "tests", "testthat", "fixtures", "genstat-grid-v1.rds")
unlink(grid)
stopifnot(!file.exists(grid))
stopifnot(!length(list.files(src, "^brms-.*\\.rds$", recursive = TRUE)))
version <- read.dcf(file.path(src, "DESCRIPTION"), "Version")[1, 1]
message("predictmeans ", version, " from ", branch, " at ", commit, " (", length(fits), " brms fits left out)")
if (grepl("\\.9000$", version)) message("Note: ", version, " is a development version, not one to submit.")
if (!identical(branch, "main")) message("Note: not built from main.")

# 3. build into 'out'
dir.create(out, showWarnings = FALSE, recursive = TRUE)
tb <- pkgbuild::build(src, dest_path = out, quiet = TRUE)
size <- file.size(tb) / 1e6
message("Built ", tb, ": ", round(size, 2), " MB")
lst <- utils::untar(tb, list = TRUE)
if (any(grepl("brms-.*\\.rds$", lst))) stop("a brms fit is in the tarball", call. = FALSE)
if (size > 5) {
  info <- file.info(file.path(src, sub("^predictmeans/", "", lst[!grepl("/$", lst)])))
  info <- info[order(-info$size), , drop = FALSE]
  warning("the tarball is above CRAN's 5 MB guideline; largest source files:\n",
          paste(utils::head(sprintf("%8.2f MB  %s", info$size / 1e6, sub(paste0(src, "/"), "", rownames(info),
                                                                               fixed = TRUE)), 8), collapse = "\n"),
          call. = FALSE)
}

# 4. the check CRAN runs
if (check) {
  Sys.setenv(NOT_CRAN = "false", `_R_CHECK_FORCE_SUGGESTS_` = "false")
  # with the PDF and HTML manual, as CRAN checks them (needs LaTeX and HTML Tidy; CI uses --no-manual)
  res <- rcmdcheck::rcmdcheck(tb, args = "--as-cran", check_dir = file.path(tmp, "check"),
                              error_on = "never", quiet = TRUE)
  print(res)
  # (outside review F07: an ERROR or WARNING stops the script instead of only being printed). A NOTE fails CRAN's
  # automatic pre-test too (2.0.2, rejected twice in December 2026), so for a release version a NOTE stops it as well.
  notes <- if (grepl("\\.9000$", version)) character() else res$notes
  if (length(res$errors) || length(res$warnings) || length(notes)) {
    stop("R CMD check --as-cran: ", length(res$errors), " error(s), ", length(res$warnings), " warning(s), ",
         length(notes), " note(s)", call. = FALSE)
  }
}
invisible(tb)
}

args <- commandArgs(trailingOnly = TRUE)
build_cran(ref = if (length(args) >= 1) args[1] else getOption("pm.ref", "HEAD"),
           out = getOption("pm.out", "c:/Work 2022/predictmeans-cran"),
           check = if (length(args) >= 2) identical(args[2], "check") else isTRUE(getOption("pm.check", FALSE)),
           repo = getOption("pm.repo", "."))
