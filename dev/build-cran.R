## Build the CRAN tarball of predictmeans from a git commit, without the saved brms test fits and the Genstat grid fixture.
##
## The repository carries files CRAN does not need. Most are left out by .Rbuildignore (dev/, docs/, .github/,
## the articles, *.Rmd.orig, AGENTS.md, CLAUDE.md, HANDOVER.md). The saved brms fits
## (tests/testthat/_data/brms-*.rds, about 14 MB) are not: GitHub CI builds the package too, and with them in its
## tarball it runs the Bayesian tests. For CRAN they are dropped here; the tests that read them skip when a fit is
## absent (read_fit() in tests/testthat/helper-bayes.R). Without them (and the 0.7 MB Genstat grid fixture, whose tests
## skip) the tarball is about 4 MB.
##
## What it does, never touching the working tree:
##   1. takes the committed tree of 'ref' (default HEAD) with `git archive` (tracked files only, exactly as
##      committed: no uncommitted edits, no untracked files);
##   2. unpacks it into a temporary folder and removes the brms fits;
##   3. builds predictmeans_<version>.tar.gz (vignettes included) into 'out' and prints its size, its md5 (to compare
##      with the file uploaded to CRAN) and, above 5 MB, its largest files;
##   4. with check = TRUE: before the build, checks that LaTeX, HTML Tidy and the V8 package are there (without them
##      R CMD check gives a NOTE or WARNING, but only at the end of its 13 minutes); after it, runs R-devel's Rd
##      contents check on the tarball (R-devel gets CRAN's new checks first: the \usage NOTE that rejected 2.0.2 on
##      2026-12-22 came from it, and R 4.6.2 does not have it), then R CMD check --as-cran on the tarball, as CRAN
##      does (NOT_CRAN = false, PDF and HTML manual included). An error or warning stops it, and so does a NOTE for a
##      release version (CRAN's automatic pre-test rejects a NOTE). CI's R-devel job fails on a NOTE.
##
## Usage, from the package root:
##   Rscript dev/build-cran.R                 # HEAD -> c:/Work 2022/predictmeans-cran
##   Rscript dev/build-cran.R main            # a branch, tag or commit
##   Rscript dev/build-cran.R main check      # and the checks of step 4
## or in R: source("dev/build-cran.R") with options(pm.ref = , pm.out = , pm.check = ) set first.
## cran-comments.md for the submission: keep it in 'out' and paste it into the comment box of the CRAN web form
## (https://cran.r-project.org/submit.html), where the tarball is uploaded. Release steps: HANDOVER.md.

# The tools R CMD check --as-cran needs for the manual, found as R finds them (tools::texi2dvi(), .find_tidy_cmd(),
# .make_KaTeX_checker()).
check_manual_tools <- function() {
  latex <- c(Sys.getenv("PDFLATEX", "pdflatex"), Sys.getenv("MAKEINDEX", "makeindex"))
  latex <- latex[!nzchar(Sys.which(latex))]
  tidy <- tools:::.find_tidy_cmd()
  missing <- c(
    if (length(latex)) paste0("LaTeX (TinyTeX or MiKTeX), for the PDF manual: no ", paste(latex, collapse = ", ")),
    if (!nzchar(tidy)) paste0("HTML Tidy 5 or later, for the HTML manual: ", attr(tidy, "msg")),
    if (is.null(tools:::.make_KaTeX_checker())) {
      "the V8 package, for the math in the HTML manual: install.packages(\"V8\")"
    }
  )
  if (length(missing)) {
    stop("R CMD check --as-cran would give a NOTE or WARNING; missing:\n  ", paste(missing, collapse = "\n  "),
         call. = FALSE)
  }
  invisible(TRUE)
}

# R-devel's "checking Rd contents" on a package folder: checkRdContents() and its format method from R-devel's
# tools/R/QC.R (with any helper this R lacks from the same file), over this R's tools namespace, with the setting
# R-devel's --as-cran turns on (_R_CHECK_RD_CONTENTS_USAGE_). Returns the lines of the NOTE; none: OK.
rdevel_rd_contents <- function(dir, urls = c(
  "https://svn.r-project.org/R/trunk/src/library/tools/R/QC.R",
  "https://raw.githubusercontent.com/wch/r-source/trunk/src/library/tools/R/QC.R")) {
  qc <- tempfile(fileext = ".R")
  on.exit(unlink(qc), add = TRUE)
  ok <- FALSE
  for (u in urls) {
    st <- tryCatch(suppressWarnings(utils::download.file(u, qc, quiet = TRUE, mode = "wb")), error = function(e) -1L)
    if (ok <- identical(as.integer(st), 0L)) break
  }
  if (!ok) stop("R-devel's tools/R/QC.R could not be downloaded", call. = FALSE)
  defs <- Filter(function(e) is.call(e) && (identical(e[[1L]], quote(`<-`)) || identical(e[[1L]], quote(`=`))) &&
                   is.name(e[[2L]]), as.list(parse(qc, keep.source = FALSE)))
  names(defs) <- vapply(defs, function(e) as.character(e[[2L]]), "")
  env <- new.env(parent = asNamespace("tools"))
  need <- c("checkRdContents", "format.checkRdContents")
  while (length(need)) {
    if (!all(need %in% names(defs))) {
      stop("R-devel's checkRdContents() needs ", paste(setdiff(need, names(defs)), collapse = ", "),
           ", which this R does not have", call. = FALSE)
    }
    for (n in need) eval(defs[[n]], env)
    used <- unique(unlist(lapply(need, function(n) codetools::findGlobals(get(n, envir = env)))))
    need <- used[!vapply(used, exists, NA, envir = env)]
  }
  old <- Sys.getenv("_R_CHECK_RD_CONTENTS_USAGE_", NA)
  Sys.setenv(`_R_CHECK_RD_CONTENTS_USAGE_` = "TRUE")
  on.exit(if (is.na(old)) Sys.unsetenv("_R_CHECK_RD_CONTENTS_USAGE_")
          else Sys.setenv(`_R_CHECK_RD_CONTENTS_USAGE_` = old), add = TRUE)
  env$format.checkRdContents(env$checkRdContents(dir = dir))
}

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
if (check) check_manual_tools()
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
# (git archive keeps the commit id in a pax global header; R's untar skips it with a warning that means nothing here)
withCallingHandlers(utils::untar(tarfile, exdir = src), warning = function(w) {
  if (identical(conditionMessage(w), "skipping pax global extended headers")) invokeRestart("muffleWarning")
})
unlink(tarfile)
fits <- list.files(file.path(src, "tests", "testthat", "_data"), "^brms-.*\\.rds$", full.names = TRUE)
unlink(fits)
# the 0.7 MB Genstat grid fixture is dropped too (pm_grid_fixture() in helper-genstat-grid.R skips without it)
grid <- file.path(src, "tests", "testthat", "fixtures", "genstat-grid-v1.rds")
unlink(grid)
stopifnot(!file.exists(grid))
stopifnot(!length(list.files(src, "^brms-.*\\.rds$", recursive = TRUE)))
version <- read.dcf(file.path(src, "DESCRIPTION"), "Version")[1, 1]
# a development version: one --as-cran notes for "large components" (.9000, .9001, ...), R's rule in
# tools:::.check_package_CRAN_incoming()
parts <- unlist(package_version(version))
dev_version <- any(parts >= 1234 & parts != as.integer(format(Sys.Date(), "%Y")))
message("predictmeans ", version, " from ", branch, " at ", commit, " (", length(fits), " brms fits left out)")
if (dev_version) message("Note: ", version, " is a development version, not one to submit.")
if (!identical(branch, "main")) message("Note: not built from main.")

# 3. build into 'out'
dir.create(out, showWarnings = FALSE, recursive = TRUE)
tb <- pkgbuild::build(src, dest_path = out, quiet = TRUE)
size <- file.size(tb) / 1e6
message("Built ", tb, ": ", round(size, 2), " MB, md5 ", unname(tools::md5sum(tb)))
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

# 4. the checks CRAN runs: R-devel's Rd contents (seconds), then R CMD check --as-cran
if (check) {
  unpacked <- file.path(tmp, "tarball")
  utils::untar(tb, exdir = unpacked)
  rd <- tryCatch(rdevel_rd_contents(file.path(unpacked, "predictmeans")), error = identity)
  if (inherits(rd, "error")) {
    warning("R-devel's Rd contents check did not run (", conditionMessage(rd), "); only CI's R-devel job checks it",
            call. = FALSE)
  } else if (length(rd)) {
    txt <- paste0("R-devel's Rd contents check: NOTE\n  ", paste(rd, collapse = "\n  "))
    if (dev_version) message(txt) else stop(txt, call. = FALSE)
  } else {
    message("R-devel's Rd contents check: OK")
  }
  Sys.setenv(NOT_CRAN = "false", `_R_CHECK_FORCE_SUGGESTS_` = "false")
  # with the PDF and HTML manual, as CRAN checks them (needs LaTeX, HTML Tidy and V8: check_manual_tools(); CI uses
  # --no-manual)
  res <- rcmdcheck::rcmdcheck(tb, args = "--as-cran", check_dir = file.path(tmp, "check"),
                              error_on = "never", quiet = TRUE)
  print(res)
  # (outside review F07: an ERROR or WARNING stops the script instead of only being printed). A NOTE fails CRAN's
  # automatic pre-test too (2.0.2, rejected twice in December 2026), so for a release version a NOTE stops it as well.
  notes <- if (dev_version) character() else res$notes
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
