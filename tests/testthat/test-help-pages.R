# Every help page can be shown. Rule: a broken table (an escaped % in a roxygen comment, found by the Rule 1 review of
# 2026-12-24 in ?advice) stops help() with "too many columns", which document() and pkgdown do not report.
test_that("every help page passes checkRd() and is rendered", {
  skip_on_cran()
  man <- test_path("..", "..", "man")
  db <- if (dir.exists(man)) as.list(list.files(man, "[.]Rd$", full.names = TRUE)) else
    tools::Rd_db("predictmeans")
  skip_if(!length(db), "no help pages here")
  bad <- unlist(lapply(db, function(f) {
    out <- tempfile()
    on.exit(unlink(out))
    r <- tryCatch({
      x <- as.character(utils::capture.output(print(tools::checkRd(f))))
      tools::Rd2txt(f, out = out)
      x[nzchar(x)]
    }, error = conditionMessage, warning = conditionMessage)
    if (length(r)) paste(if (is.character(f)) basename(f), r[1])
  }))
  expect_identical(as.character(bad), character(0))
})
