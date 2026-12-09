## Views of pm_publish() tables: LaTeX, Markdown, knitr, flextable (R/publish-latex.R, R/publish-markdown.R,
## R/publish-flextable.R). Snapshots of an lm fit (exact numbers on every platform).

pv_tables <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  f <- lm(yield ~ nitro * Variety + Block, data = d)
  list(wide = pm_publish(suppressMessages(predictmeans(f, "nitro:Variety", adj = "tukey")), caption = "Grain yield"),
       nested = pm_publish(suppressMessages(predictmeans(f, "nitro:Variety", atvar = "Variety", adj = "tukey"))),
       one = pm_publish(suppressMessages(predictmeans(f, "nitro", adj = "tukey"))))
}

test_that("LaTeX and Markdown views are stable (snapshots)", {
  skip_on_cran()
  tb <- pv_tables()
  expect_snapshot(cat(format(tb$wide, "latex"), sep = "\n"))
  expect_snapshot(cat(format(tb$nested, "latex"), sep = "\n"))
  expect_snapshot(cat(format(tb$one, "markdown", letters = "column", ci = "joined"), sep = "\n"))
  expect_snapshot(print(tb$nested))
})

test_that("LaTeX escapes text, rotates outer labels that fit and uses group rows for those that do not", {
  skip_on_cran()
  expect_identical(pm_tex_escape("a_b & 5% <0.001 \u2013"), "a\\_b \\& 5\\% $<$0.001 --")
  tb <- pv_tables()
  tex <- format(tb$nested, "latex")
  expect_true(any(grepl("\\multirow{4}{*}{\\rotatebox[origin=c]{90}{Golden Rain}}", tex, fixed = TRUE)))
  expect_false(any(grepl("\\multirow{", format(tb$nested, "latex", rotate = FALSE), fixed = TRUE)))
  set.seed(33)
  d <- expand.grid(G = factor(c("a long group name", "another long group name")), T = factor(1:2), r = 1:3)
  d$y <- rnorm(nrow(d))
  tl <- pm_publish(suppressMessages(predictmeans(lm(y ~ G * T, data = d), "G:T", atvar = "G", adj = "none")))
  tex2 <- format(tl, "latex")
  expect_true(any(grepl("\\multicolumn{5}{l}{\\textit{a long group name}}", tex2, fixed = TRUE)))
  expect_false(any(grepl("rotatebox", tex2, fixed = TRUE)))
  expect_true(any(grepl("\\begin{tablenotes}", tex, fixed = TRUE)))
})

test_that("the LaTeX table compiles (where pdflatex is installed)", {
  skip_on_cran()
  skip_if(!nzchar(Sys.which("pdflatex")), "no pdflatex")
  tb <- pv_tables()
  dir <- tempfile()
  dir.create(dir)
  tex <- c("\\documentclass{article}", "\\usepackage{booktabs, multirow, graphicx, threeparttable}",
           "\\begin{document}", format(tb$wide, "latex"), format(tb$nested, "latex"), "\\end{document}")
  writeLines(tex, file.path(dir, "t.tex"))
  old <- setwd(dir)
  on.exit(setwd(old))
  system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", "t.tex"), stdout = FALSE, stderr = FALSE)
  expect_true(file.exists(file.path(dir, "t.pdf")))
})

test_that("knitr gives Markdown with superscripts and notes; pandoc keeps them in Word", {
  skip_on_cran()
  skip_if_not_installed("rmarkdown")
  skip_if_not(rmarkdown::pandoc_available())
  tb <- pv_tables()
  k <- knit_print.pm_publish(tb$one)
  expect_s3_class(k, "knit_asis")
  expect_match(k, "79.39^A^", fixed = TRUE)
  md <- tempfile(fileext = ".md")
  writeLines(format(tb$one, "markdown"), md)
  docx <- tempfile(fileext = ".docx")
  rmarkdown::pandoc_convert(md, to = "docx", output = docx)
  txt <- tempfile(fileext = ".txt")
  rmarkdown::pandoc_convert(docx, to = "plain", output = txt)
  plain <- readLines(txt)
  expect_true(any(grepl("Means sharing a letter", plain)))
})
