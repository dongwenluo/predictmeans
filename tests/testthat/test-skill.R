# The agent skill (inst/skills/predictmeans/SKILL.md): valid front matter (Agent Skills format), and every
# function and advice id it names exists, so it cannot drift from the code.
test_that("SKILL.md has valid front matter and names only exported functions and real advice ids", {
  f <- system.file("skills", "predictmeans", "SKILL.md", package = "predictmeans")
  skip_if(!nzchar(f), "SKILL.md not found")
  x <- readLines(f, warn = FALSE)
  fm_end <- which(x == "---")
  expect_identical(fm_end[1], 1L)
  fm <- x[2:(fm_end[2] - 1)]
  field <- function(k) sub(paste0("^", k, ":\\s*"), "", grep(paste0("^", k, ":"), fm, value = TRUE))
  expect_identical(field("name"), "predictmeans")                       # = the folder name
  expect_match(field("name"), "^[a-z0-9-]{1,64}$")
  expect_true(nchar(field("description")) > 0 && nchar(field("description")) <= 1024)
  expect_lt(length(x), 500)
  body <- paste(x[-seq_len(fm_end[2])], collapse = "\n")
  fns <- unique(gsub("[`(]", "", regmatches(body, gregexpr("`[a-zA-Z_][a-zA-Z0-9_.]*\\(", body))[[1]]))
  ns <- getNamespaceExports("predictmeans")
  other <- c("cat", "readLines", "system.file", "browseVignettes", "plot", "anova", "format", "ggplot2::autoplot")
  expect_identical(setdiff(fns, c(ns, other)), character(0))
  ids <- gsub("`", "", regmatches(body, gregexpr("advice `[a-z_]+`", body))[[1]])
  ids <- sub("advice ", "", ids)
  src <- test_path("..", "..", "R", "advice.R")
  skip_if(!file.exists(src), "package sources not available")
  rox <- readLines(src, warn = FALSE)        # (the ?advice table, as test-advice.R)
  tab <- unique(unlist(regmatches(rox, gregexpr("(?<=\\\\code\\{)[a-z0-9_]+(?=\\} \\\\tab)", rox, perl = TRUE))))
  expect_true(length(ids) > 0)
  expect_identical(setdiff(ids, tab), character(0))
})
