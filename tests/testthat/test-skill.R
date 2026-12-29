# The agent skill (inst/skills/predictmeans): valid front matter (Agent Skills format: name and description only),
# every reference file linked from SKILL.md and every link resolving, and every function and advice id named in
# SKILL.md or a reference exists, so the skill cannot drift from the code.
test_that("SKILL.md has valid front matter and links every reference file", {
  dir <- system.file("skills", "predictmeans", package = "predictmeans")
  f <- file.path(dir, "SKILL.md")
  skip_if(!file.exists(f), "SKILL.md not found")
  x <- readLines(f, warn = FALSE)
  fm_end <- which(x == "---")
  expect_identical(fm_end[1], 1L)
  fm <- x[2:(fm_end[2] - 1)]
  expect_identical(sub(":.*", "", fm), c("name", "description"))      # no other fields
  field <- function(k) sub(paste0("^", k, ":\\s*"), "", grep(paste0("^", k, ":"), fm, value = TRUE))
  expect_identical(field("name"), "predictmeans")                       # = the folder name
  expect_match(field("name"), "^[a-z0-9-]{1,64}$")
  expect_true(nchar(field("description")) > 0 && nchar(field("description")) <= 1024)
  expect_lt(length(x), 500)
  body <- paste(x[-seq_len(fm_end[2])], collapse = "\n")
  links <- unique(regmatches(body, gregexpr("\\(references/[a-z-]+\\.md\\)", body))[[1]])
  links <- gsub("[()]", "", links)
  expect_true(all(file.exists(file.path(dir, links))))
  expect_setequal(links, file.path("references", list.files(file.path(dir, "references"))))
})

test_that("the skill names only exported functions and real advice ids", {
  dir <- system.file("skills", "predictmeans", package = "predictmeans")
  skip_if(!dir.exists(dir), "skill not found")
  files <- c(file.path(dir, "SKILL.md"), list.files(file.path(dir, "references"), full.names = TRUE))
  body <- paste(unlist(lapply(files, readLines, warn = FALSE)), collapse = "\n")
  calls <- regmatches(body, gregexpr("`[a-zA-Z_][a-zA-Z0-9_.:]*\\(", body))[[1]]
  fns <- unique(sub("^.*::", "", gsub("[`(]", "", calls[!grepl("::", calls) | grepl("predictmeans::", calls)])))
  ns <- getNamespaceExports("predictmeans")
  other <- c("cat", "readLines", "system.file", "browseVignettes", "plot", "anova", "format", "data", "print",
             "summary", "coef", "vcov", "as.data.frame", "lm", "glm", "lmer", "semireg", "factor", "file.path",
             "bs", "ns", "poly", "s", "t2", "te", "ti", "pp_check", "list", "c", "library", "cens", "gam", "bam",
             "predict.gam", "vignette", "autoplot", "options", "attr", "regrid", "str", "table", "range", "xtabs",
             "Error", "glmer", "gamm", "gamm4", "glmmTMB", "simulate", "log", "binom.test", "rr",
             "vm")                                            # (rr, vm: dwreml's formulas)
  expect_identical(setdiff(fns, c(ns, other)), character(0))
  ids <- sub("advice ", "", gsub("`", "", regmatches(body, gregexpr("advice `[a-z_]+`", body))[[1]]))
  src <- test_path("..", "..", "R", "advice.R")
  skip_if(!file.exists(src), "package sources not available")
  rox <- readLines(src, warn = FALSE)        # (the ?advice table, as test-advice.R)
  tab <- unique(unlist(regmatches(rox, gregexpr("(?<=\\\\code\\{)[a-z0-9_]+(?=\\} \\\\tab)", rox, perl = TRUE))))
  expect_true(length(ids) > 0)
  expect_identical(setdiff(ids, tab), character(0))
})
