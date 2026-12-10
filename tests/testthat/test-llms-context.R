# The skill's results reference must list every column of the stable tables.
test_that("the skill's references/results.md documents every column of means, pairs and settings", {
  f <- system.file("skills", "predictmeans", "references", "results.md", package = "predictmeans")
  skip_if(!nzchar(f), "references/results.md not found")
  doc <- paste(readLines(f, warn = FALSE), collapse = "\n")
  documented <- function(cols) cols[!vapply(cols, function(x) grepl(paste0("`", x, "`"), doc, fixed = TRUE), logical(1))]
  data(Drug, envir = environment())
  g <- glm(cbind(R, N - R) ~ Drug + log10Dose, family = binomial, data = Drug)
  pg <- predictmeans(g, "Drug", adj = "none")
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  fm <- lm(log(yield) ~ Block + nitro * Variety, data = d)
  pl <- predictmeans(fm, "nitro:Variety", atvar = "Variety", trans = exp)
  factor_cols <- c("Drug", "log10Dose", "nitro", "Variety")
  expect_length(documented(setdiff(union(names(pg$means), names(pl$means)), factor_cols)), 0)
  expect_length(documented(union(names(pg$pairs), names(pl$pairs))), 0)
  expect_length(documented(names(pg$settings)), 0)
})

test_that("inst/llms-context.md points to every reference file of the skill", {
  f <- system.file("llms-context.md", package = "predictmeans")
  refs <- list.files(system.file("skills", "predictmeans", "references", package = "predictmeans"))
  skip_if(!nzchar(f) || length(refs) == 0, "files not found")
  doc <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_true(all(vapply(refs, function(r) grepl(paste0("`", r, "`"), doc, fixed = TRUE), logical(1))))
})
