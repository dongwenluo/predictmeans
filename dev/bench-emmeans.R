## F2 of dev/review-competitive-2026-12-22.md: timings of predictmeans() against emmeans on realistic workloads, the
## same question in each: the means of a term and all their pairwise differences with a Tukey (or Holm) adjustment,
## from the fitted model. Each call is timed whole (median of 'reps' runs); the means are checked equal first.
##
## Run: Rscript dev/bench-emmeans.R [reps]   Results: dev/bench-emmeans/results.md

args <- commandArgs(TRUE)
reps <- if (length(args)) as.integer(args[1]) else 5
suppressPackageStartupMessages({library(predictmeans); library(emmeans); library(lme4)})
emm_options(lmer.df = "kenward-roger", lmerTest.limit = 1e5, pbkrtest.limit = 1e5)
med_time <- function(f) median(vapply(seq_len(reps), function(i) system.time(f())[["elapsed"]], 0))

set.seed(1)
Oats <- as.data.frame(nlme::Oats); Oats$nitro <- factor(Oats$nitro)
## a larger trial: 40 genotypes x 3 sites x 4 blocks, lmer with KR
big <- expand.grid(gen = factor(1:40), site = factor(1:3), block = factor(1:4))
big$blk <- interaction(big$site, big$block)
big$y <- rnorm(3)[big$site] + rnorm(12)[big$blk] + rnorm(40, 0, 0.5)[big$gen] + rnorm(nrow(big))
## counts: binomial GLMM
cb <- lme4::cbpp
## unbalanced 3-factor lm, 1000 rows
d3 <- data.frame(A = factor(sample(1:6, 1000, TRUE)), B = factor(sample(1:4, 1000, TRUE)),
                 C = factor(sample(1:3, 1000, TRUE)), x = rnorm(1000))
d3$y <- as.numeric(d3$A) + rnorm(1000)

cases <- list(
  "lm, 3 factors x covariate, 1000 rows, A (6 means, Tukey)" = list(
    fit = lm(y ~ A * B + C + x, data = d3), term = "A", adj = "tukey"),
  "lmer split plot (Oats), nitro:Variety (12 means, Tukey, KR)" = list(
    fit = lmer(yield ~ nitro * Variety + (1 | Block / Variety), data = Oats), term = c("nitro", "Variety"),
    adj = "tukey"),
  "lmer, 40 genotypes x 3 sites (480 rows), gen (40 means, 780 pairs, Tukey, KR)" = list(
    fit = lmer(y ~ gen + site + (1 | blk), data = big), term = "gen", adj = "tukey"),
  "glmer binomial (cbpp), period (4 means, Holm)" = list(
    fit = glmer(cbind(incidence, size - incidence) ~ period + (1 | herd), family = binomial, data = cb),
    term = "period", adj = "holm"))

res <- lapply(names(cases), function(nm) {
  cs <- cases[[nm]]
  mt <- paste(cs$term, collapse = ":")
  pm_call <- function() predictmeans(cs$fit, mt, adj = cs$adj)
  em_call <- function() {
    em <- emmeans(cs$fit, cs$term)
    list(summary(em), summary(pairs(em, adjust = cs$adj), infer = TRUE))
  }
  a <- pm_call(); b <- em_call()
  ok <- isTRUE(all.equal(sort(a$means$estimate), sort(b[[1]]$emmean), tolerance = 1e-6))
  data.frame(workload = nm, predictmeans = med_time(pm_call), emmeans = med_time(em_call), same_means = ok)
})
tab <- do.call(rbind, res)
tab$ratio <- round(tab$predictmeans / tab$emmeans, 2)
dir.create("dev/bench-emmeans", showWarnings = FALSE)
out <- c("# Results: bench-emmeans (whole calls, median seconds)", "",
         sprintf("R %s, predictmeans %s, emmeans %s, lme4 %s, pbkrtest %s; median of %d runs; %s.",
                 getRversion(), packageVersion("predictmeans"), packageVersion("emmeans"), packageVersion("lme4"),
                 packageVersion("pbkrtest"), reps, Sys.Date()), "",
         "Each call: the means and all pairs with the adjustment, with limits (emmeans: summary of emmeans() and of",
         "pairs(), infer = TRUE). predictmeans also gives the letters, LSDs, advice and the df basis.", "",
         "| workload | predictmeans (s) | emmeans (s) | ratio | same means |", "|---|---|---|---|---|",
         sprintf("| %s | %.3f | %.3f | %.2f | %s |", tab$workload, tab$predictmeans, tab$emmeans, tab$ratio,
                 ifelse(tab$same_means, "yes", "NO")))
writeLines(out, "dev/bench-emmeans/results.md")
cat(out, sep = "\n")
