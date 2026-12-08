## AI evaluation of predictmeans: summarise <work>/scores.csv. Pass rates by condition (overall, per check, per
## task); with 2 or more runs per task and condition, a binomial GLMM pass ~ condition + (1 | task) per check,
## analysed with predictmeans (means = pass probabilities of a typical task, pairs = odds ratios).
## Writes <work>/summary.md.
##
## Rscript dev/ai-eval/analyse.R work=<dir>

args <- commandArgs(TRUE)
work <- sub("^work=", "", grep("^work=", args, value = TRUE))
sc <- utils::read.csv(file.path(work, "scores.csv"))
sc$condition <- factor(sc$condition, intersect(c("none", "named", "skill"), unique(sc$condition)))
.libPaths(c(file.path(work, "lib"), .libPaths()))
out <- c(readLines(file.path(work, "run-info.txt")), "")
tab <- function(x) paste(capture.output(print(x, row.names = FALSE)), collapse = "\n")

## each run passes all its checks or not
run_all <- aggregate(pass ~ task + condition + rep, sc, all)
out <- c(out, "## All checks passed (share of runs)", "```",
         tab(aggregate(pass ~ condition, run_all, function(p) round(mean(p), 2))), "```", "")
sc$family <- sub("_.*$", "", sc$check)                     # (must_x -> must, not_x -> not)
out <- c(out, "## Pass rate per check", "```",
         tab(stats::reshape(aggregate(pass ~ family + condition, sc, function(p) round(mean(p), 2)),
                            idvar = "family", timevar = "condition", direction = "wide")), "```", "")
out <- c(out, "## Runs passing all checks, per task", "```",
         tab(stats::reshape(aggregate(pass ~ task + condition, run_all, function(p) round(mean(p), 2)),
                            idvar = "task", timevar = "condition", direction = "wide")), "```", "")
one <- sc[!duplicated(sc[c("task", "condition", "rep")]), ]
out <- c(out, "## Cost and turns per run (mean)", "```",
         tab(aggregate(cbind(cost_usd, turns) ~ condition, one, function(x) round(mean(x), 2))),
         paste("used predictmeans:", tab(aggregate(used_predictmeans ~ condition, one, mean))), "```", "")

## the condition effect, per check family, when there are replicates
if (max(table(run_all$task, run_all$condition)) >= 2 && nlevels(sc$condition) >= 2) {
  for (fam in c("all", unique(sc$family))) {
    d <- if (fam == "all") run_all else aggregate(pass ~ task + condition + rep, sc[sc$family == fam, ], all)
    d$pass <- as.integer(d$pass)
    g <- tryCatch(suppressMessages(lme4::glmer(pass ~ condition + (1 | task), d, family = binomial)),
                  error = function(e) NULL)
    if (is.null(g)) next
    pm <- suppressWarnings(predictmeans::predictmeans(g, "condition", adj = "holm"))
    out <- c(out, paste0("## Condition effect: ", fam), "```",
             tab(pm$means[c("condition", "response", "response.conf.low", "response.conf.high")]),
             tab(pm$pairs[c("level1", "level2", "odds.ratio", "p.adj")]),
             paste("advice:", paste(predictmeans::advice(pm)$id, collapse = ", ")), "```", "")
  }
}
writeLines(out, file.path(work, "summary.md"))
cat(out, sep = "\n")
