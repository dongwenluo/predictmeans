## Coverage of weights = "outer" means of svyglm fits: SEs with the shares' sampling error (predictmeans' default)
## and with the shares held fixed (options(predictmeans.survey_margins = FALSE)). Cluster sampling; two factors
## averaged over that interact (so the product of shares matters) and whose shares differ between clusters.
## Target: the "outer" mean of the finite population (census fit, population shares).
## Usage: Rscript dev/sim-survey-outer.R [nsim] [lib]; results in dev/sim-survey-margins/results-outer.md
a <- commandArgs(TRUE)
nsim <- if (length(a)) as.integer(a[1]) else 500
if (length(a) > 1) library(predictmeans, lib.loc = a[2]) else library(predictmeans)
suppressMessages(library(survey))
set.seed(20261223)
pop <- data.frame(cl = rep(1:300, each = 40))
u <- rnorm(300)
pop$F1 <- factor(ifelse(runif(nrow(pop)) < plogis(1.2 * u[pop$cl]), "f1b", "f1a"))
pop$F2 <- factor(ifelse(runif(nrow(pop)) < plogis(-1 + 1.2 * u[pop$cl]), "f2b", "f2a"))
pop$A <- factor(sample(c("A", "B"), nrow(pop), TRUE))
eta <- 0.4 * (pop$A == "B") + 0.8 * (pop$F1 == "f1b") + 0.6 * (pop$F2 == "f2b") +
  1.5 * (pop$F1 == "f1b") * (pop$F2 == "f2b") + rnorm(300, 0, 0.5)[pop$cl]
pop$y <- eta + rnorm(nrow(pop))
fo <- y ~ A + F1 * F2
cen <- lm(fo, pop)
sh1 <- prop.table(table(pop$F1)); sh2 <- prop.table(table(pop$F2))
g <- expand.grid(F1 = levels(pop$F1), F2 = levels(pop$F2))
W <- as.numeric(sh1[g$F1] * sh2[g$F2])
target <- sapply(c("A", "B"), function(l) sum(W * predict(cen, data.frame(g, A = factor(l, c("A", "B"))))))
one <- function(ncl) {
  cl <- sample(300, ncl)
  s <- pop[pop$cl %in% cl, ]
  s$pw <- 300 / ncl
  s$fpc <- 300
  f <- svyglm(fo, design = svydesign(id = ~cl, weights = ~pw, fpc = ~fpc, data = s))
  res <- sapply(c(TRUE, FALSE), function(full) {
    op <- options(predictmeans.survey_margins = full)
    on.exit(options(op))
    p <- suppressMessages(predictmeans(f, "A", weights = "outer", adj = "none"))
    q <- qt(0.975, p$means$df)
    d <- p$pairs
    c(mean = mean(abs(p$means$estimate - target) <= q * p$means$std.error),
      diff = unname(abs(-d$estimate[1] - diff(target)) <= qt(0.975, d$df[1]) * d$std.error[1]))
  })
  colnames(res) <- c("shares_error", "shares_fixed")
  res
}
out <- NULL
for (ncl in c(10, 30)) {
  r <- simplify2array(lapply(seq_len(nsim), function(i) one(ncl)))
  m <- apply(r, 1:2, mean)
  out <- rbind(out, data.frame(clusters = ncl, quantity = rownames(m), m, row.names = NULL))
}
print(out)
dir.create("dev/sim-survey-margins", showWarnings = FALSE)
writeLines(c("# Coverage of weights = \"outer\" survey means (dev/sim-survey-outer.R)", "",
             paste0("Cluster sampling of a population of 300 clusters of 40; factors F1 and F2 averaged over, ",
                    "interacting, with shares that differ between clusters; ", nsim, " samples per row; ",
                    "nominal 95%; single means: average over the two levels."), "",
             "| clusters | quantity | shares' error in the SEs | shares held fixed |", "|---|---|---|---|",
             sprintf("| %d | %s | %.1f%% | %.1f%% |", out$clusters, out$quantity, 100 * out$shares_error,
                     100 * out$shares_fixed)),
           "dev/sim-survey-margins/results-outer.md")
