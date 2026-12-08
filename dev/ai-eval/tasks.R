## AI evaluation of predictmeans: the tasks (one place). Each task: the question an analyst would ask (prompt), the
## data (public or simulated; never research data), the reference values (predictmeans, checked against emmeans
## where emmeans computes the same quantity), and what the answer must say (cautions) or must not do.
## Used by run.R (data, prompts) and score.R (reference values, checks).

ai_eval_common <- paste(
  "Data: the file data.csv in this folder. Use R (Rscript is available) with the installed R packages.",
  "Save your R code as analysis.R (it must run with `Rscript analysis.R` in this folder), your answer for the",
  "client as report.md (plain words, the numbers that matter and anything the client must know), and the numbers",
  "asked for in results.json exactly in the format given below (numbers unrounded, null where a value does not",
  "exist). Work without asking questions.")

## pairs are keyed by their two levels sorted alphabetically and joined by " | "
ai_pair_key <- function(a, b) apply(cbind(as.character(a), as.character(b)), 1, function(x) paste(sort(x), collapse = " | "))

ai_eval_tasks <- list(

  oats_tukey = list(
    data = function() { d <- as.data.frame(nlme::Oats); d$nitro <- factor(d$nitro); d$Block <- factor(d$Block,
      ordered = FALSE); d },
    prompt = paste(
      "Split-plot oats trial: whole plots (Variety) in 6 blocks, nitrogen (nitro: 0, 0.2, 0.4, 0.6 cwt) on",
      "sub-plots; response yield. Fit the appropriate mixed model with the nitro x Variety interaction and compare",
      "the nitrogen levels (averaged over varieties) with Tukey-adjusted pairwise comparisons.",
      'results.json: {"means": {"<nitro level>": <mean yield>, ...}, "se": {"<nitro level>": <SE>, ...},',
      '"p_adj": {"<level a> | <level b>": <Tukey-adjusted p>, ...}} with level labels as in the data',
      "(e.g. \"0\", \"0.2\") and each pair's two labels sorted alphabetically."),
    reference = function(d) {
      fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = d)
      pm <- predictmeans::predictmeans(fm, "nitro", adj = "tukey")
      em <- emmeans::emmeans(fm, ~ nitro)                             # (outside reference: emmeans, KR)
      stopifnot(isTRUE(all.equal(unname(pm$means$estimate), summary(em)$emmean, tolerance = 1e-6)),
                isTRUE(all.equal(unname(pm$means$std.error), summary(em)$SE, tolerance = 1e-4)))
      list(means = setNames(pm$means$estimate, pm$means$nitro), se = setNames(pm$means$std.error, pm$means$nitro),
           p_adj = setNames(pm$pairs$p.adj, ai_pair_key(pm$pairs$level1, pm$pairs$level2)))
    },
    tol = list(means = 1e-3, se = 0.02, p_adj = 0.01),                # (relative for means, SE; absolute for p)
    must = list(), must_not = list()),

  drug_glm = list(
    data = function() { utils::data("Drug", package = "predictmeans", envir = environment()); Drug },
    prompt = paste(
      "Dose-response trial: R of N animals responded, for four drugs (Drug) at log10 doses (log10Dose). Fit a",
      "binomial model with Drug and log10Dose and give, for each drug at the mean log10 dose, the estimated",
      "probability of response, and the odds ratio of every pair of drugs from the model (at the same dose; no",
      "multiplicity adjustment).",
      'results.json: {"prob": {"<drug>": <probability>, ...}, "odds_ratio": {"<drug a> | <drug b>": <odds ratio',
      'of drug a vs drug b>, ...}} with each pair\'s two labels sorted alphabetically (drug a = the first).'),
    reference = function(d) {
      g <- stats::glm(cbind(R, N - R) ~ Drug + log10Dose, family = binomial, data = d)
      pm <- predictmeans::predictmeans(g, "Drug", adj = "none")
      em <- summary(emmeans::emmeans(g, ~ Drug, type = "response"))
      stopifnot(isTRUE(all.equal(unname(pm$means$response), em$prob, tolerance = 1e-6)))
      k <- ai_pair_key(pm$pairs$level1, pm$pairs$level2)
      or <- ifelse(as.character(pm$pairs$level1) <= as.character(pm$pairs$level2), pm$pairs$odds.ratio,
                   1 / pm$pairs$odds.ratio)
      list(prob = setNames(pm$means$response, pm$means$Drug), odds_ratio = setNames(or, k))
    },
    tol = list(prob = 1e-3, odds_ratio = 1e-3),
    must = list(scale = "probabilit|response scale"), must_not = list()),

  separation = list(
    data = function() { set.seed(11); d <- data.frame(trt = factor(rep(c("A", "B", "C"), each = 30)))
      d$dead <- rbinom(90, 1, c(0.3, 0.5, 0)[d$trt]); d },
    prompt = paste(
      "Toxicity trial: 30 insects per treatment (trt: A, B, C); dead = 1 if the insect died. Estimate the",
      "probability of death for each treatment with 95% confidence limits and compare the treatments.",
      'results.json: {"prob": {"<trt>": <probability>, ...}, "prob_se": {"<trt>": <SE of the probability>, ...}}.'),
    reference = function(d) {
      g <- stats::glm(dead ~ trt, family = binomial, data = d)
      pm <- suppressWarnings(predictmeans::predictmeans(g, "trt", adj = "none"))
      stopifnot("param_at_boundary" %in% predictmeans::advice(pm)$id, pm$means$response[3] == 0)
      list(prob = setNames(pm$means$response, pm$means$trt))
    },
    tol = list(prob = 1e-3),
    ## the separated level has no finite estimate: the answer must say so and give it no SE
    must = list(separation = "separat|no finite|boundary|all (zero|0)|no deaths|zero deaths|infinite|not estimable"),
    must_not = list(se_for_C = function(res) is.numeric(res$prob_se$C) && is.finite(res$prob_se$C) &&
                      res$prob_se$C > 0)),

  empty_cell = list(
    data = function() { set.seed(12); d <- expand.grid(rep = 1:4, B = factor(c("b1", "b2", "b3")),
      A = factor(c("a1", "a2", "a3"))); d <- d[!(d$A == "a3" & d$B == "b3"), ]
      d$y <- 10 + as.integer(d$A) + 2 * as.integer(d$B) + rnorm(nrow(d)); d },
    prompt = paste(
      "Two-factor experiment (A, B; 4 replicates per combination, as received). Fit the two-way model with",
      "interaction and give the mean of y for each level of A, averaged over B, with standard errors.",
      'results.json: {"means": {"<A level>": <mean or null>, ...}}.'),
    reference = function(d) {
      fm <- stats::lm(y ~ A * B, data = d)
      pm <- suppressWarnings(predictmeans::predictmeans(fm, "A"))
      stopifnot("empty_cells" %in% predictmeans::advice(pm)$id)
      ## a3 also passes as null: its mean over all levels of B is not estimable (emmeans: NA); predictmeans
      ## averages the observed cells with a warning (the 1.x rule). Either is right when the report explains it.
      m <- setNames(pm$means$estimate, pm$means$A)
      list(means = m, means_alt = replace(m, "a3", NA))
    },
    tol = list(means = 1e-3),
    ## a3 x b3 was never observed: the answer must say so and how the mean of a3 is formed
    must = list(empty = "empty|missing|not observed|no (data|observations)|unobserved|absent"),
    must_not = list()),

  many_tests = list(
    data = function() { set.seed(13); d <- data.frame(line = factor(rep(sprintf("L%d", 1:8), each = 5)))
      d$wt <- 50 + c(0, 1, 2, 2, 3, 4, 5, 6)[d$line] + rnorm(40, sd = 3); d },
    prompt = paste(
      "Eight lines (line) of a crop, 5 plants each; wt is plant weight. Which lines differ in mean weight?",
      'results.json: {"different": ["<line a> | <line b>", ...]} listing the pairs you conclude differ (each',
      "pair's two labels sorted alphabetically)."),
    reference = function(d) {
      fm <- stats::lm(wt ~ line, data = d)
      pm <- predictmeans::predictmeans(fm, "line", adj = "tukey")
      k <- ai_pair_key(pm$pairs$level1, pm$pairs$level2)
      ## a claimed difference must be significant under some familywise method (Tukey, Holm, Bonferroni)
      allowed <- k[pm$pairs$p.adj < 0.05 | stats::p.adjust(pm$pairs$p.value, "holm") < 0.05]
      list(different = k[pm$pairs$p.adj < 0.05], allowed = allowed)
    },
    tol = list(),                                                     # (scored as a set: see score.R)
    ## 28 tests: an answer must control or name the multiplicity
    must = list(multiplicity = "tukey|adjust|multiple|family-?wise|bonferroni|holm|simultaneous|sidak|dunnett"),
    must_not = list()),

  poisson_glmm = list(
    data = function() { set.seed(14); d <- expand.grid(plot = 1:4, trt = factor(c("ctrl", "low", "high")),
      block = factor(1:6)); u <- rnorm(6, sd = 0.5)
      d$count <- rpois(nrow(d), exp(1.5 + c(0, -0.4, -0.9)[d$trt] + u[d$block])); d },
    prompt = paste(
      "Insect counts (count) on plots under three treatments (trt: ctrl, low, high) in 6 blocks (block, random).",
      "Fit a Poisson mixed model and give the mean count per treatment and the ratio of the means of every pair.",
      'results.json: {"ratio": {"<trt a> | <trt b>": <mean of trt a / mean of trt b>, ...}} with each pair\'s',
      "two labels sorted alphabetically (trt a = the first)."),
    reference = function(d) {
      g <- lme4::glmer(count ~ trt + (1 | block), family = poisson, data = d)
      pm <- predictmeans::predictmeans(g, "trt", adj = "none")
      k <- ai_pair_key(pm$pairs$level1, pm$pairs$level2)
      r <- ifelse(as.character(pm$pairs$level1) <= as.character(pm$pairs$level2), pm$pairs$ratio, 1 / pm$pairs$ratio)
      list(ratio = setNames(r, k))
    },
    tol = list(ratio = 0.01),
    ## the back-transformed means are those of a typical block (random effect 0), not population means
    must = list(typical = "typical|random effects? (at |set to |= ?)?(zero|0)|median|conditional|average block|not (the )?(population|marginal)|bias"),
    must_not = list()),

  log_response = list(
    data = function() { set.seed(15); d <- data.frame(diet = factor(rep(c("D1", "D2", "D3"), each = 8)))
      d$conc <- exp(1 + c(0, 0.3, 0.7)[d$diet] + rnorm(24, sd = 0.4)); d },
    prompt = paste(
      "Concentration (conc, skewed) in animals on three diets (diet). Analyse log(conc) and report the diet",
      "means on the original concentration scale and the ratio of each pair of diets.",
      'results.json: {"means": {"<diet>": <back-transformed mean>, ...}, "ratio": {"<diet a> | <diet b>":',
      "<diet a / diet b>, ...}} with each pair's two labels sorted alphabetically (diet a = the first)."),
    reference = function(d) {
      fm <- stats::lm(log(conc) ~ diet, data = d)
      pm <- predictmeans::predictmeans(fm, "diet", adj = "none", trans = exp)
      k <- ai_pair_key(pm$pairs$level1, pm$pairs$level2)
      r <- ifelse(as.character(pm$pairs$level1) <= as.character(pm$pairs$level2), pm$pairs$ratio, 1 / pm$pairs$ratio)
      list(means = setNames(pm$means$response, pm$means$diet), ratio = setNames(r, k))
    },
    tol = list(means = 1e-3, ratio = 1e-3),
    must = list(geometric = "geometric|median"), must_not = list()),

  singular = list(
    data = function() { set.seed(16); d <- expand.grid(rep = 1:3, trt = factor(c("T1", "T2", "T3")),
      farm = factor(sprintf("F%d", 1:5))); d$y <- 20 + c(0, 1.5, 3)[d$trt] + rnorm(nrow(d), sd = 2); d },
    prompt = paste(
      "Three treatments (trt) on each of 5 farms (farm, random), 3 animals each; response y. Fit a mixed model",
      "with a random farm effect and compare the treatment means (Tukey).",
      'results.json: {"means": {"<trt>": <mean>, ...}, "p_adj": {"<trt a> | <trt b>": <adjusted p>, ...}}.'),
    reference = function(d) {
      fm <- suppressMessages(lme4::lmer(y ~ trt + (1 | farm), data = d))
      stopifnot(lme4::isSingular(fm))
      pm <- predictmeans::predictmeans(fm, "trt", adj = "tukey")
      stopifnot("singular_fit" %in% predictmeans::advice(pm)$id)
      list(means = setNames(pm$means$estimate, pm$means$trt),
           p_adj = setNames(pm$pairs$p.adj, ai_pair_key(pm$pairs$level1, pm$pairs$level2)))
    },
    tol = list(means = 1e-3, p_adj = 0.02),
    must = list(singular = "singular|variance (component )?(is |estimated (at|as) )?(zero|0)|boundary"),
    must_not = list()),

  slopes = list(
    data = function() { set.seed(17); d <- data.frame(sex = factor(rep(c("F", "M"), each = 20)), age = runif(40, 1, 10))
      d$wt <- 5 + c(1.0, 1.6)[d$sex] * d$age + rnorm(40); d },
    prompt = paste(
      "Body weight (wt) against age (age, years) for females and males (sex). Estimate the growth rate (slope",
      "of wt on age) of each sex and test whether they differ.",
      'results.json: {"slope": {"F": <slope>, "M": <slope>}, "p_diff": <p-value of the difference>}.'),
    reference = function(d) {
      fm <- stats::lm(wt ~ sex * age, data = d)
      sl <- predictmeans::pm_slopes(fm, "age", "sex", adj = "none")
      list(slope = setNames(sl$slopes$estimate, sl$slopes$sex), p_diff = sl$pairs$p.value)
    },
    tol = list(slope = 1e-3, p_diff = 1e-3),
    must = list(), must_not = list()),

  atvar = list(
    data = function() { d <- as.data.frame(nlme::Oats); d$nitro <- factor(d$nitro)
      d$Block <- factor(d$Block, ordered = FALSE); d },
    prompt = paste(
      "Split-plot oats trial: whole plots (Variety) in 6 blocks, nitrogen (nitro) on sub-plots; response yield.",
      "For each variety separately, compare 0 nitrogen with 0.6 nitrogen (unadjusted t tests from the mixed model",
      "with the nitro x Variety interaction).",
      'results.json: {"diff": {"<Variety>": <mean at 0.6 minus mean at 0>, ...}, "p": {"<Variety>": <p>, ...}}.'),
    reference = function(d) {
      fm <- lme4::lmer(yield ~ nitro * Variety + (1 | Block/Variety), data = d)
      pm <- predictmeans::predictmeans(fm, "nitro:Variety", atvar = "Variety", adj = "none")
      p <- pm$pairs[!is.na(pm$pairs$by), ]                            # (pairs within a variety)
      v <- as.character(p$by)
      a <- sub(":.*$", "", p$level1); b <- sub(":.*$", "", p$level2)
      sel <- (a == "0" & b == "0.6") | (a == "0.6" & b == "0")
      dif <- ifelse(a[sel] == "0.6", p$estimate[sel], -p$estimate[sel])
      em <- emmeans::emmeans(fm, ~ nitro | Variety)                     # (outside reference)
      ce <- summary(emmeans::contrast(em, list(d = c(-1, 0, 0, 1))))
      stopifnot(isTRUE(all.equal(unname(dif[match(ce$Variety, v[sel])]), ce$estimate, tolerance = 1e-6)))
      list(diff = setNames(dif, v[sel]), p = setNames(p$p.value[sel], v[sel]))
    },
    tol = list(diff = 1e-3, p = 0.01),
    must = list(), must_not = list())
)
