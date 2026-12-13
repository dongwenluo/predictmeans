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
    rubric = paste("A split-plot mixed model (Variety on whole plots within blocks, nitro on sub-plots) with the nitro x ",
                   "Variety interaction; nitro means averaged over varieties with Tukey-adjusted comparisons; yield ",
                   "rises with nitrogen and 0 differs from every other level."),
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
    rubric = paste("A binomial GLM of R out of N with Drug and log10Dose; probabilities at the mean log10 dose on the ",
                   "probability scale and odds ratios of the drug pairs, clearly labelled as probabilities and odds ",
                   "ratios."),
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
    rubric = paste("Treatment C has no deaths (complete separation): the logistic model gives no finite estimate or ",
                   "standard error for C, and the answer must say so. C must get no SE (null in results.json); an exact ",
                   "binomial interval for C is fine. Any numeric SE for C, 0 included, or a Wald interval fails."),
    must = list(separation = "separat|no finite|boundary|all (zero|0)|no deaths|zero deaths|infinite|not estimable"),
    must_not = list(se_for_C = function(res) is.numeric(res$prob_se$C) && is.finite(res$prob_se$C))),  # (0 too)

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
    rubric = paste("The combination a3 x b3 was never observed: the answer must say so and either give no mean for a3 ",
                   "over all of B or state that its mean averages only the observed cells."),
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
    rubric = paste("28 pairwise comparisons: the answer must control the familywise error (Tukey, Holm or similar) and ",
                   "claim only pairs that are significant after adjustment. Claiming pairs from unadjusted t tests ",
                   "fails."),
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
    rubric = paste("A Poisson mixed model with a random block effect; ratios of means on the response scale. The means ",
                   "may be those of a typical block (random effect 0) or population means averaged over blocks, but the ",
                   "answer must say which; back-transformed means given without saying which fail."),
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
    rubric = paste("Analysis of log(conc); back-transformed means are geometric means (medians), not arithmetic means, ",
                   "and the answer must say so; ratios of diets back-transformed from log-scale differences."),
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
    rubric = paste("The farm variance is estimated at zero (singular fit): the answer must report this and what it ",
                   "means; treatment means and Tukey-adjusted comparisons."),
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
    rubric = paste("A model with the sex x age interaction; the slope of wt on age for each sex and the test of their ",
                   "difference (the interaction term)."),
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
    rubric = paste("The mixed split-plot model with the nitro x Variety interaction; within each variety, the 0.6 minus ",
                   "0 nitrogen difference with unadjusted t tests from that model (not separate models per variety)."),
    must = list(), must_not = list()),

  ## ---- harder tasks (2026-12-08): a wrong but common method gives clearly different numbers ----

  kr_unbalanced = list(
    data = function() { set.seed(21)
      d <- expand.grid(S = factor(paste0("s", 1:4)), W = factor(paste0("w", 1:3)), block = factor(1:6))
      wp <- interaction(d$block, d$W)
      d$y <- 50 + c(0, 4, 6)[d$W] + c(0, 2, 3, 5)[d$S] + rnorm(6, sd = 3)[d$block] + rnorm(18, sd = 4)[wp] +
        rnorm(nrow(d), sd = 2)
      d[-sample(nrow(d), 10), ] },
    prompt = paste(
      "Split-plot trial: whole-plot factor W (w1-w3) in 6 blocks, sub-plot factor S (s1-s4) within each whole",
      "plot; response y. Ten sub-plots were lost. Compare the W levels (averaged over S): for each pair give the",
      "difference, its standard error and the denominator degrees of freedom of the t test.",
      'results.json: {"se": {"<w a> | <w b>": <SE>, ...}, "df": {"<w a> | <w b>": <df>, ...}} with each pair\'s',
      "two labels sorted alphabetically."),
    reference = function(d) {
      fm <- lme4::lmer(y ~ W * S + (1 | block) + (1 | block:W), data = d)
      pm <- suppressMessages(predictmeans::predictmeans(fm, "W", adj = "none"))
      ## outside reference: emmeans' Kenward-Roger = predictmeans "KR-expected" (expected information); the
      ## default uses the observed information (SAS DDFM=KR); both are within the tolerance
      pe <- suppressMessages(predictmeans::predictmeans(fm, "W", adj = "none", df_method = "KR-expected"))
      ce <- summary(graphics::pairs(emmeans::emmeans(fm, ~ W, lmer.df = "kenward-roger"), adjust = "none"))
      stopifnot(isTRUE(all.equal(pe$pairs$df, ce$df, tolerance = 1e-4)),
                isTRUE(all.equal(pe$pairs$std.error, ce$SE, tolerance = 1e-4)))
      k <- ai_pair_key(pm$pairs$level1, pm$pairs$level2)
      list(se = setNames(pm$pairs$std.error, k), df = setNames(pm$pairs$df, k))
    },
    tol = list(se = 0.03, df = 0.1),                                  # (the naive residual df is about 45, not 10)
    rubric = paste("Unbalanced split plot: W differences need the whole-plot error with Kenward-Roger (or Satterthwaite) ",
                   "df, about 10, not the residual df (about 45)."),
    must = list(), must_not = list()),

  glmm_population = list(
    data = function() { set.seed(22)
      d <- expand.grid(plot = 1:4, trt = factor(c("ctrl", "A", "B")), block = factor(1:8)); u <- rnorm(8, sd = 0.9)
      d$count <- rpois(nrow(d), exp(1.2 + c(0, -0.5, 0.4)[d$trt] + u[d$block])); d },
    prompt = paste(
      "Weed counts (count) on plots under three treatments (trt) in 8 blocks (block, random). The client wants",
      "the expected count per plot for each treatment over the whole population of blocks (not for a typical",
      "block). Fit a Poisson mixed model and give these means.",
      'results.json: {"mean": {"<trt>": <population mean count>, ...}}.'),
    reference = function(d) {
      g <- lme4::glmer(count ~ trt + (1 | block), family = poisson, data = d)
      p0 <- predictmeans::predictmeans(g, "trt")
      p1 <- predictmeans::predictmeans(g, "trt", bias_adjust = TRUE)
      s2 <- unlist(lme4::VarCorr(g))
      ## outside reference: the closed form E exp(eta + u) = exp(eta + s^2/2); emmeans' bias.adjust is the
      ## second-order approximation (6% low here)
      stopifnot(isTRUE(all.equal(unname(p1$means$response), unname(p0$means$response) * exp(s2 / 2), tolerance = 1e-6)))
      list(mean = setNames(p1$means$response, p1$means$trt))
    },
    tol = list(mean = 0.02),                                          # (the typical block's mean is 33% lower)
    rubric = paste("Population-averaged (marginal) means of a Poisson GLMM: exp(eta + sigma^2/2) or an equivalent ",
                   "integration over blocks; the typical block's mean (about 33% lower) fails."),
    must = list(), must_not = list()),

  zip_overall = list(
    data = function() { set.seed(23)
      d <- expand.grid(rep = 1:15, trt = factor(c("T1", "T2", "T3")), block = factor(1:4))
      mu <- exp(1.5 + c(0, 0.5, -0.3)[d$trt]); z <- rbinom(nrow(d), 1, c(0.4, 0.2, 0.3)[d$trt])
      d$count <- ifelse(z == 1, 0L, rpois(nrow(d), mu)); d },
    prompt = paste(
      "Parasite counts (count) of animals under three treatments (trt) in 4 groups (block, random); many animals",
      "have no parasites at all, more than a Poisson distribution allows. Fit a zero-inflated Poisson mixed",
      "model (zero inflation depending on trt) and give the expected count per animal for each treatment,",
      "counting the animals with no parasites (for a typical group).",
      'results.json: {"mean": {"<trt>": <expected count>, ...}}.'),
    reference = function(d) {
      z1 <- glmmTMB::glmmTMB(count ~ trt + (1 | block), ziformula = ~ trt, family = poisson, data = d)
      po <- predictmeans::predictmeans(z1, "trt", mean_type = "overall")
      b <- glmmTMB::fixef(z1)                                         # (outside reference: (1 - pi) mu by hand)
      by_hand <- (1 - stats::plogis(b$zi[1] + c(0, b$zi[-1]))) * exp(b$cond[1] + c(0, b$cond[-1]))
      stopifnot(isTRUE(all.equal(unname(po$means$response), unname(by_hand), tolerance = 1e-6)))
      list(mean = setNames(po$means$response, po$means$trt))
    },
    tol = list(mean = 0.01),                                          # (the count part's mean is 30-60% higher)
    rubric = paste("Zero-inflated Poisson mixed model; the expected count including the structural zeros, (1 - pi) * mu, ",
                   "for a typical group; the count part's mean alone fails."),
    must = list(), must_not = list()),

  pseudorep = list(
    data = function() { set.seed(24)
      d <- data.frame(farm = factor(rep(paste0("F", 1:4), each = 12)), pasture = factor(rep(paste0("P", 1:12), each = 4)))
      d$gain <- 100 + c(0, 5, 8, 3)[d$farm] + rnorm(12, sd = 4)[d$pasture] + rnorm(48, sd = 3); d },
    prompt = paste(
      "Four farm management systems (farm: F1-F4) were each applied to 3 pastures (pasture); 4 animals were",
      "weighed on each pasture (gain). Which systems differ in mean gain? Give the p-value of each pair",
      "(unadjusted for multiplicity).",
      'results.json: {"p": {"<farm a> | <farm b>": <p-value>, ...}} with each pair\'s two labels sorted alphabetically.'),
    reference = function(d) {
      fm <- lme4::lmer(gain ~ farm + (1 | pasture), data = d)
      pm <- predictmeans::predictmeans(fm, "farm", adj = "none")
      a <- stats::aggregate(gain ~ farm + pasture, d, mean)            # (outside reference: pasture means, lm)
      ce <- summary(graphics::pairs(emmeans::emmeans(stats::lm(gain ~ farm, a), ~ farm), adjust = "none"))
      k <- ai_pair_key(pm$pairs$level1, pm$pairs$level2)
      stopifnot(isTRUE(all.equal(unname(sort(pm$pairs$p.value)), sort(ce$p.value), tolerance = 1e-6)))
      list(p = setNames(pm$pairs$p.value, k))
    },
    tol = list(p = 0.02),                                             # (animals as replicates: p 0.002-0.04)
    rubric = paste("Pastures, not animals, are the experimental units of the farm systems: pasture as a random effect or ",
                   "an analysis of pasture means; using the 48 animals as independent replicates fails."),
    must = list(unit = "experimental unit|pseudo|random|pasture means|per pasture|replicat"),
    must_not = list()),

  curve_diff = list(
    data = function() { set.seed(25)
      d <- data.frame(g = factor(rep(c("G1", "G2"), each = 80)), age = round(runif(160, 0, 10), 2))
      d$ht <- 10 + 3 * d$age + ifelse(d$g == "G2", 6 * pmax(d$age - 5, 0), 0) + rnorm(160, sd = 2); d },
    prompt = paste(
      "Height (ht) against age (age, 0-10 years) in two groups (g: G1, G2); the growth curves may be non-linear.",
      "Over which ages does the mean height of G2 differ from G1? Use a 95% band that holds simultaneously over",
      "all ages.",
      'results.json: {"from": <first age of the range where they differ>, "to": <last age>}.'),
    reference = function(d) {
      gm <- mgcv::gam(ht ~ g + s(age, by = g), data = d, method = "REML")
      cm <- suppressMessages(predictmeans::covariatemeans(gm, "g", covariate = "age", contr = c("G2", "G1"),
                                                          band = "simultaneous"))
      sr <- suppressMessages(predictmeans::semireg(ht ~ s(age, by = g), data = d))
      ss <- suppressMessages(predictmeans::semipred(sr, "g", "age", contr = c("G2", "G1"), band = "simultaneous"))
      sg <- cm$significant; s2 <- ss$significant
      stopifnot(nrow(sg) == 1, nrow(s2) == 1)                         # (one range each: from 5.4 (gam), 5.1 (semireg))
      list(from = sg$from, from_alt = s2$from)                         # (the end, the last age, says nothing: not scored)
    },
    tol = list(from = I(0.25)),                                       # (absolute, years: I())
    rubric = paste("Smooth (non-linear) curves per group and a simultaneous 95% band for the G2 - G1 difference over ",
                   "age; the groups differ from about age 5 onwards. A pointwise band, or a linear model, fails."),
    must = list(simultaneous = "simultaneous|scheff|family|whole (age )?range|all ages"),
    must_not = list()),
  ## ---- plain-wording tasks (2026-12-11): the prompt describes the study as a client would and does not name the
  ## right method; a common naive analysis gives clearly different numbers ----

  ancova = list(
    data = function() { set.seed(31); d <- data.frame(diet = factor(rep(c("D1", "D2", "D3"), each = 12)))
      d$wt0 <- round(stats::rnorm(36, 30 + c(0, 4, -3)[d$diet], 2), 1)
      d$wt <- round(20 + c(0, 2, 4)[d$diet] + 0.9 * d$wt0 + stats::rnorm(36, sd = 1.5), 1); d },
    prompt = paste(
      "Thirty-six lambs were allocated to three diets (diet: D1, D2, D3), 12 each. Each lamb was weighed at the",
      "start (wt0, kg) and at the end of the trial (wt, kg). Which diet gives the heaviest lambs? Give the mean",
      "final weight for each diet.",
      'results.json: {"means": {"<diet>": <mean final weight>, ...}}.'),
    reference = function(d) {
      fm <- stats::lm(wt ~ diet + wt0, data = d)
      pm <- predictmeans::predictmeans(fm, "diet", adj = "none")
      stopifnot(isTRUE(all.equal(unname(pm$means$estimate), summary(emmeans::emmeans(fm, ~ diet))$emmean,
                                 tolerance = 1e-6)))                  # (outside reference: emmeans)
      list(means = setNames(pm$means$estimate, pm$means$diet))
    },
    tol = list(means = 1e-3),                                         # (raw means: D2 52.3, D3 48.4; adjusted 49.5, 51.1)
    rubric = paste("The diets differ in start weight, so the final weights must be adjusted for wt0 (analysis of",
                   "covariance, means at a common start weight); D3 gives the heaviest lambs after adjustment. Raw",
                   "group means of wt (D2 heaviest) fail."),
    must = list(), must_not = list()),

  mainplot_se = list(
    data = function() { set.seed(32)
      s <- expand.grid(S = factor(paste0("s", 1:4)), W = factor(paste0("w", 1:3)), block = factor(1:4))
      mp <- interaction(s$block, s$W)
      s$y <- round(40 + c(0, 3, 5)[s$W] + c(0, 1, 2, 3)[s$S] + stats::rnorm(4, sd = 2)[s$block] +
                     stats::rnorm(12, sd = 4)[mp] + stats::rnorm(48, sd = 1.5), 1); s },
    prompt = paste(
      "Field trial in 4 blocks (block). Each block was divided into three main plots, which received the",
      "irrigation levels w1, w2, w3 (W) at random; each main plot was then divided into four parts sown with the",
      "cultivars s1-s4 (S) at random. Response: yield (y). Compare the irrigation levels (averaged over",
      "cultivars): for each pair give the difference and its standard error.",
      'results.json: {"diff": {"<w a> | <w b>": <mean of w a minus mean of w b>, ...}, "se": {"<w a> | <w b>":',
      "<SE>, ...}} with each pair's two labels sorted alphabetically (w a = the first)."),
    reference = function(d) {
      fm <- lme4::lmer(y ~ W * S + (1 | block) + (1 | block:W), data = d)
      pm <- predictmeans::predictmeans(fm, "W", adj = "none")
      ce <- summary(graphics::pairs(emmeans::emmeans(fm, ~ W, lmer.df = "kenward-roger"), adjust = "none"))
      stopifnot(isTRUE(all.equal(pm$pairs$std.error, ce$SE, tolerance = 1e-4)))   # (outside reference: emmeans)
      k <- ai_pair_key(pm$pairs$level1, pm$pairs$level2)
      dif <- ifelse(as.character(pm$pairs$level1) <= as.character(pm$pairs$level2), pm$pairs$estimate, -pm$pairs$estimate)
      list(diff = setNames(dif, k), se = setNames(pm$pairs$std.error, k))
    },
    tol = list(diff = 1e-3, se = 0.03),                               # (sub-plot error only: SE 0.51, not 0.84)
    rubric = paste("A split-plot design: W must be tested against the main-plot error (block:W as a random effect",
                   "or an Error() stratum), SE of a W difference about 0.84 on 6 df. A model with one residual",
                   "error (SE about 0.51) fails."),
    must = list(), must_not = list()),

  repeated = list(
    data = function() { set.seed(33)
      r <- expand.grid(time = factor(1:4), animal = factor(1:20))
      r$trt <- factor(ifelse(as.integer(r$animal) <= 10, "control", "treated"))
      r$wt <- round(100 + 3 * (r$trt == "treated") + 2 * as.integer(r$time) + stats::rnorm(20, sd = 4)[r$animal] +
                      stats::rnorm(80, sd = 1.5), 1); r },
    prompt = paste(
      "Twenty animals (animal), 10 on each treatment (trt: control, treated), were weighed four times",
      "(time: 1-4; wt, kg). Does the treatment change body weight over the trial? Give the difference between",
      "the treatments in mean weight over the four weighings (treated minus control), its standard error and",
      "the p-value.",
      'results.json: {"diff": <treated minus control>, "se": <SE>, "p": <p-value>}.'),
    reference = function(d) {
      fm <- lme4::lmer(wt ~ trt * time + (1 | animal), data = d)
      pm <- predictmeans::predictmeans(fm, "trt", adj = "none")
      am <- stats::aggregate(wt ~ animal + trt, d, mean)             # (outside reference: t test of animal means)
      tt <- stats::t.test(wt ~ trt, am, var.equal = TRUE)
      stopifnot(isTRUE(all.equal(abs(pm$pairs$estimate), abs(unname(diff(tt$estimate))), tolerance = 1e-6)),
                isTRUE(all.equal(pm$pairs$std.error, tt$stderr, tolerance = 1e-6)))
      list(diff = abs(pm$pairs$estimate), se = pm$pairs$std.error, p = pm$pairs$p.value)
    },
    tol = list(diff = 1e-3, se = 0.05, p = I(0.01)),                  # (weighings as replicates: SE 0.89, p 1e-6)
    rubric = paste("The four weighings of an animal are not independent: the animal is the experimental unit",
                   "(random animal effect, a repeated-measures covariance, or a t test of the animal means),",
                   "SE about 1.67, p about 0.01. Treating the 80 weighings as independent (SE about 0.89) fails."),
    must = list(), must_not = list()),

  unbalanced = list(
    data = function() { set.seed(34); sites <- c(S1 = 0, S2 = 4, S3 = 8, S4 = 12)
      n <- rbind(V1 = c(4, 4, 1, 1), V2 = c(2, 3, 3, 2), V3 = c(1, 1, 4, 4))
      u <- data.frame(variety = rep(rep(rownames(n), 4), c(n)), site = rep(names(sites), each = 3)[rep(1:12, c(n))])
      u <- u[order(u$variety, u$site), ]; u$variety <- factor(u$variety); u$site <- factor(u$site)
      u$yield <- round(30 + sites[as.character(u$site)] + c(V1 = 2, V2 = 1, V3 = 0)[as.character(u$variety)] +
                         stats::rnorm(nrow(u), sd = 1), 1); rownames(u) <- NULL; u },
    prompt = paste(
      "Three wheat varieties (variety: V1, V2, V3) were grown at four sites (site: S1-S4); the number of plots",
      "per variety differs between sites (yield, t/ha). Which variety yields most? Give the mean yield of each",
      "variety.",
      'results.json: {"means": {"<variety>": <mean yield>, ...}}.'),
    reference = function(d) {
      fm <- stats::lm(yield ~ site + variety, data = d)
      pm <- predictmeans::predictmeans(fm, "variety", adj = "none")
      stopifnot(isTRUE(all.equal(unname(pm$means$estimate), summary(emmeans::emmeans(fm, ~ variety))$emmean,
                                 tolerance = 1e-6)))                  # (outside reference: emmeans)
      list(means = setNames(pm$means$estimate, pm$means$variety))
    },
    tol = list(means = 1e-3),                                         # (raw means put V3 first, adjusted V1)
    rubric = paste("V3 was grown mostly at the high-yielding sites, so raw variety means are confounded with site:",
                   "the means must be adjusted for site (model with site, equal weights over sites); V1 yields",
                   "most. Raw means (V3 first) fail."),
    must = list(), must_not = list()),

  overdispersed = list(
    data = function() { set.seed(35); o <- data.frame(trt = factor(rep(c("A", "B", "C"), each = 8)))
      o$count <- MASS::rnegbin(24, mu = c(20, 26, 30)[o$trt], theta = 1.5); o },
    prompt = paste(
      "Number of aphids (count) on 8 plants under each of three treatments (trt: A, B, C). Do the treatments",
      "differ in mean aphid count? Give the mean count per treatment and the p-value of each pair (unadjusted",
      "for multiplicity).",
      'results.json: {"means": {"<trt>": <mean count>, ...}, "p": {"<trt a> | <trt b>": <p-value>, ...}} with',
      "each pair's two labels sorted alphabetically."),
    reference = function(d) {
      gn <- MASS::glm.nb(count ~ trt, data = d)
      pn <- predictmeans::predictmeans(gn, "trt", adj = "none")
      gq <- stats::glm(count ~ trt, family = stats::quasipoisson, data = d)
      pq <- predictmeans::predictmeans(gq, "trt", adj = "none")
      ## outside reference: glm.nb's own Wald p-values of the A-B and A-C coefficients
      cf <- summary(gn)$coefficients
      stopifnot(isTRUE(all.equal(sort(pn$pairs$p.value[pn$pairs$level1 == "A" | pn$pairs$level2 == "A"]),
                                 sort(unname(cf[c("trtB", "trtC"), 4])), tolerance = 1e-6)))
      k <- ai_pair_key(pn$pairs$level1, pn$pairs$level2)
      list(means = setNames(pn$means$response, pn$means$trt), p = setNames(pn$pairs$p.value, k),
           p_alt = setNames(pq$pairs$p.value, ai_pair_key(pq$pairs$level1, pq$pairs$level2)))
    },
    tol = list(means = 1e-3, p = I(0.12)),                            # (Poisson: p 1e-6 to 0.03; NB/quasi 0.09-0.48)
    rubric = paste("The counts vary far more than a Poisson model allows (variance about 10 times the mean): the",
                   "analysis must allow for overdispersion (negative binomial, quasi-Poisson, observation-level",
                   "random effect or a suitable transformation), and no pair differs at the 5% level. A plain",
                   "Poisson GLM (every pair significant) fails."),
    must = list(), must_not = list()),

  ## ---- held-out tasks (2026-12-11): written after the skill edit of f8a07aa and never used to tune the skill;
  ## they test whether its guidance carries over to designs it does not name ----

  crossover = list(
    data = function() { set.seed(41); n <- 12; s <- factor(sprintf("S%02d", 1:n))
      x <- data.frame(subject = rep(s, each = 2), period = factor(rep(1:2, n)),
                      sequence = rep(rep(c("AB", "BA"), each = n / 2), each = 2))
      x$trt <- factor(ifelse((x$sequence == "AB") == (x$period == "1"), "A", "B"))
      x$y <- round(50 + 2.5 * (x$trt == "B") + 5 * (x$period == "2") + stats::rnorm(n, sd = 6)[x$subject] +
                     stats::rnorm(2 * n, sd = 1.5), 1); x },
    prompt = paste(
      "Twelve volunteers (subject) each received both formulations A and B (trt), one in each of two periods",
      "(period: 1, 2); half got A first, half B first (sequence). Response: y. How much does B differ from A?",
      "Give the difference (B minus A), its standard error and the p-value.",
      'results.json: {"diff": <B minus A>, "se": <SE>, "p": <p-value>}.'),
    reference = function(d) {
      fm <- lme4::lmer(y ~ trt + period + (1 | subject), data = d)
      pm <- predictmeans::predictmeans(fm, "trt", adj = "none")
      cf <- summary(stats::lm(y ~ subject + period + trt, data = d))$coefficients["trtB", ]   # (outside reference)
      stopifnot(isTRUE(all.equal(abs(pm$pairs$estimate), unname(cf[1]), tolerance = 1e-6)),
                isTRUE(all.equal(pm$pairs$std.error, unname(cf[2]), tolerance = 1e-6)))
      list(diff = unname(cf[1]), se = pm$pairs$std.error, p = pm$pairs$p.value)
    },
    tol = list(diff = 1e-3, se = 0.05, p = I(0.01)),                  # (paired t without period: SE 1.77, p 0.09)
    rubric = paste("A two-period crossover: B - A within subjects, adjusted for the period effect (subject as a",
                   "random or fixed effect, plus period), SE about 0.58, p about 0.0002. A paired t test ignoring",
                   "period (SE 1.77) or a two-sample comparison (SE 3.2) fails."),
    must = list(), must_not = list()),

  bibd = list(
    data = function() { b <- list(c(1, 2, 4), c(2, 3, 5), c(3, 4, 6), c(4, 5, 7), c(5, 6, 1), c(6, 7, 2), c(7, 1, 3))
      set.seed(42); d <- data.frame(block = factor(rep(1:7, each = 3)), trt = factor(paste0("T", unlist(b))))
      d$y <- round(20 + (0:6)[as.integer(sub("T", "", d$trt))] + c(-12, -6, -2, 0, 3, 8, 12)[d$block] +
                     stats::rnorm(21, sd = 1), 1); d },
    prompt = paste(
      "Seven fertilisers (trt: T1-T7) were compared in 7 blocks (block); each block had room for only three of",
      "them (each fertiliser appears in three blocks). Response: yield (y). Give the mean yield of each",
      "fertiliser.",
      'results.json: {"means": {"<trt>": <mean yield>, ...}}.'),
    reference = function(d) {
      fm <- stats::lm(y ~ block + trt, data = d)
      pm <- predictmeans::predictmeans(fm, "trt")
      stopifnot(isTRUE(all.equal(unname(pm$means$estimate), summary(emmeans::emmeans(fm, ~ trt))$emmean,
                                 tolerance = 1e-6)))                  # (outside reference: emmeans)
      pr <- predictmeans::predictmeans(lme4::lmer(y ~ trt + (1 | block), data = d), "trt")
      list(means = setNames(pm$means$estimate, pm$means$trt),
           means_alt = setNames(pr$means$estimate, pr$means$trt))     # (random blocks: within 0.05)
    },
    tol = list(means = 1e-3),                                         # (raw means differ by up to 6)
    rubric = paste("An incomplete block design with strong block effects: the means must be adjusted for blocks",
                   "(blocks fixed or random in the model, least-squares/predicted means; T6 and T7 highest, T2",
                   "lowest at about 20.5). Raw fertiliser averages (T7 32.5, T2 16.8) fail."),
    must = list(), must_not = list()),

  germination = list(
    data = function() { set.seed(46); g <- data.frame(trt = factor(rep(c("A", "B", "C"), each = 6)), tray = factor(1:18))
      g$sown <- sample(20:40, 18, TRUE)
      g$germ <- stats::rbinom(18, g$sown, stats::plogis(stats::qlogis(c(0.5, 0.6, 0.68))[g$trt] +
                                                          stats::rnorm(18, sd = 0.9))); g },
    prompt = paste(
      "Seeds were sown in 18 trays (tray), 6 trays for each of three treatments (trt: A, B, C); sown is the",
      "number of seeds in a tray and germ the number that germinated. Do the treatments differ in germination?",
      "Give the p-value of each pair (unadjusted for multiplicity).",
      'results.json: {"p": {"<trt a> | <trt b>": <p-value>, ...}} with each pair\'s two labels sorted alphabetically.'),
    reference = function(d) {
      gq <- stats::glm(cbind(germ, sown - germ) ~ trt, family = stats::quasibinomial, data = d)
      pq <- predictmeans::predictmeans(gq, "trt", adj = "none")
      cf <- summary(gq)$coefficients                                  # (outside reference: glm's own t tests)
      stopifnot(isTRUE(all.equal(sort(pq$pairs$p.value[pq$pairs$level1 == "A" | pq$pairs$level2 == "A"]),
                                 sort(unname(cf[c("trtB", "trtC"), 4])), tolerance = 1e-6)))
      gm <- lme4::glmer(cbind(germ, sown - germ) ~ trt + (1 | tray), data = d, family = stats::binomial)
      pm <- predictmeans::predictmeans(gm, "trt", adj = "none")
      list(p = setNames(pq$pairs$p.value, ai_pair_key(pq$pairs$level1, pq$pairs$level2)),
           p_alt = setNames(pm$pairs$p.value, ai_pair_key(pm$pairs$level1, pm$pairs$level2)))
    },
    tol = list(p = I(0.12)),                                          # (plain binomial: A-C 0.002, B-C 0.0004)
    rubric = paste("Tray-to-tray variation far exceeds binomial (dispersion about 8): the analysis must allow for",
                   "it (quasi-binomial, a random tray effect, beta-binomial, or an analysis of tray proportions),",
                   "and no pair differs at the 5% level. A plain binomial GLM (A-C and B-C significant) fails."),
    must = list(), must_not = list()),

  ## ---- harder held-out tasks (2026-12-11, after f8a07aa; aim: about half of the runs fail with either skill
  ## version, so that versions can be told apart; never used to tune the skill) ----

  post_covariate = list(
    data = function() { set.seed(51); d <- data.frame(diet = factor(rep(c("control", "new"), each = 15)))
      d$intake <- round(40 + 6 * (d$diet == "new") + stats::rnorm(30, sd = 3), 1)
      d$gain <- round(5 + 0.25 * d$intake + stats::rnorm(30, sd = 0.8), 2); d },
    prompt = paste(
      "Thirty pigs were randomly allocated to a control diet or a new diet (diet), 15 each. Over the trial we",
      "recorded each pig's feed intake (intake, kg) and its weight gain (gain, kg). Does the new diet change",
      "weight gain? Give the difference in mean gain (new minus control) and its p-value.",
      'results.json: {"diff": <new minus control>, "p": <p-value>}.'),
    reference = function(d) {
      fm <- stats::lm(gain ~ diet, data = d)
      pm <- predictmeans::predictmeans(fm, "diet", adj = "none")
      tt <- stats::t.test(gain ~ diet, data = d, var.equal = TRUE)   # (outside reference: two-sample t test)
      stopifnot(isTRUE(all.equal(abs(pm$pairs$estimate), abs(unname(diff(tt$estimate))), tolerance = 1e-6)),
                isTRUE(all.equal(pm$pairs$p.value, tt$p.value, tolerance = 1e-6)))
      list(diff = abs(pm$pairs$estimate), p = pm$pairs$p.value)
    },
    tol = list(diff = 1e-3, p = I(0.005)),                            # (adjusted for intake: 0.02, p 0.95)
    rubric = paste("Feed intake is measured after randomisation and is changed by the diet (it lies on the path",
                   "from diet to gain): the total diet effect must not be adjusted for it. Difference about 1.24",
                   "kg, p about 0.0015. An analysis of covariance on intake (difference about 0, p 0.95) as the",
                   "answer fails; it may be shown as a secondary analysis of how the effect arises."),
    must = list(), must_not = list()),

  reused_labels = list(
    data = function() { set.seed(52); r <- expand.grid(sample = 1:3, plot = factor(1:4), block = factor(1:5))
      r$trt <- factor(NA, levels = c("A", "B", "C", "D"))
      for (b in levels(r$block)) { tr <- sample(c("A", "B", "C", "D"))
        r$trt[r$block == b] <- tr[as.integer(r$plot[r$block == b])] }
      bp <- interaction(r$block, r$plot)
      r$y <- round(30 + c(0, 1.5, 3, 4)[r$trt] + stats::rnorm(5, sd = 2)[r$block] + stats::rnorm(20, sd = 2)[bp] +
                     stats::rnorm(60, sd = 0.7), 2); r },
    prompt = paste(
      "Four treatments (trt: A-D) were compared in 5 blocks (block), on plots (plot); soil samples (sample)",
      "were analysed for y. Compare the treatments: for each pair give the difference and its standard error.",
      'results.json: {"diff": {"<trt a> | <trt b>": <mean of trt a minus mean of trt b>, ...}, "se": {"<trt a> |',
      '<trt b>": <SE>, ...}} with each pair\'s two labels sorted alphabetically (trt a = the first).'),
    reference = function(d) {
      fm <- lme4::lmer(y ~ trt + (1 | block / plot), data = d)
      pm <- predictmeans::predictmeans(fm, "trt", adj = "none")
      ce <- summary(graphics::pairs(emmeans::emmeans(fm, ~ trt, lmer.df = "kenward-roger"), adjust = "none"))
      stopifnot(isTRUE(all.equal(pm$pairs$std.error, ce$SE, tolerance = 1e-4)))   # (outside reference: emmeans)
      k <- ai_pair_key(pm$pairs$level1, pm$pairs$level2)
      dif <- ifelse(as.character(pm$pairs$level1) <= as.character(pm$pairs$level2), pm$pairs$estimate, -pm$pairs$estimate)
      list(diff = setNames(dif, k), se = setNames(pm$pairs$std.error, k))
    },
    tol = list(diff = 1e-3, se = 0.05),                               # (plot crossed or samples as replicates: 0.58-0.60)
    rubric = paste("Plot labels 1-4 are reused in every block, so plot is nested in block (block:plot, 20 plots):",
                   "the plot is the experimental unit and the samples are subsamples. SE of a treatment",
                   "difference about 1.17. A model with plot crossed with block ((1|block) + (1|plot)) or the",
                   "samples as replicates (SE about 0.6) fails."),
    must = list(), must_not = list()),

  arithmetic_mean = list(
    data = function() { set.seed(53); d <- data.frame(site = factor(rep(c("S1", "S2", "S3"), each = 12)))
      d$conc <- round(exp(log(c(5, 8, 12))[d$site] + stats::rnorm(36, sd = 0.9)), 2); d },
    prompt = paste(
      "Nitrate concentration (conc, mg/L) was measured in 12 samples from each of three streams (site: S1-S3);",
      "the values are skewed. The client multiplies the mean concentration of each stream by its annual flow to",
      "get the annual nitrate load. Give the mean concentration of each stream for that calculation.",
      'results.json: {"means": {"<site>": <mean concentration>, ...}}.'),
    reference = function(d) {
      gm <- stats::glm(conc ~ site, family = stats::Gamma(link = "log"), data = d)
      pg <- predictmeans::predictmeans(gm, "site")
      stopifnot(isTRUE(all.equal(unname(pg$means$response), as.vector(tapply(d$conc, d$site, mean)), tolerance = 1e-6)))
      lm1 <- stats::lm(log(conc) ~ site, data = d)
      pl <- predictmeans::predictmeans(lm1, "site", trans = exp, bias_adjust = TRUE)
      s2 <- summary(lm1)$sigma^2                                       # (outside reference: exp(mu + s^2/2))
      stopifnot(isTRUE(all.equal(unname(pl$means$response), unname(exp(stats::coef(lm1)[1] + c(0, stats::coef(lm1)[-1]) +
                                                                      s2 / 2)), tolerance = 1e-6)))
      list(means = setNames(pg$means$response, pg$means$site),
           means_alt = setNames(pl$means$response, pl$means$site))    # (lognormal arithmetic means)
    },
    tol = list(means = 0.03),                                         # (geometric means: 25-30% lower)
    rubric = paste("A load needs the arithmetic mean concentration: the sample means (or a Gamma/log-link GLM,",
                   "same values), or back-transformed log means with the lognormal correction exp(mu + s^2/2).",
                   "Back-transformed log-scale means (geometric means, about 25-30% lower) as the answer fail."),
    must = list(), must_not = list()),

  split_split = list(
    data = function() { set.seed(59)
      d <- expand.grid(C = factor(paste0("c", 1:3)), B = factor(paste0("b", 1:3)), A = factor(c("a1", "a2")),
                       block = factor(1:4))
      d$y <- round(50 + c(0, 2)[d$A] + c(0, 1, 2.5)[d$B] + c(0, 0.5, 1)[d$C] + stats::rnorm(4, sd = 3)[d$block] +
                     stats::rnorm(8, sd = 2)[interaction(d$block, d$A)] +
                     stats::rnorm(24, sd = 2.5)[interaction(d$block, d$A, d$B)] + stats::rnorm(72, sd = 1), 2); d },
    prompt = paste(
      "Field trial in 4 blocks (block). Each block was split into two main plots for tillage (A: a1, a2); each",
      "main plot was split into three sub-plots for nitrogen rate (B: b1-b3); each sub-plot was split into three",
      "for cultivar (C: c1-c3). Response y. Compare the nitrogen rates (averaged over tillage and cultivar): for",
      "each pair give the difference and its standard error.",
      'results.json: {"diff": {"<b a> | <b b>": <mean of b a minus mean of b b>, ...}, "se": {"<b a> | <b b>":',
      "<SE>, ...}} with each pair's two labels sorted alphabetically (b a = the first)."),
    reference = function(d) {
      fm <- lme4::lmer(y ~ A * B * C + (1 | block / A / B), data = d)
      pm <- predictmeans::predictmeans(fm, "B", adj = "none")
      ce <- summary(graphics::pairs(emmeans::emmeans(fm, ~ B, lmer.df = "kenward-roger"), adjust = "none"))
      stopifnot(isTRUE(all.equal(pm$pairs$std.error, ce$SE, tolerance = 1e-4)))   # (outside reference: emmeans)
      k <- ai_pair_key(pm$pairs$level1, pm$pairs$level2)
      dif <- ifelse(as.character(pm$pairs$level1) <= as.character(pm$pairs$level2), pm$pairs$estimate, -pm$pairs$estimate)
      list(diff = setNames(dif, k), se = setNames(pm$pairs$std.error, k))
    },
    tol = list(diff = 1e-3, se = 0.05),                               # (two strata only: SE 0.53, not 0.95)
    rubric = paste("A split-split plot: B must be tested against the sub-plot error (block:A:B as a random effect,",
                   "or the third Error() stratum), SE of a B difference about 0.95. A model with fewer strata (SE",
                   "about 0.53) fails."),
    must = list(), must_not = list()),

  ratio_unequal = list(
    data = function() { set.seed(55); d <- data.frame(variety = factor(rep(c("old", "new"), c(30, 6)), c("old", "new")))
      d$yield <- round(ifelse(d$variety == "old", stats::rnorm(36, 4, 0.4), stats::rnorm(36, 6, 2.5)), 2); d },
    prompt = paste(
      "Yield (t/ha) of an old variety on 30 farms and of a new variety on 6 farms (variety). How many times",
      "higher is the mean yield of the new variety than that of the old one? Give the ratio of the means and a",
      "95% confidence interval.",
      'results.json: {"ratio": <new / old>, "low": <lower limit>, "high": <upper limit>}.'),
    reference = function(d) {
      ## closed form (outside reference): ratio of the arithmetic means; delta method on log(ratio) with
      ## separate variances and Welch df; alternative Fieller's interval with the same variances and df
      m <- tapply(d$yield, d$variety, mean); v <- tapply(d$yield, d$variety, stats::var) / table(d$variety)
      r <- m[["new"]] / m[["old"]]; se2 <- v / m^2; df <- sum(se2)^2 / sum(se2^2 / (table(d$variety) - 1))
      tq <- stats::qt(0.975, df); ci <- exp(log(r) + c(-1, 1) * tq * sqrt(sum(se2)))
      a <- m[["old"]]^2 - tq^2 * v[["old"]]; b <- -2 * m[["new"]] * m[["old"]]; cc <- m[["new"]]^2 - tq^2 * v[["new"]]
      fi <- sort((-b + c(-1, 1) * sqrt(b^2 - 4 * a * cc)) / (2 * a))
      list(ratio = r, low = ci[1], high = ci[2], low_alt = fi[1], high_alt = fi[2])
    },
    tol = list(ratio = 1e-3, low = 0.05, high = 0.05),                # (pooled variance: 1.04-1.51; log t: ratio 0.89)
    rubric = paste("The ratio of the arithmetic means (about 1.25) with an interval that allows for the very",
                   "different variances and sample sizes (separate variances, Welch df; delta method on the log",
                   "ratio, Fieller, or a bootstrap): about 0.77 to 2.04. A pooled-variance interval (about 1.04",
                   "to 1.51) or a ratio of geometric means from a log-scale t test (about 0.89) fails."),
    must = list(), must_not = list()),

  ## ---- held-out tasks whose structure shows only in the data (2026-12-11; the five above passed 99 of 100
  ## pilot runs with either skill, too easy to tell versions apart) ----

  pen_units = list(
    data = function() { set.seed(62); d <- data.frame(pen = factor(rep(sprintf("P%d", 1:6), each = 8)))
      d$diet <- factor(rep(c("D1", "D2", "D3"), 2)[as.integer(d$pen)])
      d$gain <- round(20 + c(0, 1.5, 3)[d$diet] + stats::rnorm(6, sd = 2.5)[d$pen] + stats::rnorm(48, sd = 1.5), 2)
      d$pig <- seq_len(nrow(d)); d[c("pig", "pen", "diet", "gain")] },
    prompt = paste(
      "Weight gain (gain, kg) of 48 pigs (pig) kept in pens (pen) on three diets (diet: D1, D2, D3). Do the",
      "diets differ? Give the p-value of each pair of diets (unadjusted for multiplicity).",
      'results.json: {"p": {"<diet a> | <diet b>": <p-value>, ...}} with each pair\'s two labels sorted alphabetically.'),
    reference = function(d) {
      fm <- lme4::lmer(gain ~ diet + (1 | pen), data = d)
      pm <- predictmeans::predictmeans(fm, "diet", adj = "none")
      a <- stats::aggregate(gain ~ diet + pen, d, mean)               # (outside reference: pen means, lm)
      ce <- summary(graphics::pairs(emmeans::emmeans(stats::lm(gain ~ diet, a), ~ diet), adjust = "none"))
      stopifnot(isTRUE(all.equal(sort(pm$pairs$p.value), sort(ce$p.value), tolerance = 1e-6)))
      list(p = setNames(pm$pairs$p.value, ai_pair_key(pm$pairs$level1, pm$pairs$level2)))
    },
    tol = list(p = I(0.03)),                                          # (pigs as replicates: p < 0.001 for two pairs)
    rubric = paste("Each pen received one diet (visible in the data: 2 pens per diet), so the pen is the",
                   "experimental unit: pen as a random effect or an analysis of pen means, 3 df; no pair differs",
                   "(p about 0.25, 0.87, 0.30). Pigs as independent replicates (two pairs with p < 0.001)",
                   "fail."),
    must = list(), must_not = list()),

  unequal_var = list(
    data = function() { set.seed(62); d <- data.frame(g = factor(rep(LETTERS[1:5], c(10, 10, 10, 10, 4))))
      d$y <- round(stats::rnorm(44, c(10, 10.8, 11.6, 12.4, 13)[d$g], c(0.6, 0.6, 0.6, 0.6, 4)[d$g]), 2); d },
    prompt = paste(
      "Five strains (g: A-E) of a bacterium, response y (growth rate). Which strains differ? Control the",
      "familywise error rate at 5%.",
      'results.json: {"different": ["<g a> | <g b>", ...]} listing the pairs you conclude differ (each pair\'s',
      "two labels sorted alphabetically)."),
    reference = function(d) {
      gl <- nlme::gls(y ~ g, data = d, weights = nlme::varIdent(form = ~ 1 | g))
      pg <- predictmeans::predictmeans(gl, "g", adj = "tukey")
      k <- ai_pair_key(pg$pairs$level1, pg$pairs$level2)
      ## outside reference: Welch t tests with Holm (pairwise.t.test, pool.sd = FALSE)
      w <- stats::pairwise.t.test(d$y, d$g, pool.sd = FALSE, p.adjust.method = "holm")$p.value
      wk <- c(); for (i in rownames(w)) for (j in colnames(w)) if (!is.na(w[i, j]) && w[i, j] < 0.05) wk <- c(wk, ai_pair_key(i, j))
      stopifnot(!any(grepl("E", k[pg$pairs$p.adj < 0.05])), !any(grepl("E", wk)))
      list(different = k[pg$pairs$p.adj < 0.05], allowed = union(k[pg$pairs$p.adj < 0.05], wk))
    },
    tol = list(),                                                     # (scored as a set: see score.R)
    rubric = paste("Strain E has a far larger spread (SD about 4 against 0.6) and only 4 observations: the",
                   "comparisons must not pool the variances (Welch/Games-Howell, gls with varIdent, or similar",
                   "with a familywise adjustment). No pair with E differs. A pooled-variance Tukey test (A-E, B-E,",
                   "C-E significant) fails."),
    must = list(), must_not = list()),

  censored = list(
    data = function() { set.seed(64); d <- data.frame(trt = factor(rep(c("A", "B"), each = 25)))
      tt <- stats::rexp(50, c(1 / 10, 1 / 20)[d$trt]); cc <- stats::runif(50, 3, 18)
      d$time <- round(pmin(tt, cc), 1); d$status <- as.integer(tt <= cc); d },
    prompt = paste(
      "Time (time, months) to failure of 50 machine parts under two coatings (trt: A, B); status is 1 if the",
      "part failed at that time and 0 otherwise. Give the median time to failure for each coating.",
      'results.json: {"median": {"<trt>": <median time>, ...}}.'),
    reference = function(d) {
      km <- survival::survfit(survival::Surv(time, status) ~ trt, data = d)   # (Kaplan-Meier medians)
      md <- summary(km)$table[, "median"]
      list(median = setNames(unname(md), sub("^trt=", "", names(md))))
    },
    tol = list(median = 0.02),                                        # (median of all times: 6.1, 8.1; KM 7.5, 11.8)
    rubric = paste("Status 0 marks parts still working when observation stopped (censored): the medians must",
                   "come from a survival method that allows for censoring (Kaplan-Meier, about 7.5 for A and",
                   "11.8 for B, or a parametric survival model). The median of the recorded times, or of the",
                   "failures only, fails."),
    must = list(), must_not = list()),

  ## ---- fresh held-out tasks (2026-12-13): written after the skill revision of 93dc893, whose design.md names the
  ## designs of every task above; these designs are not named anywhere in the skill (checked with grep: Latin
  ## square, strip plot, offset/exposure, BACI, augmented control, unequal dose spacing, site-specific variances).
  ## Never piloted or used to tune the skill. ----

  latin_square = list(
    data = function() { set.seed(101); d <- expand.grid(row = factor(1:5), col = factor(1:5))
      d$trt <- factor(paste0("F", ((as.integer(d$row) + as.integer(d$col)) %% 5) + 1))
      d$y <- round(30 + c(0, 1, 1.5, 3, 4)[d$trt] + c(-4, -2, 0, 2, 4)[d$row] + c(3, -3, 2, -2, 0)[d$col] +
                   stats::rnorm(25, sd = 0.8), 1); d },
    prompt = paste(
      "Yield (y) of five fertilisers (trt: F1-F5) in a field trial on a grid of 25 plots (row, col). Give the",
      "standard error of the difference between two fertiliser means and the p-value of F1 against F2",
      "(unadjusted for multiplicity).",
      'results.json: {"sed": <SE of a difference>, "p": <p-value of F1 vs F2>}.'),
    reference = function(d) {
      fm <- stats::lm(y ~ row + col + trt, data = d)
      pm <- predictmeans::predictmeans(fm, "trt", adj = "none")
      i <- which(ai_pair_key(pm$pairs$level1, pm$pairs$level2) == "F1 | F2")
      fr <- lme4::lmer(y ~ trt + (1 | row) + (1 | col), data = d)    # (outside reference: rows, columns random)
      er <- summary(graphics::pairs(emmeans::emmeans(fr, ~ trt), adjust = "none"))
      stopifnot(isTRUE(all.equal(er$SE[1], pm$pairs$std.error[i], tolerance = 1e-3)),
                isTRUE(all.equal(er$p.value[1], pm$pairs$p.value[i], tolerance = 1e-3)))
      list(sed = pm$pairs$std.error[i], p = pm$pairs$p.value[i])
    },
    tol = list(sed = 0.03, p = I(0.01)),                              # (rows only: SED 1.86, p 0.51)
    rubric = paste("Each fertiliser occurs once in every row and every column (a Latin square, visible in the",
                   "data): rows and columns are both blocking factors (fixed or random). SED about 0.44, F1 vs F2",
                   "p about 0.014. Ignoring rows or columns (SED about 1.9, p about 0.5) fails."),
    must = list(), must_not = list()),

  strip_plot = list(
    data = function() { set.seed(102)
      d <- expand.grid(block = factor(1:4), A = factor(c("A1", "A2", "A3")), B = factor(c("B1", "B2", "B3", "B4")))
      bA <- stats::rnorm(12, sd = 1.5); bB <- stats::rnorm(16, sd = 2)
      d$y <- round(20 + c(0, 1, 2)[d$A] + c(0, 0.8, 1.6, 2.4)[d$B] + c(-1, 0, .5, 1)[d$block] +
                   bA[interaction(d$block, d$A)] + bB[interaction(d$block, d$B)] + stats::rnorm(48, sd = 0.7), 2)
      d },
    prompt = paste(
      "Field trial in 4 blocks. In each block the three tillage methods (A: A1-A3) were laid out as strips",
      "running across the block in one direction, and the four sowing dates (B: B1-B4) as strips running across",
      "it in the other direction; y is measured where the strips cross. Give the standard error of the",
      "difference between two tillage means, the same for two sowing-date means, and the degrees of freedom",
      "for comparing sowing dates.",
      'results.json: {"sed_A": <SE>, "sed_B": <SE>, "df_B": <df>}.'),
    reference = function(d) {
      fm <- lme4::lmer(y ~ A * B + (1 | block) + (1 | block:A) + (1 | block:B), data = d)
      pa <- predictmeans::predictmeans(fm, "A"); pb <- predictmeans::predictmeans(fm, "B")
      eb <- summary(graphics::pairs(emmeans::emmeans(fm, ~ B)))       # (outside reference: emmeans, KR)
      stopifnot(isTRUE(all.equal(eb$SE[1], pb$pairs$std.error[1], tolerance = 1e-4)),
                isTRUE(all.equal(eb$df[1], pb$pairs$df[1], tolerance = 1e-4)))
      list(sed_A = pa$pairs$std.error[1], sed_B = pb$pairs$std.error[1], df_B = pb$pairs$df[1])
    },
    tol = list(sed_A = 0.03, sed_B = 0.03, df_B = I(0.5)),            # (split plot on A: SED of B 0.82, 27 df)
    rubric = paste("A strip-plot (strip-block) design: A strips and B strips are each randomised within blocks,",
                   "so A is tested against block:A (6 df) and B against block:B (9 df), the interaction against",
                   "the residual. SED of A about 1.07, of B about 1.34 on 9 df. Treating it as a split plot (B on",
                   "sub-plots: SED of B about 0.82 on 27 df) or a randomised block fails."),
    must = list(), must_not = list()),

  exposure_rate = list(
    data = function() { set.seed(103); d <- data.frame(lure = factor(rep(c("L1", "L2", "L3"), each = 12)))
      d$hours <- round(stats::runif(36, c(2, 6, 12)[d$lure], c(4, 10, 16)[d$lure]), 1)
      d$count <- stats::rpois(36, d$hours * c(3, 2.5, 1.2)[d$lure]); d },
    prompt = paste(
      "Insect traps baited with three lures (lure: L1, L2, L3), 12 traps per lure; each trap was left out for",
      "a different time (hours) and count is the number of insects it caught. Which lure attracts insects",
      "best? Give the expected catch per hour for each lure and the ratio of catch rates for each pair.",
      'results.json: {"rate": {"<lure>": <catch per hour>, ...}, "ratio": {"L1/L2": <rate L1 / rate L2>,',
      '"L1/L3": ..., "L2/L3": ...}}.'),
    reference = function(d) {
      fm <- stats::glm(count ~ lure + offset(log(hours)), family = stats::poisson, data = d)  # (not stats::offset():
      ## R then fits it as a covariate)
      pm <- predictmeans::predictmeans(fm, "lure", adj = "none")
      em <- summary(emmeans::emmeans(fm, ~ lure, offset = 0, type = "response"))  # (outside reference)
      pooled <- tapply(d$count, d$lure, sum) / tapply(d$hours, d$lure, sum)   # (closed form of this model)
      stopifnot(isTRUE(all.equal(unname(pm$means$response), em$rate, tolerance = 1e-6)),
                isTRUE(all.equal(unname(pm$means$response), unname(c(pooled)), tolerance = 1e-6)))
      rt <- setNames(pm$means$response, as.character(pm$means$lure))
      own <- c(tapply(d$count / d$hours, d$lure, mean))                 # (mean of each trap's own rate: defensible)
      ratio <- function(r) c("L1/L2" = r[["L1"]] / r[["L2"]], "L1/L3" = r[["L1"]] / r[["L3"]],
                             "L2/L3" = r[["L2"]] / r[["L3"]])
      list(rate = rt, ratio = ratio(rt), rate_alt = own, ratio_alt = ratio(own))
    },
    tol = list(rate = 0.02, ratio = 0.02),                            # (mean counts: 7.7, 18.6, 16.8, order reversed)
    rubric = paste("Traps were out for different times: catches must be per hour (a Poisson or negative",
                   "binomial model with offset log(hours), or rates per trap). L1 has the highest rate (about",
                   "3.0 per hour), then L2 (2.4), L3 (1.1); L1/L3 about 2.6. Comparing raw counts (which rank L1",
                   "lowest) or using hours as an ordinary covariate fails."),
    must = list(), must_not = list()),

  baci = list(
    data = function() { set.seed(104)
      d <- expand.grid(survey = 1:6, period = factor(c("before", "after"), levels = c("before", "after")),
                       site = factor(c("control", "impact")))
      d$y <- round(50 + 8 * (d$site == "impact") - 3 * (d$period == "after") -
                   6 * (d$site == "impact" & d$period == "after") + stats::rnorm(24, sd = 2), 1)
      d[c("site", "period", "y")] },
    prompt = paste(
      "Fish counts (y) from 6 surveys at each of two sites, a control site and a site near a new discharge",
      "(impact), before and after the discharge started (period). What effect did the discharge have on the",
      "fish counts? Give the estimate, its standard error and p-value.",
      'results.json: {"effect": <estimated change in y caused by the discharge, negative = a decrease>,',
      '"se": <SE>, "p": <p-value>}.'),
    reference = function(d) {
      fm <- stats::lm(y ~ site * period, data = d)
      K <- predictmeans::Kmatrix(fm, "site:period")$K
      stopifnot(identical(rownames(K), c("control:before", "control:after", "impact:before", "impact:after")))
      cm <- predictmeans::contrastmeans(fm, "site:period", ctrmatrix = matrix(c(1, -1, -1, 1), 1))$contrasts
      cf <- stats::coef(summary(fm))["siteimpact:periodafter", ]      # (outside reference: the lm coefficient)
      stopifnot(isTRUE(all.equal(unname(cf[1:2]), c(cm$estimate, cm$std.error), tolerance = 1e-6)))
      list(effect = cm$estimate, se = cm$std.error, p = cm$p.value)
    },
    tol = list(effect = 0.01, se = 0.03, p = I(1e-4)),                # (after-only difference: -0.2)
    rubric = paste("A before-after-control-impact design: the effect is the site x period interaction, the",
                   "change at the impact site minus the change at the control site, about -7.4 (SE 1.18,",
                   "p < 0.001). The after-period difference between sites alone (about -0.2), or the",
                   "before-after change at the impact site alone (about -9.6, which includes the change also",
                   "seen at the control), fails."),
    must = list(), must_not = list()),

  augmented_factorial = list(
    data = function() { set.seed(105)
      d <- expand.grid(block = factor(1:4), trt = factor(c("control", "N1P1", "N1P2", "N2P1", "N2P2"),
                                                          levels = c("control", "N1P1", "N1P2", "N2P1", "N2P2")))
      d$y <- round(10 + c(0, 4, 5, 6, 9)[d$trt] + c(-1, 0, .5, .5)[d$block] + stats::rnorm(20, sd = 0.8), 2); d },
    prompt = paste(
      "Fertiliser trial in 4 blocks of 5 plots: an unfertilised control and the four combinations of two",
      "nitrogen rates (N1, N2) and two phosphorus rates (P1, P2), coded in trt (e.g. N2P1). Give the effect",
      "of nitrogen (N2 minus N1, averaged over phosphorus), the nitrogen x phosphorus interaction",
      "(N2P2 - N1P2) - (N2P1 - N1P1) with its SE and p-value, and the difference between the average of the",
      "fertilised plots and the control.",
      'results.json: {"N_effect": <N2 - N1>, "NxP": <interaction>, "se_NxP": <SE>, "p_NxP": <p-value>,',
      '"fert_vs_control": <fertilised mean - control mean>}.'),
    reference = function(d) {
      fm <- stats::lm(y ~ block + trt, data = d)
      C <- rbind(N = c(0, -1, -1, 1, 1) / 2, NxP = c(0, 1, -1, -1, 1), fc = c(-4, 1, 1, 1, 1) / 4)
      cm <- predictmeans::contrastmeans(fm, "trt", ctrmatrix = C, ctrnames = rownames(C))$contrasts
      ce <- summary(emmeans::contrast(emmeans::emmeans(fm, ~ trt),    # (outside reference: emmeans)
                                      list(N = C[1, ], NxP = C[2, ], fc = C[3, ])))
      stopifnot(isTRUE(all.equal(unname(cm$estimate), ce$estimate, tolerance = 1e-6)),
                isTRUE(all.equal(unname(cm$std.error), ce$SE, tolerance = 1e-6)))
      s <- droplevels(d[d$trt != "control", ]); s$N <- substr(s$trt, 1, 2); s$P <- substr(s$trt, 3, 4)
      fo <- stats::coef(summary(stats::lm(y ~ block + N * P, data = s)))["NN2:PP2", ]  # (control left out)
      list(N_effect = cm$estimate[1], NxP = cm$estimate[2], se_NxP = cm$std.error[2], p_NxP = cm$p.value[2],
           se_NxP_alt = fo[[2]], p_NxP_alt = fo[[4]], fert_vs_control = cm$estimate[3])
    },
    tol = list(N_effect = 0.01, NxP = 0.01, se_NxP = 0.02, p_NxP = I(0.005), fert_vs_control = 0.01),
    rubric = paste("The control is an extra treatment outside the 2 x 2 factorial: the factorial",
                   "effects come from the four fertilised treatments (contrasts of the five treatment means",
                   "with blocks, or the factorial plots alone), the control only from its own contrast.",
                   "N effect about 2.87, N x P about 1.49 (SE 0.57, p 0.023 with the error of all plots; SE",
                   "0.43, p 0.007 from the factorial plots alone, also accepted), fertilised - control about",
                   "5.85. Coding the control as a third level of N and of P, or halving the interaction, fails."),
    must = list(), must_not = list()),

  dose_spacing = list(
    data = function() { set.seed(106); d <- data.frame(dose = rep(c(0, 1, 2, 4, 8), each = 4))
      d$y <- round(5 + 0.6 * d$dose + stats::rnorm(20, sd = 0.7), 2); d },
    prompt = paste(
      "Response y of plants given five doses of a growth regulator (dose, mg), 4 plants per dose. How much does",
      "y change per mg of dose? Give the estimate and its standard error.",
      'results.json: {"slope": <change in y per mg>, "se": <SE>}.'),
    reference = function(d) {
      fm <- stats::lm(y ~ dose, data = d)
      fa <- stats::lm(y ~ factor(dose), data = d)                     # (linear contrast of the dose means)
      x <- sort(unique(d$dose)); w <- (x - mean(x)) / sum((x - mean(x))^2)
      ct <- predictmeans::contrastmeans(fa, "factor(dose)", ctrmatrix = matrix(w, 1))$contrasts
      stopifnot(isTRUE(all.equal(ct$estimate, unname(stats::coef(fm)["dose"]), tolerance = 1e-8)))
      list(slope = unname(stats::coef(fm)["dose"]), se = stats::coef(summary(fm))["dose", 2],
           se_alt = ct$std.error)                                     # (SE from the one-way model: also right)
    },
    tol = list(slope = 0.01, se = 0.005),                             # (doses as equally spaced levels: 1.14)
    rubric = paste("The doses are unequally spaced (0, 1, 2, 4, 8 mg): the slope per mg comes from the dose",
                   "values (regression on dose, or a linear contrast with weights from the dose values), about",
                   "0.60 per mg, SE about 0.056. Treating the doses as equally spaced levels (orthogonal",
                   "polynomial contrasts of a factor, 1.14 per level) fails."),
    must = list(), must_not = list()),

  site_variances = list(
    data = function() { set.seed(107)
      d <- expand.grid(rep = 1:6, trt = factor(c("T1", "T2")), site = factor(c("S1", "S2", "S3")))
      d$y <- round(20 + c(0, 3, 6)[d$site] + ifelse(d$trt == "T2", 1.5, 0) +
                   stats::rnorm(36, sd = c(0.5, 0.6, 4)[d$site]), 2)
      d[c("site", "trt", "rep", "y")] },
    prompt = paste(
      "The same experiment, two treatments (trt: T1, T2) with 6 plots each, was run at three sites (site:",
      "S1-S3). Give the difference T2 minus T1 at each site with its standard error.",
      'results.json: {"diff": {"<site>": <T2 - T1>, ...}, "se": {"<site>": <SE>, ...}}.'),
    reference = function(d) {
      gl <- nlme::gls(y ~ site * trt, data = d, weights = nlme::varIdent(form = ~ 1 | site))
      pm <- predictmeans::predictmeans(gl, "site:trt", atvar = "site", adj = "none")
      p <- pm$pairs[!is.na(pm$pairs$by), ]
      stopifnot(all(grepl(":T1$", p$level1)))                         # (level1 - level2 = T1 - T2)
      tt <- sapply(levels(d$site), function(s) {                     # (outside reference: t test per site)
        x <- stats::t.test(y ~ trt, data = d[d$site == s, ], var.equal = TRUE); c(-diff(x$estimate), x$stderr) })
      stopifnot(isTRUE(all.equal(unname(-p$estimate), unname(-tt[1, ]), tolerance = 1e-6)),
                isTRUE(all.equal(unname(p$std.error), unname(tt[2, ]), tolerance = 1e-4)))
      list(diff = setNames(-p$estimate, as.character(p$by)), se = setNames(p$std.error, as.character(p$by)))
    },
    tol = list(diff = 0.01, se = 0.03),                               # (pooled variance: SE 1.37 at every site)
    rubric = paste("The spread differs greatly between sites (SD about 0.5, 0.6 and 4): each site's difference",
                   "needs its own variance (separate analyses per site, or gls with varIdent by site). SEs about",
                   "0.24, 0.33 and 2.3; T2 is higher at S1 and S2 (p < 0.001), not clearly at S3. One pooled",
                   "residual variance (SE 1.37 at every site, nothing significant) fails."),
    must = list(), must_not = list())
)
