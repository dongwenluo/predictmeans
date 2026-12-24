## Probe (2026-12-22, dev/review-competitive-2026-12-22.md, item E): GEE and survey fits vs emmeans.
## Needs geepack, survey, emmeans (not in DESCRIPTION). Run: Rscript dev/check-gee-survey.R
suppressMessages({library(predictmeans); library(geepack); library(survey); library(emmeans)})
## GEE: dietox, Weight ~ Time + Cu, exchangeable within Pig
data(dietox, package = "geepack"); dietox$Cu <- factor(dietox$Cu)
g <- geeglm(Weight ~ Time + Cu, id = Pig, data = dietox, corstr = "exchangeable")
cat("class:", class(g), "\n")
pm <- suppressWarnings(predictmeans(g, "Cu"))
print(pm$means[, c("Cu", "estimate", "std.error", "df")])
cat("settings source / df:", pm$settings$source, "/", pm$settings$df_method, "\n")
em <- summary(emmeans(g, "Cu"))
print(em[, c("Cu", "emmean", "SE", "df")])
cat("robust SE of Cu2 coef:", sqrt(diag(vcov(g)))[3], " naive:", sqrt(diag(g$geese$vbeta.naiv))[3], "\n")
## binomial GEE
data(ohio, package = "geepack"); ohio$smoke <- factor(ohio$smoke)
gb <- geeglm(resp ~ age + smoke, id = id, data = ohio, family = binomial, corstr = "exchangeable")
pb <- suppressWarnings(predictmeans(gb, "smoke"))
print(pb$means[, c("smoke", "estimate", "std.error", "df")])
print(summary(emmeans(gb, "smoke"))[, c("smoke", "emmean", "SE", "df")])
## survey: api data, stratified design
data(api, package = "survey")
ds <- svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
s <- svyglm(api00 ~ stype + enroll, design = ds)
cat("class:", class(s), "\n")
ps <- suppressWarnings(predictmeans(s, "stype"))
print(ps$means[, c("stype", "estimate", "std.error", "df")])
print(summary(emmeans(s, "stype"))[, c("stype", "emmean", "SE", "df")])
cat("df.residual(svyglm):", df.residual(s), " nrow:", nrow(apistrat), "\n")
## proportional weights: survey-weighted vs row frequencies

## weights = "proportional" for a survey fit: sample shares (rows) or population shares (survey weights)?
s <- svyglm(api00 ~ stype + sch.wide, design = ds)
cm <- summary(emmeans(s, ~ stype * sch.wide))
w_pop <- prop.table(tapply(apistrat$pw, apistrat$stype, sum)); w_row <- prop.table(table(apistrat$stype))
for (lv in c("No", "Yes")) { e <- cm$emmean[cm$sch.wide == lv]
  cat(lv, " pop-share:", round(sum(e * w_pop), 4), " row-share:", round(sum(e * w_row), 4), "\n") }
cat("weights(s) sum:", sum(weights(s)), " head:", head(weights(s), 3), "\n")
pw <- suppressWarnings(predictmeans(s, "sch.wide", weights = "proportional"))
print(pw$means[, c("sch.wide", "estimate")]); cat("weights_by:", pw$settings$weights_by, "\n")
print(summary(emmeans(s, "sch.wide", weights = "proportional"))[, c("sch.wide", "emmean")])
