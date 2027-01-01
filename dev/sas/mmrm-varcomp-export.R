## Writes dev/sas/mmrm-varcomp.sas (PROC MIXED check of varcomp(), R2_model(), CookD() and the normalized residuals of
## mmrm fits; data inline) and dev/sas/mmrm-varcomp-predictmeans.csv (the values of predictmeans, row by row as SAS
## prints them). Run from the package root: Rscript --vanilla dev/sas/mmrm-varcomp-export.R
suppressMessages({library(predictmeans); library(mmrm)})
d <- as.data.frame(mmrm::fev_data)
d <- d[!is.na(d$FEV1), c("USUBJID", "ARMCD", "RACE", "AVISIT", "VISITN", "FEV1")]
d$race <- c("Asian" = "Asian", "Black or African American" = "Black", "White" = "White")[as.character(d$RACE)]
d$visitn <- as.integer(d$AVISIT)
f <- function(cv, spatial = FALSE) as.formula(paste0("FEV1 ~ RACE + ARMCD * AVISIT + ", cv, "(",
                                                     if (spatial) "visitn" else "AVISIT", " | USUBJID)"))

## SAS TYPE= and the structure of mmrm
runs <- list(
  un = list(sas = "un", mm = "us"), csh = list(sas = "csh", mm = "csh"), arh1 = list(sas = "arh(1)", mm = "ar1h"),
  ar1 = list(sas = "ar(1)", mm = "ar1"), toeph = list(sas = "toeph", mm = "toeph"),
  ante1 = list(sas = "ante(1)", mm = "adh"), sppow = list(sas = "sp(pow)(visitn)", mm = "sp_exp"),
  cs = list(sas = "cs", mm = "cs"), toep = list(sas = "toep", mm = "toep"))
out <- list()
add <- function(run, table, row, estimate, se = NA, lower = NA, upper = NA) {
  out[[length(out) + 1]] <<- data.frame(run = run, table = table, row = row, estimate = estimate, se = se,
                                        lower = lower, upper = upper)
}
for (k in names(runs)) {
  mm <- runs[[k]]$mm
  v <- varcomp(mmrm(f(mm, mm == "sp_exp"), data = d))
  add(k, "covparms", rownames(v), v[[1]], v[[2]], v[[3]], v[[4]])
}
g <- varcomp(mmrm(FEV1 ~ RACE + ARMCD * AVISIT + ar1h(AVISIT | ARMCD/USUBJID), data = d))
add("group", "covparms", rownames(g), g[[1]], g[[2]], g[[3]], g[[4]])
m <- mmrm(f("us"), data = d)
r2 <- R2_model(m)
add("un", "r2", "Fixed", unname(unclass(r2)["Fixed"]))
cd <- CookD(m, group = "USUBJID", plot = FALSE)
add("un", "cookd", names(cd), unname(cd))
r <- stats::residuals(m, type = "normalized")
ff <- m$tmb_data$full_frame
add("un", "scaledresid", paste(ff$USUBJID, ff$AVISIT), unname(r))
write.csv(do.call(rbind, out), "dev/sas/mmrm-varcomp-predictmeans.csv", row.names = FALSE)

rows <- sprintf("%s %s %s %s %d %s", d$USUBJID, d$ARMCD, d$race, d$AVISIT, d$visitn, format(d$FEV1, digits = 15, trim = TRUE))
rows <- vapply(split(rows, (seq_along(rows) - 1) %/% 2), paste, "", collapse = "  ")
one <- function(name, type, group = "") paste0(
  '\ntitle "', name, ': TYPE=', toupper(type), if (nzchar(group)) paste0(", GROUP=", group), '";
ods output CovParms=cp AsyCov=ac;
proc mixed data=fev method=reml covtest cl asycov convh=1e-10;
  class usubjid armcd race avisit;
  model fev1 = race armcd avisit armcd*avisit;
  repeated avisit / subject=usubjid type=', type, if (nzchar(group)) paste0(" group=", group), ';
run;
proc print data=cp; format _numeric_ best16.; run;
proc print data=ac; format _numeric_ best16.; run;
')
sas <- c(
'/* Check of varcomp(), R2_model(), CookD() and the normalized residuals of mmrm fits in predictmeans.

   How to run: SAS OnDemand for Academics (https://welcome.oda.sas.com/), SAS Studio, New SAS Program. Paste this
   program, run it, save the Results window as PDF or text and upload it. Not the log. Nothing is written to the server.

   Data: fev_data of the R package mmrm (197 patients with a value, 4 visits, 537 values, simulated by its authors).

   Part 1. PROC MIXED REPEATED with nine covariance structures, and AR(1) heterogeneous with GROUP=.
           Table CovParms: estimates, standard errors (observed information) and 95% limits.
           Expected (dev/sas/mmrm-varcomp-predictmeans.csv):
           - the variances and their SEs and limits, and the correlations and their SEs, are the rows of varcomp()
           - limits of covariances and correlations differ: SAS uses estimate +- z SE, varcomp() Fisher z
           - TYPE=CS and TYPE=TOEP: SAS gives covariances and a residual. The variance of varcomp() is their sum for CS
             and the residual for TOEP, a correlation is covariance / variance, and the SEs follow from table AsyCov
   Part 2. TYPE=UN by maximum likelihood, INFLUENCE by patient with the covariance estimated again (ITER=).
           Column CookD is CookD(fit, group = "USUBJID").
   Part 3. TYPE=UN by REML, VCIRY: column ScaledResid is residuals(fit, type = "normalized").
   Part 4. R2 of Piepho (2019, 2023) from the fitted covariance in PROC IML: value Fixed is R2_model(fit). */

options ls=200 nodate nonumber;
ods graphics off;

data fev;
  length usubjid $ 6 armcd $ 3 race $ 5 avisit $ 4;
  input usubjid $ armcd $ race $ avisit $ visitn fev1 @@;
  datalines;', rows, ';
run;
proc sort data=fev; by usubjid avisit; run;
', '/* Part 1 */', vapply(names(runs), function(k) one(k, runs[[k]]$sas), ""), one("group", "arh(1)", "armcd"),
'/* Part 2 */
title "un, ML: Cook distance by patient, covariance estimated again";
ods exclude all;
ods output Influence=inf;
proc mixed data=fev method=ml convh=1e-10;
  class usubjid armcd race avisit;
  model fev1 = race armcd avisit armcd*avisit / influence(effect=usubjid iter=50);
  repeated avisit / subject=usubjid type=un;
run;
ods exclude none;
proc print data=inf; format _numeric_ best16.; run;

/* Part 3 and what part 4 needs */
title "un, REML: scaled residuals";
ods exclude all;
ods output CovParms=cpun SolutionF=sf CovB=cb;
proc mixed data=fev method=reml convh=1e-10;
  class usubjid armcd race avisit;
  model fev1 = race armcd avisit armcd*avisit / vciry outpm=res solution covb;
  repeated avisit / subject=usubjid type=un;
run;
proc glmmod data=fev outdesign=xmat noprint;
  class armcd race avisit;
  model fev1 = race armcd avisit armcd*avisit;
run;
ods exclude none;
proc print data=res; var usubjid avisit fev1 pred resid scaledresid; format _numeric_ best16.; run;
title "un, REML: covariance parameters and solution used in part 4";
proc print data=cpun; format _numeric_ best16.; run;
proc print data=sf; format _numeric_ best16.; run;

/* Part 4 */
title "un, REML: R2 of Piepho";
proc iml;
  use fev; read all var {usubjid} into id; read all var {visitn} into t; close fev;
  use xmat; read all var _num_ into x0[colname=nm]; close xmat;
  k = loc(upcase(substr(nm, 1, 3)) = "COL");
  x = x0[, k];
  use cpun; read all var {estimate} into cp; close cpun;
  use sf; read all var {estimate} into b; close sf;
  use cb; read all var _num_ into cb0[colname=cn]; close cb;
  kc = loc(upcase(substr(cn, 1, 3)) = "COL");
  c = cb0[, kc];
  b = choose(b = ., 0, b);
  c = choose(c = ., 0, c);
  s = j(4, 4, 0);
  m = 0;
  do i = 1 to 4; do l = 1 to i; m = m + 1; s[i, l] = cp[m]; s[l, i] = cp[m]; end; end;
  n = nrow(x);
  trv = 0;
  sumv = 0;
  u = unique(id);
  do i = 1 to ncol(u);
    r = loc(id = u[i]);
    v = s[t[r], t[r]];
    trv = trv + trace(v);
    sumv = sumv + sum(v);
  end;
  thetav = (trv - sumv / n) / (n - 1);
  xp = x - repeat(x[:, ], n, 1);
  a = xp` * xp;
  thetax = (b` * a * b - trace(a * c)) / (n - 1);
  Fixed = thetax / (thetax + thetav);
  print n [format=best16.] thetav [format=best16.] thetax [format=best16.] Fixed [format=best16.];
quit;
title;')
writeLines(sas, "dev/sas/mmrm-varcomp.sas")
cat(length(readLines("dev/sas/mmrm-varcomp.sas")), "lines\n")
