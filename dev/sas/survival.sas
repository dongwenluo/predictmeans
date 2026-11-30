/* Reference output for predictmeans: survival models (dev/review-classes-2.md, Step C2).
   Cox proportional hazards (PROC PHREG) and accelerated failure time models (PROC LIFEREG):
   LS-means of ph.ecog on the linear predictor scale, their pairwise differences with SEs
   and Wald limits, hazard ratios (PHREG) and the parameter estimates with their covariance.
   predictmeans compares with survival::coxph() and survival::survreg() fits of the same models.
   Data: the NCCTG lung cancer data of R's survival package (survival::lung), the 226
   patients with time, status, sex, ph.ecog, age and institution (inst, 18 institutions)
   recorded (dev/sas/lung.txt), inlined below. status: 1 = censored, 2 = dead.
   Runs 7-9 are clustered data: robust (sandwich) SEs by institution, as coxph(cluster = inst),
   and shared frailties by institution (gamma, log-normal), as coxph(... + frailty(inst)).
   The results pages (PDF) are enough; the CSV files are a bonus. */

%let out = ~/pm_sas_out;
options dlcreatedir;
libname pmout "&out";
libname pmout clear;

data lung;
  input time status sex ecog age inst @@;
  datalines;
306 2 1 1 74 3  455 2 1 0 68 3  1010 1 1 0 56 3  210 2 1 1 57 5  883 2 1 0 60 1
1022 1 1 1 74 12  310 2 2 2 68 7  361 2 2 2 71 11  218 2 1 1 53 1  166 2 1 2 61 7
170 2 1 1 57 6  654 2 2 2 68 16  728 2 2 1 68 11  567 2 1 1 57 12  144 2 1 1 67 1
613 2 1 1 70 22  707 2 1 2 63 16  61 2 2 2 56 1  88 2 1 1 57 21  301 2 1 1 67 11
81 2 2 0 49 6  624 2 1 1 50 11  371 2 1 0 58 15  394 2 1 0 72 12  520 2 2 1 70 12
574 2 1 0 60 4  118 2 1 3 70 13  390 2 1 1 53 13  12 2 1 2 74 1  473 2 2 1 69 12
26 2 1 2 73 1  533 2 1 2 48 7  107 2 2 2 60 16  53 2 1 2 61 12  122 2 2 2 62 1
814 2 1 2 65 22  965 1 2 1 66 15  93 2 1 2 74 1  731 2 2 1 64 1  460 2 1 1 70 5
153 2 2 2 73 11  433 2 2 0 59 10  145 2 2 2 60 12  583 2 1 1 68 7  95 2 2 2 76 7
303 2 1 0 74 1  519 2 1 1 63 3  643 2 1 0 74 13  765 2 2 1 50 22  735 2 2 1 72 3
189 2 1 0 63 12  53 2 1 0 68 21  246 2 1 0 58 1  689 2 1 1 59 6  65 2 1 0 62 1
5 2 2 0 65 5  132 2 1 2 57 22  687 2 2 1 58 3  345 2 2 1 64 1  444 2 2 2 75 22
223 2 1 1 48 12  175 2 1 1 73 21  60 2 2 1 65 11  163 2 1 1 69 3  65 2 1 2 68 3
208 2 2 2 67 16  821 1 2 0 64 5  428 2 1 0 68 22  230 2 1 1 67 6  840 1 1 0 63 13
305 2 2 1 48 3  11 2 1 2 74 5  132 2 1 1 40 2  226 2 2 1 53 21  426 2 2 1 71 12
705 2 2 0 51 1  363 2 2 1 56 6  11 2 1 0 81 3  176 2 1 0 73 1  791 2 1 0 59 4
95 2 1 1 55 13  196 1 1 1 42 11  167 2 2 1 44 21  806 1 1 1 44 16  284 2 1 1 71 6
641 2 2 1 62 22  147 2 1 0 61 21  740 1 2 1 44 13  163 2 1 2 72 1  655 2 1 0 63 11
239 2 1 1 70 22  88 2 1 1 66 5  245 2 2 1 57 10  588 1 2 0 69 1  30 2 1 2 72 12
179 2 1 1 69 3  310 2 1 1 71 12  477 2 1 1 64 11  166 2 2 0 70 3  559 1 2 0 58 1
450 2 2 1 69 6  364 2 1 1 56 13  107 2 1 1 63 6  177 2 1 2 59 13  156 2 1 1 66 12
529 1 2 1 54 26  11 2 1 1 67 1  429 2 1 1 55 21  351 2 2 2 75 3  15 2 1 0 69 13
181 2 1 1 44 1  283 2 1 1 80 10  201 2 2 0 75 3  524 2 2 1 54 6  13 2 1 2 76 1
212 2 1 2 49 3  524 2 1 2 68 1  288 2 1 2 66 16  363 2 1 1 80 15  442 2 1 0 75 22
199 2 2 2 60 26  550 2 2 1 69 3  54 2 1 2 72 11  558 2 1 0 70 1  207 2 1 1 66 22
92 2 1 1 50 7  60 2 1 1 64 12  551 1 2 2 77 16  543 1 2 0 48 12  293 2 2 1 59 4
202 2 1 1 53 16  353 2 1 0 47 6  511 1 2 1 55 13  267 2 1 0 67 1  511 1 2 2 74 22
371 2 2 1 58 12  387 2 1 2 56 13  457 2 1 1 54 1  337 2 1 0 56 5  201 2 2 2 73 21
404 1 1 1 74 3  222 2 1 2 76 26  62 2 2 1 65 1  458 1 1 1 57 11  356 1 2 1 53 26
353 2 1 0 71 16  163 2 1 1 54 16  31 2 1 0 82 12  340 2 2 0 59 13  229 2 1 1 70 13
444 1 1 0 60 22  315 1 2 0 62 5  182 2 2 1 53 16  156 2 1 2 55 32  364 1 2 1 68 26
291 2 1 2 62 4  179 2 1 1 63 12  376 1 2 1 56 1  384 1 2 0 62 32  268 2 2 1 44 10
292 1 1 2 69 11  142 2 1 1 63 6  413 1 1 1 64 7  266 1 2 0 57 16  194 2 2 1 60 11
320 2 1 0 46 21  181 2 1 1 61 6  285 2 1 0 65 12  301 1 1 1 61 13  348 2 2 0 58 2
197 2 1 1 56 2  382 1 2 0 43 16  303 1 1 1 53 1  296 1 2 1 59 13  180 2 1 2 56 1
186 2 2 1 55 13  145 2 2 1 53 1  269 1 2 0 74 7  300 1 1 0 60 13  284 1 1 0 39 1
350 2 2 0 66 16  272 1 2 1 65 32  292 1 2 0 51 12  332 1 2 0 45 12  285 2 2 2 72 2
259 1 1 0 58 3  110 2 1 1 64 15  286 2 1 0 53 22  270 2 1 1 72 16  81 2 1 2 52 16
131 2 1 1 50 12  225 1 1 1 64 1  269 2 1 1 71 22  225 1 1 0 70 12  243 1 2 1 63 32
279 1 1 1 64 21  276 1 2 0 52 1  135 2 1 1 60 32  79 2 2 1 64 15  59 2 1 1 73 22
240 1 2 0 63 32  202 1 2 0 50 3  235 1 2 0 63 26  105 2 1 2 62 33  224 1 2 0 55 5
239 2 2 2 50 13  237 1 1 1 69 21  173 1 2 1 59 33  252 1 2 0 60 1  221 1 1 1 67 6
185 1 1 1 69 15  92 1 2 2 64 11  13 2 1 1 65 11  222 1 1 1 65 11  192 1 2 1 41 13
183 2 1 2 76 21  211 1 2 2 70 11  175 1 2 0 57 2  197 1 1 1 67 22  203 1 2 1 71 11
116 2 1 1 76 1  188 1 1 1 77 1  191 1 1 0 39 13  105 1 2 2 75 32  174 1 1 1 66 6
177 1 2 1 58 22
;
run;

%macro exp(ds, name);
  proc export data=&ds outfile="&out/&name..csv" dbms=csv replace; run;
%mend;

/* 1-2. Cox model, Efron ties (as coxph's default) and Breslow ties */
%macro cox(ties=);
  title "PHREG, ties=&ties: time = ecog sex age";
  ods output ParameterEstimates=pe CovB=cb LSMeans=lsm Diffs=dif HazardRatios=hr;
  proc phreg data=lung;
    class ecog sex / param=glm;
    model time*status(1) = ecog sex age / ties=&ties covb;
    lsmeans ecog / diff cl;
    hazardratio ecog / diff=pairwise cl=wald;
  run;
  %exp(pe, phreg_&ties._parms) %exp(cb, phreg_&ties._covb) %exp(lsm, phreg_&ties._lsmeans)
  %exp(dif, phreg_&ties._diffs) %exp(hr, phreg_&ties._hr)
%mend;
%cox(ties=efron)
%cox(ties=breslow)

/* 3. Cox model stratified by sex (Efron ties) */
title "PHREG, strata sex: time = ecog age";
ods output ParameterEstimates=pe LSMeans=lsm Diffs=dif;
proc phreg data=lung;
  class ecog / param=glm;
  model time*status(1) = ecog age / ties=efron;
  strata sex;
  lsmeans ecog / diff cl;
run;
%exp(pe, phreg_strata_parms) %exp(lsm, phreg_strata_lsmeans) %exp(dif, phreg_strata_diffs)

/* 4-6. Accelerated failure time models: Weibull, log-normal, exponential */
%macro aft(dist=);
  title "LIFEREG, dist=&dist: time = ecog sex age";
  ods output ParameterEstimates=pe LSMeans=lsm Diffs=dif;
  proc lifereg data=lung;
    class ecog sex;
    model time*status(1) = ecog sex age / dist=&dist covb;
    lsmeans ecog / diff cl;
  run;
  %exp(pe, lifereg_&dist._parms) %exp(lsm, lifereg_&dist._lsmeans) %exp(dif, lifereg_&dist._diffs)
%mend;
%aft(dist=weibull)
%aft(dist=lognormal)
%aft(dist=exponential)

/* 7. Cox model with robust (sandwich) SEs by institution, as coxph(..., cluster = inst) */
title "PHREG, covsandwich(aggregate) by inst: time = ecog sex age";
ods output ParameterEstimates=pe CovB=cb LSMeans=lsm Diffs=dif;
proc phreg data=lung covs(aggregate);
  class ecog sex / param=glm;
  model time*status(1) = ecog sex age / ties=efron covb;
  id inst;
  lsmeans ecog / diff cl;
run;
%exp(pe, phreg_robust_parms) %exp(cb, phreg_robust_covb) %exp(lsm, phreg_robust_lsmeans) %exp(dif, phreg_robust_diffs)

/* 8-9. Shared frailty by institution: gamma and log-normal (penalized partial likelihood) */
%macro frail(dist=);
  title "PHREG, random inst / dist=&dist: time = ecog sex age";
  ods output ParameterEstimates=pe CovParms=cp LSMeans=lsm Diffs=dif;
  proc phreg data=lung;
    class ecog sex inst / param=glm;
    model time*status(1) = ecog sex age / ties=efron;
    random inst / dist=&dist;
    lsmeans ecog / diff cl;
  run;
  %exp(pe, phreg_frailty_&dist._parms) %exp(cp, phreg_frailty_&dist._covparms)
  %exp(lsm, phreg_frailty_&dist._lsmeans) %exp(dif, phreg_frailty_&dist._diffs)
%mend;
%frail(dist=gamma)
%frail(dist=lognormal)
