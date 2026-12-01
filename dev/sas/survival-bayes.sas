/* Reference output for predictmeans: Bayesian survival models (dev/review-bayes.md, E4; the maintainer's request
   of 2026-12-01 for an outside reference of the brms survival quantities).
   Data: the lung data of dev/sas/survival.sas (226 patients), with ecog < 3 (225 patients, as the brms fits of
   tests/testthat/_data/brms-weibull*.rds). status: 1 = censored, 2 = dead.
   Two uses:
   (a) the same draws: SAS's posterior draws (OUTPOST=) are read by predictmeans through a pm_draws() adapter, and
       predictmeans' time ratios, hazard ratios, S(t) and median survival of each draw must equal those computed here
       in SAS DATA steps from the same draws (exact, up to the printed digits): an outside check of the formulas;
   (b) the fits: SAS's posterior summaries against the brms fits (flat priors on the coefficients in both; agreement
       within Monte Carlo error and the small effect of the other priors).
   Runs:
   1. PROC LIFEREG Weibull, BAYES with uniform priors on the coefficients: its posterior summaries and draws (the
      derived quantities of each draw are computed from these draws in R, by predictmeans and by hand).
   2. PROC PHREG Cox, BAYES (uniform priors): hazard ratios of ecog (HAZARDRATIO statements) and draws.
   3. PROC MCMC Weibull with a normal random institution effect (frailty on the log-time scale), as brms
      weibull() with (1 | inst): coefficients, institution SD, and the S(t) of women of mean age for a typical
      institution (random effect 0) and averaged over institutions (integrated over the random effect, per draw).
   Parametrisation: SAS's Weibull intercept b0 is the log scale (log T = b0 + x'b + sigma W); brms' weibull() mu is
   the log of the mean time, so its intercept is b0 + log Gamma(1 + sigma) and its shape 1 / sigma. The other
   coefficients (log time ratios) are the same in both.
   Percentiles: PROC UNIVARIATE's default definition (PCTLDEF=5) is R's quantile(type = 2); predictmeans uses type 7,
   so the reference test compares the draws' quantiles with type = 2.
   Output: CSV files in &out (please upload all of them, and the results PDF). */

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

data lung2;
  set lung;
  if ecog < 3;
  female = (sex = 2);
  run;

proc means data=lung2 noprint;
  var age;
  output out=agemean mean=age_bar;
  run;
data _null_;
  set agemean;
  call symputx('agebar', age_bar);
  run;

/* 1. Weibull AFT, Bayesian: log T = b0 + b1 ecog1 + b2 ecog2 + b3 female + b4 age + sigma W */
title "1. LIFEREG Weibull, BAYES (uniform coefficient priors)";
proc lifereg data=lung2;
  class ecog sex;
  model time*status(1) = ecog sex age / dist=weibull;
  bayes seed=20261201 nbi=2000 nmc=20000 thin=5 coeffprior=uniform outpost=lr_post;
  run;

/* the derived quantities of each draw: ecog levels 0 (reference: SAS uses the last level, 2, as reference for
   CLASS variables; the names of the draws' columns say which) */
proc contents data=lr_post varnum; run;
proc export data=lr_post outfile="&out/bayes_lifereg_draws.csv" dbms=csv replace; run;

/* 2. Cox, Bayesian */
title "2. PHREG Cox, BAYES (uniform priors)";
proc phreg data=lung2;
  class ecog(ref='0') sex(ref='1') / param=ref;
  model time*status(1) = ecog sex age / ties=breslow;
  bayes seed=20261201 nbi=2000 nmc=20000 thin=5 coeffprior=uniform outpost=ph_post;
  hazardratio 'ecog' ecog / diff=all;
  run;
proc export data=ph_post outfile="&out/bayes_phreg_draws.csv" dbms=csv replace; run;

/* 3. Weibull with a normal random institution effect on the log-time scale (PROC MCMC) */
title "3. MCMC Weibull with a random institution effect";
data lung3;
  set lung2;
  e1 = (ecog = 1);
  e2 = (ecog = 2);
  event = (status = 2);
  run;
proc mcmc data=lung3 seed=20261201 nbi=5000 nmc=40000 thin=10 outpost=mc_post monitor=(b0 b1 b2 b3 b4 sigma sd_inst);
  parms b0 6 b1 0 b2 0 b3 0 b4 0;
  parms sigma 0.8 sd_inst 0.2;
  prior b: ~ general(0);
  prior sigma ~ igamma(0.01, scale=0.01);
  prior sd_inst ~ uniform(0, 5);
  random u ~ normal(0, sd=sd_inst) subject=inst;
  mu = b0 + b1*e1 + b2*e2 + b3*female + b4*age + u;
  /* Weibull: log T = mu + sigma W, W extreme-value (minimum) */
  z = (log(time) - mu) / sigma;
  if event = 1 then ll = -log(sigma) - log(time) + z - exp(z);
  else ll = -exp(z);
  model general(ll);
  run;
proc export data=mc_post outfile="&out/bayes_mcmc_draws.csv" dbms=csv replace; run;

/* 4. Summaries computed in SAS from the draws (the reference for (a)): ecog 1 vs 0 and 2 vs 0 time ratios exp(b),
   hazard ratios exp(-b / sigma), S(t) and the median survival of women of mean age for each ecog level; for the
   MCMC fit also S(t) averaged over the institution effect (trapezoid rule on 401 equally spaced z in [-6, 6]) */
data mc_derived;
  set mc_post;
  array s200[0:2] s200_0-s200_2;
  array s400[0:2] s400_0-s400_2;
  array m200[0:2] m200_0-m200_2;
  array med[0:2] med_0-med_2;
  do k = 0 to 2;
    mu = b0 + b1*(k = 1) + b2*(k = 2) + b3 + b4*&agebar;
    s200[k] = exp(-exp((log(200) - mu) / sigma));
    s400[k] = exp(-exp((log(400) - mu) / sigma));
    med[k] = exp(mu + sigma*log(log(2)));
    /* marginal over the institution effect: E_u exp(-exp((log t - mu - u) / sigma)), u ~ N(0, sd_inst^2) */
    acc = 0; wsum = 0;
    do j = 0 to 400;
      zz = -6 + 12*j/400;
      w = pdf('normal', zz) * (12/400) * (1 - 0.5*(j = 0 or j = 400));
      acc = acc + w*exp(-exp((log(200) - mu - sd_inst*zz) / sigma));
      wsum = wsum + w;
    end;
    m200[k] = acc / wsum;
  end;
  tr1 = exp(b1); tr2 = exp(b2);
  hr1 = exp(-b1/sigma); hr2 = exp(-b2/sigma);
  run;
/* posterior median and 2.5% / 97.5% quantiles of each quantity (PROC MEANS has no 2.5 and 97.5 percentiles) */
%macro summ(vars);
  %local i v;
  %do i = 1 %to %sysfunc(countw(&vars));
    %let v = %scan(&vars, &i);
    proc univariate data=mc_derived noprint;
      var &v;
      output out=q_&i n=n pctlpts=2.5 50 97.5 pctlpre=p_;
      run;
    data q_&i; length quantity $ 8; set q_&i; quantity = "&v"; run;
  %end;
  data mc_summ; set %do i = 1 %to %sysfunc(countw(&vars)); q_&i %end;; run;
%mend;
%summ(tr1 tr2 hr1 hr2 s200_0 s200_1 s200_2 s400_0 s400_1 s400_2 m200_0 m200_1 m200_2 med_0 med_1 med_2 sd_inst)
proc print data=mc_summ; run;
proc export data=mc_summ outfile="&out/bayes_mcmc_summaries.csv" dbms=csv replace; run;
