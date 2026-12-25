/* SEs of the predicted random effects (BLUPs) that allow for the estimated variance components: PROC MIXED with
   DDFM=KR, for se_ranef() of predictmeans (default since 2026-12-25). The same data and model as se-ranef.sas (Oats
   without 7 plots), where DDFM=KR was not used.

   Run 2026-12-25: agrees (README.md, output se-ranef-kr-sas-output.pdf).

   How to run: SAS OnDemand for Academics, SAS Studio. Paste this program, run it, save the Results window
   (not the log) and send it. Nothing is written to the server.

   What it checks. The SAS manual says that DDFM=KR also inflates the covariance matrix of the random effects
   (Prasad and Rao 1990, Harville and Jeske 1992). Expected in SolutionR: StdErrPred = SE.expected and DF = df below.
   predictmeans adds the same variance taken at the observed data instead of its expected value, so its own SEs differ
   by level (dev/sim-ranef/results.md). SE.expected uses the same derivatives and the same covariance of the variance
   components, so it checks both.

   R values (lme4 REML, variance components Block 284.9621, Block x Variety 110.9739, residual 171.5319),
   SE.known = se_ranef(vcov_adjust = FALSE) = StdErrPred without DDFM=KR:
     group          level             estimate SE.known  SE.expected  df
     Variety:Block  GoldenRain:I       -0.3260   8.4076    9.2942   7.263
     Variety:Block  GoldenRain:II       4.8225   7.9730    8.6363   7.720
     Variety:Block  GoldenRain:III     -6.2935   8.0025    8.6866   7.783
     Variety:Block  GoldenRain:IV       6.5881   7.9730    8.6363   7.720
     Variety:Block  GoldenRain:V        0.1303   8.1482    8.8225   7.756
     Variety:Block  GoldenRain:VI      -4.9214   8.0025    8.6866   7.783
     Variety:Block  Marvellous:II       4.9203   8.0688    8.6897   7.397
     Variety:Block  Marvellous:III     10.9347   8.0946    8.7337   7.450
     Variety:Block  Marvellous:IV      -8.4610   8.0688    8.6897   7.397
     Variety:Block  Marvellous:V      -10.3241   8.0938    8.7322   7.449
     Variety:Block  Marvellous:VI       2.9302   8.0946    8.7337   7.450
     Variety:Block  Victory:I          11.9333   8.4103    9.2945   7.258
     Variety:Block  Victory:II         -8.7040   7.9793    8.6428   7.722
     Variety:Block  Victory:III        -7.9207   8.1594    8.8345   7.753
     Variety:Block  Victory:IV         -0.0862   7.9793    8.6428   7.722
     Variety:Block  Victory:V           5.4437   8.0080    8.6916   7.784
     Variety:Block  Victory:VI         -0.6661   8.1594    8.8345   7.753
     Block          I                  29.8054   9.9082   10.7818   8.465
     Block          II                  2.6673   9.1854    9.7310   7.660
     Block          III                -8.4212   9.2349    9.7945   7.752
     Block          IV                 -5.0306   9.1854    9.7310   7.660
     Block          V                 -12.1974   9.2339    9.7928   7.751
     Block          VI                 -6.8235   9.2349    9.7945   7.752 */

data oats;
  length Block $ 3 Variety $ 10 Nitro $ 3;
  input Block $ Variety $ Nitro $ Yield;
  datalines;
I    Victory     0.0  111
I    Victory     0.2  130
I    Victory     0.4  157
I    Victory     0.6  174
I    GoldenRain  0.0  117
I    GoldenRain  0.2  114
I    GoldenRain  0.4  161
I    GoldenRain  0.6  141
II   Victory     0.0   61
II   Victory     0.2   91
II   Victory     0.4   97
II   Victory     0.6  100
II   GoldenRain  0.0   70
II   GoldenRain  0.2  108
II   GoldenRain  0.4  126
II   GoldenRain  0.6  149
II   Marvellous  0.0   96
II   Marvellous  0.2  124
II   Marvellous  0.4  121
II   Marvellous  0.6  144
III  Victory     0.0   68
III  Victory     0.2   64
III  Victory     0.6   86
III  GoldenRain  0.0   60
III  GoldenRain  0.2  102
III  GoldenRain  0.4   89
III  GoldenRain  0.6   96
III  Marvellous  0.0   89
III  Marvellous  0.2  129
III  Marvellous  0.4  132
III  Marvellous  0.6  124
IV   Victory     0.0   74
IV   Victory     0.2   89
IV   Victory     0.4   81
IV   Victory     0.6  122
IV   GoldenRain  0.0   64
IV   GoldenRain  0.2  103
IV   GoldenRain  0.4  132
IV   GoldenRain  0.6  133
IV   Marvellous  0.0   70
IV   Marvellous  0.2   89
IV   Marvellous  0.4  104
IV   Marvellous  0.6  117
V    Victory     0.0   62
V    Victory     0.2   90
V    Victory     0.4  100
V    Victory     0.6  116
V    GoldenRain  0.2   82
V    GoldenRain  0.4   94
V    GoldenRain  0.6  126
V    Marvellous  0.0   63
V    Marvellous  0.2   70
V    Marvellous  0.4  109
V    Marvellous  0.6   99
VI   Victory     0.0   53
VI   Victory     0.2   74
VI   Victory     0.4  118
VI   GoldenRain  0.0   89
VI   GoldenRain  0.2   82
VI   GoldenRain  0.4   86
VI   GoldenRain  0.6  104
VI   Marvellous  0.0   97
VI   Marvellous  0.2   99
VI   Marvellous  0.4  119
VI   Marvellous  0.6  121
;
run;

ods output SolutionR = solr CovParms = cp;
proc mixed data=oats method=reml;
  class Block Variety Nitro;
  model Yield = Nitro|Variety / ddfm=kr;
  random int / subject=Block solution;
  random Variety / subject=Block solution;
run;

title "DDFM=KR";
proc print data=cp; format _numeric_ best16.; run;
proc print data=solr; format _numeric_ best16.; run;

ods output SolutionR = solr1;
proc mixed data=oats method=reml;
  class Block Variety Nitro;
  model Yield = Nitro|Variety / ddfm=kr(firstorder);
  random int / subject=Block solution;
  random Variety / subject=Block solution;
run;

title "DDFM=KR(FIRSTORDER)";
proc print data=solr1; format _numeric_ best16.; run;
title;
