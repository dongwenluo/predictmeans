/* Reference values for the agridat examples of the documentation
   (vignettes/missing-cells.Rmd, vignettes/sas.Rmd, vignettes/checking.Rmd).
   Data copied exactly from agridat 1.27 (yates.missing, harvey.lsmeans,
   john.alpha); "." is a missing value.
   (1) yates.missing: 2^3 NPK factorial in 10 blocks, 9 plots missing.
       Model y = n|p|k, random block, DDFM=KR; LSMEANS n*p with SE and diffs.
   (2) harvey.lsmeans: average daily gain of steers, 3 lines, 9 sires in
       lines, age of dam (A3-A5) and weaning age covariate; unbalanced.
       Model adg = line damage weanage, random sire(line), DDFM=KR;
       LSMEANS line damage (at mean weaning age) with diffs.
   (3) john.alpha: alpha lattice, 24 genotypes, 3 reps, 6 blocks per rep.
       Model yield = rep gen, random block(rep), DDFM=KR; LSMEANS gen with
       SE, and the average SED (from the DIFFS table).
   Run in SAS (or SAS OnDemand / SAS Studio) and send back the results page
   (saved as PDF or HTML). Nothing needs editing. */

ods html;

data yates;
  length block $ 3;
  input block $ n p k y;
  datalines;
B01 1 1 1 3.55
B01 0 1 1 2.30
B01 1 1 0 3.96
B01 1 0 1 2.99
B01 0 1 0 .
B01 0 0 1 2.36
B01 1 0 0 2.16
B01 0 0 0 3.16
B02 1 1 1 2.29
B02 0 1 1 4.03
B02 1 1 0 3.62
B02 1 0 1 3.99
B02 0 1 0 3.07
B02 0 0 1 3.47
B02 1 0 0 2.34
B02 0 0 0 2.52
B03 1 1 1 .
B03 0 1 1 2.54
B03 1 1 0 3.46
B03 1 0 1 2.90
B03 0 1 0 3.49
B03 0 0 1 2.64
B03 1 0 0 1.96
B03 0 0 0 2.39
B04 1 1 1 2.00
B04 0 1 1 2.82
B04 1 1 0 2.50
B04 1 0 1 3.97
B04 0 1 0 1.07
B04 0 0 1 3.17
B04 1 0 0 2.60
B04 0 0 0 3.68
B05 1 1 1 3.34
B05 0 1 1 3.29
B05 1 1 0 2.94
B05 1 0 1 4.49
B05 0 1 0 3.99
B05 0 0 1 3.26
B05 1 0 0 3.77
B05 0 0 0 .
B06 1 1 1 3.83
B06 0 1 1 2.93
B06 1 1 0 3.70
B06 1 0 1 4.70
B06 0 1 0 3.48
B06 0 0 1 3.28
B06 1 0 0 .
B06 0 0 0 .
B07 1 1 1 3.86
B07 0 1 1 .
B07 1 1 0 3.82
B07 1 0 1 3.86
B07 0 1 0 3.80
B07 0 0 1 .
B07 1 0 0 3.20
B07 0 0 0 3.85
B08 1 1 1 3.50
B08 0 1 1 2.55
B08 1 1 0 2.54
B08 1 0 1 .
B08 0 1 0 3.68
B08 0 0 1 .
B08 1 0 0 3.47
B08 0 0 0 3.36
B09 1 1 1 2.23
B09 0 1 1 2.20
B09 1 1 0 3.18
B09 1 0 1 3.50
B09 0 1 0 3.24
B09 0 0 1 3.07
B09 1 0 0 2.67
B09 0 0 0 2.50
B10 1 1 1 2.91
B10 0 1 1 2.30
B10 1 1 0 3.69
B10 1 0 1 3.59
B10 0 1 0 2.70
B10 0 0 1 3.12
B10 1 0 0 3.33
B10 0 0 0 4.13
;
run;

title "(1) yates.missing: NPK with missing plots";
proc mixed data=yates method=reml;
  class block n p k;
  model y = n|p|k / ddfm=kr;
  random block;
  lsmeans n*p / cl diff;
  lsmeans n p k / cl;
run;

data harvey;
  length line $ 2 sire $ 2 damage $ 2 calf $ 3;
  input line $ sire $ damage $ calf $ weanage adg;
  datalines;
L1 S1 A3 C01 192 2.24
L1 S1 A3 C02 154 2.65
L1 S1 A4 C03 185 2.41
L1 S1 A4 C04 183 2.25
L1 S1 A5 C05 186 2.58
L1 S1 A5 C06 177 2.67
L1 S1 A5 C07 177 2.71
L1 S1 A5 C08 163 2.47
L1 S2 A4 C09 188 2.29
L1 S2 A4 C10 178 2.26
L1 S2 A5 C11 198 1.97
L1 S2 A5 C12 193 2.14
L1 S2 A5 C13 186 2.44
L1 S2 A5 C14 175 2.52
L1 S2 A5 C15 171 1.72
L1 S2 A5 C16 168 2.75
L1 S3 A3 C17 154 2.38
L1 S3 A4 C18 184 2.46
L1 S3 A5 C19 174 2.29
L1 S3 A5 C20 170 2.30
L1 S3 A5 C21 169 2.94
L2 S4 A3 C22 158 2.50
L2 S4 A3 C23 158 2.44
L2 S4 A4 C24 169 2.44
L2 S4 A4 C25 144 2.15
L2 S4 A5 C26 159 2.54
L2 S4 A5 C27 152 2.74
L2 S4 A5 C28 149 2.50
L2 S4 A5 C29 149 2.54
L2 S5 A3 C30 189 2.65
L2 S5 A4 C31 187 2.52
L2 S5 A4 C32 165 2.67
L2 S5 A5 C33 181 2.79
L2 S5 A5 C34 177 2.33
L2 S5 A5 C35 151 2.67
L2 S5 A5 C36 147 2.69
L3 S6 A4 C37 184 3.00
L3 S6 A4 C38 184 2.49
L3 S6 A5 C39 187 2.25
L3 S6 A5 C40 184 2.49
L3 S6 A5 C41 183 2.02
L3 S6 A5 C42 177 2.31
L3 S7 A3 C43 205 2.57
L3 S7 A3 C44 193 2.37
L3 S7 A4 C45 162 2.64
L3 S7 A5 C46 206 2.37
L3 S7 A5 C47 205 2.22
L3 S7 A5 C48 187 1.90
L3 S7 A5 C49 178 2.61
L3 S7 A5 C50 175 2.13
L3 S8 A3 C51 200 2.16
L3 S8 A3 C52 184 2.33
L3 S8 A3 C53 175 2.52
L3 S8 A4 C54 178 2.45
L3 S8 A5 C55 189 1.44
L3 S8 A5 C56 184 1.72
L3 S8 A5 C57 183 2.17
L3 S9 A3 C58 166 2.68
L3 S9 A4 C59 187 2.43
L3 S9 A4 C60 186 2.36
L3 S9 A4 C61 184 2.44
L3 S9 A5 C62 180 2.66
L3 S9 A5 C63 177 2.46
L3 S9 A5 C64 175 2.52
L3 S9 A5 C65 164 2.42
;
run;

title "(2) harvey.lsmeans: unbalanced lines and sires";
proc mixed data=harvey method=reml;
  class line sire damage;
  model adg = line damage weanage / ddfm=kr solution;
  random sire(line);
  lsmeans line damage / cl diff;
run;

data john;
  length rep $ 2 block $ 2 gen $ 3;
  input rep $ block $ gen $ yield;
  datalines;
R1 B1 G11 4.1172
R1 B1 G04 4.4461
R1 B1 G05 5.8757
R1 B1 G22 4.5784
R1 B2 G21 4.6540
R1 B2 G10 4.1736
R1 B2 G20 4.0141
R1 B2 G02 4.3350
R1 B3 G23 4.2323
R1 B3 G14 4.7572
R1 B3 G16 4.4906
R1 B3 G18 3.9737
R1 B4 G13 4.2530
R1 B4 G03 3.3420
R1 B4 G19 4.7269
R1 B4 G08 4.9989
R1 B5 G17 4.7876
R1 B5 G15 5.0902
R1 B5 G07 4.1505
R1 B5 G01 5.1202
R1 B6 G06 4.7085
R1 B6 G12 5.2560
R1 B6 G24 4.9577
R1 B6 G09 3.3986
R2 B1 G08 3.9926
R2 B1 G20 3.6056
R2 B1 G14 4.5294
R2 B1 G04 4.3599
R2 B2 G24 3.9039
R2 B2 G15 4.9114
R2 B2 G03 3.7999
R2 B2 G23 4.3042
R2 B3 G12 5.3127
R2 B3 G11 5.1163
R2 B3 G21 5.3802
R2 B3 G17 5.0744
R2 B4 G05 5.1202
R2 B4 G09 4.2955
R2 B4 G10 4.9057
R2 B4 G01 5.7161
R2 B5 G02 5.1566
R2 B5 G18 5.0988
R2 B5 G13 5.4840
R2 B5 G22 5.0969
R2 B6 G19 5.3148
R2 B6 G07 4.6297
R2 B6 G06 5.1751
R2 B6 G16 5.3024
R3 B1 G11 3.9205
R3 B1 G01 4.6512
R3 B1 G14 4.3887
R3 B1 G19 4.5552
R3 B2 G02 4.0510
R3 B2 G15 4.6783
R3 B2 G09 3.1407
R3 B2 G08 3.9821
R3 B3 G17 4.3234
R3 B3 G18 4.2486
R3 B3 G04 4.3960
R3 B3 G06 4.2474
R3 B4 G12 4.1746
R3 B4 G13 4.7512
R3 B4 G10 4.0875
R3 B4 G23 3.8721
R3 B5 G21 4.4130
R3 B5 G22 4.2397
R3 B5 G16 4.3852
R3 B5 G24 3.5655
R3 B6 G03 2.8873
R3 B6 G05 4.1972
R3 B6 G20 3.7349
R3 B6 G07 3.6096
;
run;

title "(3) john.alpha: alpha lattice";
proc mixed data=john method=reml;
  class rep block gen;
  model yield = rep gen / ddfm=kr;
  random block(rep);
  lsmeans gen / cl diff;
  ods output Diffs=john_diffs;
run;
proc means data=john_diffs mean min max;
  var StdErr;
  title2 "Average, smallest and largest SED of the genotype means";
run;
