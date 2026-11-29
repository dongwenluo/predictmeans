# Writes dev/genstat/pspline2d-product.gen: Genstat's TENSORSPLINE on the simulated 15 x 10 trial of
# tests/testthat/fixtures/genstat-grid-v1.rds, as the outside check of semireg's default
# s(col, row, bs = "pspline2d") (cubic, second differences, product interaction, one variance per
# component). Usage: Rscript dev/genstat/make-pspline2d-product.R
d <- readRDS("tests/testthat/fixtures/genstat-grid-v1.rds")$data
d <- d[order(d$plot_id), ]
y <- ifelse(is.na(d$y), "*", formatC(d$y, digits = 15, format = "g"))
rows <- sprintf("%d %d %d %d %d %s", d$plot_id, d$col, d$row, as.integer(d$block), as.integer(d$trt), y)
fit <- function(tag, opts, note) c(
  sprintf('CAPTION \'%s\'; STYLE=major', tag), note,
  sprintf("TENSORSPLINE [NX1SEGMENTS=14; NX2SEGMENTS=9%s] X1=Col; X2=Row; XFIXED=XF%s; XRANDOM=XR%s;\\", opts, tag, tag),
  sprintf("             X1KNOTS=K1%s; X2KNOTS=K2%s", tag, tag),
  sprintf("PRINT K1%s,K2%s; DECIMALS=6", tag, tag),
  "\" fixed: Trt + Block + the plane as R's col*row (raw, so the REML likelihood is comparable) \"",
  sprintf("VCOMPONENTS [FIXED=Trt+Block+Col+Row+ColRow] RANDOM=XR%s[]; CONSTRAINTS=positive", tag),
  sprintf("REML [PRINT=model,components,deviance,monitoring; METHOD=Fisher; MAXCYCLE=500] Y; SAVE=S%s", tag),
  sprintf("VKEEP [SAVE=S%s; SIGMA2=Sig2%s; DEVIANCE=Dev%s; FITTEDVALUES=Fit%s; RESIDUALS=Res%s]", tag, tag, tag, tag, tag),
  sprintf("SCALAR VC%s[1...5]", tag),
  sprintf("VKEEP [SAVE=S%s] TERMS=XR%s[]; COMPONENTS=VC%s[1...5]", tag, tag, tag),
  sprintf("VAIC [PRINT=deviance,aic,dffixed,dfrandom; LMETHOD=residual; INCLUDE=pi] DEVIANCE=DevPi%s; SAVE=S%s", tag, tag),
  sprintf("CALCULATE LogLik%s = -DevPi%s/2", tag, tag),
  sprintf("PRINT Sig2%s,Dev%s,DevPi%s,LogLik%s; DECIMALS=10", tag, tag, tag, tag),
  sprintf("PRINT VC%s[1...5]; DECIMALS=12", tag),
  "\" Trt means (spline at zero, covariates at their means): differences and SEDs are what is compared \"",
  sprintf("VPREDICT [PRINT=prediction,se,sed; PREDICTIONS=TM%s; SE=TSE%s; SED=TSED%s; SAVE=S%s] Trt", tag, tag, tag, tag),
  sprintf("PRINT TSED%s; DECIMALS=10", tag),
  sprintf("VARIATE [NVALUES=10] TMv%s,TSEv%s", tag, tag),
  sprintf("EQUATE TM%s,TSE%s; NEWSTRUCTURES=TMv%s,TSEv%s", tag, tag, tag, tag),
  sprintf("EXPORT [PRINT=*; OUTFILE='pspline2d_%s_means.csv'; METHOD=overwrite; PLAINNAMES=yes; MISSING='NA'] \\", tag),
  sprintf("    DATA=TreatmentID,TMv%s,TSEv%s; COLUMNS='treatment_id','mean','se'", tag, tag),
  sprintf("EXPORT [PRINT=*; OUTFILE='pspline2d_%s_plots.csv'; METHOD=overwrite; PLAINNAMES=yes; MISSING='NA'] \\", tag),
  sprintf("    DATA=PlotID,Col,Row,Y,Fit%s,Res%s; COLUMNS='plot_id','col','row','y','fitted','residual'", tag, tag),
  "")
gen <- c(
  "\" Genstat reference for predictmeans: cubic tensor spline (product interaction) on the simulated",
  "  15 x 10 trial (150 plots; Y missing at plots 7, 51, 92). Written by dev/genstat/make-pspline2d-product.R.",
  "  Fit a: TENSORSPLINE as semireg's s(col, row, bs = 'pspline2d'): 14 x 9 segments (knots at every grid",
  "  value), degree 3, second differences, one variance per component, random parts NOT orthogonalised",
  "  (semireg's basis is B U D^-1/2, not projected off the polynomials). Fit b: Genstat's defaults",
  "  (ORTHOGONALIZATION=fixed), for comparison. Keep the complete Output window. \"",
  "VARIATE [NVALUES=150] PlotID,Col,Row,BlockCode,TrtCode,Y",
  "READ PlotID,Col,Row,BlockCode,TrtCode,Y", rows, ":",
  "FACTOR [NVALUES=150; LEVELS=3] Block; VALUES=BlockCode",
  sprintf("FACTOR [NVALUES=150; LEVELS=10; LABELS=!t(%s)] Trt; VALUES=TrtCode",
          paste0("'", levels(d$trt), "'", collapse = ",")),
  "CALCULATE ColRow = Col*Row",
  "VARIATE [VALUES=1...10] TreatmentID", "",
  fit("a", "; ORTHOGONALIZATION=none", "\" a: as semireg (random parts not orthogonalised; automatic scaling only rescales) \""),
  fit("b", "", "\" b: Genstat's default construction (random parts orthogonalised to the fixed polynomials) \""),
  "STOP")
writeLines(gen, "dev/genstat/pspline2d-product.gen")
cat("written:", length(gen), "lines\n")
