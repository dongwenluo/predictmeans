## glmmTMB, polr, multinom, clmm: SEs after the corrections of R/glmm-vcov.R, estimates and log-likelihood against the fit
## on the centred covariate. Rscript --vanilla dev/sim-raw-years/other.R <tmb_pois|tmb_bin|tmb_nb|polr|multinom|clmm> <seed>
suppressMessages({library(predictmeans);library(ordinal)}); q <- function(e) suppressWarnings(suppressMessages(e)); a <- commandArgs(TRUE)
set.seed(as.integer(a[2])); d <- expand.grid(A=factor(1:3),g=factor(1:10),yr=1:8); u <- rnorm(10,0,.5); d$cc <- d$yr-4.5
d$y <- rpois(nrow(d),exp(1+.3*(d$A==2)+.05*d$yr+u[d$g])); d$z <- rbinom(nrow(d),1,plogis(.3*(d$A==2)+.1*(d$yr-4)+u[d$g])); d$h <- rnorm(240,u[d$g]+.1*d$cc)
d$cls <- cut(.4*(d$A==2)+.3*d$cc+u[d$g]+rlogis(240),c(-Inf,-1,1,Inf),labels=c("low","mid","hi"),ordered_result=TRUE)
fit <- list(tmb_pois=function(d) glmmTMB::glmmTMB(y~A*w+(1|g),d,family=poisson), tmb_bin=function(d) glmmTMB::glmmTMB(z~A*w+(1|g),d,family=binomial), tmb_nb=function(d) glmmTMB::glmmTMB(y~A*w+(1|g),d,family=glmmTMB::nbinom2),
 tmb_ga=function(d) glmmTMB::glmmTMB(h~A*w+(1|g),d), tmb_reml=function(d) glmmTMB::glmmTMB(h~A*w+(1|g),d,REML=TRUE), polr=function(d) MASS::polr(cls~A*w,d,Hess=TRUE), multinom=function(d) nnet::multinom(cls~A*w,transform(d,cls=factor(cls,ordered=FALSE)),trace=FALSE), clmm=function(d) clmm(cls~A*w+(1|g),d,Hess=TRUE))[[a[1]]]
ns <- asNamespace("predictmeans"); V <- function(m) { if (inherits(m,"polr")||inherits(m,"clmm")) return(sqrt(diag(ns$pm_ord_vcov(m)))[c("w","A2:w","A3:w")]); if (inherits(m,"glmmTMB")) m <- ns$pm_tmb_rescale(m); v <- q(vcov(m)); if (is.list(v)) v <- v$cond; sqrt(diag(as.matrix(v)))[c("w","A2:w","A3:w")] }
B <- function(m) (if (inherits(m,"multinom")) coef(m)[1,] else if (inherits(m,"glmmTMB")) glmmTMB::fixef(m)$cond else m$coefficients)[c("w","A2:w","A3:w")]
d$w <- d$cc; m0 <- q(fit(d)); if (a[1]=="multinom") V <- function(m) sqrt(diag(vcov(m)))[c("mid:w","mid:A2:w","mid:A3:w")]; s0 <- V(m0)
for (cs in list(c(1,30),c(1,100),c(1,300),c(1,2000),c(10,0),c(100,0),c(1000,0),c(.1,0),c(.02,0),c(.001,0))) {
 d$w <- (d$cc + cs[2])*cs[1]; k <- cs[1]; m <- tryCatch(q(fit(d)),error=function(e) NULL); if (is.null(m)) { cat(a[1],cs,"no fit\n"); next }
 s <- tryCatch(V(m)*k,error=function(e) {cat(conditionMessage(e),""); NA}); cat(sprintf("%s x*%g+%g  SE err %.1e  b err/SE %.1e dLL %.1e conv %s\n", a[1], k, cs[2], max(abs(s/s0-1)), max(abs(B(m)*k-B(m0))/s0), as.numeric(logLik(m)-logLik(m0)), if (inherits(m,"glmmTMB")) m$fit$convergence else if (inherits(m,"polr")) m$convergence else "")); sh <- ns$pm_ml_short(if (inherits(m,"glmmTMB")) ns$pm_tmb_rescale(m) else m); if (!is.null(sh)) cat("     short:", signif(sh$gain,3), sh$hard, "\n") }
