## glmer(): the error of vcov() and of pm_glmer_info() (R/glmm-vcov.R) against the fit on the centred covariate, by the
## origin and unit of the covariate. Rscript --vanilla dev/sim-raw-years/glmer.R <seed>
suppressMessages(library(predictmeans)); q <- function(e) suppressWarnings(suppressMessages(e)); ns <- asNamespace("predictmeans")
set.seed(as.integer(commandArgs(TRUE)[1])); d <- expand.grid(A=factor(1:3),g=factor(1:10),yr=1:8); u <- rnorm(10,0,.5)
d$y <- rpois(nrow(d),exp(1+.3*(d$A==2)+.05*d$yr+u[d$g])); d$z <- rbinom(nrow(d),1,plogis(.3*(d$A==2)+.1*(d$yr-4)+u[d$g])); d$cc <- d$yr-4.5
for (r in c("y","z")) { f <- if (r=="y") poisson else binomial
 m0 <- q(lme4::glmer(as.formula(paste(r,"~A*cc+(1|g)")),d,family=f)); s0 <- sqrt(diag(as.matrix(vcov(m0))))
 vt0 <- 2*solve(m0@optinfo$derivs$Hessian)[1,1]
 for (cs in list(c(1,0),c(1,30),c(1,100),c(1,300),c(1,1000),c(1,2000),c(10,0),c(30,0),c(100,0),c(1000,0),c(.1,0),c(.02,0),c(.01,0),c(.001,0))) {
 d$w <- (d$cc + cs[2])*cs[1]; k <- cs[1]
 m <- tryCatch(q(lme4::glmer(as.formula(paste(r,"~A*w+(1|g)")),d,family=f)),error=function(e) NULL); if (is.null(m)) { cat(r,cs,"no fit\n"); next }
 j <- c("w","A2:w","A3:w"); j0 <- c("cc","A2:cc","A3:cc"); s <- sqrt(diag(as.matrix(q(vcov(m)))))[j]*k
 t1 <- system.time(o <- ns$pm_glmer_info(m))[3]; so <- if (is.null(o)) NA else sqrt(diag(o$vcov))[j]*k
 cat(sprintf("%s x*%g+%g rms %.3g  lme4 err %.1e  own err %s  theta %s  %.2fs dLL %.1e\n", r, k, cs[2], sqrt(mean(d$w^2)), max(abs(s/s0[j0]-1)), if (is.null(o)) "-" else sprintf("%.1e",max(abs(so/s0[j0]-1))), if (is.null(o)) "-" else sprintf("%.1e", o$theta[1,1]/vt0-1), t1, as.numeric(logLik(m)-logLik(m0)))) } }
