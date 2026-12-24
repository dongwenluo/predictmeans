## The O'Sullivan (Wand and Ormerod 2008) and low-rank thin plate spline bases by M. P. Wand, used by the smooth
## classes "os" and "ztps" (R/semireg-smooth.R).

# For creation of O'Sullivan-type Z matrices.
# Last changed: 04 OCT 2021 by M.P.Wand.
ZOSull <- function(x,intKnots, range.x, drv=0) {
  if (drv>2) {
    stop("splines not smooth enough for more than 2 derivatives")
  }

  # Set defaults for `range.x' and `intKnots'
  if (missing(range.x)) {
    range.x <- c(1.05*min(x)-0.05*max(x),1.05*max(x)-0.05*min(x))
  }

  if (missing(intKnots))
  {
    numIntKnots <- min(length(unique(x)),35)
    intKnots <- quantile(unique(x),seq(0,1,length=
                                         (numIntKnots+2))[-c(1,(numIntKnots+2))])
  }
  numIntKnots <- length(intKnots)

  # Obtain the penalty matrix.
  allKnots <- c(rep(range.x[1],4),intKnots,rep(range.x[2],4))
  K <- length(intKnots) ; L <- 3*(K+8)
  xtilde <- (rep(allKnots,each=3)[-c(1,(L-1),L)]+
               rep(allKnots,each=3)[-c(1,2,L)])/2
  wts <- rep(diff(allKnots),each=3)*rep(c(1,4,1)/6,K+7)
  Bdd <- splines::spline.des(allKnots,xtilde,derivs=rep(2,length(xtilde)),
                             outer.ok=TRUE)$design
  Omega     <- t(Bdd*wts)%*%Bdd

  # Use the spectral decomposition of Omega to obtain Z.
  eigOmega <- eigen(Omega)
  indsZ <- 1:(numIntKnots+2)
  UZ <- eigOmega$vectors[,indsZ]
  LZ <- t(t(UZ)/sqrt(eigOmega$values[indsZ]))

  # Perform stability check.
  indsX <- (numIntKnots+3):(numIntKnots+4)
  UX <- eigOmega$vectors[,indsX]
  Lmat <- cbind(UX,LZ)
  stabCheck <- t(crossprod(Lmat,t(crossprod(Lmat,Omega))))
  if (sum(stabCheck^2) > 1.0001*(numIntKnots+2)) {
    warning("ZOSull(): numerical instability in the spectral decomposition of the penalty.", call. = FALSE)
  }

  # Obtain B and post-multiply by LZ matrix to get Z.
  B <- splines::spline.des(allKnots,x,derivs=rep(drv,length(x)),
                           outer.ok=TRUE)$design

  Z <- crossprod(t(B),LZ)

  # Order the columns of Z with respect to the eigenvalues of "Omega" (a
  # matrix also for one value of x)
  Z <- Z[, order(eigOmega$values[indsZ]), drop = FALSE]

  # Add the `range.x' and 'intKnots' as attributes
  # of the return object.
  attr(Z,"range.x") <- range.x
  attr(Z,"knots") <- intKnots

  # Return Z matrix with 2 attributes.
  return(Z)
}

Ztps <- function(x, k, knots=NULL, range.x=NULL) {
  # Set up thin plate spline generalised
  # covariance function:
  tps.cov <- function(r,m=2,d=1)
  {
    r <- as.matrix(r)
    num.row <- nrow(r)
    num.col <- ncol(r)
    r <- as.vector(r)
    nzi <- (seq_along(r))[r!=0]
    ans <- rep(0,length(r))
    if ((d+1)%%2!=0) {
      ans[nzi] <- (abs(r[nzi]))^(2*m-d)*log(abs(r[nzi])) # d is even
    } else {
      ans[nzi] <- (abs(r[nzi]))^(2*m-d)
    }

    if (num.col>1) {
      ans <- matrix(ans,num.row,num.col)     # d is odd
    }
    return(ans)
  }

  # Set up function for matrix square-roots:
  matrix.sqrt <- function(A)
  {
    sva <- svd(A)
    if (min(sva$d)>=0) {
      Asqrt <- t(sva$v %*% (t(sva$u) * sqrt(sva$d)))
    } else {
      stop("Matrix square root is not defined")
    }
    return(Asqrt)
  }

  if(is.null(knots)) {
    x1_grid <- seq(range(x[,1])[1], range(x[,1])[2], length = k)
    x2_grid <- seq(range(x[,2])[1], range(x[,2])[2], length = k)
    knots <- expand.grid(x1_grid, x2_grid)
    names(knots) <- colnames(x)
  }

  if (!is.null(range.x)) {
    inBdry <- pm_points_in_poly(knots, range.x)
    knots <- knots[inBdry, ]
  }

  # Obtain  matrix of inter-knot distances:
  numKnots <- nrow(knots)

  dist.mat <- matrix(0,numKnots,numKnots)
  dist.mat[lower.tri(dist.mat)] <- dist(as.matrix(knots))
  dist.mat <- dist.mat + t(dist.mat)

  Omega <- tps.cov(dist.mat,d=2)

  # Obtain preliminary Z matrix of knot to data covariances:
  x.knot.diffs.1 <- outer(x[,1],knots[,1],"-")
  x.knot.diffs.2 <- outer(x[,2],knots[,2],"-")
  x.knot.dists <- sqrt(x.knot.diffs.1^2+x.knot.diffs.2^2)

  prelim.Z <- tps.cov(x.knot.dists,m=2,d=2)

  # Transform to canonical form:
  sqrt.Omega <- matrix.sqrt(Omega)
  Z <- t(solve(sqrt.Omega,t(prelim.Z)))
  attr(Z,"knots") <- knots
  if (!is.null(range.x)) {
    attr(Z,"range.x") <- range.x
  }
  return(Z)
}
