## Letter groups of comparisons ("a", "ab", "b"): the letters of a matrix of p-values (multcompLetters(), from the
## package multcompView, with a faster absorb step), or of the overlap of intervals (pm_ci_mcp()).

vec2mat2 <- function (x, sep = "-")
{
  splits <- strsplit(x, sep)
  n.spl <- sapply(splits, length)
  if (any(n.spl != 2)) {
    stop("Names must contain exactly one '", sep, "' each;  instead got ",
         paste(x, collapse = ", "))
  }
  x2 <- t(as.matrix(as.data.frame(splits)))
  dimnames(x2) <- list(x, NULL)
  x2
}

## The "absorb" step of the insert-absorb letter algorithm (Piepho 2004), as
## in multcompView: while a column of the letter matrix A is contained in
## another, drop it, taking the pairs of columns (i < j) in order and checking
## j-in-i before i-in-j. multcompView rechecks every pair after each drop. Here
## only pairs with a 'changed' column are checked: the other columns came out
## of the previous absorb, so none of them is contained in another, and a
## column that only lost rows can't come to contain one. Same drops in the
## same order, so the same letters; 200 means take seconds instead of minutes.
pm_absorb <- function(A, changed) {
  repeat {
    k <- ncol(A)
    ch <- which(changed)
    if (k < 2 || length(ch) == 0) return(A)
    cs <- colSums(A)
    S <- crossprod(A + 0, A[, ch, drop = FALSE] + 0)   # S[i, t]: rows in both column i and column ch[t]
    i <- rep(seq_len(k), length(ch))
    cc <- rep(ch, each = k)
    s <- as.vector(S)
    ok <- i != cc
    c_in_i <- ok & s == cs[cc]                        # column cc within column i
    i_in_c <- ok & s == cs[i]                         # column i within column cc
    hit <- which(c_in_i | i_in_c)
    if (length(hit) == 0) return(A)
    p <- pmin(i, cc)[hit]
    q <- pmax(i, cc)[hit]
    first <- hit[order(p, q)[1]]
    pq <- c(min(i[first], cc[first]), max(i[first], cc[first]))
    q_in_p <- if (cc[first] == pq[2]) c_in_i[first] else i_in_c[first]
    drop <- if (q_in_p) pq[2] else pq[1]
    A <- A[, -drop, drop = FALSE]
    changed <- changed[-drop]
  }
}

## Letter groups aligned for printing: each letter in its own column ("a  ", " bc", "  c"), left-justified when a
## label has characters outside the letter set. The stored letters are trimmed (R/tidy.R).
pm_letters_align <- function(g) {
  set <- pm_letter_set()
  ch <- strsplit(ifelse(is.na(g), "", g), "")
  pos <- lapply(ch, match, set)
  if (anyNA(unlist(pos))) return(format(ifelse(is.na(g), "", g), justify = "left"))
  w <- max(c(0L, unlist(pos)))
  vapply(pos, function(p) { r <- rep(" ", w); r[p] <- set[p]; paste(r, collapse = "") }, "")
}

## The letters of letter groups: lowercase (a, b, c; the default since 2.0.1, as most journals print them) or
## uppercase (1.x), from options(predictmeans.letters = "lower" / "upper"). Every letter display uses it.
pm_letter_set <- function() {
  o <- getOption("predictmeans.letters", "lower")
  if (!(is.character(o) && length(o) == 1L && o %in% c("lower", "upper"))) {
    stop("options(predictmeans.letters = ) must be \"lower\" or \"upper\".", call. = FALSE)
  }
  if (o == "upper") LETTERS else letters
}

multcompLetters <- function (x, compare = "<", threshold = 0.05,   # function from package 'multcompView'
                             Letters = c(letters, LETTERS, "."), reversed = FALSE)
{
  x.is <- deparse(substitute(x))
  if (inherits(x, "dist")) {
    x <- as.matrix(x)
  }
  if (!is.logical(x)) {
    x <- do.call(compare, list(x, threshold))
  }
  dimx <- dim(x)
  {
    if ((length(dimx) == 2) && (dimx[1] == dimx[2])) {
      Lvls <- dimnames(x)[[1]]
      if (length(Lvls) != dimx[1]) {
        stop("Names requred for ", x.is)
      } else {
        x2. <- t(outer(Lvls, Lvls, paste, sep = ""))
        x2.n <- outer(Lvls, Lvls, function(x1, x2) nchar(x2))
        x2.2 <- x2.[lower.tri(x2.)]
        x2.2n <- x2.n[lower.tri(x2.n)]
        x2a <- substring(x2.2, 1, x2.2n)
        x2b <- substring(x2.2, x2.2n + 1)
        x2 <- cbind(x2a, x2b)
        x <- x[lower.tri(x)]
      }
    } else {
      namx <- names(x)
      if (length(namx) != length(x)) {
        stop("Names required for ", x.is)
      }
      x2 <- vec2mat2(namx)
      Lvls <- unique(as.vector(x2))
    }
  }
  n <- length(Lvls)
  LetMat <- array(TRUE, dim = c(n, 1), dimnames = list(Lvls, NULL))
  k2 <- sum(x)
  if (k2 == 0) {
    Ltrs <- rep(Letters[1], n)
    names(Ltrs) <- Lvls
    dimnames(LetMat)[[2]] <- Letters[1]
    return(Ltrs)
  }
  distinct.pairs <- x2[x, , drop = FALSE]
  for (i in 1:k2) {
    dpi <- distinct.pairs[i, ]
    ijCols <- (LetMat[dpi[1], ] & LetMat[dpi[2], ])
    if (any(ijCols)) {
      A1 <- LetMat[, ijCols, drop = FALSE]
      A1[dpi[1], ] <- FALSE
      LetMat[dpi[2], ijCols] <- FALSE
      LetMat <- cbind(LetMat, A1)
      LetMat <- pm_absorb(LetMat, c(ijCols, rep(TRUE, ncol(A1))))
    }
  }
  sortCols <- function(B) {
    firstRow <- apply(B, 2, function(x) which(x)[1])
    B <- B[, order(firstRow)]
    firstRow <- apply(B, 2, function(x) which(x)[1])
    reps <- (diff(firstRow) == 0)
    if (any(reps)) {
      nrep <- table(which(reps))
      irep <- as.numeric(names(nrep))
      k <- dim(B)[1]
      for (i in irep) {
        i. <- i:(i + nrep[as.character(i)])
        j. <- (firstRow[i] + 1):k
        B[j., i.] <- sortCols(B[j., i., drop = FALSE])
      }
    }
    B
  }
  LetMat. <- sortCols(LetMat)
  if (reversed) {
    LetMat. <- LetMat.[, rev(seq_len(ncol(LetMat.)))]
  }
  k.ltrs <- dim(LetMat.)[2]
  makeLtrs <- function(kl, ltrs = Letters) {
    kL <- length(ltrs)
    if (kl < kL) {
      return(ltrs[1:kl])
    }
    ltrecurse <- c(paste(ltrs[kL], ltrs[-kL], sep = ""),
                   ltrs[kL])
    c(ltrs[-kL], makeLtrs(kl - kL + 1, ltrecurse))
  }
  Ltrs <- makeLtrs(k.ltrs, Letters)
  dimnames(LetMat.)[[2]] <- Ltrs
  LetVec <- rep(NA, n)
  names(LetVec) <- Lvls
  for (i in 1:n) LetVec[i] <- paste(Ltrs[LetMat.[i, ]], collapse = "")
  nch.L <- nchar(Ltrs)
  blk.L <- rep(NA, k.ltrs)
  for (i in 1:k.ltrs) blk.L[i] <- paste(rep(" ", nch.L[i]),
                                        collapse = "")
  monoVec <- rep(NA, n)
  names(monoVec) <- Lvls
  for (j in 1:n) {
    ch2 <- blk.L
    if (any(LetMat.[j, ])) {
      ch2[LetMat.[j, ]] <- Ltrs[LetMat.[j, ]]
    }
    monoVec[j] <- paste(ch2, collapse = "")
  }
  return(monoVec)
}

# To perform a multiple comparison test based on the confidence intervals for each treatment's mean value. Specifically, if the confidence intervals for two treatments overlap, then they are not significantly different from each other, and if the confidence intervals do not overlap, then the treatments are significantly different from each other.
## LL -- Lower Limit of CI
## UL -- Upper Limit of CI
## trt_n -- names of treatment
## Letters from the overlap of intervals (LL, UL): the engine of
## predictmeans(letter_ci = TRUE), whose intervals are the comparison intervals
## (R/comparison.R). Exported as ci_mcp() before 2.0: letters from overlapping
## confidence intervals (95% or 83.4%) do not answer the pairwise tests.
pm_ci_mcp <- function(LL, UL, trt_n=NULL) {

  stopifnot("Check your LL and UL input!"={
    is.numeric(LL)
	is.numeric(UL)
	length(LL)==length(UL)
	all(LL <= UL)   # a mean with SE 0 has LL = UL
  })
  trt_len <- length(LL)
  if(is.null(trt_n) || length(unique(trt_n))!=trt_len) {
    trt_n <- as.character(1:trt_len)
  }

  ci_mcp_letters_0 <- rep(pm_letter_set()[1], trt_len)
  names(ci_mcp_letters_0) <- trt_n

  results <- matrix(NA_real_, nrow = trt_len, ncol = trt_len)

  for (i in 1:trt_len) {
    for (j in (i+1):trt_len) {
      if (j > trt_len) break
      ci1 <- c(LL[i],  UL[i])
      ci2 <-  c(LL[j],  UL[j])
      if (max(ci1) < min(ci2) || max(ci2) < min(ci1)) {
        results[i,j] <- 0.01
      } else {
        results[i,j] <- 0.08
      }
    }
  }

  if (all(unique(na.omit(as.vector(results)))==0.08)) {
    ci_mcp_letters <- ci_mcp_letters_0
  } else {
    rownames(results) <- colnames(results) <- trt_n
    results[lower.tri(results)] <- t(results)[lower.tri(results)]
    ci_mcp_letters <- multcompLetters(results, Letters = pm_letter_set())
  }
  return(ci_mcp_letters)
}
