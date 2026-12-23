# Small helpers used by many test files (each defined here once).

# without the messages and warnings (tests that check them do not use it)
quiet <- function(e) suppressWarnings(suppressMessages(e))

# the ids of the advice kept with a result
ids_of <- function(x) advice(x)$id

# the split-plot oats data as a plain data frame, nitrogen a factor
oats_fac <- function() {
  d <- as.data.frame(nlme::Oats)
  d$nitro <- factor(d$nitro)
  d
}

# 12 subjects in two groups, measured at three times
rep_data <- function() {
  y <- c(20.1, 24.5, 28.2, 18.4, 22.0, 25.9, 22.3, 26.1, 30.4, 19.0, 23.4, 27.1, 21.5, 25.0, 29.0, 17.8, 21.2, 24.8,
         19.5, 21.0, 22.4, 21.0, 22.8, 23.9, 18.2, 19.5, 20.8, 20.4, 21.9, 23.1, 22.1, 23.5, 24.6, 19.0, 20.1, 21.5)
  data.frame(Subj = factor(rep(1:12, each = 3)), Group = factor(rep(c("TrtA", "TrtB"), each = 18)),
             Time = factor(rep(1:3, 12)), Y = y)
}

# every permutation of the elements of v, as a list
perm_all <- function(v) if (length(v) == 1) list(v) else
  do.call(c, lapply(seq_along(v), function(i) lapply(perm_all(v[-i]), function(r) c(v[i], r))))
