## AR(1) repeated measures with 5 of 48 values missing: dwreml's first-order KR against the real SAS run
## (dev/sas/pm-reference-ar1.sas; KR(FIRSTORDER)). Run from this folder.
source("helpers.R"); source("kr1.R"); r <- "../../tests/testthat/_data/sas/"
d0 <- read.table(paste0(r, "ar1.txt"), header = TRUE); s <- read.csv(paste0(r, "proc-mixed-ar1.csv.gz"), colClasses = "character")
d <- merge(merge(expand.grid(Time = 1:4, Subj = unique(d0$Subj)), unique(d0[c("Subj", "Group")])), d0, all.x = TRUE)
d <- d[order(d$Subj, d$Time), ]; for (v in c("Subj", "Time", "Group")) d[[v]] <- factor(d[[v]]); names(d)[names(d) == "Y"] <- "y"; rownames(d) <- NULL
m <- q(dwreml(y ~ Group * Time, residual = ~ Subj:ar1(Time), data = d, trace = FALSE, na.action = na.method(y = "include", x = "include")))
z <- kr1(m, d, A = W_obs(m, d)); z1 <- kr1(m, d); G <- expand.grid(Group = levels(d$Group), Time = levels(d$Time)); full <- Xof2(m, d)
K <- t(sapply(seq_len(nrow(G)), function(i) full[which(d$Group == G$Group[i] & d$Time == G$Time[i])[1], ]))
L <- rbind(t(sapply(levels(d$Group), function(a) colMeans(K[G$Group == a, ]))), t(sapply(levels(d$Time), function(a) colMeans(K[G$Time == a, ]))))
se <- function(V) round(sqrt(rowSums((L %*% V) * L)), 4)
x <- s[s$table == "lsmeans" & s$effect %in% c("Group", "Time"), ]; sas <- function(k) as.numeric(x$se[x$ddfm == k])
D <- lapply(z$P, function(p) z$Phi %*% p %*% z$Phi); v <- rowSums((L %*% z$Phi) * L); g <- sapply(D, function(a) rowSums((L %*% a) * L))
print(cbind(unadjusted = se(z$Phi), first_order = se(z$PhiA), "SAS KR(FIRSTORDER)" = sas("KR(FIRSTORDER)"), "SAS KR" = sas("KR"), "SAS KR2" = sas("KR2"),
            df = round(2 * v^2 / rowSums((g %*% z$W) * g), 1), df_average = round(2 * v^2 / rowSums((g %*% z1$W) * g), 1), "SAS df" = as.numeric(x$df[x$ddfm == "KR(FIRSTORDER)"])))
