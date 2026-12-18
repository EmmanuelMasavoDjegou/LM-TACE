# 91_vi_incidence.R : how often, when and in whom vascular invasion (VI) develops after the first TACE (RQ1),
# how it is first detected, and survival after it is detected.
suppressMessages({library(survival); library(cmprsk); library(jsonlite)})
set.seed(91)
A <- readRDS("data/_vi_analysis.rds"); R <- list()
B <- c("age", "male", "daa", "dm", "htn", "smoking", "ps1", "lafp", "alb", "lbili", "inr", "lcr", "plt", "hgb", "childB", "size", "multi", "varices", "ascites")
# time to VI with death without VI as competing event
A$ct <- ifelse(A$vi == 1, A$t_vi, A$time); A$cs <- ifelse(A$vi == 1, 1, ifelse(A$status == 1, 2, 0))
cif <- function(s, t = c(6, 12, 24, 36)) { tp <- timepoints(cuminc(s$ct, s$cs, cencode = 0), t); e <- tp$est; se <- sqrt(tp$var)
  list(vi = rbind(est = e[1, ], lo = pmax(0, e[1, ] - 1.96 * se[1, ]), hi = e[1, ] + 1.96 * se[1, ]), death_first = e[2, ]) }
R$cif_all <- cif(A); R$cif_dev <- cif(A[A$period == "dev", ]); R$cif_val <- cif(A[A$period == "val", ])
R$gray_period <- cuminc(A$ct, A$cs, A$period, cencode = 0)$Tests[1, ]
v <- A[A$vi == 1, ]
R$vi_n <- nrow(v); R$vi_time_q <- quantile(v$t_vi, c(.25, .5, .75))
R$vi_with_unt_same_date <- sum(v$unt == 1 & abs(v$t_unt - v$t_vi) <= 0.5)
R$vi_with_ehs <- sum(v$ehs == 1); R$vi_ehs_same_date <- sum(v$ehs == 1 & abs(v$t_ehs - v$t_vi) <= 0.5)
first <- v$rel == 1 & abs(v$t_rel - v$t_vi) <= 0.25; prior <- v$rel == 1 & v$t_rel < v$t_vi - 0.25
R$vi_first_sign <- sum(first); R$vi_after_relapse <- sum(prior); R$vi_no_relapse <- sum(v$rel == 0); R$vi_relapse_after <- sum(v$rel == 1 & v$t_rel > v$t_vi + 0.25)
R$gap_relapse_to_vi <- quantile(v$t_vi[prior] - v$t_rel[prior], c(.25, .5, .75))
R$vi_after_cr <- sum(v$cr == 1 & v$t_cr < v$t_vi); R$cr_total <- sum(A$cr == 1)
R$cr_to_vi <- quantile((v$t_vi - v$t_cr)[v$cr == 1 & v$t_cr < v$t_vi], c(.25, .5, .75))
R$vi_by_m1 <- as.list(table(factor(v$m1, 1:4, c("CR", "PR", "SD", "PD"))))
R$m1_all <- as.list(table(factor(A$m1, 1:4, c("CR", "PR", "SD", "PD"))))
ci_m1 <- cuminc(A$ct, A$cs, factor(A$m1, 1:4, c("CR", "PR", "SD", "PD")), cencode = 0)
tp <- timepoints(ci_m1, c(12, 24)); R$cif_vi_by_m1 <- lapply(c("CR", "PR", "SD", "PD"), function(k) tp$est[paste(k, 1), ]); names(R$cif_vi_by_m1) <- c("CR", "PR", "SD", "PD")
R$gray_m1 <- ci_m1$Tests[1, ]
# survival after VI and after progression without VI
fv <- survfit(Surv(time - t_vi, status) ~ 1, v); sv <- summary(fv, times = c(3, 6, 12))
R$surv_after_vi <- list(median = unname(summary(fv)$table[c("median", "0.95LCL", "0.95UCL")]), S = sv$surv, q = quantile(fv, c(.25, .75))$quantile,
  dead3 = sum(v$status == 1 & v$time - v$t_vi <= 3), deaths = sum(v$status))
R$surv_after_vi_period <- sapply(split(v, v$period), function(s) unname(summary(survfit(Surv(time - t_vi, status) ~ 1, s))$table["median"]))
nr <- A[A$rel == 1 & A$vi == 0, ]; fr <- survfit(Surv(time - t_rel, status) ~ 1, nr)
R$surv_after_rel_novi <- list(n = nrow(nr), median = unname(summary(fr)$table[c("median", "0.95LCL", "0.95UCL")]), S = summary(fr, times = c(3, 6, 12))$surv)
R$surv_after_vi_first_vs_prior <- c(first = unname(summary(survfit(Surv(time - t_vi, status) ~ 1, v[first, ]))$table["median"]),
  prior = unname(summary(survfit(Surv(time - t_vi, status) ~ 1, v[prior, ]))$table["median"]))
# predictability of VI from baseline: cause-specific Cox, 10-fold cross-validation repeated 20 times; gAFT-TACE predictor alone
X <- A[B]; cvc <- function() { f <- sample(rep(1:10, length.out = nrow(A))); lp <- numeric(nrow(A))
  for (k in 1:10) { tr <- f != k; m <- coxph(Surv(A$ct[tr], A$cs[tr] == 1) ~ ., data = X[tr, ]); lp[!tr] <- predict(m, X[!tr, ]) }
  concordance(Surv(A$ct, A$cs == 1) ~ lp, reverse = TRUE)$concordance }
cc <- replicate(20, cvc()); R$vi_cv_c <- c(mean = mean(cc), min = min(cc), max = max(cc))
mfull <- coxph(Surv(ct, cs == 1) ~ ., data = cbind(A[c("ct", "cs")], X)); R$vi_apparent_c <- concordance(mfull)$concordance
R$vi_eta_c <- concordance(Surv(A$ct, A$cs == 1) ~ A$eta)$concordance
sm <- summary(mfull)$coefficients; R$vi_cs_cox <- lapply(rownames(sm), function(r) c(hr = sm[r, "exp(coef)"], p = sm[r, "Pr(>|z|)"])); names(R$vi_cs_cox) <- rownames(sm)
q <- cut(A$eta, c(-Inf, quantile(A$eta[A$period == "dev"], c(.2, .4, .6, .8)), Inf), labels = 1:5)
R$cif_vi24_by_eta_fifth <- sapply(levels(q), function(k) { s <- q == k; tp <- timepoints(cuminc(A$ct[s], A$cs[s], cencode = 0), 24); c(est = tp$est[1, 1], se = sqrt(tp$var[1, 1]), n = sum(s)) })
write_json(R, "results/main/incidence.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("incidence done\n")
