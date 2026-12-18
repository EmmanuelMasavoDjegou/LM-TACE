# 92_time_dependent_cox.R : effect of vascular invasion and other post-TACE events on the hazard of death (RQ2),
# with the events entered as time-dependent covariates (counting-process data) and baseline risk summarized by the
# gAFT-TACE linear predictor. Fitted in the development cohort; repeated in the validation cohort and with the 19 baseline variables.
suppressMessages({library(survival); library(jsonlite)})
A <- readRDS("data/_vi_analysis.rds"); R <- list()
B <- c("age", "male", "daa", "dm", "htn", "smoking", "ps1", "lafp", "alb", "lbili", "inr", "lcr", "plt", "hgb", "childB", "size", "multi", "varices", "ascites")
cp_data <- function(s) {
  base <- s[c("id", "time", "status", "eta", B)]
  td <- tmerge(base, base, id = id, death = event(time, status))
  tv <- function(v) data.frame(id = s$id, t = ifelse(s[[v]] == 1 & s[[paste0("t_", v)]] < s$time, s[[paste0("t_", v)]], NA))
  td <- tmerge(td, tv("rel"), id = id, rel_t = tdc(t)); td <- tmerge(td, tv("vi"), id = id, vi_t = tdc(t))
  td <- tmerge(td, tv("ehs"), id = id, ehs_t = tdc(t)); td <- tmerge(td, tv("cr"), id = id, cr_t = tdc(t))
  for (k in c("rel_t", "vi_t", "ehs_t", "cr_t")) td[[k]][is.na(td[[k]])] <- 0
  td$prog_novi <- as.integer(td$rel_t == 1 & td$vi_t == 0)            # progression recorded, no vascular invasion (yet)
  td }
fitsum <- function(m) { s <- summary(m)$coefficients; ci <- exp(confint(m))
  lapply(setNames(rownames(s), rownames(s)), function(r) c(hr = unname(exp(s[r, "coef"])), lo = unname(ci[r, 1]), hi = unname(ci[r, 2]), p = unname(s[r, ncol(s)]))) }
dev <- cp_data(A[A$period == "dev", ]); val <- cp_data(A[A$period == "val", ]); all <- cp_data(A)
f <- Surv(tstart, tstop, death) ~ eta + prog_novi + vi_t + ehs_t + cr_t
m_dev <- coxph(f, dev); m_val <- coxph(f, val); m_all <- coxph(f, all)
R$dev <- fitsum(m_dev); R$val <- fitsum(m_val); R$all <- fitsum(m_all)
R$dev_n <- c(patients = length(unique(dev$id)), deaths = sum(dev$death), rows = nrow(dev))
z <- cox.zph(m_dev); R$zph <- lapply(setNames(rownames(z$table), rownames(z$table)), function(r) z$table[r, c("chisq", "p")])
# sensitivity: 19 baseline variables instead of the gAFT-TACE linear predictor
f19 <- as.formula(paste("Surv(tstart, tstop, death) ~ prog_novi + vi_t + ehs_t + cr_t +", paste(B, collapse = " + ")))
R$dev_19 <- fitsum(coxph(f19, dev))[c("prog_novi", "vi_t", "ehs_t", "cr_t")]
# effect of VI by time since it was detected (0-3, 3-6, >6 months)
split_vi <- function(td, s) { vt <- ifelse(s$vi == 1 & s$t_vi < s$time, s$t_vi, NA)
  td <- tmerge(td, data.frame(id = s$id, a = vt + 3, b = vt + 6), id = id, vi3 = tdc(a), vi6 = tdc(b))
  td$vi3[is.na(td$vi3)] <- 0; td$vi6[is.na(td$vi6)] <- 0
  td$vi_0_3 <- as.integer(td$vi_t == 1 & td$vi3 == 0); td$vi_3_6 <- as.integer(td$vi3 == 1 & td$vi6 == 0); td$vi_6p <- td$vi6; td }
dsp <- split_vi(dev, A[A$period == "dev", ])
m_sp <- coxph(Surv(tstart, tstop, death) ~ eta + prog_novi + vi_0_3 + vi_3_6 + vi_6p + ehs_t + cr_t, dsp)
R$dev_vi_by_time <- fitsum(m_sp)[c("vi_0_3", "vi_3_6", "vi_6p")]
# does the effect of VI depend on baseline risk or on prior complete response?
m_int <- coxph(Surv(tstart, tstop, death) ~ eta * vi_t + prog_novi + ehs_t + cr_t, dev)
R$int_eta_vi_p <- anova(m_dev, m_int)[2, "Pr(>|Chi|)"]
dev$cr_before_vi <- dev$vi_t * dev$cr_t
m_int2 <- coxph(Surv(tstart, tstop, death) ~ eta + prog_novi + vi_t + cr_before_vi + ehs_t + cr_t, dev)
R$int_cr_vi <- fitsum(m_int2)["cr_before_vi"]
saveRDS(list(m_dev = m_dev), "results/main/_tdcox.rds")
write_json(R, "results/main/tdcox.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("time-dependent Cox done\n")
