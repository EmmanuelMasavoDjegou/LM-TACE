# 93_landmark.R : dynamic prediction of death within the next 12 months by landmarking (RQ3).
# At each landmark s (0, 3, ..., 24 months after the first TACE), patients alive at s enter with their event history up to s;
# follow-up is restarted at s and censored at s + w (w = 12 months). The stacked data are fitted with a Cox "supermodel"
# whose baseline hazard and coefficients may vary smoothly with s (van Houwelingen 2007). Fitted in the development cohort;
# validated, unchanged, in the validation cohort at every landmark.
suppressMessages({library(survival); library(jsonlite); library(riskRegression); library(prodlim)})
A <- readRDS("data/_vi_analysis.rds"); R <- list()
LM <- seq(0, 24, by = 3); W <- 12
stack <- function(s_data) do.call(rbind, lapply(LM, function(s) {
  d <- s_data[s_data$time > s, ]
  if (!nrow(d)) return(NULL)
  on <- function(v) as.integer(d[[v]] == 1 & !is.na(d[[paste0("t_", v)]]) & d[[paste0("t_", v)]] <= s)
  data.frame(id = d$id, period = d$period, LM = s, sL = s / 24, eta = d$eta,
    vi = on("vi"), prog_novi = as.integer(on("rel") == 1 & on("vi") == 0), ehs = on("ehs"), cr = on("cr"),
    pd1 = as.integer(s >= 3 & d$m1 == 4),
    t = pmin(d$time, s + W) - s, dead = as.integer(d$status == 1 & d$time <= s + W)) }))
S <- stack(A); S$etac <- S$eta - mean(A$eta[A$period == "dev"])
dev <- S[S$period == "dev", ]; val <- S[S$period == "val", ]
R$n_at_landmark <- lapply(split(S, list(S$period, S$LM)), function(x) c(n = nrow(x), deaths = sum(x$dead), vi = sum(x$vi), prog = sum(x$prog_novi), ehs = sum(x$ehs), cr = sum(x$cr)))
# model building in the development cohort: static model, then event history, then interactions (likelihood-ratio tests, 5% level)
f_static <- Surv(t, dead) ~ etac + sL + I(sL^2) + etac:sL + cluster(id)
f_dyn0 <- Surv(t, dead) ~ etac + vi + prog_novi + ehs + cr + pd1 + sL + I(sL^2) + cluster(id)
m_static <- coxph(f_static, dev, method = "breslow"); m0 <- coxph(f_dyn0, dev, method = "breslow")
lr <- function(a, b) { st <- 2 * (b$loglik[2] - a$loglik[2]); df <- length(coef(b)) - length(coef(a)); c(chisq = st, df = df, p = pchisq(st, df, lower.tail = FALSE)) }
R$static_etac_sL <- summary(m_static)$coefficients["etac:sL", c("coef", "Pr(>|z|)")]
# candidate interactions, tested one at a time against the main-effects dynamic model
cand <- c("etac:vi", "vi:sL", "etac:sL", "prog_novi:sL", "cr:vi", "pd1:sL", "ehs:sL", "cr:sL")
R$interaction_tests <- lapply(setNames(cand, cand), function(k) lr(m0, update(m0, as.formula(paste(". ~ . +", k)))))
keep <- cand[sapply(R$interaction_tests, function(z) z["p"] < 0.05)]
# forward selection: add significant interactions in order of p-value while they remain significant
cur <- m0; added <- character()
for (k in keep[order(sapply(R$interaction_tests[keep], function(z) z["p"]))]) { mm <- update(cur, as.formula(paste(". ~ . +", k))); if (lr(cur, mm)["p"] < 0.05) { cur <- mm; added <- c(added, k) } }
m_dyn <- cur; R$interactions_kept <- added
cs <- summary(m_dyn)$coefficients; ci <- exp(cbind(coef(m_dyn) - 1.96 * cs[, "robust se"], coef(m_dyn) + 1.96 * cs[, "robust se"]))
R$dyn_coef <- lapply(setNames(rownames(cs), rownames(cs)), function(r) c(coef = cs[r, "coef"], hr = cs[r, "exp(coef)"], lo = ci[r, 1], hi = ci[r, 2], robust_se = cs[r, "robust se"], p = cs[r, "Pr(>|z|)"]))
cs0 <- summary(m_static)$coefficients; R$static_coef <- lapply(setNames(rownames(cs0), rownames(cs0)), function(r) c(coef = cs0[r, "coef"], hr = cs0[r, "exp(coef)"], p = cs0[r, "Pr(>|z|)"]))
R$lr_dyn_vs_static <- lr(m_static, m_dyn)
m_vi <- coxph(Surv(t, dead) ~ etac + vi + sL + I(sL^2) + etac:sL + cluster(id), dev, method = "breslow")
m_main <- coxph(Surv(t, dead) ~ etac + vi + prog_novi + ehs + cr + pd1 + sL + I(sL^2) + etac:sL + cluster(id), dev, method = "breslow")
MODELS <- list(static = m_static, vi_only = m_vi, events = m_main, events_int = m_dyn)
R$aic <- sapply(MODELS, AIC); R$lr_steps <- list(vi_vs_static = lr(m_static, m_vi), events_vs_vi = lr(m_vi, m_main), int_vs_events = lr(m_main, m_dyn))
cm <- summary(m_main)$coefficients; cim <- exp(cbind(coef(m_main) - 1.96 * cm[, "robust se"], coef(m_main) + 1.96 * cm[, "robust se"]))
R$main_coef <- lapply(setNames(rownames(cm), rownames(cm)), function(r) c(coef = cm[r, "coef"], hr = cm[r, "exp(coef)"], lo = cim[r, 1], hi = cim[r, 2], p = cm[r, "Pr(>|z|)"]))
cv <- summary(m_vi)$coefficients; R$vi_only_coef <- lapply(setNames(rownames(cv), rownames(cv)), function(r) c(coef = cv[r, "coef"], hr = cv[r, "exp(coef)"], p = cv[r, "Pr(>|z|)"]))
zp <- cox.zph(m_dyn); R$zph_global <- zp$table["GLOBAL", c("chisq", "p")]
zm <- cox.zph(m_main); R$zph_main <- lapply(setNames(rownames(zm$table), rownames(zm$table)), function(r) zm$table[r, c("chisq", "p")])
R$eta_centre <- mean(A$eta[A$period == "dev"])
H0w <- function(m) { H <- basehaz(m, centered = FALSE); approx(H$time, H$hazard, xout = W, rule = 2, method = "constant")$y }
R$H0_w <- sapply(MODELS, H0w)
risk <- function(k, d) 1 - exp(-R$H0_w[[k]] * exp(predict(MODELS[[k]], newdata = d, type = "lp", reference = "zero")))
perf <- function(d, s) {
  x <- d[d$LM == s, ]; if (sum(x$dead) < 10) return(NULL)
  P <- lapply(setNames(names(MODELS), names(MODELS)), function(k) risk(k, x))
  sc <- Score(P, formula = Hist(t, dead) ~ 1, data = x, times = W - 1e-6, metrics = c("auc", "brier"), summary = "ipa", null.model = TRUE,
    conf.int = TRUE, contrasts = TRUE, se.fit = TRUE)
  au <- as.data.frame(sc$AUC$score); br <- as.data.frame(sc$Brier$score); dc <- as.data.frame(sc$AUC$contrasts)
  km <- 1 - summary(prodlim(Hist(t, dead) ~ 1, data = x), times = W - 1e-6, intervals = FALSE)$surv
  cal <- function(p) { lp <- log(-log(1 - pmin(pmax(p, 1e-6), 1 - 1e-6))); unname(coef(coxph(Surv(t, dead) ~ lp, x))) }
  out <- list(n = nrow(x), deaths = sum(x$dead), obs = km)
  for (k in names(MODELS)) out[[k]] <- c(pred = mean(P[[k]]), auc = au$AUC[au$model == k], auc_lo = au$lower[au$model == k], auc_hi = au$upper[au$model == k],
    brier = br$Brier[br$model == k], ipa = br$IPA[br$model == k], oe = km / mean(P[[k]]), slope = cal(P[[k]]))
  out$brier_null <- br$Brier[br$model == "Null model"]
  out$auc_vs_static <- lapply(setNames(names(MODELS)[-1], names(MODELS)[-1]), function(k) unlist(dc[dc$model == k & dc$reference == "static", c("delta.AUC", "lower", "upper", "p")]))
  out }
R$perf_dev <- lapply(setNames(LM, paste0("s", LM)), function(s) perf(dev, s))
R$perf_val <- lapply(setNames(LM, paste0("s", LM)), function(s) perf(val, s))
# summary over landmarks 3-24 (each landmark weighted equally)
avg <- function(P, k, m) mean(sapply(P[paste0("s", LM[LM >= 3])], function(z) if (is.null(z)) NA else z[[k]][[m]]), na.rm = TRUE)
R$avg <- lapply(c(dev = "perf_dev", val = "perf_val"), function(pp) sapply(names(MODELS), function(k) c(auc = avg(R[[pp]], k, "auc"), ipa = avg(R[[pp]], k, "ipa"), slope = avg(R[[pp]], k, "slope"), oe = avg(R[[pp]], k, "oe"))))
saveRDS(list(models = MODELS, H0_w = R$H0_w, eta_centre = R$eta_centre, W = W, LM = LM), "results/main/_landmark_models.rds")
write_json(R, "results/main/landmark.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("landmark done\n")
