# 95_extras.R : descriptive table by vascular invasion, refit of the VI landmark model in the validation cohort (transport of the
# coefficients), survival after VI or progression by baseline prognosis, and the worked example.
suppressMessages({library(survival); library(jsonlite)})
src <- readLines("R/93_landmark.R"); eval(parse(text = src[1:grep("^dev <- S\\[S\\$period", src)]))
R <- list(); A$vi_any <- A$vi == 1
raw <- raw_like <- A
q <- function(x) unname(quantile(x, c(.5, .25, .75), na.rm = TRUE))
desc <- function(s) list(n = nrow(s), age = q(s$age), male = mean(s$male), afp = q(exp(s$lafp)), size = q(s$size), multi = mean(s$multi),
  childB = mean(s$childB), alb = q(s$alb), bili = q(exp(s$lbili)), varices = mean(s$varices), ascites = mean(s$ascites), ps1 = mean(s$ps1),
  m1 = as.list(prop.table(table(factor(s$m1, 1:4, c("CR", "PR", "SD", "PD"))))), cr = mean(s$cr), eta = q(s$eta))
R$desc <- list(vi = desc(A[A$vi == 1, ]), novi = desc(A[A$vi == 0, ]), all = desc(A))
R$desc_p <- c(age = wilcox.test(age ~ vi, A)$p.value, afp = wilcox.test(lafp ~ vi, A)$p.value, size = wilcox.test(size ~ vi, A)$p.value,
  multi = chisq.test(table(A$vi, A$multi))$p.value, childB = fisher.test(table(A$vi, A$childB))$p.value, male = chisq.test(table(A$vi, A$male))$p.value,
  alb = wilcox.test(alb ~ vi, A)$p.value, bili = wilcox.test(lbili ~ vi, A)$p.value, varices = chisq.test(table(A$vi, A$varices))$p.value,
  m1 = chisq.test(table(A$vi, A$m1))$p.value, cr = chisq.test(table(A$vi, A$cr))$p.value, eta = wilcox.test(eta ~ vi, A)$p.value)
# transport: refit of the VI-only landmark model in each cohort
fv <- Surv(t, dead) ~ etac + vi + sL + I(sL^2) + etac:sL + cluster(id)
cf <- function(d) { m <- coxph(fv, d, method = "breslow"); s <- summary(m)$coefficients
  lapply(c(etac = "etac", vi = "vi"), function(r) c(hr = s[r, "exp(coef)"], lo = exp(s[r, "coef"] - 1.96 * s[r, "robust se"]), hi = exp(s[r, "coef"] + 1.96 * s[r, "robust se"]))) }
R$vi_lm_dev <- cf(dev); R$vi_lm_val <- cf(val)
# survival after VI / after progression without VI by thirds of baseline gAFT-TACE predictor
tert <- quantile(A$eta[A$period == "dev"], c(1/3, 2/3))
grp <- function(e) cut(e, c(-Inf, tert, Inf), labels = c("poor", "intermediate", "good"))
v <- A[A$vi == 1, ]; v$g <- grp(v$eta); p <- A[A$rel == 1 & A$vi == 0, ]; p$g <- grp(p$eta)
med <- function(f) unname(summary(f)$table[, "median"])
R$after_vi_by_eta <- list(n = as.list(table(v$g)), median = med(survfit(Surv(time - t_vi, status) ~ g, v)), logrank_p = 1 - pchisq(survdiff(Surv(time - t_vi, status) ~ g, v)$chisq, 2),
  hr_per_unit = summary(coxph(Surv(time - t_vi, status) ~ eta, v))$coefficients[1, c("exp(coef)", "Pr(>|z|)")], c = concordance(Surv(time - t_vi, status) ~ eta, v)$concordance)
R$after_prog_by_eta <- list(n = as.list(table(p$g)), median = med(survfit(Surv(time - t_rel, status) ~ g, p)), logrank_p = 1 - pchisq(survdiff(Surv(time - t_rel, status) ~ g, p)$chisq, 2),
  hr_per_unit = summary(coxph(Surv(time - t_rel, status) ~ eta, p))$coefficients[1, c("exp(coef)", "Pr(>|z|)")], c = concordance(Surv(time - t_rel, status) ~ eta, p)$concordance)
R$eta_tertiles <- tert
# worked example: the reference patient of the gAFT-TACE paper (eta = 3.454), predictions at landmarks with and without VI
M <- readRDS("results/main/_landmark_models.rds"); m <- M$models$vi_only; H <- M$H0_w[["vi_only"]]
ex <- expand.grid(LM = LM, vi = 0:1); ex$sL <- ex$LM / 24; ex$etac <- 3.454 - M$eta_centre
ex$risk <- 1 - exp(-H * exp(predict(m, newdata = ex, type = "lp", reference = "zero")))
R$example <- split(ex$risk, ex$vi); names(R$example) <- c("no_vi", "vi"); R$example_LM <- LM
co <- coef(m); R$formula <- list(coef = as.list(co), H0_w = H, eta_centre = M$eta_centre)
write_json(R, "results/main/extras.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("extras done\n")
