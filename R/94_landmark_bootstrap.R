# 94_landmark_bootstrap.R : internal validation of the four candidate landmark models by the bootstrap (patients resampled,
# all their landmark rows kept together). Optimism of the calibration slope and of Harrell's c within the 12-month window,
# averaged over landmarks 3-24 months, is used to choose the model before the validation cohort is examined.
suppressMessages({library(survival); library(jsonlite)})
set.seed(94)
src <- readLines("R/93_landmark.R"); eval(parse(text = src[1:grep("^dev <- S\\[S\\$period", src)]))
FORMS <- list(
  static = Surv(t, dead) ~ etac + sL + I(sL^2) + etac:sL,
  vi_only = Surv(t, dead) ~ etac + vi + sL + I(sL^2) + etac:sL,
  events = Surv(t, dead) ~ etac + vi + prog_novi + ehs + cr + pd1 + sL + I(sL^2) + etac:sL,
  events_int = Surv(t, dead) ~ etac + vi + prog_novi + ehs + cr + pd1 + sL + I(sL^2) + etac:vi + vi:cr + etac:sL)
L3 <- LM[LM >= 3]
metr <- function(m, d) { lp <- predict(m, newdata = d, type = "lp", reference = "zero")
  sapply(L3, function(s) { k <- d$LM == s; c(c = concordance(Surv(d$t[k], d$dead[k]) ~ lp[k], reverse = TRUE)$concordance,
    slope = unname(coef(coxph(Surv(d$t[k], d$dead[k]) ~ lp[k])))) }) }
app <- lapply(FORMS, function(f) rowMeans(metr(coxph(f, dev, method = "breslow"), dev)))
ids <- unique(dev$id); B <- 200; opt <- lapply(FORMS, function(f) matrix(NA, B, 2, dimnames = list(NULL, c("c", "slope"))))
for (b in 1:B) { bi <- sample(ids, replace = TRUE); bd <- do.call(rbind, lapply(seq_along(bi), function(j) { x <- dev[dev$id == bi[j], ]; x$id <- j; x }))
  for (k in names(FORMS)) { m <- coxph(FORMS[[k]], bd, method = "breslow"); opt[[k]][b, ] <- rowMeans(metr(m, bd)) - rowMeans(metr(m, dev)) } }
R <- lapply(setNames(names(FORMS), names(FORMS)), function(k) list(apparent = app[[k]], optimism = colMeans(opt[[k]]), corrected = app[[k]] - colMeans(opt[[k]])))
R$B <- B
write_json(R, "results/main/landmark_bootstrap.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("bootstrap done\n")
