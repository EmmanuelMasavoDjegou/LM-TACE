# 90_vi_data.R : analysis data for the landmark study of vascular invasion after TACE.
# Baseline predictors are imputed exactly as in the overall-survival analysis (development cohort with outcome, validation cohort
# predictor-only from development rows); post-baseline events are taken from their recorded dates.
source("R/utils_data.R"); suppressMessages(library(jsonlite))
MO <- 30.4375
d <- raw_analysis()
raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
names(raw)[which(names(raw) == "Reaching CR")[1]] <- "reach_cr"
tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
keep <- as.numeric(endd - tace) / MO > 0; raw <- raw[keep, ]; tace <- tace[keep]
mo <- function(x) as.numeric(as.Date(x) - tace) / MO
vdate <- suppressWarnings(as.Date(as.numeric(raw[["date of vascular spread"]]), origin = "1899-12-30"))   # stored as Excel serial numbers
ev <- data.frame(cr = raw$reach_cr, t_cr = mo(raw[["Date of CR"]]), rel = raw$Relapse, t_rel = mo(raw[["Date of relapse"]]),
  vi = raw[["vascular spread"]], t_vi = as.numeric(vdate - tace) / MO, ehs = raw[["Extra hepatic spread"]], t_ehs = mo(raw[["date of extra hepatic spread"]]),
  unt = raw[["unTACEable progression"]], t_unt = mo(raw[["time of unTACEable"]]), m1 = raw[["mRECIST after first TACE"]])
stopifnot(nrow(ev) == nrow(d))
E <- list(n = nrow(d))
# event dates: recorded only for events; dates after the end of follow-up are set to the end of follow-up
for (v in c("cr", "rel", "vi", "ehs", "unt")) { tv <- ev[[paste0("t_", v)]]; e <- ev[[v]] == 1
  E$dates_after_end[[v]] <- sum(tv[e] > d$time[e] + 1 / MO, na.rm = TRUE); E$dates_missing[[v]] <- sum(is.na(tv[e]))
  tv[e] <- pmin(pmax(tv[e], 0), d$time[e]); tv[!e] <- NA; ev[[paste0("t_", v)]] <- tv }
d <- cbind(d, ev)
# imputation of baseline predictors (as in the overall-survival analysis)
dev <- d[d$period == "dev", ]; val <- d[d$period == "val", ]
dev_i <- impute_train(dev); val_i <- impute_test(dev, val)
A <- rbind(dev_i, val_i); A <- A[order(A$id), ]
A$afp <- exp(A$lafp); A$bili <- exp(A$lbili); A$cr_lab <- exp(A$lcr)
# baseline gAFT-TACE linear predictor (formula of the companion overall-survival paper; higher = longer expected survival)
A$eta <- with(A, 2.0141 - 0.002373 * (afp / 1e5)^-0.5 - 0.1504 * log(afp / 1e5) + 0.1402 * alb - 0.1776 * log(bili) + 0.1862 * log(cr_lab) +
  0.0425 * hgb - 0.0752 * size - 0.1955 * smoking - 0.1616 * multi + 0.2594 * varices - 0.1050 * dm)
saveRDS(A, "data/_vi_analysis.rds")
E$counts <- lapply(split(A, A$period), function(s) list(n = nrow(s), deaths = sum(s$status), vi = sum(s$vi), ehs = sum(s$ehs), rel = sum(s$rel), cr = sum(s$cr)))
dir.create("results/main", showWarnings = FALSE, recursive = TRUE)
write_json(E, "results/main/data.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("data ready\n")
