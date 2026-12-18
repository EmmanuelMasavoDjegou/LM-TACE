# calculator_LMTACE.R : stand-alone calculator for LM-TACE (no packages, no data needed).
# Step 1: baseline prognosis eta (gAFT-TACE linear predictor) from the pre-procedural values before the first TACE.
# Step 2: risk of death within the next 12 months at a landmark s (0-24 months after the first TACE) for a patient alive at s,
#         given whether vascular invasion (VI) has been detected by s.
lmtace_eta <- function(afp, albumin, bilirubin, creatinine, hemoglobin, size, smoking, multiple, varices, diabetes) {
  # units: AFP ng/mL; albumin, hemoglobin g/dL; bilirubin, creatinine mg/dL; size = largest tumor diameter in cm; binary items 0/1
  2.0141 - 0.002373 * (afp / 1e5)^-0.5 - 0.1504 * log(afp / 1e5) + 0.1402 * albumin - 0.1776 * log(bilirubin) +
    0.1862 * log(creatinine) + 0.0425 * hemoglobin - 0.0752 * size - 0.1955 * smoking - 0.1616 * multiple +
    0.2594 * varices - 0.1050 * diabetes }
lmtace_risk12 <- function(eta, s, vi) {
  stopifnot(all(s >= 0 & s <= 24), all(vi %in% 0:1))
  e <- eta - 3.6254; sp <- s / 24
  L <- -1.6980 * e + 1.2297 * vi + 1.9801 * sp - 1.0118 * sp^2 + 0.7267 * e * sp
  1 - exp(-0.1378 * exp(L)) }

if (sys.nframe() == 0) {   # worked example of the paper
  eta <- lmtace_eta(afp = 25, albumin = 3.5, bilirubin = 1.1, creatinine = 0.9, hemoglobin = 12.5, size = 5,
                    smoking = 0, multiple = 1, varices = 0, diabetes = 1)
  cat(sprintf("eta = %.3f\n", eta))
  for (s in c(0, 6, 12, 24)) cat(sprintf("landmark %2d months: 12-month risk of death %.0f%% without VI, %.0f%% with VI\n",
    s, 100 * lmtace_risk12(eta, s, 0), 100 * lmtace_risk12(eta, s, 1)))
}
