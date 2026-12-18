<p align="center">
  <img src="images/banner.png" alt="LM-TACE: vascular invasion after TACE and landmark-based dynamic prediction of survival" width="100%">
</p>

## LM-TACE: Vascular Invasion After TACE and Dynamic Prediction of Survival

Code for the paper **"Vascular Invasion After Transarterial Chemoembolization for Hepatocellular Carcinoma: Incidence, Prognostic Impact and Landmark-Based Dynamic Prediction of Survival"** (Djegou & Shiha).
Repository: <https://github.com/EmmanuelMasavoDjegou/LM-TACE> · License: MIT · Cite: `CITATION.cff`

**LM-TACE** is a **l**and**m**ark model for patients treated with **TACE**. At any time from the first TACE up to 24 months, it updates a patient's
risk of death within the next 12 months from two items: the baseline prognosis at the first TACE (the gAFT-TACE linear predictor η) and whether
vascular invasion (VI) has been detected so far.

The study asks three questions:

- **RQ1. Incidence and predictability.** How often, when and in whom does vascular invasion develop after the first TACE, and can it be predicted from baseline variables?
- **RQ2. Prognostic impact.** How much does vascular invasion change the hazard of death, compared with other post-TACE events, and does baseline prognosis still matter after it?
- **RQ3. Dynamic prediction.** Does a landmark model that adds the event history to baseline prognosis predict death within the next 12 months better than baseline prognosis alone, in later patients?

> **Patient data are not included.** The data come from a single Egyptian TACE center and
> cannot be shared publicly. To run, the scripts need the center's workbook (`data/hcc_workbook.xlsx`).
> The JSON files in `results/main/` contain aggregate results only.

## Key terms

Plain-language definitions for readers less familiar with the statistical or the clinical vocabulary (the same definitions appear in Table 1 of the paper).

**Clinical terms**

- **Vascular invasion (VI).** Growth of the tumor into the portal or hepatic veins, detected on imaging during follow-up; it defines advanced stage and usually ends the role of TACE.
- **Progression without VI.** Recurrence or growth of the tumor recorded during follow-up without vascular invasion ("relapse" in the clinical database).
- **Complete response (mRECIST).** Disappearance of all viable, contrast-enhancing tumor on imaging after TACE.
- **cTACE, AFP.** Conventional TACE with Lipiodol; alpha-fetoprotein, a blood tumor marker.

**Statistical terms**

- **Time-dependent covariate.** A characteristic whose value can change during follow-up, for example "vascular invasion detected so far: no, then yes".
- **Immortal time bias.** The error made when patients are grouped by an event that happened after the start of follow-up: they had to survive until the event, so the event group looks better than it is.
- **Landmark.** A fixed time after the first TACE (here 0, 3, …, 24 months) at which patients still alive are re-assessed using what has happened to them so far.
- **Prediction window.** The period after a landmark over which risk is predicted; here, death within the next 12 months.
- **Landmark supermodel.** One Cox model fitted to the data of all landmarks together, with effects allowed to vary smoothly with the landmark time.
- **Hazard ratio (HR).** How many times higher the instantaneous risk of death is in one group than in another.
- **Linear predictor η (gAFT-TACE).** A patient's baseline prognostic score from our gAFT-TACE model for overall survival (companion paper, see "Related papers"); a higher value means longer expected survival.
- **Cumulative incidence.** The probability of having had vascular invasion by a given time, taking into account that some patients die first.
- **Discrimination (concordance, AUC).** How well predicted risks rank patients: 0.5 is chance, 1 is perfect.
- **Calibration (slope, O/E).** Agreement between predicted and observed risks: a slope of 1 and an observed/expected ratio of 1 are ideal.
- **Index of prediction accuracy (IPA).** Percentage reduction in prediction error (Brier score) compared with giving every patient the same, average risk.
- **Bootstrap optimism, temporal validation.** Over-estimation of performance when a model is tested on its own data, estimated by resampling; testing an unchanged model in later patients from the same center.

## Files

| File | Purpose |
|---|---|
| `R/utils_data.R` | Reading the workbook and imputing baseline values (identical to the overall-survival analysis) |
| `R/90_vi_data.R` | Analysis data: baseline predictors, gAFT-TACE linear predictor η, dated post-TACE events |
| `R/91_vi_incidence.R` | RQ1: cumulative incidence of VI (death as competing event), sequence of events, survival after VI, predictability from baseline (cross-validated concordance) |
| `R/92_time_dependent_cox.R` | RQ2: Cox models with VI, progression without VI, extrahepatic spread and complete response as time-dependent covariates; checks; effect by time since VI; interactions |
| `R/93_landmark.R` | RQ3: stacked landmark data (0–24 months, 12-month window), four landmark supermodels, temporal validation at each landmark |
| `R/94_landmark_bootstrap.R` | Bootstrap internal validation of the four landmark models (200 samples) |
| `R/95_extras.R` | Descriptive table, refit of the VI coefficient in the validation cohort, survival after VI by baseline prognosis, worked example |
| `R/96_figures.R` | Figures (aggregate curves only) |
| `R/calculator_LMTACE.R` | Stand-alone calculator (base R, no data needed) |
| `run_all.sh` | Runs scripts 90–96 in order |
| `results/main/*.json` | Aggregate results used in the paper |
| `results/main/fig/*.pdf` | Figures of the paper |

## Using the model for one patient

```r
source("R/calculator_LMTACE.R")
eta <- lmtace_eta(afp = 25, albumin = 3.5, bilirubin = 1.1, creatinine = 0.9, hemoglobin = 12.5,
                  size = 5, smoking = 0, multiple = 1, varices = 0, diabetes = 1)   # eta = 3.454
lmtace_risk12(eta, s = 6, vi = 0)   # alive, no VI at 6 months: 12-month risk of death 24%
lmtace_risk12(eta, s = 6, vi = 1)   # VI detected by 6 months:   12-month risk of death 61%
```

The formula is

- η = gAFT-TACE linear predictor (see the calculator or Table 7 of the paper);
- L = −1.6980 (η − 3.6254) + 1.2297 VI(s) + 1.9801 s′ − 1.0118 s′² + 0.7267 (η − 3.6254) s′, with s′ = s/24;
- risk of death within the next 12 months = 1 − exp(−0.1378 · exp(L)).

## How to run

Place the workbook in `data/` and run `./run_all.sh` (about 3 minutes). R ≥ 4.3 with `survival`, `cmprsk`, `prodlim`, `riskRegression`, `mice`, `readxl` and `jsonlite`.

## Main results

- **Incidence (RQ1):** VI in 236 of 1,006 patients; cumulative incidence 11.0% at 12 months and 17.3% at 24 months, the same in both cohorts. Median time to VI 13.2 months.
- **Not foreseen:** cross-validated concordance of all 19 baseline variables 0.61; in 149 patients (63%) VI was the first recorded sign of progression, and 86 (36%) had earlier reached complete response. Progressive disease at the first imaging was the only early signal.
- **Prognostic impact (RQ2):** median survival 5.0 months after VI versus 20.7 months after progression without VI; time-dependent HR for death 7.14 (5.48–9.29) in the development and 4.17 in the validation cohort. After VI, baseline prognosis no longer separated survival (median 5.0, 5.1 and 4.9 months for poor, intermediate and good baseline prognosis).
- **Dynamic prediction (RQ3):** adding VI to baseline prognosis (LM-TACE) raised the validation AUC, averaged over landmarks 3–24 months, from 0.670 to 0.695 and the IPA from 7.9% to 11.7%, with calibration slope 1.01; the VI hazard ratio was 3.42 in development and 3.18 when refitted in validation. Richer models fitted better internally but transported less well. All models under-predicted death in later patients (O/E 1.18).

## Notes

- **Immortal time bias avoided.** Post-TACE events enter only from the date they were recorded (time-dependent covariates) or at landmarks, never as "ever had the event" groups.
- **Model choice.** LM-TACE was chosen after internal and temporal validation; its performance in the validation cohort is therefore somewhat optimistic and needs external confirmation.
- **Items to confirm with the clinical team:** definition and confirmation of VI, meaning of "relapse", mRECIST coding, interval between surveillance scans, treatment after VI.
- Follows the survival-modeling sequence of Collett (2023), *Modelling Survival Data in Medical Research*, 4th ed., and the landmarking approach of van Houwelingen and Putter (2012).

## Related papers

- Baseline prognosis η and the imputation come from: Djegou E, Shiha A. *Development of an Accelerated Failure Time Model for Overall Survival after Transarterial Chemoembolization and Temporal Validation against mHAP-III* (gAFT-TACE). **[Journal, volume, pages, DOI and link to be added upon publication]**
- The cohort and event definitions are shared with: Djegou E, Shiha A. *A Competing-Risks Accelerated Failure Time Model for Predicting Treatment Failure in Patients With Hepatocellular Carcinoma Following Initial Transarterial Chemoembolization* (crAFT-TACE). **[Journal, volume, pages, DOI and link to be added upon publication]**

## Contact

Emmanuel Djegou, Missouri University of Science and Technology, <emmanueldjegou5@gmail.com> · Ahmed Shiha, California State University, Northridge, <Ahmedgshiha@gmail.com>
