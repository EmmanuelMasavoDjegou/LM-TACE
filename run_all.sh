#!/usr/bin/env bash
# Runs the full vascular-invasion landmark analysis. Requires data/hcc_workbook.xlsx (not distributed).
set -e; cd "$(dirname "$0")"; mkdir -p logs results/main/fig
export LC_ALL=C.UTF-8
Rscript -e 'for (p in c("survival","cmprsk","prodlim","riskRegression","mice","readxl","jsonlite")) if (!requireNamespace(p, quietly = TRUE)) stop("Please install package: ", p)'
for s in 90_vi_data 91_vi_incidence 92_time_dependent_cox 93_landmark 94_landmark_bootstrap 95_extras 96_figures; do
  echo "== $s"; Rscript "R/$s.R" > "logs/$s.log" 2>&1 || { echo "FAILED: $s (see logs/$s.log)"; exit 1; }
done
echo "All analyses completed."
