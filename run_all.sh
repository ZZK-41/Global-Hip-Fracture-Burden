#!/bin/sh
# Reproduces the statistical results of the study.
#   sh run_all.sh               stage 0 (GBD extract, if missing) and stage 4 (recalibration and projection) from Research_Data/intermediate
#   sh run_all.sh --all-stages  stages 0-4 from the raw data; stage 2 needs the restricted cohort microdata (see README.md)
# Logs go to logs/ under output/ (or $HIP_WORK). Compare stage 4 results and any completed earlier stages with the data package.
set -eu
if [ "$#" -gt 1 ] || { [ "$#" -eq 1 ] && [ "${1:-}" != "--all-stages" ]; }; then
  echo "Usage: sh run_all.sh [--all-stages]" >&2
  exit 2
fi
CODE="$(cd "$(dirname "$0")" && pwd)"; cd "$CODE"
PY="python3 -I -B -W ignore"
P() { $PY -c "import sys; sys.path.insert(0, 'config'); import paths; print(paths.$1)"; }
WORK="$(P WORK)"; LOG="$WORK/logs"; mkdir -p "$LOG"
RAW="$(P RAW)"; EXT="$(P EXTERNAL)"; GBDZ="$(P GBD_DOWNLOADS)"
run() { d=$1; s=$2; shift 2; echo "== $d/$s${TAG:-}"; $PY "$d/$s.py" "$@" > "$LOG/$s${TAG:-}.log" 2>&1 || { echo "FAILED: $d/$s (log: $s${TAG:-}.log)"; tail -20 "$LOG/$s${TAG:-}.log"; exit 1; }; }

# ---- stage 0: GBD 2023 analysis extract (204 countries and territories) from the Results Tool downloads
[ -f "$(P GBD_EXTRACT)" ] || run 00_gbd_extract build_gbd_extract

if [ "${1:-}" = "--all-stages" ]; then
  # ---- stage 1: Eurostat hospital discharges, national hip fracture series, GBD uncertainty intervals and inputs, hospital beds
  S1="$(P STAGE1)"; rm -f "$S1/COMPLETED"; mkdir -p "$S1/derived/eurostat"
  cp "$RAW/eurostat/hlth_co_disch1_S72.json" "$RAW/eurostat/hlth_tinpat1_S72.json" "$S1/derived/eurostat/"
  run 01_hospital_data parse_eurostat "$S1/derived/eurostat/hlth_co_disch1_S72.json" "$S1/derived/eurostat/hlth_tinpat1_S72.json"
  for s in build_panel panel_analysis level_analysis hip_specific fetch_sources vintage_2021_2023 ui_and_vintage registry_trends_sing \
           planning_projection gdp_level planning_beds outside_europe_level table_s1; do run 01_hospital_data $s; done
  touch "$S1/COMPLETED"
  # ---- stage 2: ageing cohorts (restricted microdata), US and China comparisons, national ratios for 46 countries
  S2="$(P STAGE2)"; rm -f "$S2/COMPLETED"; COH="$EXT/cohorts"
  for c in HRS ELSA SHARE KLoSA MHAS CHARLS LASI; do TAG="_$c" run 02_cohorts_and_coverage survey_intervals "$c" "$COH"; done
  TAG=""
  run 02_cohorts_and_coverage hrs_exit_intervals "$COH/HRS"
  run 02_cohorts_and_coverage klosa_exit_intervals "$COH/KLoSA"
  run 02_cohorts_and_coverage parse_demo "$RAW/eurostat_demo/demo_pjan.json" pop "$RAW/eurostat_demo/demo_magec.json" deaths "$S2/derived/eurostat_demo_long.csv"
  for s in post_pandemic_check us_nis_trend china_claims_ratio survey_compare survey_exit_compare us_hrs_vs_nis global_coverage country_concordance trajectory_index; do
    run 02_cohorts_and_coverage $s; done
  run 02_cohorts_and_coverage ever_fracture "$COH"
  touch "$S2/COMPLETED"
  # ---- stage 3: GBD 2023 extract for 2000-23 and the femur category, national audits and registries, registry trends over identical years
  S3="$(P STAGE3)"; rm -f "$S3/COMPLETED"
  run 03_registries_and_audits gbd_extract "$GBDZ/IHME-GBD_2023_DATA-f840f4ef-1.zip" "$GBDZ/IHME-GBD_2023_DATA-772954e6-1.zip" "$GBDZ/IHME-GBD_2023_DATA-dd43974f-1.zip"
  run 03_registries_and_audits evidence_update
  run 03_registries_and_audits registry_windows
  touch "$S3/COMPLETED"
fi

# ---- stage 4: recalibration of GBD 2023 counts, projections to 2050, level evidence by source
D4=04_recalibration_and_projection
run $D4 gbd204
run $D4 national_corrections
run $D4 lmic_compare "$(P REVIEW)"
run $D4 burden_final
run $D4 level_sources
# ---- validation: independent recalculation in R, then comparison with the published results
echo "== 05_validation/verify_final.R"
Rscript 05_validation/verify_final.R "$(P STAGE4)" "$(P STAGE2_IN)" "$EXT" "$RAW" "$(P REVIEW)" > "$LOG/verify_final.log" 2>&1 || { echo "FAILED: verify_final.R"; tail -20 "$LOG/verify_final.log"; exit 1; }
tail -1 "$LOG/verify_final.log"
run 05_validation compare_results; tail -1 "$LOG/compare_results.log"
echo "all steps finished"
