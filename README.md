# Research code: global hip fracture incidence recalibrated against independent data, 2019-2050

Analysis code for comparing Global Burden of Disease (GBD) 2023 hip fracture incidence with independent data, recalibrating GBD counts at ages 65 years and older in 204 countries and territories, and projecting them to 2050. The code produces result tables in CSV format and JSON summaries. It does not generate publication figures, formatted tables or manuscript files.

## Requirements

- Python 3.14 with the packages in requirements.txt (`python3 -m pip install -r requirements.txt`).
- R 4.6 with data.table 1.18 (validation step only).
- A POSIX shell, gzip, and curl (curl is used only for missing IHME source pages in stage 1).

## Data and file verification

This repository contains code only. Obtain the separate `Research_Data/` directory and the external inputs before running it. For the layout used in the data documentation, clone the repository as `Research_Code/` beside `Research_Data/`. Alternatively set `HIP_DATA` to the absolute path of the data directory. External inputs belong in `Research_Data/external/` unless `HIP_EXTERNAL` is set. Output goes to `output/` unless `HIP_WORK` is set. Use a fresh output directory for each run. Existing `COMPLETED` markers cause subsequent stages to use prior outputs instead of packaged intermediate files.

- The default analysis uses aggregate files in `intermediate/`, national data in `raw/`, study data in `systematic_review/`, GBD estimates and location metadata, and UN World Population Prospects 2024. The full analysis also requires the source files and restricted cohort data described in `Research_Data/EXTERNAL_INPUTS.md`. Stage 0 reuses `gbd2023_hip_fracture_204_locations.csv.gz` if present. Otherwise it builds the extract from the three specified ZIP archives.
- In `Research_Data/`, `checksums_sha256.txt` lists the SHA-256 digests of the packaged files. `external_checksums_sha256.txt` identifies external input versions. For GBD archives, verify the CSV inside each ZIP. Put the three stage 0 archives in `external/gbd_downloads/extract_2010_2023/` as described in `Research_Data/EXTERNAL_INPUTS.md`.
- For `--all-stages`, stage 2 uses HRS, KLoSA, ELSA and SHARE for the main cohort comparisons. It also reads MHAS, CHARLS and LASI for ancillary comparisons. See `02_cohorts_and_coverage/survey_intervals.py` for the exact paths, including the 2006–2020 RAND HRS Fat Files, the 2013, 2015 and 2018 CHARLS Health Status and Functioning files, and LASI Wave 1 (Version B), in addition to the longitudinal, harmonized and exit files. Do not share restricted inputs or person-level outputs.

## Running

From the code directory, verify the separate data package first using `(cd "${HIP_DATA:-../Research_Data}" && shasum -a 256 -c checksums_sha256.txt)`. Use one of these commands.

```sh
sh run_all.sh               # stage 0 and stage 4, starting from Research_Data/intermediate
sh run_all.sh --all-stages  # stages 0-4 from the raw data (stage 2 needs the cohort microdata)
```

Stage 4 writes estimates to `output/stage4/results/` in CSV and JSON format. The main source comparisons are in `level_by_source.csv` and the recalibrated counts and projections are in `burden_projection.csv`.

`05_validation/verify_final.R` independently checks 17 key quantities against the Python results. `05_validation/compare_results.py` checks all 13 stage 4 CSV and JSON files listed in the data manifest and the listed intermediate CSV and JSON files from any completed earlier stages. Both checks use a relative tolerance of 1e-9 and an absolute tolerance of 1e-12 for numeric values. SHA-256 checks verify the original files. Recalculated values can differ in the last digits when the input order changes.

## Stages

| Stage | Content |
|---|---|
| 0 | Builds the GBD 2023 analysis extract (incidence of hip fracture, 204 countries and territories, ages 50 years and older, 2010-23) from the Results Tool downloads |
| 1 | Eurostat hospital discharges, national hip fracture series, GBD uncertainty intervals and inputs, registry levels, hospital beds in 2035 |
| 2 | Ageing cohorts (HRS, KLoSA, ELSA, SHARE), US and Chinese comparisons, national ratios for 46 countries |
| 3 | GBD 2000-23 and femur categories, national audits and registries, registry trends over identical years |
| 4 | Population-based studies in low-income and middle-income countries, recalibration, projections to 2050, level evidence by source |
| Validation | Independent recalculation in R; comparison with the reference results |

## File map

| File | Purpose |
|---|---|
| 00_gbd_extract/build_gbd_extract.py | Build the GBD 2023 analysis extract from the zip files downloaded from the GBD Results Tool |
| 01_hospital_data/build_panel.py | Combine Eurostat S72 discharges, UN population estimates and GBD 2023 hip fracture incidence by country, year, sex and 5-year age group at ages 65 and older |
| 01_hospital_data/fetch_sources.py | Fetch IHME GBD 2023 Sources Tool listings for selected countries and extract the latest year mentioned in potential hospital or claims source titles or citations |
| 01_hospital_data/gdp_level.py | Post hoc: national income vs the GBD/hospital level ratio (Eurostat panel, 2015-2019 pooled) |
| 01_hospital_data/hip_specific.py | Compare GBD 2023 hip fracture incidence levels and 2010-2019 trends with national hip fracture series using country-specific definitions |
| 01_hospital_data/level_analysis.py | Analysis A: level validity of GBD 2023 hip-fracture incidence against Eurostat S72 discharges, 2015-2019 |
| 01_hospital_data/outside_europe_level.py | Post hoc, conservative level check outside the Eurostat panel |
| 01_hospital_data/panel_analysis.py | Analyses B (trend concordance) and C (rolling-origin backtest) on the Eurostat x GBD 2023 panel |
| 01_hospital_data/parse_eurostat.py | Parse Eurostat JSON-stat 2.0 files into tidy CSV |
| 01_hospital_data/planning_beds.py | Post hoc translation of the 2035 projection into bed capacity (15 trend countries, ages 65+, S72) |
| 01_hospital_data/planning_projection.py | Project femur fracture admissions in 15 countries to 2035 and 2050 under constant rates, observed trends and GBD trends (post hoc) |
| 01_hospital_data/registry_trends_sing.py | Compare GBD trends with registry trends by site and sex over the available years (exploratory analysis, Sing et al, Table S4) |
| 01_hospital_data/table_s1.py | Summarise stage 1 country comparisons, OECD lower bounds by Eurostat panel membership and projected bed requirements |
| 01_hospital_data/ui_and_vintage.py | Check Eurostat counts against GBD 2023 uncertainty bounds and compare GBD 2019 with GBD 2023 for the same populations |
| 01_hospital_data/vintage_2021_2023.py | Revision between GBD 2021 and GBD 2023 for identical country-year-age-sex cells (65+, 2018-2021), five countries with both rounds on file; plus Spearman correlation of GBD hospital-input recency with trend gap and forecast harm |
| 02_cohorts_and_coverage/china_claims_ratio.py | GBD 2023 hip-fracture incidence (Injuries) for China vs published urban insurance-claims rates (Zhang C et al. 2020 PLoS Med, 10.1371/journal.pmed.1003180; both sexes, 3 age bands, 2012-2016; table in raw/national_sources) |
| 02_cohorts_and_coverage/country_concordance.py | Countries with two or more independent sources: GBD 2023 / observed ratio from each source side by side |
| 02_cohorts_and_coverage/ever_fracture.py | Compare lifetime hip fracture reports in SHARE and ELSA with cumulative incidence implied by GBD rates from age 50 (post hoc) |
| 02_cohorts_and_coverage/global_coverage.py | GBD 2023 hip-fracture incidence (Injuries x Fracture of hip) at ages 65+ in 2019 and the share in countries with an empirical GBD/observed ratio, with recalibration scenarios |
| 02_cohorts_and_coverage/hrs_exit_intervals.py | HRS exit (proxy, post-death) interviews 2010-2020: hip fracture between the last core interview and death (item C082, 'Did he/she fracture his/her hip since [previous wave interview]?') |
| 02_cohorts_and_coverage/klosa_exit_intervals.py | KLoSA exit (post-death proxy) interviews, waves 2-8: hip fracture in a fall since the previous interview (C304 any fracture -> C305 hip) |
| 02_cohorts_and_coverage/parse_demo.py | Parse Eurostat JSON-stat (demo_pjan population 1 Jan, demo_magec deaths) to long CSV |
| 02_cohorts_and_coverage/post_pandemic_check.py | Compare observed fracture hospital rates in 2020-2025 with log-linear trends fitted to available years in 2010-2019 (exploratory, not pre-specified) |
| 02_cohorts_and_coverage/survey_compare.py | Exploratory: self-reported incident hip fracture in harmonised ageing surveys vs GBD 2023 and hospital (Eurostat S72) rates |
| 02_cohorts_and_coverage/survey_exit_compare.py | Compare fracture incidence in survivors and decedents in HRS and KLoSA and estimate adjustments for ELSA and SHARE |
| 02_cohorts_and_coverage/survey_intervals.py | Build survey intervals at ages 65+ at the midpoint from interviews or 2-year recall windows, including ancillary fracture or surgery outcomes |
| 02_cohorts_and_coverage/survey_lib.py | Exploratory: self-reported incident hip fracture in harmonised ageing surveys vs (a) GBD 2023 'Fracture of hip' incidence and (b) hospital discharge rates (Eurostat S72, SHARE/ELSA countries) |
| 02_cohorts_and_coverage/trajectory_index.py | Pooled age-band trajectory of hospital fracture rates vs GBD 2023 hip fracture rates, 2010-2023 (figure input, post hoc) |
| 02_cohorts_and_coverage/us_hrs_vs_nis.py | US check (post hoc): HRS self-reported hip fracture (intervals with mid-point 2015.5-2020.5) and NIS weighted principal-diagnosis S72.0-S72.2 discharges (all ages, 2016-2019), each relative to GBD 2023 (ages 65+) |
| 02_cohorts_and_coverage/us_nis_trend.py | Compare US inpatient discharge counts with counts expected at constant 2016 rates and with GBD trends (post hoc) |
| 03_registries_and_audits/evidence_update.py | Stage 3 evidence update, using the GBD 2023 extract (derived/gbd2023_hip_femur_50loc_2000_2023.csv.gz) |
| 03_registries_and_audits/gbd_extract.py | Stage 3: combine and check the three GBD 2023 downloads |
| 03_registries_and_audits/registry_windows.py | Compare GBD and registry trends over identical periods for 30 site-sex pairs (Sing et al, Table S4) |
| 04_recalibration_and_projection/burden_final.py | Final analysis, step 3: hip fractures at ages 65+ in the 204 countries and territories of GBD 2023, GBD vs recalibrated, 2019 and 2023, and projected to 2050 with UN WPP 2024 (medium variant) at constant 2019 age-sex rates |
| 04_recalibration_and_projection/common.py | Shared definitions, source classifications and GBD super-region assignments |
| 04_recalibration_and_projection/gbd204.py | Final analysis, step 0: GBD 2023 hip fracture incidence over the 204 countries and territories of GBD 2023 |
| 04_recalibration_and_projection/level_sources.py | Final analysis, step 4: one table of the level evidence (GBD 2023 incidence / independently observed incidence) used by Figure 1 and Table 1 |
| 04_recalibration_and_projection/lmic_compare.py | Compare GBD estimates with population-based incidence studies using the files in `Research_Data/systematic_review/` |
| 04_recalibration_and_projection/national_corrections.py | Final analysis, step 1: corrected copies of two inherited result files (the Stage 1 and Stage 2 originals are left unchanged) |
| 05_validation/compare_results.py | Compare the reproduced results (output/stage4/results and, if rerun, stages 1-3) with the reference result files in Research_Data |
| 05_validation/verify_final.R | Independently check 17 key quantities against the Python results using source inputs and derived ratios |

## Notes

- The 204-location input extract includes location_id 8. The stage 2 and 3 coverage and global comparisons use 203 locations. Stage 4 includes location_id 8 in world and super-region totals and omits it from location-level result tables.
- Stages 2 and 3 read person-level files built from the cohort microdata (stage 2 derived/); these files stay in output/ and must not be shared.
- All rights to the code are reserved by the authors. Data licences are described in `Research_Data/SOURCES_AND_LICENCES.md`.
