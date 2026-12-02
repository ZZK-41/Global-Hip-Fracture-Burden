# Research code: global hip fracture incidence recalibrated against independent data, 2019-50

Analysis code for comparing Global Burden of Disease (GBD) 2023 hip fracture incidence with independent data, recalibrating GBD counts at ages 65 years and older in 204 countries and territories, and projecting them to 2050. Figures, tables, and manuscript files are not produced by this code.

## Requirements

- Python 3.14 with the packages in requirements.txt (`python3 -m pip install -r requirements.txt`).
- R 4.6 with data.table (validation step only).
- About 2 GB of memory; stage 4 runs in about 2 minutes, all stages in about 15 minutes.

## Data

The code expects the data package beside it (`Research_Data/`; set HIP_DATA otherwise) and writes all output to `output/` (HIP_WORK). External inputs (GBD downloads, UN WPP 2024, the GBD location hierarchy, the published registry supplement, and the restricted cohort microdata) go to `Research_Data/external/` (HIP_EXTERNAL); see Research_Data/EXTERNAL_INPUTS.md for download parameters and checksums. All paths are set in config/paths.py.

## Running

```sh
sh run_all.sh               # stage 0 and stage 4, starting from Research_Data/intermediate
sh run_all.sh --all-stages  # stages 0-4 from the raw data (stage 2 needs the cohort microdata)
```

The last steps recalculate the main results independently in R (05_validation/verify_final.R) and compare every result file with Research_Data/results (05_validation/compare_results.py, relative tolerance 1e-9).

## Stages

| Stage | Content |
|---|---|
| 0 | Builds the GBD 2023 analysis extract (incidence of hip fracture, 204 countries and territories, ages 50 years and older, 2010-23) from the Results Tool downloads |
| 1 | Eurostat hospital discharges, national hip fracture series, GBD uncertainty intervals and inputs, registry levels, hospital beds in 2035 |
| 2 | Ageing cohorts (HRS, KLoSA, ELSA, SHARE), US and Chinese comparisons, national ratios for 46 countries |
| 3 | GBD 2000-23 and femur categories, national audits and registries, registry trends over identical years |
| 4 | Population-based studies in low-income and middle-income countries, recalibration, projections to 2050, level evidence by source |
| Validation | Independent recalculation in R; comparison with the published results |

## File map

| File | Purpose |
|---|---|
| 00_gbd_extract/build_gbd_extract.py | Build the GBD 2023 analysis extract from the zip files downloaded from the GBD Results Tool |
| 01_hospital_data/build_panel.py | Country x year x sex x 5-year-age panel (65-69 ... 95+): Eurostat S72 inpatient discharges (principal diagnosis), UN WPP 2024 mid-year population (estimates to 2023), GBD 2023 'Fracture of hip' incidence (Injuries and Falls; … |
| 01_hospital_data/fetch_sources.py | Fetch IHME GBD 2023 Sources Tool listings (non-fatal component 5, cause Injuries 687) for panel countries and extract the latest data year of hospital/claims sources |
| 01_hospital_data/gdp_level.py | Post hoc: national income vs the GBD/hospital level ratio (Eurostat panel, 2015-2019 pooled) |
| 01_hospital_data/hip_specific.py | level ratio and 2010-2019 trend gap of GBD 2023 hip-fracture incidence vs national principal-diagnosis S72.0-S72.2 discharge series (country-specific definitions kept) |
| 01_hospital_data/level_analysis.py | Analysis A: level validity of GBD 2023 hip-fracture incidence against Eurostat S72 discharges, 2015-2019 |
| 01_hospital_data/outside_europe_level.py | Post hoc, conservative level check outside the Eurostat panel |
| 01_hospital_data/panel_analysis.py | Analyses B (trend concordance) and C (rolling-origin backtest) on the Eurostat x GBD 2023 panel |
| 01_hospital_data/parse_eurostat.py | Parse Eurostat JSON-stat 2.0 files into tidy CSV |
| 01_hospital_data/planning_beds.py | Post hoc translation of the 2035 projection into bed capacity (15 trend countries, ages 65+, S72) |
| 01_hospital_data/planning_projection.py | Planning illustration (post hoc): 65+ femur-fracture (S72) admissions in 2035 and 2050 for the 15 trend countries, starting from 2019 observed age-sex rates x WPP 2024 medium projections, under (a) constant rates, (b) each … |
| 01_hospital_data/registry_trends_sing.py | Exploratory external check (added after main analyses): GBD 2023 age-standardised hip-fracture trends vs curated registry trends reported by Sing et al. 2023 JBMR (Table S4: AAPC of age-standardised incidence, by sex, 50+; … |
| 01_hospital_data/table_s1.py | Supplementary Table S1: one row per Eurostat panel country (level, trend, h=2 backtest, GBD input recency, GDP, 2035 projection) |
| 01_hospital_data/ui_and_vintage.py | (1) Are observed hospital counts inside GBD 2023's own 95% UI? (Eurostat S72, 65+, 2015-2019 pooled per country, using summed lower/upper bounds - conservative because summed bounds are wider than the UI of a sum.) (2) GBD … |
| 01_hospital_data/vintage_2021_2023.py | Revision between GBD 2021 and GBD 2023 for identical country-year-age-sex cells (65+, 2018-2021), five countries with both rounds on file; plus Spearman correlation of GBD hospital-input recency with trend gap and forecast harm |
| 02_cohorts_and_coverage/china_claims_ratio.py | GBD 2023 hip-fracture incidence (Injuries) for China vs published urban insurance-claims rates (Zhang C et al. 2020 PLoS Med, 10.1371/journal.pmed.1003180; both sexes, 3 age bands, 2012-2016; table in raw/national_sources) |
| 02_cohorts_and_coverage/country_concordance.py | Countries with two or more independent sources: GBD 2023 / observed ratio from each source side by side |
| 02_cohorts_and_coverage/ever_fracture.py | Plausibility (post hoc): share of community respondents reporting EVER having had a hip fracture at their first interview (SHARE r#hipe, ELSA r#hipe) vs the cumulative probability implied by GBD 2023 rates from age 50 … |
| 02_cohorts_and_coverage/global_coverage.py | GBD 2023 hip-fracture incidence (Injuries x Fracture of hip) at ages 65+ in 2019 and the share in countries with an empirical GBD/observed ratio, with recalibration scenarios |
| 02_cohorts_and_coverage/hrs_exit_intervals.py | HRS exit (proxy, post-death) interviews 2010-2020: hip fracture between the last core interview and death (item C082, 'Did he/she fracture his/her hip since [previous wave interview]?') |
| 02_cohorts_and_coverage/klosa_exit_intervals.py | KLoSA exit (post-death proxy) interviews, waves 2-8: hip fracture in a fall since the previous interview (C304 any fracture -> C305 hip) |
| 02_cohorts_and_coverage/parse_demo.py | Parse Eurostat JSON-stat (demo_pjan population 1 Jan, demo_magec deaths) to long CSV |
| 02_cohorts_and_coverage/post_pandemic_check.py | Quick check (exploratory, not pre-specified): observed hip-fracture hospital rates 2020-2025 vs the country's own 2010-2019 log-linear trend (indirectly age-sex standardised to the 2015-2019 mean cell rates) |
| 02_cohorts_and_coverage/survey_compare.py | Exploratory: self-reported incident hip fracture in harmonised ageing surveys vs GBD 2023 and hospital (Eurostat S72) rates |
| 02_cohorts_and_coverage/survey_exit_compare.py | Survivorship check with measured data: incident hip fracture among survivors (core interviews) and decedents (exit interviews, proxy report of a hip fracture between the last core interview and death), HRS and KLoSA, … |
| 02_cohorts_and_coverage/survey_intervals.py | Self-reported incident hip fracture between consecutive interviews, ages 65+ at mid-interval |
| 02_cohorts_and_coverage/survey_lib.py | Exploratory: self-reported incident hip fracture in harmonised ageing surveys vs (a) GBD 2023 'Fracture of hip' incidence and (b) hospital discharge rates (Eurostat S72, SHARE/ELSA countries) |
| 02_cohorts_and_coverage/trajectory_index.py | Pooled age-band trajectory of hip-fracture rates, 2010-2023, observed vs GBD 2023 for the same series (figure input, post hoc) |
| 02_cohorts_and_coverage/us_hrs_vs_nis.py | US check (post hoc): HRS self-reported hip fracture (intervals with mid-point 2015.5-2020.5) and NIS weighted principal-diagnosis S72.0-S72.2 discharges (all ages, 2016-2019), each relative to GBD 2023 (ages 65+) |
| 02_cohorts_and_coverage/us_nis_trend.py | US check (post hoc): NIS weighted principal-diagnosis S72.0-S72.2 discharges (all ages, 2016-2023, published HCUPnet subtotals, raw/national_sources) vs expected counts under constant 2016 age-sex rates (GBD 2023 age … |
| 03_registries_and_audits/evidence_update.py | Stage 3 evidence update, using the GBD 2023 extract (derived/gbd2023_hip_femur_50loc_2000_2023.csv.gz) |
| 03_registries_and_audits/gbd_extract.py | Stage 3: combine and check the three GBD 2023 downloads |
| 03_registries_and_audits/registry_windows.py | Registry trends (Sing et al. 2023 JBMR, Table S4; AAPC of age-standardised incidence, 50+, US Medicare 65+) vs GBD 2023 over the identical registry window, now possible for all 30 site-sex pairs because extract covers … |
| 04_recalibration_and_projection/burden_final.py | Final analysis, step 3: hip fractures at ages 65+ in the 204 countries and territories of GBD 2023, GBD vs recalibrated, 2019 and 2023, and projected to 2050 with UN WPP 2024 (medium variant) at constant 2019 age-sex rates |
| 04_recalibration_and_projection/common.py | Shared constants and helpers for the final analysis (imported with an explicit sys.path entry; scripts run with python3 -I) |
| 04_recalibration_and_projection/gbd204.py | Final analysis, step 1: GBD 2023 hip fracture incidence over the 204 countries and territories of GBD 2023 |
| 04_recalibration_and_projection/level_sources.py | Final analysis, step 4: one table of the level evidence (GBD 2023 incidence / independently observed incidence) used by Figure 1 and Table 1 |
| 04_recalibration_and_projection/lmic_compare.py | Final analysis, step 2: GBD 2023 hip fracture incidence vs population-based incidence studies in low-income and middle-income countries (systematic search, lmic_review/) |
| 04_recalibration_and_projection/national_corrections.py | Final analysis, step 0: corrected copies of two inherited result files (the Stage 1 and Stage 2 originals are left unchanged) |
| 05_validation/compare_results.py | Compare the reproduced results (output/stage4/results and, if rerun, stages 1-3) with the published result files in Research_Data |
| 05_validation/verify_final.R | Independent R check of the final headline numbers (204 countries and territories) |

## Notes

- Location rule: location_id 8 enters world and super-region totals only; no output file has a row for it.
- The scripts were run in this order for the published results; each stage reads only its own outputs and those of earlier stages.
- Stages 2 and 3 read person-level files built from the cohort microdata (stage 2 derived/); these files stay in output/ and must not be shared.
- Licence: see LICENSE_TO_CONFIRM.txt.
