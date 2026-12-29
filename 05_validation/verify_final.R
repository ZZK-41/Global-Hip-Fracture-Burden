# Independent R check of the final headline numbers (204 countries and territories). Rebuilds them from the raw inputs with its own
# code and compares with the Python result files. Usage: Rscript verify_final.R <stage4 dir> <stage2 results dir> <external dir> <raw dir> <review dir>  (see run_all.sh)
# Inputs read here: the GBD 2023 extract (H1), the GBD results hierarchy (super-regions), UN WPP 2024, the national ratios
# (results/national_ratios_2019.csv), Stage 2 country concordance and China claims, the population-based study ratios
# (results/lmic_studies_vs_gbd.csv; two of them are recomputed here from the extracted rates), and the Ecuador INEC discharges.
suppressPackageStartupMessages(library(data.table))
A <- commandArgs(trailingOnly = TRUE)   # stage 4 output, stage 2 results, external inputs, raw data, systematic-review folder
W <- A[1]; P2 <- A[2]; EXT <- A[3]; RAW <- A[4]; REV <- A[5]
rj <- function(path, key) { x <- readLines(path, warn = FALSE); i <- grep(paste0('"', key, '"'), x)[1]; as.numeric(sub('.*: *([-0-9.eE]+),?.*', '\\1', x[i])) }
res <- list(); cmp <- function(name, r, py) res[[name]] <<- data.table(quantity = name, R = r, Python = py, abs_diff = abs(r - py))
H1 <- file.path(EXT, "gbd2023_hip_fracture_204_locations.csv.gz")
h <- fread(cmd = paste("gzip -dc", shQuote(H1)), select = c("location_id", "location_name", "sex_name", "age_id", "cause_id", "metric_name", "year", "val"))
h <- h[cause_id == 687 & sex_name %in% c("Female", "Male")]
stopifnot(uniqueN(h$location_id) == 204)
AGE <- c(`18` = 65, `19` = 70, `20` = 75, `30` = 80, `31` = 85, `32` = 90, `235` = 95)
n <- h[metric_name == "Number"]
pr <- fread(file.path(W, "results/burden_projection.csv")); wl <- pr[region == "World (204 countries and territories)"]
cmp("GBD 65+ 2019, 204 locations (M)", n[age_id %in% as.integer(names(AGE)) & year == 2019, sum(val)] / 1e6, wl[year == 2019]$gbd_reported / 1e6)
cmp("GBD 65+ 2023, 204 locations (M)", n[age_id %in% as.integer(names(AGE)) & year == 2023, sum(val)] / 1e6, wl[year == 2023]$gbd_reported / 1e6)
cmp("GBD 50+ 2010, 204 locations (M)", n[year == 2010, sum(val)] / 1e6, rj(file.path(W, "results/gbd204_summary.json"), "2010") / 1e6)
# ---- super-regions from the GBD results hierarchy (nested id/children objects), parsed with base R
hs <- paste(readLines(file.path(EXT, "gbd_results_hierarchy.json"), warn = FALSE), collapse = "")
hs <- substr(hs, regexpr('"locations":', hs, fixed = TRUE)[1] + 12, nchar(hs))
tk <- regmatches(hs, gregexpr('"id":[0-9]+|[\\[\\]{}]', hs, perl = TRUE))[[1]]
stack <- integer(0); depth <- 0; srm <- c()
for (t in tk) {
  if (t == "[") { depth <- depth + 1 } else if (t == "]") { depth <- depth - 1; if (depth == 0) break }
  else if (t == "{") { stack <- c(stack, NA_integer_) } else if (t == "}") { stack <- stack[-length(stack)] }
  else { stack[length(stack)] <- as.integer(sub('"id":', "", t, fixed = TRUE))
         if (length(stack) == 4 && stack[1] == 1 && stack[2] %in% c(64, 31, 103, 137, 158, 4, 166)) srm[as.character(stack[4])] <- stack[2] }
}
loc <- unique(h[, .(location_id, location_name)]); loc[, sr := srm[as.character(location_id)]]
stopifnot(nrow(loc) == 204, !anyNA(loc$sr))
# ---- ratios: national (46), population-based studies (median per country), reference groups elsewhere
cv <- fread(file.path(W, "results/national_ratios_2019.csv")); stopifnot(nrow(cv) == 203, sum(!is.na(cv$ratio)) == 46)
ls <- fread(file.path(W, "results/lmic_studies_vs_gbd.csv"))[primary == TRUE]
st <- ls[, .(smed = median(ratio_65plus), smin = min(ratio_65plus), smax = max(ratio_65plus)), by = .(location_name = location)]
L <- merge(merge(loc, cv[, .(location_name, ratio)], by = "location_name", all.x = TRUE), st, by = "location_name", all.x = TRUE)
L[, tier := fifelse(!is.na(ratio), "national", fifelse(!is.na(smed), "study", "none"))]
qA <- quantile(L[tier == "national" & sr == 64, ratio], c(.25, .5, .75), names = FALSE)
qB <- quantile(c(L[tier == "national" & sr != 64, ratio], L[tier == "study", smed]), c(.25, .5, .75), names = FALSE)
cc <- fread(file.path(P2, "results/country_concordance.csv")); ch <- fread(file.path(P2, "results/china_gbd_vs_claims.csv"))$ratio
lo <- setNames(cc$min, cc$country); hi <- setNames(cc$max, cc$country); lo["China"] <- min(ch); hi["China"] <- max(ch)
L[, rc := fifelse(tier == "national", ratio, fifelse(tier == "study", smed, fifelse(sr == 64, qA[2], qB[2])))]
L[, rl := fifelse(tier == "national", pmax(fifelse(location_name %in% names(hi), hi[location_name], ratio), ratio), fifelse(tier == "study", pmax(smax, qB[3]), fifelse(sr == 64, qA[3], qB[3])))]
L[, rh := fifelse(tier == "national", pmin(fifelse(location_name %in% names(lo), lo[location_name], ratio), ratio), fifelse(tier == "study", pmin(smin, qB[1]), fifelse(sr == 64, qA[1], qB[1])))]
stopifnot(!anyNA(L$rc), !anyNA(L$rl), !anyNA(L$rh), L[, sum(tier == "study")] == 10)
n65 <- n[age_id %in% as.integer(names(AGE))][, a := AGE[as.character(age_id)]]
r19 <- merge(n65[year == 2019, .(N = sum(val)), by = location_name], L, by = "location_name"); stopifnot(nrow(r19) == 204)
cmp("recalibrated 65+ 2019 central (M)", r19[, sum(N / rc)] / 1e6, wl[year == 2019]$recal_reported_central / 1e6)
cmp("recalibrated 65+ 2019 low count (M)", r19[, sum(N / rl)] / 1e6, wl[year == 2019]$recal_reported_low / 1e6)
cmp("recalibrated 65+ 2019 high count (M)", r19[, sum(N / rh)] / 1e6, wl[year == 2019]$recal_reported_high / 1e6)
cmp("recalibrated 65+ 2019 central, high-income super-region (M)", r19[sr == 64, sum(N / rc)] / 1e6, pr[region == "High-income" & year == 2019]$recal_reported_central / 1e6)
cmp("share of GBD 65+ 2019 with a national ratio", r19[tier == "national", sum(N)] / r19[, sum(N)], rj(file.path(W, "results/burden_projection.json"), "measured_share_of_gbd2019"))
cmp("share of GBD 65+ 2019 with a national ratio or study", r19[tier != "none", sum(N)] / r19[, sum(N)], rj(file.path(W, "results/burden_projection.json"), "evidence_share_of_gbd2019"))
# ---- projection to 2050 at constant 2019 rates (WPP 2024 medium)
wpp <- fread(cmd = paste("gzip -dc", shQuote(file.path(EXT, "WPP2024_PopulationByAge5GroupSex_Medium.csv.gz"))),
             select = c("Location", "LocTypeName", "Time", "AgeGrpStart", "PopMale", "PopFemale"))[LocTypeName == "Country/Area" & AgeGrpStart >= 65 & Time %in% c(2019, 2022, 2023, 2050)]
wpp[, a := pmin(AgeGrpStart, 95)]
wl_ <- melt(wpp[, .(Male = sum(PopMale), Female = sum(PopFemale)), by = .(Location, Time, a)], id.vars = c("Location", "Time", "a"), variable.name = "sex_name", value.name = "pop")
wp <- dcast(wl_[Time %in% c(2019, 2050)], Location + sex_name + a ~ Time, value.var = "pop"); setnames(wp, c("2019", "2050"), c("p19", "p50"))
NM <- c(`Democratic People's Republic of Korea` = "Dem. People's Republic of Korea", `Micronesia (Federated States of)` = "Micronesia (Fed. States of)",
        Palestine = "State of Palestine", Taiwan = "China, Taiwan Province of China")
M <- n65[year == 2019, .(val = sum(val)), by = .(location_name, sex_name, a)]
M[, Location := fifelse(location_name %in% names(NM), NM[location_name], location_name)]
M <- merge(M, wp, by = c("Location", "sex_name", "a"), all.x = TRUE); stopifnot(!anyNA(M$p50))
M[, tot := sum(p50) / sum(p19), by = location_name]; M[, gf := fifelse(p19 > 0, p50 / p19, tot)]
M <- merge(M, L[, .(location_name, rc)], by = "location_name")
cmp("GBD 65+ 2050 at constant 2019 rates (M)", M[, sum(val * gf)] / 1e6, wl[year == 2050]$gbd_constant_rates / 1e6)
cmp("recalibrated 65+ 2050 central (M)", M[, sum(val * gf / rc)] / 1e6, wl[year == 2050]$recal_central / 1e6)
cmp("population 65+ 2050 (M)", M[, sum(p50)] / 1e3, wl[year == 2050]$pop65 / 1e6)
# ---- decomposition 2010-19, 204 locations, within-location rate component
r <- dcast(h[age_id %in% as.integer(names(AGE)) & year %in% c(2010, 2019)], location_id + sex_name + age_id ~ metric_name + year, value.var = "val")
r[, p19 := 1e5 * Number_2019 / Rate_2019]
cmp("GBD 65+ 2010-19 within-location rate component (%)", 100 * (r[, sum(Number_2019)] / r[, sum(Rate_2010 / 1e5 * p19)] - 1),
    rj(file.path(W, "results/gbd204_summary.json"), "within_location_rate_component_pct"))
# ---- Oden 2013 check, ages 50+, 2010
o <- merge(n[year == 2010, .(N = sum(val)), by = location_name], L[, .(location_name, rc)], by = "location_name")
cmp("recalibrated 50+ 2010 central (M)", o[, sum(N / rc)] / 1e6, rj(file.path(W, "results/burden_projection.json"), "recal_50plus_2010_central") / 1e6)
# ---- Ecuador national discharges (INEC, all sectors, 2022-23) against GBD rates on the WPP population
ie <- fread(file.path(RAW, "national_sources/hip_external/ecuador_inec/clinical.csv"))[measure == "hospital_count" & sector == "all" & year %in% 2022:2023]
band <- function(a) fifelse(a < 75, "65-74", fifelse(a < 85, "75-84", "85+"))
ge <- dcast(h[location_name == "Ecuador" & age_id %in% as.integer(names(AGE)) & year %in% 2022:2023], sex_name + age_id + year ~ metric_name, value.var = "val")
ge[, b := band(AGE[as.character(age_id)])][, gpop := 1e5 * Number / Rate]
gb <- ge[, .(ginc = sum(Number), gpop = sum(gpop)), by = .(year, sex_name, b)]
we <- wl_[Location == "Ecuador" & Time %in% 2022:2023, .(wpp = sum(pop) * 1000), by = .(year = Time, sex_name, b = band(a))]
ob <- ie[, .(count = sum(value)), by = .(year, sex_name = sex, b = age)]
me <- merge(merge(gb, we, by = c("year", "sex_name", "b")), ob, by = c("year", "sex_name", "b")); stopifnot(nrow(me) == 12)
cmp("Ecuador national ratio, INEC all sectors 2022-23", me[, sum(ginc / gpop * wpp) / sum(count)], rj(file.path(W, "results/national_corrections.json"), "ratio"))
# ---- two population-based studies recomputed from the extracted rates (South Africa, The Gambia)
ex <- fread(file.path(REV, "extracted_rates.csv"), colClasses = list(character = "rate_per_100k"))
lmic_ratio <- function(sid, gloc, yrs) {
  x <- ex[study_id == sid & tolower(sex) %in% c("female", "male") & age_start >= 65]
  x <- x[!(age_start == 65 & is.na(age_end))]                        # 'total over 65' summary rows
  x[, `:=`(sex_name = fifelse(tolower(sex) == "female", "Female", "Male"), rate = as.numeric(rate_per_100k), e = fifelse(is.na(age_end), 104, age_end))]
  g <- dcast(h[location_name == gloc & year %in% yrs & age_id %in% as.integer(names(AGE))], sex_name + age_id + year ~ metric_name, value.var = "val")
  g[, `:=`(a0 = AGE[as.character(age_id)], pop = 1e5 * Number / Rate)]
  g <- g[, .(Number = sum(Number) / length(yrs), pop = sum(pop) / length(yrs)), by = .(sex_name, a0)]
  tot_g <- 0; tot_s <- 0
  for (i in seq_len(nrow(x))) {
    gg <- g[sex_name == x$sex_name[i]]; top <- fifelse(gg$a0 >= 95, 104, gg$a0 + 4)
    ov <- pmax(pmin(x$e[i], top) - pmax(x$age_start[i], gg$a0) + 1, 0) / (top - gg$a0 + 1)
    tot_g <- tot_g + sum(ov * gg$Number); tot_s <- tot_s + x$rate[i] / 1e5 * sum(ov * gg$pop)
  }
  tot_g / tot_s
}
lr <- fread(file.path(W, "results/lmic_studies_vs_gbd.csv"))
cmp("population-based study ratio, South Africa (Hawley 2022)", lmic_ratio("ZAF_Hawley2022", "South Africa", 2017:2018), lr[study_id == "ZAF_Hawley2022"]$ratio_65plus)
cmp("population-based study ratio, The Gambia (Wilson 2026)", lmic_ratio("GMB_Wilson2026", "Gambia", 2022:2023), lr[study_id == "GMB_Wilson2026"]$ratio_65plus)
out <- rbindlist(res)
sink(file.path(W, "results/independent_R_check_final.txt"))
cat("Independent R check of the final results\n"); print(out, digits = 8)
cat("max abs difference:", format(max(out$abs_diff), digits = 3), "\n"); sink()
cat(readLines(file.path(W, "results/independent_R_check_final.txt")), sep = "\n")
# Require all 17 comparisons to meet the numeric tolerances used for the reference files.
stopifnot(nrow(out) == 17L, uniqueN(out$quantity) == 17L,
          all(is.finite(out$R)), all(is.finite(out$Python)),
          all(out$abs_diff <= 1e-12 + 1e-9 * abs(out$Python)))
