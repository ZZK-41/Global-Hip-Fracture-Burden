"""Final analysis, step 3: hip fractures at ages 65+ in the 204 countries and territories of GBD 2023, GBD vs recalibrated, 2019 and
2023, and projected to 2050 with UN WPP 2024 (medium variant) at constant 2019 age-sex rates. Regions: GBD super-regions.
Country ratios: results/national_ratios_2019.csv (Stage 2 global_coverage_2019.csv with the Ecuador ratio corrected by
national_corrections.py; 46 countries with a national ratio; source priority documented in Stage 2).
Central estimates divide GBD counts by a national ratio in 46 countries, the median of primary study ratios in 10 other
countries, and the applicable reference median in the remaining 148 locations. Reference A comprises national ratios
in the GBD high-income super-region. Reference B uses one ratio per country with evidence outside that super-region,
giving priority to national ratios over country medians from primary studies.
Range: the largest ratio gives the low count and the smallest gives the high count. Use the national source range
(including annual claims ratios for China), the primary study range extended to cover the reference B interquartile
range, or the applicable reference interquartile range for locations without either type of ratio.
All four sensitivity analyses retain the 46 national ratios. For locations without a national ratio, r_med46 uses the
median of the 46 ratios and r_gdp uses predictions from a log-log regression on 2019 GDP per capita (PPP) in those
46 countries. Predictions have a minimum of 1. Missing GDP is replaced by the median GDP among locations without a
national ratio. For r_lmic, all 19 studies with calculable ratios contribute to the study medians, and reference B
is recomputed using national ratios plus study medians only for countries lacking a national ratio.
For r_one, only locations outside the high-income super-region with neither a national nor a primary study ratio
have their central ratio set to 1.
Reported values: GBD 2023's own counts for 2019 and 2023, divided by the same ratios. The constant-rate scenario holds 2019 age-sex rates fixed.
Projection: each location-sex-age cell's 2019 GBD count x WPP population(y) / WPP population(2019); the 2019 ratio is kept.
Cells with WPP 2019 population 0 grow with the location's 65+ population.
GBD-trend scenario: the 2010-2019 log-linear trend in each age-sex GBD rate of the 204 locations combined, applied from 2019.
Falling-incidence scenario: recalibrated rates in the GBD high-income super-region change from 2019 at the median average annual
percentage change of the 20 European and North American registry series (Stage 3 identical-window trends); elsewhere constant rates.
Age composition: recalibrated counts at ages 80 years and older (GBD age groups 80-84 to 95+).
Per-location outputs omit location_id 8, which enters world and super-region totals only (study rule)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
HERE = paths.STAGE4; ROOT = paths.CODE
P1 = paths.STAGE1_IN; P2 = paths.STAGE2_IN
H1 = paths.GBD_EXTRACT
WPP = paths.WPP
AGE = {18: 65, 19: 70, 20: 75, 30: 80, 31: 85, 32: 90, 235: 95}
YEARS = [2019, 2023, 2030, 2035, 2040, 2045, 2050]
WORLD = 'World (204 countries and territories)'; HI = 'High-income'
sys.path.insert(0, str(Path(__file__).resolve().parent)); import common as cm
_h = pd.read_csv(H1, usecols=['location_id', 'location_name']).drop_duplicates(); _sr = cm.superregion_of()
SRM = pd.Series({r.location_name: _sr[r.location_id] for r in _h.itertuples()})
# ---- GBD 2023 counts by location, sex, age (65+)
h0 = pd.read_csv(H1); h0 = h0[(h0.cause_id == 687) & h0.sex_name.isin(['Female', 'Male'])]
h = h0[(h0.metric_name == 'Number') & h0.age_id.isin(AGE)]
h = h.assign(a=h.age_id.map(AGE), sex=h.sex_name, country=h.location_name)
N = h[h.year.isin([2019, 2023])].pivot_table(index=['country', 'sex', 'a'], columns='year', values='val')
N.columns = [f'n{c}' for c in N.columns]; N = N.reset_index()
assert N.country.nunique() == 204
LID8 = h0.loc[h0.location_id == 8, 'location_name'].iloc[0]        # enters aggregates only
# ---- WPP 2024 population, same cells
w = pd.read_csv(WPP, usecols=['LocID', 'Location', 'LocTypeName', 'ISO3_code', 'Time', 'AgeGrpStart', 'PopMale', 'PopFemale'], low_memory=False)
meta = w.drop_duplicates('LocID').set_index('LocID')[['Location', 'LocTypeName', 'ISO3_code']]
NAME = {"Democratic People's Republic of Korea": "Dem. People's Republic of Korea", 'Micronesia (Federated States of)': 'Micronesia (Fed. States of)',
        'Palestine': 'State of Palestine', LID8: 'China, Taiwan Province of China'}
cw = w[(w.LocTypeName == 'Country/Area') & (w.AgeGrpStart >= 65) & w.Time.isin(YEARS)].copy()
cw['a'] = cw.AgeGrpStart.clip(upper=95)
cw = cw.groupby(['Location', 'Time', 'a'])[['PopMale', 'PopFemale']].sum().reset_index().melt(id_vars=['Location', 'Time', 'a'], var_name='sex', value_name='pop')
cw['sex'] = cw.sex.map({'PopMale': 'Male', 'PopFemale': 'Female'})
P = cw.pivot_table(index=['Location', 'sex', 'a'], columns='Time', values='pop')
P.columns = [f'p{c}' for c in P.columns]; P = P.reset_index()
N['Location'] = N.country.replace(NAME)
M = N.merge(P, on=['Location', 'sex', 'a'], how='left', validate='one_to_one')
assert M[[f'p{y}' for y in YEARS]].notna().all().all(), 'WPP match incomplete'
Z = M.p2019 <= 0
for y in YEARS:
    tot = M.groupby('country')[f'p{y}'].transform('sum') / M.groupby('country').p2019.transform('sum')
    M[f'g{y}'] = np.where(Z, tot, M[f'p{y}'] / M.p2019.where(~Z, 1.0))
M['region'] = M.country.map(SRM); assert M.region.notna().all()
# ---- ratios
cv = pd.read_csv(HERE / 'results/national_ratios_2019.csv').rename(columns={'location_name': 'country'}).set_index('country')
assert len(cv) == 203 and LID8 not in cv.index
cv = pd.concat([cv, pd.DataFrame({'ratio': [np.nan], 'source': [np.nan]}, index=[LID8])])
gd = json.load(open(paths.RAW / 'worldbank/gdp_pc_ppp_2019.json'))[1]; GDP = {d['countryiso3code']: d['value'] for d in gd if d['value'] is not None}
iso = meta[meta.LocTypeName == 'Country/Area'].set_index('Location').ISO3_code
C = pd.DataFrame({'Location': [NAME.get(c, c) for c in cv.index]}, index=cv.index).join(cv)
C['iso3'] = C.Location.map(iso); C['gdp'] = C.iso3.map(GDP); C['region'] = C.index.map(SRM)
cov = C.ratio.notna(); fit = C[cov]; assert cov.sum() == 46
b1, b0 = np.polyfit(np.log(fit.gdp), np.log(fit.ratio), 1)
med_gdp_unc = C[~cov].gdp.median()
C['ratio_pred'] = np.exp(b0 + b1 * np.log(C.gdp.fillna(med_gdp_unc))).clip(lower=1)
MED, Q1, Q3 = float(fit.ratio.median()), float(fit.ratio.quantile(.25)), float(fit.ratio.quantile(.75))
cc = pd.read_csv(P2 / 'results/country_concordance.csv').set_index('country'); ch = pd.read_csv(P2 / 'results/china_gbd_vs_claims.csv').ratio
lowest, highest = cc['min'].to_dict(), cc['max'].to_dict(); lowest['China'], highest['China'] = float(ch.min()), float(ch.max())
# ---- evidence tiers (central estimate and range)
#   national: the 46 national ratios; range = lowest and highest ratio over the country's sources
#   study: no national ratio, one or more primary population-based studies (lmic_compare.py); central = median of the country's studies;
#          range = the study ratios widened to the IQR of reference B (a subnational study may not represent the country)
#   none: other locations; central = median of the reference set for the location's super-region group; range = IQR of that set
#   reference A (high-income super-region): national ratios of countries in that super-region
#   reference B (other super-regions): one value per country outside the high-income super-region with a national ratio or a primary
#               study (national ratio where available, otherwise the median of its studies)
LMC = HERE / 'results/lmic_studies_vs_gbd.csv'
Ls = pd.read_csv(LMC) if LMC.exists() else pd.DataFrame(columns=['location', 'ratio_65plus', 'primary'])
Lp = Ls[Ls.primary.astype(bool)] if len(Ls) else Ls
st_med, st_min, st_max = (Lp.groupby('location').ratio_65plus.agg(f) for f in ('median', 'min', 'max'))
st_only = [c for c in st_med.index if c in C.index and not cov[c]]
refA = C[cov & (C.region == HI)].ratio
refB = pd.concat([C[cov & (C.region != HI)].ratio, st_med.reindex(st_only)])
A_MED, A_Q1, A_Q3 = float(refA.median()), float(refA.quantile(.25)), float(refA.quantile(.75))
B_MED, B_Q1, B_Q3 = float(refB.median()), float(refB.quantile(.25)), float(refB.quantile(.75))
C['tier'] = np.where(cov, 'national', np.where(C.index.isin(st_only), 'study', 'none'))
isA = C.region == HI
C['r_central'] = np.where(C.tier == 'national', C.ratio, np.where(C.tier == 'study', st_med.reindex(C.index), np.where(isA, A_MED, B_MED)))
C['r_hi_count'] = [min(lowest.get(c, r), r) if t == 'national' else (min(st_min[c], B_Q1) if t == 'study' else (A_Q1 if a else B_Q1))
                   for c, r, t, a in zip(C.index, C.ratio, C.tier, isA)]
C['r_lo_count'] = [max(highest.get(c, r), r) if t == 'national' else (max(st_max[c], B_Q3) if t == 'study' else (A_Q3 if a else B_Q3))
                   for c, r, t, a in zip(C.index, C.ratio, C.tier, isA)]
# All four sensitivity analyses retain national ratios. The restriction to tier 'none' outside the
# high-income super-region applies only to r_one.
C['r_med46'] = C.ratio.fillna(MED)
C['r_one'] = np.where((C.tier == 'none') & ~isA, 1.0, C.r_central)   # retain GBD counts when neither ratio is available outside the high-income super-region
C['r_gdp'] = C.ratio.fillna(C.ratio_pred)
if len(Ls):
    sa_med = Ls.groupby('location').ratio_65plus.median(); sa_only = [c for c in sa_med.index if c in C.index and not cov[c]]
    refB_all = pd.concat([C[cov & (C.region != HI)].ratio, sa_med.reindex(sa_only)]); B_MED_all = float(refB_all.median())
    C['r_lmic'] = np.where(cov, C.ratio, np.where(C.index.isin(sa_only), sa_med.reindex(C.index), np.where(isA, A_MED, B_MED_all)))
else:
    C['r_lmic'] = C.r_central
C['covered'] = cov
M = M.merge(C[['r_central', 'r_hi_count', 'r_lo_count', 'r_gdp', 'r_lmic', 'r_med46', 'r_one', 'tier', 'covered', 'source']], left_on='country', right_index=True, how='left')
# ---- GBD 2023 age-sex rate trend 2010-2019, 204 locations combined (GBD population = 100,000 x Number / Rate)
g = h0[h0.age_id.isin(AGE) & h0.year.between(2010, 2019)]
g = g.pivot_table(index=['location_id', 'sex_name', 'age_id', 'year'], columns='metric_name', values='val').reset_index(); assert (g.Rate > 0).all()
g['pop'] = 1e5 * g.Number / g.Rate; g = g.groupby(['sex_name', 'age_id', 'year'])[['Number', 'pop']].sum().reset_index()
g['a'] = g.age_id.map(AGE); g['rate'] = g.Number / g['pop']
tr = g.groupby(['sex_name', 'a']).apply(lambda d: np.polyfit(d.year - 2015, np.log(d.rate), 1)[0], include_groups=False).rename('b').reset_index().rename(columns={'sex_name': 'sex'})
M = M.merge(tr, on=['sex', 'a'], how='left'); assert M.b.notna().all()
# ---- falling-incidence scenario: median registry AAPC, European and North American series (same years as the registry data)
RW = pd.read_csv(paths.STAGE3_IN / 'results/registry_trends_identical_windows.csv')
EURNA = {'Denmark', 'Finland', 'UK', 'France', 'Germany', 'Italy', 'The Netherlands', 'Spain', 'Canada', 'US (Medicare)'}
en = RW[RW.site.isin(EURNA)]; assert len(en) == 20
AAPC_HI = float(en.registry_aapc.median())          # % per year
# ---- scenarios by year, world and super-regions
rows = []
for y in YEARS:
    gy_all = M.n2019 * M[f'g{y}']
    rep = M.n2019 if y == 2019 else (M.n2023 if y == 2023 else None)   # GBD 2023's own estimates
    for reg, idx in [(WORLD, M.index)] + [(r, M.index[M.region == r]) for r in sorted(M.region.unique())]:
        m = M.loc[idx]; gy = gy_all.loc[idx]
        fdec = np.where(m.region.values == HI, (1 + AAPC_HI / 100) ** (y - 2019), 1.0)   # falling-incidence scenario factor
        rows.append(dict(region=reg, year=y, gbd_constant_rates=gy.sum(), gbd_with_2010_19_trend=(gy * np.exp(m.b * (y - 2019))).sum(),
                         recal_central=(gy / m.r_central).sum(), recal_low=(gy / m.r_lo_count).sum(), recal_high=(gy / m.r_hi_count).sum(),
                         recal_gdp_sensitivity=(gy / m.r_gdp).sum(), recal_lmic_sensitivity=(gy / m.r_lmic).sum(), recal_med46_sensitivity=(gy / m.r_med46).sum(), recal_one_sensitivity=(gy / m.r_one).sum(),
                         recal_tier_study=(gy / m.r_central)[m.tier == 'study'].sum(), recal_tier_none=(gy / m.r_central)[m.tier == 'none'].sum(),
                         recal_with_gbd_trend=(gy * np.exp(m.b * (y - 2019)) / m.r_central).sum(),
                         recal_hi_decline=(gy * fdec / m.r_central).sum(), recal_hi_decline_low=(gy * fdec / m.r_lo_count).sum(), recal_hi_decline_high=(gy * fdec / m.r_hi_count).sum(),
                         recal_central_80plus=(gy / m.r_central)[m.a >= 80].sum(),
                         recal_central_female=(gy / m.r_central)[m.sex == 'Female'].sum(), gbd_constant_female=gy[m.sex == 'Female'].sum(),
                         recal_measured_part=(gy / m.r_central)[m.covered].sum(), gbd_covered_part=gy[m.covered].sum(), pop65=m[f'p{y}'].sum() * 1e3,
                         gbd_reported=(rep.loc[idx].sum() if rep is not None else np.nan),
                         recal_reported_central=((rep.loc[idx] / m.r_central).sum() if rep is not None else np.nan),
                         recal_reported_low=((rep.loc[idx] / m.r_lo_count).sum() if rep is not None else np.nan),
                         recal_reported_high=((rep.loc[idx] / m.r_hi_count).sum() if rep is not None else np.nan),
                         recal_reported_lmic=((rep.loc[idx] / m.r_lmic).sum() if rep is not None else np.nan),
                         recal_reported_gdp=((rep.loc[idx] / m.r_gdp).sum() if rep is not None else np.nan),
                         recal_reported_med46=((rep.loc[idx] / m.r_med46).sum() if rep is not None else np.nan),
                         recal_reported_one=((rep.loc[idx] / m.r_one).sum() if rep is not None else np.nan)))
R = pd.DataFrame(rows); R.to_csv(HERE / 'results/burden_projection.csv', index=False)
Wd = R[R.region == WORLD].drop(columns='region').set_index('year'); r19, r50 = Wd.loc[2019], Wd.loc[2050]
out = dict(locations=int(M.country.nunique()), measured=int(cov.sum()),
           gdp_fit=dict(slope=b1, intercept=b0, n=int(cov.sum()), spearman=float(fit[['gdp', 'ratio']].corr('spearman').iloc[0, 1])),
           predicted_ratio_examples={c: float(C.loc[c, 'ratio_pred']) for c in ('India', 'Nigeria', 'Indonesia', 'Brazil', 'Gambia', 'Zimbabwe')},
           predicted_vs_study_poorest={c: [float(C.loc[c, 'ratio_pred']), float(st_med[c])] for c in st_med.index if c in C.index and C.loc[c, 'gdp'] < 8000},
           y2019={k: float(v) for k, v in r19.items()}, y2023={k: float(v) for k, v in Wd.loc[2023].items()}, y2035={k: float(v) for k, v in Wd.loc[2035].items()},
           y2050={k: float(v) for k, v in r50.items()},
           growth_2019_2050=dict(pop65=float(r50.pop65 / r19.pop65), gbd=float(r50.gbd_constant_rates / r19.gbd_constant_rates), recal_central=float(r50.recal_central / r19.recal_central)),
           share_imputed_central={int(y): float(1 - Wd.loc[y, 'recal_measured_part'] / Wd.loc[y, 'recal_central']) for y in (2019, 2050)},
           measured_share_of_gbd2019=float(r19.gbd_covered_part / r19.gbd_constant_rates),
           gbd_trend_204_pct_per_year={f'{r.sex} {r.a}': float(100 * (np.exp(r.b) - 1)) for r in tr.itertuples()},
           ratio_unmeasured=dict(central_median=MED, q1=Q1, low_count_upper_quartile=Q3, n=int(cov.sum())),
           reference=dict(A=dict(n=int(len(refA)), median=A_MED, q1=A_Q1, q3=A_Q3), B=dict(n=int(len(refB)), median=B_MED, q1=B_Q1, q3=B_Q3, n_national=int((cov & (C.region != HI)).sum()), n_study=int(len(st_only)))),
           tiers={t: int((C.tier == t).sum()) for t in ('national', 'study', 'none')},
           study_country_ratio={c: float(st_med[c]) for c in st_only})
unc = C[~cov]; nb = M[~M.covered].groupby('country').n2019.sum(); below = unc.index[unc.gdp < fit.gdp.min()]
out['gdp_extrapolation'] = dict(poorest_measured=[fit.gdp.idxmin(), float(fit.gdp.min())], unmeasured=int(len(unc)), unmeasured_poorer=int(len(below)),
                                unmeasured_without_gdp=int(unc.gdp.isna().sum()), share_of_unmeasured_gbd2019_poorer=float(nb.reindex(below).sum() / nb.sum()))
out['sensitivity'] = dict(gdp=dict(recal_2019=float(r19.recal_reported_gdp), recal_2050=float(r50.recal_gdp_sensitivity)),
                          lmic=dict(recal_2019=float(r19.recal_reported_lmic), recal_2050=float(r50.recal_lmic_sensitivity)),
                          med46=dict(recal_2019=float(r19.recal_reported_med46), recal_2050=float(r50.recal_med46_sensitivity)),
                          one=dict(recal_2019=float(r19.recal_reported_one), recal_2050=float(r50.recal_one_sensitivity)))
out['share_by_tier'] = {int(y): dict(national=float(Wd.loc[y, 'recal_measured_part'] / Wd.loc[y, 'recal_central']), study=float(Wd.loc[y, 'recal_tier_study'] / Wd.loc[y, 'recal_central']),
                                     none=float(Wd.loc[y, 'recal_tier_none'] / Wd.loc[y, 'recal_central'])) for y in (2019, 2050)}
R19 = R[R.year == 2019].set_index('region')
out['crude_rate_per_100k_65plus_2019'] = {k: (1e5 * R19[c] / R19.pop65).round(1).to_dict() for k, c in
                                          (('gbd', 'gbd_reported'), ('recal_central', 'recal_reported_central'))}
RC = R.pivot_table(index='region', columns='year', values='recal_central')
out['share_recal_outside_high_income'] = {int(y): float(1 - RC.loc[HI, y] / RC.loc[WORLD, y]) for y in (2019, 2050)}
out['growth_recal_2019_2050_by_region'] = (RC[2050] / RC[2019]).round(4).to_dict()
_inc = RC[2050] - RC[2019]; out['share_of_increase_2019_2050_by_region'] = (_inc.drop(WORLD) / _inc[WORLD]).round(4).to_dict()
cover = M.assign(cov_n=M.n2019.where(M.covered, 0), ev_n=M.n2019.where(M.tier != 'none', 0)).groupby('region')[['cov_n', 'ev_n', 'n2019']].sum()
out['evidence_share_of_gbd2019_by_region'] = (cover.ev_n / cover.n2019).round(4).to_dict()
out['evidence_share_of_gbd2019'] = float(M.n2019.where(M.tier != 'none', 0).sum() / M.n2019.sum())
out['measured_share_of_gbd2019_by_region'] = (cover.cov_n / cover.n2019).round(4).to_dict()
# ---- external check, EU27 + UK + Switzerland, ages 50+ (like-for-like with SCOPE 2021)
EU27_2 = ['Austria', 'Belgium', 'Bulgaria', 'Croatia', 'Cyprus', 'Czechia', 'Denmark', 'Estonia', 'Finland', 'France', 'Germany', 'Greece', 'Hungary', 'Ireland',
          'Italy', 'Latvia', 'Lithuania', 'Luxembourg', 'Malta', 'Netherlands', 'Poland', 'Portugal', 'Romania', 'Slovakia', 'Slovenia', 'Spain', 'Sweden',
          'United Kingdom', 'Switzerland']
h50 = h0[(h0.metric_name == 'Number') & (h0.year == 2019) & h0.location_name.isin(EU27_2)]
g50 = h50.groupby('location_name').val.sum(); assert len(g50) == len(EU27_2)
out['check_scope_eu27_2'] = dict(scope2021_50plus_2019=826708, gbd_50plus_2019=float(g50.sum()),
                                 recal_50plus_2019_central=float((g50 / C.r_central.reindex(g50.index)).sum()),
                                 recal_50plus_2019_low=float((g50 / C.r_lo_count.reindex(g50.index)).sum()),
                                 recal_50plus_2019_high=float((g50 / C.r_hi_count.reindex(g50.index)).sum()),
                                 countries_without_ratio=sorted(set(EU27_2) - set(C.index[C.covered])))
# ---- external check, world, ages 50+, 2010: Oden et al. 2013 (Calcif Tissue Int 92:42-49) estimated about 2.7 million hip fractures
# worldwide in 2010 from age-specific incidence in 58 countries (83.5% of the world population aged 50+), extrapolated to the world.
# Same assumption as for SCOPE: the 65+ location ratios are applied at ages 50+.
h10 = h0[(h0.metric_name == 'Number') & h0.year.isin([2010, 2019])].groupby(['location_name', 'year']).val.sum().unstack()
assert len(h10) == 204
rc = C.r_central.reindex(h10.index); rl = C.r_lo_count.reindex(h10.index); rh = C.r_hi_count.reindex(h10.index)
out['check_oden2013_world_50plus'] = dict(oden2013_2010=2.7e6, gbd_50plus_2010=float(h10[2010].sum()), recal_50plus_2010_central=float((h10[2010] / rc).sum()),
                                          recal_50plus_2010_low=float((h10[2010] / rl).sum()), recal_50plus_2010_high=float((h10[2010] / rh).sum()),
                                          gbd_50plus_2019=float(h10[2019].sum()), recal_50plus_2019_central=float((h10[2019] / rc).sum()),
                                          note='65+ location ratios applied to ages 50+ (assumes age-invariant ratios)')
# ---- women's share and the share of GBD hip fractures due to falls (ages 65+, 2019)
out['female_share'] = {int(y): dict(recal_central=float(Wd.loc[y, 'recal_central_female'] / Wd.loc[y, 'recal_central']),
                                    gbd=float(Wd.loc[y, 'gbd_constant_female'] / Wd.loc[y, 'gbd_constant_rates'])) for y in (2019, 2050)}
hf = pd.read_csv(H1); hf = hf[(hf.metric_name == 'Number') & hf.sex_name.isin(['Female', 'Male']) & hf.age_id.isin(AGE) & (hf.year == 2019)]
fs = hf.groupby('cause_id').val.sum(); out['falls_share_of_gbd_hip_65plus_2019'] = float(fs[697] / fs[687])
out['recal_with_gbd_trend_2050'] = float(r50.recal_with_gbd_trend)
out['hi_decline_scenario'] = dict(aapc_pct_per_year=AAPC_HI, n_series=int(len(en)), recal_2050=float(r50.recal_hi_decline),
                                  recal_2050_low=float(r50.recal_hi_decline_low), recal_2050_high=float(r50.recal_hi_decline_high),
                                  growth_2019_2050=float(r50.recal_hi_decline / r19.recal_central),
                                  high_income_2050=float(R[(R.region == HI) & (R.year == 2050)].recal_hi_decline.iloc[0]),
                                  high_income_2019=float(R[(R.region == HI) & (R.year == 2019)].recal_central.iloc[0]))
out['share_80plus'] = {int(y): float(Wd.loc[y, 'recal_central_80plus'] / Wd.loc[y, 'recal_central']) for y in (2019, 2050)}
out['count_80plus'] = {int(y): float(Wd.loc[y, 'recal_central_80plus']) for y in (2019, 2050)}
# ---- per-location results (location_id 8 omitted)
T = C[['ratio', 'source', 'region', 'tier', 'gdp', 'ratio_pred', 'r_central', 'r_hi_count', 'r_lo_count', 'covered']].join(M.groupby('country')[['n2019', 'n2023']].sum())
T['recal_central_2019'] = T.n2019 / T.r_central; T['recal_low_2019'] = T.n2019 / T.r_lo_count; T['recal_high_2019'] = T.n2019 / T.r_hi_count
T = T.drop(index=LID8)
T.rename(columns={'n2019': 'gbd2023_65plus_2019', 'n2023': 'gbd2023_65plus_2023', 'ratio': 'measured_ratio', 'ratio_pred': 'gdp_predicted_ratio', 'r_central': 'ratio_used_central',
                  'r_hi_count': 'ratio_for_high_count', 'r_lo_count': 'ratio_for_low_count', 'region': 'gbd_super_region'}) \
 .sort_values('gbd2023_65plus_2019', ascending=False).to_csv(HERE / 'results/burden_by_location_2019.csv')
(HERE / 'results/burden_projection.json').write_text(json.dumps(out, indent=1))
pd.set_option('display.width', 250)
cols = ['gbd_constant_rates', 'gbd_with_2010_19_trend', 'recal_central', 'recal_low', 'recal_high', 'recal_gdp_sensitivity', 'recal_lmic_sensitivity', 'pop65']
print((Wd[cols] / 1e6).round(3).to_string())
print((R[R.year.isin([2019, 2050])].set_index(['region', 'year'])[['gbd_reported', 'recal_reported_central', 'recal_reported_low', 'recal_reported_high', 'gbd_constant_rates', 'recal_central', 'recal_low', 'recal_high']] / 1e6).round(3).to_string())
print(json.dumps({k: v for k, v in out.items() if k not in ('y2019', 'y2023', 'y2035', 'y2050', 'gbd_trend_204_pct_per_year')}, indent=1))
