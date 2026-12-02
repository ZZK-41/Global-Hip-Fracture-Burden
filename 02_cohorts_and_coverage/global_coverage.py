"""GBD 2023 hip-fracture incidence (Injuries x Fracture of hip) at ages 65+ in 2019 and the share in countries with an empirical
GBD/observed ratio, with recalibration scenarios. Ratio sources in priority order: national S72.0-2 series (Stage 1), Eurostat S72
2015-19 (Stage 1; conservative, S72 > hip), US HRS cohort incl. decedents (NIS all-age lower bound as a scenario), China urban claims (Zhang 2020), KLoSA (survivors + decedents)
and SHARE-Israel (decedent-corrected) surveys (this phase), OECD all-age S72 (Stage 1 Table S2; lower bound).
GBD world totals, coverage shares and recalibration scenarios are all sums over the 203 countries and territories analysed
(location_id 8 is not included in this study; the GBD 'Global' aggregate includes it and is not used)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import numpy as np, pandas as pd
ROOT = paths.CODE
P1 = paths.STAGE1_IN
OUT1 = (paths.STAGE1 / 'tables')
HERE = paths.STAGE2
H1 = paths.GBD_EXTRACT
AGE65 = [18, 19, 20, 30, 31, 32, 235]
g = pd.read_csv(H1); g = g[(g.cause_id == 687) & (g.metric_name == 'Number') & g.sex_name.isin(['Female', 'Male']) & (g.location_id != 8)]   # location 8 excluded from this study
assert g.location_id.nunique() == 203
tot = g.groupby('year').val.sum(); tot65 = g[g.age_id.isin(AGE65)].groupby('year').val.sum()   # world totals = sum of the 203 countries and territories
by = g[g.age_id.isin(AGE65) & (g.year == 2019)].groupby('location_name').val.sum()
g50 = g[g.year == 2019].groupby('location_name').val.sum()
src, ratio = {}, {}
def put(c, r, s):
    if c not in ratio and pd.notna(r): ratio[c] = float(r); src[c] = s
hs = pd.read_csv(P1 / 'results/hip_specific_summary.csv').set_index('country').gbd_to_hospital_ratio
for c, k in [('Germany', 'Germany'), ('Czechia', 'Czechia'), ('Spain', 'Spain'), ('Netherlands', 'Netherlands'), ('Canada', 'Canada'), ('Chile', 'Chile'),
             ('Mexico', 'Mexico (public sector)'), ('Ecuador', 'Ecuador'), ('Thailand', 'Thailand')]:
    put(c, hs[k], 'national S72.0-2')
for c, r in pd.read_csv(OUT1 / 'TableS1_country_results.csv').set_index('country').gbd_to_observed_ratio.items():
    put(c, r, 'Eurostat S72')
G = g[(g.location_name == 'United States of America') & g.year.between(2016, 2019) & g.age_id.isin(AGE65)].val.sum()
nis = pd.read_csv(paths.NATIONAL / 'hip_external/us_ahrq/principal_us_allages.csv')
nis = nis[nis.definition == 'S720_S721_S722'].set_index('year').published_weighted_subtotal.loc[2016:2019].sum()
import json
sm = json.load(open(HERE / 'results/survey_survivorship_measured.json'))
# USA: the HRS cohort ratio (survivors + decedents) is a direct estimate; the NIS all-age ratio is only a lower bound of the ratio and is larger,
# so the HRS value is the conservative choice. The NIS value is kept as a scenario.
put('United States of America', sm['HRS']['cohort_gbd_over_survey'], 'HRS survey, survivors + decedents')
put('China', pd.read_csv(HERE / 'results/china_gbd_vs_claims.csv').ratio.median(), 'urban insurance claims')
put('Republic of Korea', sm['KLoSA']['cohort_gbd_over_survey'], 'KLoSA survey, survivors + decedents')
# Israel: survivors only in SHARE; divided by the larger measured survivor-to-cohort factor (HRS), which lowers the ratio
put('Israel', 1 / (pd.read_csv(HERE / 'results/share_by_country.csv').set_index('country').loc['Israel', 'OE_gbd'] * max(sm['HRS']['factor'], sm['KLoSA']['factor'])),
    'SHARE survey, decedent-corrected')
oecd = pd.read_csv(OUT1 / 'TableS2_outside_europe_level_lower_bound.csv')
for _, r in oecd[oecd.outside_eurostat_panel].iterrows():
    put(r.country, r.lower_bound_ratio, 'OECD all-age S72 (lower bound)')
R = pd.DataFrame({'gbd65_2019': by}).join(pd.Series(ratio, name='ratio')).join(pd.Series(src, name='source'))
R.sort_values('gbd65_2019', ascending=False).to_csv(HERE / 'results/global_coverage_2019.csv')
cov = R.dropna(subset=['ratio']); unc = R[R.ratio.isna()]
W65 = float(R.gbd65_2019.sum()); UNC = float(unc.gbd65_2019.sum())   # basis: the 203 countries and territories analysed
def scen(name, override=None, rest=1.0):
    r = cov.ratio.copy()
    if override:
        for c, v in override.items(): r[c] = v
    total = (cov.gbd65_2019 / r).sum() + UNC / rest
    return dict(scenario=name, recalibrated_65plus_M=total / 1e6, gbd_65plus_M=W65 / 1e6, gbd_over_recalibrated=W65 / total)
S = pd.DataFrame([scen('all ratios; GBD assumed correct where no data'),
                  scen('China and Mexico set to GBD (ratio 1); GBD correct where no data', {'China': 1.0, 'Mexico': 1.0}),
                  scen('only Europe, US and Canada corrected; GBD correct elsewhere', {c: 1.0 for c in cov.index if src[c] not in ('Eurostat S72', 'national S72.0-2') and c not in ('United States of America',)} | {c: 1.0 for c in ('Chile', 'Mexico', 'Ecuador', 'Thailand')}),
                  scen('all ratios; lowest observed ratio applied where no data', rest=cov.ratio.min()),
                  scen('all ratios; median ratio applied where no data', rest=cov.ratio.median()),
                  scen('all ratios; USA at NIS all-age lower bound', {'United States of America': G / nis})])
S.to_csv(HERE / 'results/global_recalibration_scenarios.csv', index=False)
print('GBD 2023 global 50+ (M):', (tot.loc[[2010, 2019, 2023]] / 1e6).round(2).to_dict(), '| 65+ (M):', (tot65.loc[[2010, 2019, 2023]] / 1e6).round(2).to_dict())
print(f'USA 2019: GBD 50+ {g50["United States of America"]/1e6:.2f}M ({100*g50["United States of America"]/g50.sum():.1f}% of the 203 countries), 65+ {by["United States of America"]/1e6:.2f}M; NIS all-age S72.0-2 2019 = 350,200')
print(f'countries with a ratio: {len(cov)}; GBD 65+ in them {cov.gbd65_2019.sum()/1e6:.2f}M of {W65/1e6:.2f}M ({100*cov.gbd65_2019.sum()/W65:.0f}%); ratio median {cov.ratio.median():.2f}, min {cov.ratio.min():.2f} ({cov.ratio.idxmin()}), max {cov.ratio.max():.2f}')
print(cov.groupby('source').agg(n=('ratio', 'size'), gbd65_M=('gbd65_2019', lambda s: s.sum() / 1e6), median_ratio=('ratio', 'median')).round(2).to_string())
print('largest uncovered:', (unc.gbd65_2019.sort_values(ascending=False).head(6) / 1e6).round(2).to_dict())
print(S.round(2).to_string(index=False))

import json
json.dump(dict(gbd50_2010=float(tot.loc[2010]), gbd50_2019=float(tot.loc[2019]), gbd50_2023=float(tot.loc[2023]), gbd65_2019=W65,
               usa_gbd50_2019=float(g50['United States of America']), usa_share_50=float(g50['United States of America'] / g50.sum()),
               usa_gbd65_2019=float(by['United States of America']), n_countries_ratio=int(len(cov)), covered_gbd65=float(cov.gbd65_2019.sum()),
               covered_share=float(cov.gbd65_2019.sum() / W65), ratio_median=float(cov.ratio.median()), ratio_min=float(cov.ratio.min()),
               ratio_min_country=str(cov.ratio.idxmin()), ratio_max=float(cov.ratio.max()), ratio_max_country=str(cov.ratio.idxmax()),
               india_gbd65=float(by['India']), usa_gbd65_over_nis_allage=float(G / nis),
               covered_recalibrated_65=float((cov.gbd65_2019 / cov.ratio).sum()), uncovered_gbd65=float(UNC)), open(HERE / 'results/global_coverage_summary.json', 'w'), indent=1)
