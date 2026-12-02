"""Post hoc translation of the 2035 projection into bed capacity (15 trend countries, ages 65+, S72).
Bed-days = projected discharges x Eurostat S72 average length of stay for the same country and 5-year age group (hlth_co_inpst,
both sexes, mean of 2015-2019 with available years; sex-specific ALOS is not published for this table). Beds = bed-days / (365 x 0.85).
Same projection rules as planning_projection.py (2019 or last trend-year rates, WPP 2024 medium 2035, trends capped +/-0.10)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import json
import numpy as np, pandas as pd
HERE = paths.STAGE1; ROOT = paths.CODE
OCC = 0.85
B = pd.read_csv(HERE / 'results/B_cell_trends_2010_2019.csv')
P = pd.read_csv(HERE / 'derived/panel_eurostat_gbd2023.csv')
AG = {'Y65-69': 65, 'Y70-74': 70, 'Y75-79': 75, 'Y80-84': 80, 'Y85-89': 85, 'Y90-94': 90, 'Y_GE95': 95}
L = pd.read_csv(paths.RAW / 'eurostat_alos/hlth_co_inpst_S72.csv')
L = L[L.age.isin(AG) & L.time.between(2015, 2019) & L.value.notna()].assign(age_start=lambda d: d.age.map(AG))
L = L.groupby(['geo_name', 'age_start'], as_index=False).value.mean().rename(columns={'geo_name': 'country', 'value': 'alos'})
w = pd.read_csv(paths.WPP,
                usecols=['Location', 'LocTypeName', 'Time', 'AgeGrpStart', 'PopMale', 'PopFemale'], low_memory=False)
w = w[(w.LocTypeName == 'Country/Area') & w.Location.isin(B.country.unique()) & (w.Time == 2035) & (w.AgeGrpStart >= 65)]
w['age_start'] = w.AgeGrpStart.clip(upper=95)
w = w.groupby(['Location', 'age_start'])[['PopMale', 'PopFemale']].sum().reset_index().melt(id_vars=['Location', 'age_start'], var_name='sex', value_name='pop')
w['sex'] = w.sex.map({'PopMale': 'Male', 'PopFemale': 'Female'}); w['pop'] *= 1000
m = (B[['country', 'sex', 'age_start', 'last', 'obs_slope', 'gbd_slope']]
     .merge(P[['country', 'year', 'sex', 'age_start', 'discharges_S72', 'wpp_pop']], left_on=['country', 'last', 'sex', 'age_start'],
            right_on=['country', 'year', 'sex', 'age_start'], validate='one_to_one')
     .merge(w.rename(columns={'Location': 'country'}), on=['country', 'sex', 'age_start'], validate='one_to_one')
     .merge(L, on=['country', 'age_start'], how='left', validate='many_to_one'))
assert m.alos.notna().all(), m[m.alos.isna()][['country', 'age_start']].drop_duplicates()
yrs = 2035 - m['last']
m['constant'] = m.discharges_S72 / m.wpp_pop * m['pop']
m['observed_trend'] = m.constant * np.exp(yrs * m.obs_slope.clip(-.1, .1))
m['gbd_trend'] = m.constant * np.exp(yrs * m.gbd_slope.clip(-.1, .1))
for k in ['constant', 'observed_trend', 'gbd_trend']:
    m[f'beds_{k}'] = m[k] * m.alos / (365 * OCC)
t = m.groupby('country')[['constant', 'observed_trend', 'gbd_trend', 'beds_constant', 'beds_observed_trend', 'beds_gbd_trend']].sum()
t['excess_beds_gbd_vs_observed'] = t.beds_gbd_trend - t.beds_observed_trend
t['excess_beds_gbd_vs_constant'] = t.beds_gbd_trend - t.beds_constant
t.round(1).to_csv(HERE / 'results/planning_beds_2035_by_country.csv')
tot = t.sum()
s = dict(countries=int(len(t)), occupancy=OCC, alos_years='2015-2019 mean, both sexes, by 5-year age group',
         discharges_2035=dict(constant=float(tot.constant), observed_trend=float(tot.observed_trend), gbd_trend=float(tot.gbd_trend)),
         beds_2035=dict(constant=float(tot.beds_constant), observed_trend=float(tot.beds_observed_trend), gbd_trend=float(tot.beds_gbd_trend)),
         excess_beds_gbd_vs_observed=float(tot.excess_beds_gbd_vs_observed), excess_beds_gbd_vs_constant=float(tot.excess_beds_gbd_vs_constant),
         germany_excess_beds_gbd_vs_observed=float(t.loc['Germany', 'excess_beds_gbd_vs_observed']),
         excess_beds_gbd_vs_observed_excl_germany=float(t.drop('Germany').excess_beds_gbd_vs_observed.sum()),
         median_country_excess_beds_gbd_vs_observed=float(t.excess_beds_gbd_vs_observed.median()))
(HERE / 'results/planning_beds_2035.json').write_text(json.dumps(s, indent=1))
pd.set_option('display.width', 250); print(t.round(0).sort_values('excess_beds_gbd_vs_observed').to_string()); print(json.dumps(s, indent=1))
