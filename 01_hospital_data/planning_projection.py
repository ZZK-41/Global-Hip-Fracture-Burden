"""Planning illustration (post hoc): 65+ femur-fracture (S72) admissions in 2035 and 2050 for the 15 trend countries, starting from
2019 observed age-sex rates x WPP 2024 medium projections, under (a) constant rates, (b) each cell's observed 2010-2019 trend,
(c) each cell's GBD 2023 2010-2019 trend. Trends capped at +/-0.10 per year as elsewhere. Illustrative extrapolation only."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import json
import numpy as np, pandas as pd
HERE = paths.STAGE1; ROOT = paths.CODE
B = pd.read_csv(HERE / 'results/B_cell_trends_2010_2019.csv')
P = pd.read_csv(HERE / 'derived/panel_eurostat_gbd2023.csv')
w = pd.read_csv(paths.WPP,
                usecols=['Location', 'LocTypeName', 'Time', 'AgeGrpStart', 'PopMale', 'PopFemale'], low_memory=False)
w = w[(w.LocTypeName == 'Country/Area') & w.Location.isin(B.country.unique()) & w.Time.isin([2035, 2050]) & (w.AgeGrpStart >= 65)]
w['age_start'] = w.AgeGrpStart.clip(upper=95)
w = w.groupby(['Location', 'Time', 'age_start'])[['PopMale', 'PopFemale']].sum().reset_index().melt(
    id_vars=['Location', 'Time', 'age_start'], var_name='sex', value_name='pop')
w['sex'] = w.sex.map({'PopMale': 'Male', 'PopFemale': 'Female'}); w['pop'] *= 1000
base = B[['country', 'sex', 'age_start', 'last', 'obs_slope', 'gbd_slope']].merge(
    P[['country', 'year', 'sex', 'age_start', 'discharges_S72', 'wpp_pop']], left_on=['country', 'last', 'sex', 'age_start'],
    right_on=['country', 'year', 'sex', 'age_start'])
base['rate'] = base.discharges_S72 / base.wpp_pop
rows = []
for T in [2035, 2050]:
    m = base.merge(w[w.Time == T].rename(columns={'Location': 'country'}), on=['country', 'sex', 'age_start'])
    yrs = T - m['last']
    m['constant'] = m.rate * m['pop']
    m['observed_trend'] = m.constant * np.exp(yrs * m.obs_slope.clip(-0.1, 0.1))
    m['gbd_trend'] = m.constant * np.exp(yrs * m.gbd_slope.clip(-0.1, 0.1))
    t = m[['discharges_S72', 'constant', 'observed_trend', 'gbd_trend']].sum()
    rows.append(dict(year=T, base_year_total=float(t.discharges_S72), constant_rates=float(t.constant), observed_trend=float(t.observed_trend),
                     gbd_trend=float(t.gbd_trend), gbd_vs_constant_pct=float(100 * (t.gbd_trend / t.constant - 1)),
                     observed_vs_constant_pct=float(100 * (t.observed_trend / t.constant - 1)),
                     gbd_vs_observed_trend_pct=float(100 * (t.gbd_trend / t.observed_trend - 1))))
R = pd.DataFrame(rows); R.to_csv(HERE / 'results/planning_projection_2035_2050.csv', index=False)
# per-country 2035 (Figure 3)
m = base.merge(w[w.Time == 2035].rename(columns={'Location': 'country'}), on=['country', 'sex', 'age_start'])
yrs = 2035 - m['last']
m['c'] = m.discharges_S72 / m.wpp_pop * m['pop']
m['o'] = m.c * np.exp(yrs * m.obs_slope.clip(-.1, .1)); m['g'] = m.c * np.exp(yrs * m.gbd_slope.clip(-.1, .1))
t = m.groupby('country')[['discharges_S72', 'c', 'o', 'g']].sum()
t['gbd_vs_constant_pct'] = 100 * (t.g / t.c - 1); t['obs_vs_constant_pct'] = 100 * (t.o / t.c - 1); t['gbd_vs_obs_pct'] = 100 * (t.g / t.o - 1)
t.to_csv(HERE / 'results/planning_projection_2035_by_country.csv')
print('2035 per country: median GBD vs constant %.1f%%, IQR %s; median observed-trend vs constant %.1f%%; pooled excl. Germany %.1f%%' % (
    t.gbd_vs_constant_pct.median(), t.gbd_vs_constant_pct.quantile([.25, .75]).round(1).tolist(), t.obs_vs_constant_pct.median(),
    100 * (t.drop('Germany').g.sum() / t.drop('Germany').c.sum() - 1)))
pd.set_option('display.width', 250); print(R.round(1).to_string(index=False))
