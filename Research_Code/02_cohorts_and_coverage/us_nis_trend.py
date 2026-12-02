"""US check (post hoc): NIS weighted principal-diagnosis S72.0-S72.2 discharges (all ages, 2016-2023, published HCUPnet subtotals, raw/national_sources)
vs expected counts under constant 2016 age-sex rates (GBD 2023 age pattern, ages 50+, WPP 2024 population); compared with GBD's own
age-standardised trend over the same years."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import numpy as np, pandas as pd
ROOT = paths.CODE
HERE = paths.STAGE2
H1 = paths.GBD_EXTRACT
WPP = paths.WPP
AGE = {15: 50, 16: 55, 17: 60, 18: 65, 19: 70, 20: 75, 30: 80, 31: 85, 32: 90, 235: 95}
nis = pd.read_csv(paths.NATIONAL / 'hip_external/us_ahrq/principal_us_allages.csv')
nis = nis[nis.definition == 'S720_S721_S722'].set_index('year').published_weighted_subtotal
g = pd.read_csv(H1); g = g[(g.cause_id == 687) & g.age_id.isin(AGE) & (g.location_name == 'United States of America') & g.sex_name.isin(['Female', 'Male'])]
g = g.pivot_table(index=['sex_name', 'age_id', 'year'], columns='metric_name', values='val').reset_index()
g['a5'] = g.age_id.map(AGE); g['rate'] = g.Rate / 1e5; g = g.rename(columns={'sex_name': 'sex'})
w = pd.read_csv(WPP, usecols=['Location', 'Time', 'AgeGrpStart', 'PopMale', 'PopFemale'], low_memory=False)
w = w[(w.Location == 'United States of America') & w.Time.between(2016, 2023) & (w.AgeGrpStart >= 50)]
w['a5'] = w.AgeGrpStart.clip(upper=95)
w = w.groupby(['Time', 'a5'])[['PopMale', 'PopFemale']].sum().reset_index().melt(id_vars=['Time', 'a5'], var_name='sex', value_name='pop')
w['sex'] = w.sex.map({'PopMale': 'Male', 'PopFemale': 'Female'}); w['pop'] *= 1000; w = w.rename(columns={'Time': 'year'})
r16 = g[g.year == 2016][['sex', 'a5', 'rate']]
E = w.merge(r16, on=['sex', 'a5']).assign(e=lambda x: x['pop'] * x.rate).groupby('year').e.sum()
p16 = w[w.year == 2016][['sex', 'a5', 'pop']]
G = g[g.year.between(2016, 2023)].merge(p16, on=['sex', 'a5']).assign(e=lambda x: x['pop'] * x.rate).groupby('year').e.sum()
T = pd.DataFrame({'nis_count': nis, 'expected_const2016': E, 'gbd_std': G}).loc[2016:2023]
T['obs_std_index'] = (T.nis_count / T.expected_const2016) / (T.nis_count / T.expected_const2016).iloc[0]
T['gbd_std_index'] = T.gbd_std / T.gbd_std.iloc[0]
T.to_csv(HERE / 'results/us_nis_vs_gbd_trend.csv')
print(T.round(3).to_string())
for a, b in [(2016, 2019), (2016, 2023)]:
    x = T.loc[a:b]; yrs = x.index.values
    so = np.polyfit(yrs, np.log(x.obs_std_index), 1)[0]; sg = np.polyfit(yrs, np.log(x.gbd_std_index), 1)[0]
    print(f'{a}-{b}: observed age-standardised {100*(np.exp(so)-1):+.2f}%/yr, GBD {100*(np.exp(sg)-1):+.2f}%/yr')

import json
res = {}
for a, b in [(2016, 2019), (2016, 2023)]:
    x = T.loc[a:b]; yrs = x.index.values
    res[f'obs_pct_yr_{a}_{b}'] = float(100 * (np.exp(np.polyfit(yrs, np.log(x.obs_std_index), 1)[0]) - 1))
    res[f'gbd_pct_yr_{a}_{b}'] = float(100 * (np.exp(np.polyfit(yrs, np.log(x.gbd_std_index), 1)[0]) - 1))
json.dump(res, open(HERE / 'results/us_nis_trend_summary.json', 'w'), indent=1)
