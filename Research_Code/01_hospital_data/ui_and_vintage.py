"""(1) Are observed hospital counts inside GBD 2023's own 95% UI? (Eurostat S72, 65+, 2015-2019 pooled per country, using
summed lower/upper bounds - conservative because summed bounds are wider than the UI of a sum.)
(2) GBD 2019 (Sing et al. 2023 JBMR Table S16, ages 50+, 2018; Canada 2017) vs GBD 2023 for the same location-year-age."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import json
import numpy as np, pandas as pd
HERE = paths.STAGE1; ROOT = paths.CODE
OUT = HERE / 'results'
H1 = paths.GBD_EXTRACT
AGE65 = {18: 65, 19: 70, 20: 75, 30: 80, 31: 85, 32: 90, 235: 95}
h = pd.read_csv(H1); h = h[(h.cause_id == 687) & (h.metric_name == 'Number') & h.sex_name.isin(['Female', 'Male'])]
# (1)
P = pd.read_csv(HERE / 'derived/panel_eurostat_gbd2023.csv')
P = P[P.year.between(2015, 2019)]
full = P.groupby(['country', 'year']).age_start.transform('size') == 14
nozero = P.groupby(['country', 'year']).discharges_S72.transform('min') > 0   # zero-cell rule
P = P[full & nozero & P.gbd_inc.notna()]
b = h[h.age_id.isin(AGE65)].assign(age_start=lambda x: x.age_id.map(AGE65)).rename(columns={'location_name': 'country', 'sex_name': 'sex'})
m = P.merge(b[['country', 'year', 'sex', 'age_start', 'lower', 'upper']], on=['country', 'year', 'sex', 'age_start'])
c = m.groupby('country').agg(obs=('discharges_S72', 'sum'), gbd=('gbd_inc', 'sum'), lo=('lower', 'sum'), hi=('upper', 'sum'),
                             years=('year', 'nunique'))
c['obs_below_lower'] = c.obs < c.lo
c['ratio_to_lower'] = c.lo / c.obs
vol = c.obs / c.years
c = c[vol >= 500]
cell = m.assign(below=m.discharges_S72 < m.lower)
res1 = dict(countries=int(len(c)), countries_obs_below_gbd_lower=int(c.obs_below_lower.sum()),
            median_lower_bound_to_observed=float(c.ratio_to_lower.median()),
            min_lower_bound_to_observed=[c.ratio_to_lower.idxmin(), float(c.ratio_to_lower.min())],
            cells_below_lower_pct=float(100 * cell.below.mean()))
c.to_csv(OUT / 'A_ui_coverage.csv')
# (2)
sing = pd.DataFrame([('Singapore', 2018, 3146, 6973), ('Denmark', 2018, 7800, 24774), ('Finland', 2018, 7083, 37895),
                     ('Italy', 2018, 93636, 271773), ('Spain', 2018, 51936, 148407),
                     ('New Zealand', 2018, 4215, 27246), ('Republic of Korea', 2018, 38679, 154000), ('Canada', 2017, 28030, 194411)],
                    columns=['location', 'year', 'observed_sing', 'gbd2019_sing'])
a50 = h[h.age_id.isin([15, 16, 17, *AGE65])]
g23 = a50.groupby(['location_name', 'year']).val.sum().rename('gbd2023').reset_index()
s = sing.merge(g23, left_on=['location', 'year'], right_on=['location_name', 'year'], how='left')
s['ratio_gbd2019_to_obs'] = s.gbd2019_sing / s.observed_sing
s['ratio_gbd2023_to_obs'] = s.gbd2023 / s.observed_sing
s['change_2019_to_2023_vintage_pct'] = 100 * (s.gbd2023 / s.gbd2019_sing - 1)
s.drop(columns='location_name').to_csv(OUT / 'vintage_gbd2019_vs_2023_sing_sites.csv', index=False)
assert s.gbd2023.notna().all()   # every site has a GBD 2023 value, so both vintages use the same 8 sites
res2 = dict(sites=int(len(s)), median_ratio_gbd2019=float(s.ratio_gbd2019_to_obs.median()),
            median_ratio_gbd2023=float(s.ratio_gbd2023_to_obs.median()),
            pooled_ratio_gbd2019=float(s.gbd2019_sing.sum() / s.observed_sing.sum()),
            pooled_ratio_gbd2023=float(s.gbd2023.sum() / s.observed_sing.sum()),
            vintage_change_range_pct=[float(s.change_2019_to_2023_vintage_pct.min()), float(s.change_2019_to_2023_vintage_pct.max())],
            median_vintage_change_pct=float(s.change_2019_to_2023_vintage_pct.median()))
(OUT / 'A_ui_and_vintage.json').write_text(json.dumps(dict(ui=res1, vintage=res2), indent=1))
pd.set_option('display.width', 250)
print(json.dumps(res1, indent=1)); print(c[['obs', 'gbd', 'lo', 'hi', 'ratio_to_lower']].round(2).sort_values('ratio_to_lower').to_string())
print(s.drop(columns='location_name').round(2).to_string(index=False)); print(json.dumps(res2, indent=1))
