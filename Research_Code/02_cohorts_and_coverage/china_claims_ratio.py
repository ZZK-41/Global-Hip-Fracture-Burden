"""GBD 2023 hip-fracture incidence (Injuries) for China vs published urban insurance-claims rates
(Zhang C et al. 2020 PLoS Med, 10.1371/journal.pmed.1003180; both sexes, 3 age bands, 2012-2016; table in raw/national_sources)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import numpy as np, pandas as pd
ROOT = paths.CODE
HERE = paths.STAGE2
c = pd.read_csv(paths.NATIONAL / 'hip_external/china_published/urban_published_age_rates.csv')
c['band'] = c.age.map({'65–74': '65-74', '75–84': '75-84', '≥85': '85+'})
H1 = paths.GBD_EXTRACT
AGE = {18: 65, 19: 70, 20: 75, 30: 80, 31: 85, 32: 90, 235: 95}
g = pd.read_csv(H1); g = g[(g.cause_id == 687) & g.age_id.isin(AGE) & (g.location_name == 'China') & g.sex_name.isin(['Female', 'Male'])]
g = g.pivot_table(index=['sex_name', 'age_id', 'year'], columns='metric_name', values='val').reset_index()
g['gpop'] = 1e5 * g.Number / g.Rate; a5 = g.age_id.map(AGE)
g['band'] = np.where(a5 < 75, '65-74', np.where(a5 < 85, '75-84', '85+'))
g = g.groupby(['year', 'band'], as_index=False)[['Number', 'gpop']].sum()
g['gbd_per100k'] = 1e5 * g.Number / g.gpop
m = c.merge(g[['year', 'band', 'gbd_per100k']], on=['year', 'band'])
m['ratio'] = m.gbd_per100k / m.rate_per_100k
m.to_csv(HERE / 'results/china_gbd_vs_claims.csv', index=False)
print(m[['band', 'year', 'rate_per_100k', 'gbd_per100k', 'ratio']].round(2).to_string(index=False))
print(m.groupby('band').ratio.median().round(2).to_dict(), 'overall median', round(m.ratio.median(), 2))
