"""Post hoc: national income vs the GBD/hospital level ratio (Eurostat panel, 2015-2019 pooled).
World Bank GDP per capita, PPP (constant 2021 international $), 2019; saved from the World Bank API (country/all query)
to raw/worldbank/gdp_pc_ppp_2019.json. Spearman correlations only."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import json
import pandas as pd
from scipy.stats import spearmanr
HERE = paths.STAGE1
d = json.load(open(paths.RAW / 'worldbank/gdp_pc_ppp_2019.json', encoding='utf-8'))[1]
g = pd.DataFrame([dict(country=r['country']['value'], gdp=r['value']) for r in d if r['value']])
g['country'] = g.country.replace({'Slovak Republic': 'Slovakia', 'Turkiye': 'Türkiye'})
A = pd.read_csv(HERE / 'results/A_country_level.csv').merge(g, on='country', how='left', validate='one_to_one')
assert A.gdp.notna().all(), A[A.gdp.isna()].country.tolist()
res = {}
for k, col in [('ratio', 'ratio'), ('observed_asr', 'asr_obs'), ('gbd_asr', 'asr_gbd')]:
    r = spearmanr(A.gdp, A[col]); res[k] = dict(rho=float(r.statistic), p=float(r.pvalue))
res['countries'] = int(len(A))
# trend gap (2010-19, GBD minus observed, pp/yr) vs income and vs level ratio, 15 trend countries
import numpy as np
B = pd.read_csv(HERE / 'results/B_country_trends_2010_2019.csv')
B['gap_pp'] = 100 * (np.exp(B.gbd_slope) - np.exp(B.obs_slope))
Bm = B.merge(A[['country', 'gdp', 'ratio']], on='country', validate='one_to_one')
for k, col in [('trend_gap_vs_gdp', 'gdp'), ('trend_gap_vs_level_ratio', 'ratio')]:
    r = spearmanr(Bm[col], Bm.gap_pp); res[k] = dict(rho=float(r.statistic), p=float(r.pvalue), n=int(len(Bm)))
A[['country', 'ratio', 'asr_obs', 'asr_gbd', 'gdp']].to_csv(HERE / 'results/A_ratio_vs_gdp.csv', index=False)
(HERE / 'results/A_ratio_vs_gdp.json').write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
