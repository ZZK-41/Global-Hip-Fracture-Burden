"""Revision between GBD 2021 and GBD 2023 for identical country-year-age-sex cells (65+, 2018-2021), five countries with
both rounds on file; plus Spearman correlation of GBD hospital-input recency with trend gap and forecast harm."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import zipfile, json, re
import numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = paths.STAGE1; ROOT = paths.CODE
AGE = {18: 65, 19: 70, 20: 75, 30: 80, 31: 85, 32: 90, 235: 95}
def read(z):
    f = zipfile.ZipFile(z); n = [x for x in f.namelist() if x.endswith('.csv')][0]; return pd.read_csv(f.open(n))
g21 = pd.concat([read(paths.GBD_DOWNLOADS / 'IHME-GBD_2021_DATA-c34b1615-1.zip'),
                 read(paths.GBD_DOWNLOADS / 'IHME-GBD_2021_DATA-e4e5de69-1.zip')])
g23 = pd.read_csv(paths.GBD_EXTRACT)
def prep(g, v):
    g = g[(g.cause_name == 'Injuries') & (g.rei_name == 'Fracture of hip') & g.age_id.isin(AGE) & g.sex_name.isin(['Female', 'Male']) & g.year.between(2018, 2021)]
    g = g.pivot_table(index=['location_name', 'sex_name', 'age_id', 'year'], columns='metric_name', values='val').reset_index()
    g['pop'] = 1e5 * g.Number / g.Rate
    return g.rename(columns={'Number': f'n{v}', 'pop': f'p{v}', 'Rate': f'r{v}'})
m = prep(g21, 21).merge(prep(g23, 23), on=['location_name', 'sex_name', 'age_id', 'year'], validate='one_to_one')
assert len(m) == 5 * 2 * 7 * 4
m['age'] = m.age_id.map(AGE)
tot = m.groupby(['location_name']).agg(n21=('n21', 'sum'), n23=('n23', 'sum'), p21=('p21', 'sum'), p23=('p23', 'sum'))
tot['count_revision_pct'] = 100 * (tot.n23 / tot.n21 - 1)
tot['rate_revision_pct'] = 100 * ((tot.n23 / tot.p23) / (tot.n21 / tot.p21) - 1)
tot['population_revision_pct'] = 100 * (tot.p23 / tot.p21 - 1)
cell = m.assign(rr=m.r23 / m.r21)
rng_cell = cell.groupby('location_name').rr.agg(['min', 'max'])
def slope(df, col):
    t = df.year - df.year.mean(); y = np.log(df[col]); return float((t * (y - y.mean())).sum() / (t ** 2).sum())
tr = []
for loc, d in m.groupby('location_name'):
    a = d.groupby('year')[['n21', 'p21', 'n23', 'p23']].sum().reset_index()
    a['q21'] = a.n21 / a.p21; a['q23'] = a.n23 / a.p23
    tr.append(dict(location=loc, trend_65plus_gbd2021=100 * slope(a, 'q21'), trend_65plus_gbd2023=100 * slope(a, 'q23')))
T = pd.DataFrame(tr).set_index('location')
out = tot.join(T).join(rng_cell.rename(columns={'min': 'cell_rate_ratio_min', 'max': 'cell_rate_ratio_max'}))
out.to_csv(HERE / 'results/vintage_gbd2021_vs_2023.csv')
# recency (titles only; hospital-based administrative or hospital morbidity survey sources)
D = pd.read_csv(HERE / 'derived/gbd2023_injury_sources.csv')
D['title_year'] = D.title.fillna('').apply(lambda t: max([int(y) for y in re.findall(r'(?<!\d)(19[89]\d|20[0-2]\d)(?!\d)', t)], default=np.nan))
hosp = D[D.hospital_like]
rec = hosp.groupby('country').title_year.max().rename('latest_hospital_input_year')
rec.to_csv(HERE / 'derived/gbd2023_latest_hospital_input_year.csv')
B = pd.read_csv(HERE / 'results/B_country_trends_2010_2019.csv').set_index('country')
S = pd.read_csv(HERE / 'results/C_country_target_scores.csv')
h2 = S[S.design == 'h2_pre'].groupby('country').mean(numeric_only=True)
h2['dGBD'] = h2.WAPE_gbd_full - h2.WAPE_fixed
x = B.assign(gap=B.gbd_slope - B.obs_slope).join(rec)
y = h2.join(rec)
res = dict(revision=out.round(3).reset_index().to_dict(orient='records'),
           recency_vs_abs_gap=dict(zip(['rho', 'p', 'n'], [*spearmanr(x.latest_hospital_input_year, x.gap.abs(), nan_policy='omit'), int(x.latest_hospital_input_year.notna().sum())])),
           recency_vs_forecast_harm=dict(zip(['rho', 'p', 'n'], [*spearmanr(y.latest_hospital_input_year, y.dGBD, nan_policy='omit'), int(y.latest_hospital_input_year.notna().sum())])),
           european_latest_input=rec.reindex(B.index.union(h2.index)).describe().to_dict())
res = json.loads(json.dumps(res, default=float))
(HERE / 'results/vintage_and_recency.json').write_text(json.dumps(res, indent=1, ensure_ascii=False))
pd.set_option('display.width', 250)
print(out.round(2).to_string()); print(json.dumps({k: v for k, v in res.items() if k != 'revision'}, indent=1))
