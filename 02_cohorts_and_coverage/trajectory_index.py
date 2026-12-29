"""Pooled age-band trajectory of hospital fracture rates vs GBD 2023 hip fracture rates, 2010-2023 (figure input, post hoc).
Observed: Eurostat S72 (WPP 2024 denominators) for countries with complete 2010-2023 data and no series break in 2011-2023, Germany and
Czechia replaced by their national S72.0-2 series, plus Canada (national). GBD: GBD 2023 Injuries x Fracture of hip incidence, same
countries, GBD population (100,000 x Number / Rate). Per series and band: indirectly standardised ratio to the series' own 2015-19 cell rates,
divided by its 2015-19 geometric mean. Pooled index = geometric mean across series; 95% interval by resampling series (2,000 draws)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import numpy as np, pandas as pd
ROOT = paths.CODE
P1 = paths.STAGE1_IN
H1 = paths.GBD_EXTRACT
HERE = paths.STAGE2
YEARS = list(range(2010, 2024)); BANDS = ('65-79', '80-89', '90+')
AGE = {18: 65, 19: 70, 20: 75, 30: 80, 31: 85, 32: 90, 235: 95}
def band3(a): a = np.asarray(a, float); return np.where(a < 80, '65-79', np.where(a < 90, '80-89', '90+'))

def index_rows(series):
    rows = []
    for c, d in series.items():
        d = d.copy(); d['b3'] = band3(d.a)
        for bd, x in d.groupby('b3'):
            rr = x[x.year.between(2015, 2019)].groupby(['sex', 'a'])[['count', 'pop']].sum(); rr['r'] = rr['count'] / rr['pop']
            x = x.merge(rr.r.reset_index(), on=['sex', 'a']); x['e'] = x['pop'] * x.r
            t = x.groupby('year').agg(o=('count', 'sum'), e=('e', 'sum'))
            if sorted(t.index) != YEARS or (t.o <= 0).any(): continue
            sr = np.log(t.o / t.e); sr -= sr.loc[2015:2019].mean()
            rows += [dict(country=c, band=bd, year=int(y), log_index=float(v)) for y, v in sr.items()]
    return pd.DataFrame(rows)

def pool(L, cs, label, rng):
    W = L.pivot_table(index=['band', 'country'], columns='year', values='log_index'); out = []
    for bd in BANDS:
        m = W.loc[bd].loc[cs].values
        boots = np.array([m[rng.integers(0, len(cs), len(cs))].mean(axis=0) for _ in range(2000)])
        for j, y in enumerate(YEARS):
            out.append(dict(source=label, band=bd, year=y, index=float(np.exp(m[:, j].mean())), lo=float(np.exp(np.quantile(boots[:, j], .025))),
                            hi=float(np.exp(np.quantile(boots[:, j], .975))), n_series=len(cs)))
    return out

p = pd.read_csv(P1 / 'derived/panel_eurostat_gbd2023.csv'); br = pd.read_csv(P1 / 'derived/series_breaks.csv')
p = p[p.discharges_S72.notna() & (p.wpp_pop > 0) & p.year.between(2010, 2023)].rename(columns={'discharges_S72': 'count', 'wpp_pop': 'pop', 'age_start': 'a'})
nc = pd.read_csv(HERE / 'derived/national_cells.csv', dtype={'band': str})
obs = {}
for c, d in p.groupby('country'):
    if c in ('Germany', 'Czechia') or len(br[(br.country == c) & (br.year > 2010) & (br.year <= 2023)]): continue
    obs[c] = d[['year', 'sex', 'a', 'count', 'pop']]
for c in ('Germany', 'Czechia', 'Canada'):
    d = nc[(nc.country == c) & nc.year.between(2010, 2023)].copy(); d['a'] = d.band.str.extract(r'(\d+)')[0].astype(int)
    obs[c] = d[['year', 'sex', 'a', 'count', 'pop']]
L = index_rows(obs)
keep = L.groupby('country').band.nunique(); cs = np.array(sorted(keep[keep == 3].index)); L = L[L.country.isin(cs)]
g = pd.read_csv(H1, usecols=['location_name', 'sex_name', 'age_id', 'cause_id', 'metric_name', 'year', 'val'])
g = g[(g.cause_id == 687) & g.age_id.isin(AGE) & g.sex_name.isin(['Female', 'Male']) & g.location_name.isin(cs) & g.year.between(2010, 2023)]
g = g.pivot_table(index=['location_name', 'sex_name', 'age_id', 'year'], columns='metric_name', values='val').reset_index()
g = g.assign(sex=g.sex_name, a=g.age_id.map(AGE), count=g.Number, pop=g.Number / (g.Rate / 1e5))
LG = index_rows({c: d[['year', 'sex', 'a', 'count', 'pop']] for c, d in g.groupby('location_name')})
assert sorted(LG.country.unique()) == list(cs), 'GBD series missing'
pd.concat([L.assign(source='observed'), LG.assign(source='GBD 2023')]).to_csv(HERE / 'results/trajectory_index_by_country.csv', index=False)
rng = np.random.default_rng(20261124)
O = pd.DataFrame(pool(L, cs, 'observed', rng) + pool(LG, cs, 'GBD 2023', rng))
O.to_csv(HERE / 'results/trajectory_index_pooled.csv', index=False)
# sensitivity: Eurostat series with Eurostat mid-year population (1 Jan average, demo_pjan) instead of WPP 2024; national series unchanged
demo = pd.read_csv(HERE / 'derived/eurostat_demo_long.csv'); demo = demo[(demo.measure == 'pop') & (demo.age >= 65)]
demo = demo.assign(sex=demo.sex.map({'F': 'Female', 'M': 'Male'}), a=(demo.age.clip(upper=95) // 5 * 5).astype(int))
d5 = demo.groupby(['geo', 'sex', 'year', 'a'], as_index=False).value.sum()
nx = d5.assign(year=d5.year - 1).rename(columns={'value': 'nxt'}); mp = d5.merge(nx, on=['geo', 'sex', 'year', 'a']); mp['epop'] = (mp.value + mp.nxt) / 2
geo = p.groupby('country').geo.first()
obs2 = {}
for c, d in obs.items():
    if c in ('Germany', 'Czechia', 'Canada'): obs2[c] = d; continue
    x = p[p.country == c].merge(mp[mp.geo == geo[c]][['sex', 'year', 'a', 'epop']], on=['sex', 'year', 'a'], how='left')
    obs2[c] = x.assign(pop=x.epop)[['year', 'sex', 'a', 'count', 'pop']].dropna()
L2 = index_rows(obs2); c2 = np.array(sorted(set(L2.groupby('country').band.nunique().pipe(lambda s: s[s == 3].index)) & set(cs)))
S2 = pd.DataFrame(pool(L2[L2.country.isin(c2)], c2, 'observed, Eurostat population', np.random.default_rng(20261124)))
S2.to_csv(HERE / 'results/trajectory_index_pooled_estat_pop.csv', index=False)
print('Eurostat-population sensitivity, series', len(c2)); print(S2[S2.year.isin([2019, 2020, 2023])].pivot_table(index='year', columns='band', values='index').round(3).to_string())
print('series:', ', '.join(cs))
print(O.pivot_table(index='year', columns=['source', 'band'], values='index').round(3).to_string())
