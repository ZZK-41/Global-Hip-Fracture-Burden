"""level ratio and 2010-2019 trend gap of GBD 2023 hip-fracture incidence vs national
principal-diagnosis S72.0-S72.2 discharge series (country-specific definitions kept)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import json
import numpy as np, pandas as pd

HERE = paths.STAGE1
ROOT = paths.CODE
W3 = paths.NATIONAL
OUT = HERE / 'results'
H1 = paths.GBD_EXTRACT
WPP = paths.WPP
AGE = {18: 65, 19: 70, 20: 75, 30: 80, 31: 85, 32: 90, 235: 95}

g = pd.read_csv(H1)
g = g[(g.cause_id == 687) & g.age_id.isin(AGE) & g.sex_name.isin(['Female', 'Male'])]
g = g.pivot_table(index=['location_name', 'sex_name', 'age_id', 'year'], columns='metric_name', values='val').reset_index()
g['gpop'] = 1e5 * g.Number / g.Rate
g = g.rename(columns={'location_name': 'country', 'sex_name': 'sex', 'Number': 'ginc'}); g['age5'] = g.age_id.map(AGE)
w = pd.read_csv(WPP, usecols=['Location', 'LocTypeName', 'Time', 'AgeGrpStart', 'PopMale', 'PopFemale'], low_memory=False)
w = w[(w.LocTypeName == 'Country/Area') & w.Time.between(2010, 2024) & (w.AgeGrpStart >= 65)]
w['age5'] = w.AgeGrpStart.clip(upper=95)
w = w.groupby(['Location', 'Time', 'age5'])[['PopMale', 'PopFemale']].sum().reset_index().melt(
    id_vars=['Location', 'Time', 'age5'], var_name='sex', value_name='pop')
w['sex'] = w.sex.map({'PopMale': 'Male', 'PopFemale': 'Female'}); w['pop'] *= 1000
w = w.rename(columns={'Location': 'country', 'Time': 'year'})

def band_of(country, a):
    if country == 'Chile':
        return np.where(a < 70, None, np.where(a < 80, '70-79', '80+'))
    if country == 'Canada':
        return np.where(a >= 90, '90+', pd.Series(a).astype(int).astype(str) + '-' + (pd.Series(a) + 4).astype(int).astype(str))
    if country == 'Thailand':
        return np.where(a >= 80, '80+', pd.Series(a).astype(int).astype(str))
    return np.select([a < 75, a < 85], ['65-74', '75-84'], '85+')

def gbd_bands(country):
    x = g[g.country == country].copy(); x['band'] = band_of(country, x.age5.values)
    x = x[x.band.notna()]
    x = x.merge(w[w.country == country][['year', 'sex', 'age5', 'pop']], on=['year', 'sex', 'age5'], how='left')
    return x.groupby(['year', 'sex', 'band'], as_index=False).agg(ginc=('ginc', 'sum'), gpop=('gpop', 'sum'), wpp=('pop', 'sum'))

obs = {}
de = pd.read_csv(W3 / 'hip/raw/germany_icd_2010_to_2025.csv'); de['age5'] = de.age.str[:2].astype(int)
obs['Germany'] = de.groupby(['year', 'sex', 'age5'])['count'].sum().reset_index()
cz = pd.read_csv(W3 / 'hip_external/czechia_nzip_2025/national_observed_65plus_fine.csv')
obs['Czechia'] = cz.rename(columns={'age_start': 'age5', 'discharges': 'count'})[['year', 'sex', 'age5', 'count']]
es = pd.read_csv(W3 / 'hip_external/major_europe_probes/spain_exact_source_age_sex.csv')
obs['Spain'] = es.groupby(['year', 'sex', 'age_start']).contacts.sum().reset_index().rename(columns={'age_start': 'age5', 'contacts': 'count'})
rows, trends = [], []
for c, o in obs.items():
    o = o.copy(); o['band'] = band_of(c, o.age5.values)
    o = o.groupby(['year', 'sex', 'band'], as_index=False)['count'].sum()
    gb = gbd_bands(c)
    m = o.merge(gb, on=['year', 'sex', 'band'])
    m['obs_rate'] = m['count'] / m.wpp
    rows.append(m.assign(country=c))
# Chile (70+, 2 bands)
cl = pd.read_csv(W3 / 'hip_external/chile/historical_extension/chile_deis_70plus_2010_to_2025.csv')
cl = cl.rename(columns={'age': 'band', 'hospital_count': 'count'})[['year', 'sex', 'band', 'count']]
m = cl.merge(gbd_bands('Chile'), on=['year', 'sex', 'band']); m['obs_rate'] = m['count'] / m.wpp; rows.append(m.assign(country='Chile'))
# Netherlands (CBS bands, official mean population)
nl = pd.read_csv(W3 / 'hip/rolling_01/clinical.csv'); nl = nl[nl.country == 'Netherlands'].rename(columns={'age': 'band', 'hospital_count': 'count'})
m = nl.merge(gbd_bands('Netherlands'), on=['year', 'sex', 'band']); m['obs_rate'] = m['count'] / m.official_mean_population
rows.append(m[['year', 'sex', 'band', 'count', 'ginc', 'gpop', 'wpp', 'obs_rate']].assign(country='Netherlands'))
# Canada PHAC CCDSS (fiscal year, published rate per 100k insured; counts randomly rounded to 5)
ca = pd.read_csv(W3 / 'hip_external/canada_cihi/phac_ccdss_hip_age65_sex_year.csv')
ca = ca.assign(sex=ca.SexName.map({'Males': 'Male', 'Females': 'Female'}), band=ca.AgeGrpName.str.replace('–', '-'),
               year=ca.S_Year, count=ca.R_Num, obs_rate=ca.Rate / 1e5)[['year', 'sex', 'band', 'count', 'obs_rate']]
m = ca.merge(gbd_bands('Canada'), on=['year', 'sex', 'band']); rows.append(m.assign(country='Canada'))
# Thailand UC (admissions / UC enrolment estimate)
th = pd.read_csv(W3 / 'hip_external/thailand_uc_2022/aligned_65plus.csv'); th = th[th.cause_id == 687]
th = th.assign(band=np.where(th.age_start >= 80, '80+', th.age_start.astype(str)), count=th.admissions, obs_rate=th.admissions / th.uc_pop_est)
th = th.groupby(['year', 'sex', 'band'], as_index=False).agg(count=('count', 'sum'), uc=('uc_pop_est', 'sum'))
th['obs_rate'] = th['count'] / th.uc
m = th.merge(gbd_bands('Thailand'), on=['year', 'sex', 'band']); rows.append(m.assign(country='Thailand'))
# Mexico SAEH public sector (coverage-varying; trend reference only)
mx = pd.read_csv(W3 / 'hip_external/mexico_saeh/clinical.csv'); mx = mx[mx.scope == 'public_sector'].rename(columns={'age': 'band', 'hospital_count': 'count'})
m = mx.merge(gbd_bands('Mexico'), on=['year', 'sex', 'band']); m['obs_rate'] = m['count'] / m.wpp; rows.append(m.assign(country='Mexico (public sector)'))
# Ecuador (short series, level only)
ec = pd.read_csv(W3 / 'hip_external/ecuador_inec/clinical.csv'); ec = ec[(ec.measure == 'hospital_count')]
ec = ec.groupby(['year', 'sex', 'age'], as_index=False).value.sum().rename(columns={'age': 'band', 'value': 'count'})
m = ec.merge(gbd_bands('Ecuador'), on=['year', 'sex', 'band']); m['obs_rate'] = m['count'] / m.wpp; rows.append(m.assign(country='Ecuador'))

A = pd.concat(rows, ignore_index=True)
A['grate'] = A.ginc / A.gpop
A.to_csv(OUT / 'hip_specific_cells.csv', index=False)

def slope(t, y):
    t = np.asarray(t, float) - np.mean(t); y = np.log(np.asarray(y, float))
    return float((t * (y - y.mean())).sum() / (t ** 2).sum())

summ = []
for c, d in A.groupby('country'):
    lvl = d[d.year.between(2015, 2019)]
    lvl_years = sorted(lvl.year.unique()) if len(lvl) else sorted(d.year.unique())[:3]
    lvl = d[d.year.isin(lvl_years)]
    # implied hospital volume ratio: GBD rate x observed denominator / observed count  (denominator-consistent)
    denom = lvl['count'] / lvl.obs_rate
    ratio = float((lvl.grate * denom).sum() / lvl['count'].sum())
    tr = d[d.year.between(2010, 2019)]
    out = dict(country=c, level_years=f'{lvl_years[0]}-{lvl_years[-1]}', gbd_to_hospital_ratio=ratio,
               mean_annual_cases=float(lvl.groupby('year')['count'].sum().mean()))
    if tr.year.nunique() >= 8:
        cells = []
        for (sx, b), x in tr.groupby(['sex', 'band']):
            x = x.sort_values('year')
            cells.append(dict(w=x['count'].mean(), so=slope(x.year, x.obs_rate), sg=slope(x.year, x.grate)))
        cells = pd.DataFrame(cells)
        out.update(trend_years=f'{tr.year.min()}-{tr.year.max()}', obs_slope=float(np.average(cells.so, weights=cells.w)),
                   gbd_slope=float(np.average(cells.sg, weights=cells.w)),
                   cell_sign_agreement=float((np.sign(cells.so) == np.sign(cells.sg)).mean()), cells=len(cells))
        out['gap'] = out['gbd_slope'] - out['obs_slope']
    summ.append(out)
Sm = pd.DataFrame(summ)
Sm.to_csv(OUT / 'hip_specific_summary.csv', index=False)
pd.set_option('display.width', 250)
print(Sm.round(4).to_string(index=False))
