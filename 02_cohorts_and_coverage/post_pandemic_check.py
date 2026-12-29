"""Exploratory comparison (not pre-specified) of observed fracture hospital rates in 2020-2025 with log-linear trends
fitted to available years in 2010-2019 (Spain from 2016, the Netherlands from 2015, Thailand from 2013). Reference
rates pool available 2015-2019 counts and populations by age and sex. Finland uses the German reference profile."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

ROOT = paths.CODE
W3 = paths.NATIONAL
P1 = paths.STAGE1_IN
OUT = paths.STAGE2 / 'results'
WPP = paths.WPP

w = pd.read_csv(WPP, usecols=['Location', 'LocTypeName', 'Time', 'AgeGrpStart', 'PopMale', 'PopFemale'], low_memory=False)
w = w[(w.LocTypeName == 'Country/Area') & w.Time.between(2000, 2026) & (w.AgeGrpStart >= 65)]
w = w.melt(id_vars=['Location', 'Time', 'AgeGrpStart'], value_vars=['PopMale', 'PopFemale'], var_name='sex', value_name='pop')
w['sex'] = w.sex.map({'PopMale': 'Male', 'PopFemale': 'Female'}); w['pop'] *= 1000
w = w.rename(columns={'Location': 'country', 'Time': 'year', 'AgeGrpStart': 'a'})

def wpp_band(country, cuts, labels):
    x = w[w.country == country].copy()
    x['band'] = pd.cut(x.a, bins=cuts, labels=labels, right=False).astype(object)
    x = x[x.band.notna()]
    return x.groupby(['year', 'sex', 'band'], as_index=False)['pop'].sum()

FIVE = ([65, 70, 75, 80, 85, 90, 95, 200], ['65', '70', '75', '80', '85', '90', '95'])
series = {}
# Germany S72.0-2, Destatis
de = pd.read_csv(W3 / 'hip/raw/germany_icd_2010_to_2025.csv')
de['band'] = de.age.astype(str).str.extract(r'(\d+)')[0]
de = de.groupby(['year', 'sex', 'band'], as_index=False)['count'].sum()
series['Germany'] = de.merge(wpp_band('Germany', *FIVE), on=['year', 'sex', 'band'])
# Czechia NZIP
cz = pd.read_csv(W3 / 'hip_external/czechia_nzip_2025/national_observed_65plus_fine.csv')
cz = cz.assign(band=cz.age_start.clip(upper=95).astype(int).astype(str), count=cz.discharges).groupby(['year', 'sex', 'band'], as_index=False)['count'].sum()
series['Czechia'] = cz.merge(wpp_band('Czechia', *FIVE), on=['year', 'sex', 'band'])
# Spain RAE-CMBD (2016-2024)
es = pd.read_csv(W3 / 'hip_external/major_europe_probes/spain_exact_source_age_sex.csv')
es = es.assign(band=es.age_start.clip(upper=95).astype(int).astype(str)).groupby(['year', 'sex', 'band'], as_index=False).contacts.sum().rename(columns={'contacts': 'count'})
series['Spain'] = es.merge(wpp_band('Spain', *FIVE), on=['year', 'sex', 'band'])
# Chile DEIS 70+
cl = pd.read_csv(W3 / 'hip_external/chile/historical_extension/chile_deis_70plus_2010_to_2025.csv')
cl = cl.rename(columns={'age': 'band', 'hospital_count': 'count'})[['year', 'sex', 'band', 'count']]
series['Chile'] = cl.merge(wpp_band('Chile', [70, 80, 200], ['70-79', '80+']), on=['year', 'sex', 'band'])
# Netherlands CBS (official mean population)
nl = pd.read_csv(W3 / 'hip/rolling_01/clinical.csv'); nl = nl[nl.country == 'Netherlands']
series['Netherlands'] = nl.rename(columns={'age': 'band', 'hospital_count': 'count', 'official_mean_population': 'pop'})[['year', 'sex', 'band', 'count', 'pop']]
# Canada PHAC CCDSS (fiscal year; insured population implied by count/rate)
ca = pd.read_csv(W3 / 'hip_external/canada_cihi/phac_ccdss_hip_age65_sex_year.csv')
ca = ca.assign(sex=ca.SexName.map({'Males': 'Male', 'Females': 'Female'}), band=ca.AgeGrpName.str.replace('–', '-'), year=ca.S_Year,
               count=ca.R_Num, pop=ca.R_Num / ca.Rate * 1e5)
series['Canada'] = ca[ca.sex.notna()][['year', 'sex', 'band', 'count', 'pop']]
# Sweden persons, 3-year blocks (block midpoint)
se = pd.read_csv(W3 / 'hip_external/independent_holdout/sweden_observed_counts.csv')
sp = wpp_band('Sweden', [65, 80, 200], ['65-79', '80+'])
rows = []
for _, r in se.iterrows():
    pp = sp[(sp.year.between(r.first_year, r.last_year)) & (sp.sex == r.sex) & (sp.band == r.age)]['pop'].mean()
    rows.append(dict(year=int((r.first_year + r.last_year) / 2), sex=r.sex, band=r.age, count=r.persons_per_year, pop=pp))
series['Sweden (3-yr blocks)'] = pd.DataFrame(rows)
# Finland any-position S72, 65+ by sex: crude 65+ only -> age structure handled by external 5-yr profile (Germany 2015-2019)
fi = pd.read_csv(W3 / 'hip_external/finland_thl_699_scoped.csv'); fi = fi[fi.sex.isin(['female', 'male'])]
fi = fi.assign(sex=fi.sex.str.title(), band='65+', count=fi.hospital_count)[['year', 'sex', 'band', 'count']]
ref = series['Germany'].query('2015<=year<=2019').groupby(['sex', 'band'])[['count', 'pop']].sum(); ref['r'] = ref['count'] / ref['pop']
fw = wpp_band('Finland', *FIVE).merge(ref.r.reset_index(), on=['sex', 'band'])
fw['exp_ref'] = fw['pop'] * fw.r
fpop = fw.groupby(['year', 'sex'], as_index=False).agg(pop=('pop', 'sum'), exp_ref=('exp_ref', 'sum'))
series['Finland (any S72, 65+)'] = fi.merge(fpop, on=['year', 'sex'])
# Mexico public sector (coverage changes 2020: INSABI) and Thailand UC: secondary
mx = pd.read_csv(W3 / 'hip_external/mexico_saeh/clinical.csv'); mx = mx[mx.scope == 'public_sector'].rename(columns={'age': 'band', 'hospital_count': 'count'})
bands = sorted(mx.band.unique()); 
th = pd.read_csv(W3 / 'hip_external/thailand_uc_2022/aligned_65plus.csv'); th = th[th.cause_id == 687]
th = th.assign(band=np.where(th.age_start >= 80, '80+', th.age_start.astype(str))).groupby(['year', 'sex', 'band'], as_index=False).agg(count=('admissions', 'sum'), pop=('uc_pop_est', 'sum'))
series['Thailand (UC)'] = th

def mexico_pop():
    lo = {b: int(str(b).split('-')[0].replace('+', '')) for b in bands}
    cuts = sorted(lo.values()) + [200]
    labs = [b for b, _ in sorted(lo.items(), key=lambda kv: kv[1])]
    return wpp_band('Mexico', cuts, labs)
series['Mexico (public sector)'] = mx[['year', 'sex', 'band', 'count']].merge(mexico_pop(), on=['year', 'sex', 'band'])

def oe(d, pre=(2010, 2019), refyrs=(2015, 2019)):
    d = d.copy()
    if 'exp_ref' not in d:
        rr = d[d.year.between(*refyrs)].groupby(['sex', 'band'])[['count', 'pop']].sum()
        rr['r'] = rr['count'] / rr['pop']
        d = d.merge(rr.r.reset_index(), on=['sex', 'band']); d['exp_ref'] = d['pop'] * d.r
    t = d.groupby('year', as_index=False)[['count', 'exp_ref']].sum()
    t['sr'] = t['count'] / t.exp_ref
    fit = t[t.year.between(*pre)]
    x, y = fit.year.values - 2015.0, np.log(fit.sr.values)
    n = len(x); X = np.c_[np.ones(n), x]; beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta; s2 = (resid ** 2).sum() / (n - 2); XtXi = np.linalg.inv(X.T @ X)
    out = []
    for _, r in t[t.year >= 2020].iterrows():
        x0 = np.array([1, r.year - 2015.0]); yhat = x0 @ beta
        se_pred = np.sqrt(s2 * (1 + x0 @ XtXi @ x0)); q = stats.t.ppf(0.975, n - 2)
        lo_, hi_ = np.exp(np.log(r.sr) - yhat - q * se_pred), np.exp(np.log(r.sr) - yhat + q * se_pred)
        out.append(dict(year=int(r.year), obs=float(r['count']), oe=float(np.exp(np.log(r.sr) - yhat)), lo=float(lo_), hi=float(hi_),
                        log_oe=float(np.log(r.sr) - yhat), se=float(se_pred), vs2019=float(r.sr / t.loc[t.year == 2019, 'sr'].iloc[0]) if (t.year == 2019).any() else np.nan))
    return dict(pre_slope=float(beta[1]), pre_n=n, resid_sd=float(np.sqrt(s2)), first=int(fit.year.min())), pd.DataFrame(out)

pd.concat([d.assign(country=c) for c, d in series.items()], ignore_index=True).to_csv(paths.STAGE2 / 'derived/national_cells.csv', index=False)
res, summ = [], []
for c, d in series.items():
    pre = (2016, 2019) if c == 'Spain' else ((2015, 2019) if c == 'Netherlands' else ((2013, 2019) if c.startswith('Thailand') else (2010, 2019)))
    info, o = oe(d, pre=pre)
    o['country'] = c; res.append(o)
    summ.append(dict(country=c, pre=f'{info["first"]}-{pre[1]}', pre_slope_pct=100 * (np.exp(info['pre_slope']) - 1), resid_sd=info['resid_sd'],
                     **{f'OE_{int(r.year)}': f'{r.oe:.3f} ({r.lo:.3f}-{r.hi:.3f})' for _, r in o.iterrows()},
                     **{f'vs2019_{int(r.year)}': round(r.vs2019, 3) for _, r in o.iterrows()}))
R = pd.concat(res); R.to_csv(OUT / 'post_pandemic_national_oe.csv', index=False)
S = pd.DataFrame(summ)
pd.set_option('display.width', 400); pd.set_option('display.max_columns', 40)
print(S[['country', 'pre', 'pre_slope_pct', 'resid_sd'] + [c for c in S.columns if c.startswith('OE_')]].to_string(index=False))
print()
print(S[['country'] + [c for c in S.columns if c.startswith('vs2019_')]].to_string(index=False))

# random-effects pooling by year (main national set; Mexico public sector, Thailand and Sweden excluded)
MAIN = ['Germany', 'Czechia', 'Spain', 'Chile', 'Netherlands', 'Canada', 'Finland (any S72, 65+)']
def dl(y, v):
    wts = 1 / v; mu = (wts * y).sum() / wts.sum(); Q = (wts * (y - mu) ** 2).sum(); k = len(y)
    tau2 = max(0, (Q - (k - 1)) / (wts.sum() - (wts ** 2).sum() / wts.sum())) if k > 1 else 0
    ws = 1 / (v + tau2); m = (ws * y).sum() / ws.sum(); se = np.sqrt(1 / ws.sum())
    return np.exp(m), np.exp(m - 1.96 * se), np.exp(m + 1.96 * se), k, tau2
print('\npooled O/E (DerSimonian-Laird, national main set):')
for yr in range(2020, 2026):
    z = R[(R.year == yr) & R.country.isin(MAIN)]
    if len(z): print(yr, [round(v, 3) if isinstance(v, float) else v for v in dl(z.log_oe.values, z.se.values ** 2)], sorted(z.country))

pool_rows = []
for yr in range(2020, 2026):
    z = R[(R.year == yr) & R.country.isin(MAIN)]
    if len(z):
        m, lo, hi, k, t2 = dl(z.log_oe.values, z.se.values ** 2)
        pool_rows.append(dict(year=yr, pooled_oe=m, lo=lo, hi=hi, k=k, tau2=t2, countries=';'.join(sorted(z.country))))
pd.DataFrame(pool_rows).to_csv(OUT / 'post_pandemic_national_pooled.csv', index=False)
