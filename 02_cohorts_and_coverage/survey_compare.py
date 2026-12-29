"""Exploratory: self-reported incident hip fracture in harmonised ageing surveys vs GBD 2023 and hospital (Eurostat S72) rates.
Helpers (GBD/hospital reference rates, interval loader, person-cluster bootstrap O/E) are in survey_lib.py."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from survey_lib import *          # noqa: F401,F403  (g, h, load, oe, HERE, np, pd)
specs = [('HRS', 'hrs', None, 'United States', 'hip fracture since last interview'),
         ('ELSA', 'elsa', None, 'England', 'hip fracture since last interview (60+, no proxies)'),
         ('SHARE', 'share', None, '20 European countries + Israel', 'hip fracture since last interview'),
         ('KLoSA', 'klosa', None, 'Korea', 'new report of ever hip fracture due to a fall'),
         ('MHAS', 'mhas', 'hip', 'Mexico', 'hip fracture in last 2 years (wave 5)'),
         ('MHAS', 'mhas', 'any_bone', 'Mexico', 'any fracture incl. hip, last 2 years (waves 3-5)'),
         ('CHARLS', 'charls', None, 'China', 'hip fracture since last interview'),
         ('LASI', 'lasi', 'any_bone', 'India', 'any bone/joint fracture, last 2 years'),
         ('LASI', 'lasi', 'hip_surgery', 'India', 'hip surgery (any cause), last 2 years')]
rows = []
for lab, name, kind, setting, item in specs:
    X = load(name, kind)
    r = dict(survey=lab, setting=setting, item=item, years=f'{X.year.min()}-{X.year.max()}', persons=X.pid.nunique(), events=int(X.event.sum()),
             py=round(X.pt.sum()), crude_per_1000py=1000 * X.event.sum() / X.pt.sum())
    a = oe(X, 'Eg'); r.update(OE_gbd=a['OE'], OE_gbd_lo=a['lo'], OE_gbd_hi=a['hi'])
    X10 = X[X.year_mid >= 2010]
    a10 = oe(X10, 'Eg'); r.update(OE_gbd_2010on=a10['OE'], OE_gbd_2010on_lo=a10['lo'], OE_gbd_2010on_hi=a10['hi'], events_2010on=int(X10.event.sum()),
                                  py_2010on=round(X10.pt.sum()), persons_2010on=X10.pid.nunique())
    if X10.Eh.notna().mean() > 0.5:
        b10 = oe(X10, 'Eh'); r.update(OE_hosp_2010on=b10['OE'], OE_hosp_2010on_lo=b10['lo'], OE_hosp_2010on_hi=b10['hi'], hosp_cover_2010on=X10.Eh.notna().mean(),
                                      hosp_countries_2010on=X10.dropna(subset=['Eh']).country.nunique())
    aw = oe(X, 'Eg', B=300, weighted=True); r.update(OE_gbd_weighted=aw['OE'])
    if X.Eh.notna().mean() > 0.5:
        b = oe(X, 'Eh'); r.update(OE_hosp=b['OE'], OE_hosp_lo=b['lo'], OE_hosp_hi=b['hi'], hosp_cover=X.Eh.notna().mean())
        r['OE_gbd_same_rows'] = oe(X.dropna(subset=['Eh']), 'Eg', B=200)['OE']
    rows.append(r)
pool = []
for lab, name in [('HRS', 'hrs'), ('ELSA', 'elsa'), ('SHARE', 'share'), ('KLoSA', 'klosa')]:
    Xp = load(name); Xp = Xp[Xp.year_mid >= 2010].copy(); Xp['pid'] = lab + '_' + Xp.pid.astype(str); pool.append(Xp)
Xp = pd.concat(pool, ignore_index=True); ap = oe(Xp, 'Eg')
rows.append(dict(survey='Pooled (HRS, ELSA, SHARE, KLoSA)', setting='USA, England, 20 SHARE countries, Korea', item='incident hip fracture, intervals from 2010',
                 years=f'{Xp.year.min()}-{Xp.year.max()}', persons=Xp.pid.nunique(), events=int(Xp.event.sum()), py=round(Xp.pt.sum()),
                 crude_per_1000py=1000 * Xp.event.sum() / Xp.pt.sum(), OE_gbd_2010on=ap['OE'], OE_gbd_2010on_lo=ap['lo'], OE_gbd_2010on_hi=ap['hi'],
                 events_2010on=int(Xp.event.sum()), py_2010on=round(Xp.pt.sum()), persons_2010on=Xp.pid.nunique()))
R = pd.DataFrame(rows)
R['gbd_over_survey'] = 1 / R.OE_gbd
R.to_csv(HERE / 'results/survey_vs_gbd_hospital.csv', index=False)
pd.set_option('display.width', 300); pd.set_option('display.max_columns', 30)
print(R.round(3).to_string(index=False))

# SHARE by country from 2010. The >=40-event threshold is applied in country_concordance.py.
S = load('share'); S = S[S.year_mid >= 2010]; out = []   # same period as the headline (intervals from 2010)
for c, X in S.groupby('country'):
    a = oe(X, 'Eg', B=500); b = oe(X, 'Eh', B=500) if X.Eh.notna().mean() > 0.8 else dict(OE=np.nan, lo=np.nan, hi=np.nan)
    out.append(dict(country=c, events=int(X.event.sum()), py=round(X.pt.sum()), OE_gbd=a['OE'], OE_gbd_lo=a['lo'], OE_gbd_hi=a['hi'],
                    OE_hosp=b['OE'], OE_hosp_lo=b['lo'], OE_hosp_hi=b['hi']))
C = pd.DataFrame(out); C.to_csv(HERE / 'results/share_by_country.csv', index=False)
print(C.round(3).to_string(index=False))

# ---- trend: does survey incidence follow GBD's within-country trend? Poisson GLM with offset log(person-years x 2015-19 GBD cell rate)
import statsmodels.api as sm
tr = []
for lab, name, kind in [('HRS', 'hrs', None), ('ELSA', 'elsa', None), ('SHARE', 'share', None), ('KLoSA', 'klosa', None), ('CHARLS', 'charls', None), ('MHAS (any fracture)', 'mhas', 'any_bone')]:
    X = load(name, kind)
    X = X[X.year_mid.between(2010, 2023)].dropna(subset=['Eg'])
    ref = g[g.year.between(2015, 2019)].groupby(['country', 'sex', 'a5']).g_rate.mean().rename('g_ref').reset_index()
    X = X.merge(ref, on=['country', 'sex', 'a5'], how='left')
    t = (X.year_mid - 2015) / 10
    Xm = pd.DataFrame({'const': 1.0, 't': t})
    if X.country.nunique() > 1:
        Xm = pd.concat([Xm, pd.get_dummies(X.country, drop_first=True, dtype=float).set_index(X.index)], axis=1)
    # (a) survey trend vs constant 2015-19 GBD rate (absolute survey trend, age-sex standardised by GBD age pattern)
    fa = sm.GLM(X.event, Xm, family=sm.families.Poisson(), offset=np.log(X.pt * X.g_ref)).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(X.pid)[0]})
    # (b) survey vs GBD's own year-specific rates: slope 0 means survey follows GBD's trend
    fb = sm.GLM(X.event, Xm, family=sm.families.Poisson(), offset=np.log(X.Eg)).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(X.pid)[0]})
    # GBD's own trend over the same person-time
    # GBD's own trend over the same person-time, weighted by expected events (Poisson GLM on expected counts), so that the survey trend
    # minus the GBD trend is close to the direct survey-vs-GBD slope (b)
    gb = sm.GLM(X.Eg, Xm, family=sm.families.Poisson(), offset=np.log(X.pt * X.g_ref)).fit().params.t
    pct = lambda b: 100 * (np.exp(b / 10) - 1)
    tr.append(dict(survey=lab, years=f'{int(X.year_mid.min())}-{int(X.year_mid.max())}', events=int(X.event.sum()),
                   survey_trend_pct_yr=pct(fa.params.t), lo=pct(fa.conf_int().loc['t', 0]), hi=pct(fa.conf_int().loc['t', 1]),
                   gbd_trend_pct_yr=pct(gb), survey_minus_gbd_pct_yr=pct(fb.params.t), d_lo=pct(fb.conf_int().loc['t', 0]), d_hi=pct(fb.conf_int().loc['t', 1])))
T = pd.DataFrame(tr); T.to_csv(HERE / 'results/survey_trend_vs_gbd.csv', index=False)
print('\n### survey trend vs GBD trend (% per year; age-sex-country adjusted via GBD 2015-19 cell rates)')
print(T.round(2).to_string(index=False))
