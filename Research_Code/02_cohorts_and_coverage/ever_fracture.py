"""Plausibility (post hoc): share of community respondents reporting EVER having had a hip fracture at their first interview
(SHARE r#hipe, ELSA r#hipe) vs the cumulative probability implied by GBD 2023 rates from age 50 (period rates of the interview year,
clipped to 2010-2023). GBD cumulative risk = 1 - exp(-sum of annual rates from 50 to current age); survivor bias bound: fractured persons
reported as the relative survival of fractured vs never-fractured people that would be needed to reconcile the two figures."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys
from pathlib import Path
import numpy as np, pandas as pd, pyreadstat
HERE = paths.STAGE2
B = Path(sys.argv[1])
sys.path.insert(0, str(Path(__file__).resolve().parent))
import survey_lib as sl
AGE = {15: 50, 16: 55, 17: 60, 18: 65, 19: 70, 20: 75, 30: 80, 31: 85, 32: 90, 235: 95}
G = pd.read_csv(sl.H1); G = G[(G.cause_id == 687) & G.age_id.isin(AGE) & G.sex_name.isin(['Female', 'Male']) & (G.metric_name == 'Rate')]
G = G.assign(a5=G.age_id.map(AGE), r=G.val / 1e5)
piv = G.pivot_table(index=['location_name', 'year', 'sex_name'], columns='a5', values='r')
AGES = np.arange(50, 110)
CUM = np.concatenate([np.zeros((len(piv), 1)), np.cumsum(piv[np.minimum(AGES // 5 * 5, 95)].values, axis=1)], axis=1)
def cumrisk(country, year, sex, age):
    """1 - exp(-sum of GBD annual rates over single ages 50 .. age-1), period rates of the given (clipped) year."""
    idx = piv.index.get_indexer(pd.MultiIndex.from_arrays([np.asarray(country), np.clip(np.asarray(year, float).astype(int), 2010, 2023), np.asarray(sex)]))
    k = np.clip(np.asarray(age, float).astype(int) - 50, 0, len(AGES))
    return np.where(idx >= 0, 1 - np.exp(-CUM[np.maximum(idx, 0), k]), np.nan)
rows = []
f = paths.COHORTS['SHARE'] / 'H_SHARE_f2.dta'
W = [1, 2, 4, 5, 6, 7, 8]
cols = ['mergeid', 'isocountry', 'ragender'] + [f'r{w}{v}' for w in W for v in ('hipe', 'agey', 'iwstat', 'iwy')]
d, _ = pyreadstat.read_dta(str(f), usecols=cols, apply_value_formats=False)
NUM = {40: 'Austria', 56: 'Belgium', 756: 'Switzerland', 203: 'Czechia', 276: 'Germany', 208: 'Denmark', 233: 'Estonia', 724: 'Spain', 250: 'France',
       300: 'Greece', 191: 'Croatia', 348: 'Hungary', 376: 'Israel', 380: 'Italy', 442: 'Luxembourg', 528: 'Netherlands', 616: 'Poland', 620: 'Portugal',
       752: 'Sweden', 705: 'Slovenia'}
first = pd.Series(np.nan, index=d.index)
for w in W:      # first interview with a valid ever-report
    ok = first.isna() & (d[f'r{w}iwstat'] == 1) & d[f'r{w}hipe'].isin([0, 1])
    for v in ('hipe', 'agey', 'iwy'):
        d.loc[ok, f'f_{v}'] = d.loc[ok, f'r{w}{v}']
    first = first.where(~ok, w)
S = pd.DataFrame({'survey': 'SHARE', 'country': d.isocountry.map(NUM), 'sex': d.ragender.map({1: 'Male', 2: 'Female'}), 'age': d.f_agey, 'year': d.f_iwy, 'ever': d.f_hipe})
f = paths.COHORTS['ELSA'] / 'h_elsa_g3.dta'
W = list(range(1, 10))
cols = ['idauniq', 'ragender'] + [f'r{w}{v}' for w in W for v in ('hipe', 'agey', 'iwstat', 'iwindy')]
e, _ = pyreadstat.read_dta(str(f), usecols=cols, apply_value_formats=False)
first = pd.Series(np.nan, index=e.index)
for w in W:
    ok = first.isna() & (e[f'r{w}iwstat'] == 1) & e[f'r{w}hipe'].isin([0, 1])
    for v, src in (('hipe', 'hipe'), ('agey', 'agey'), ('iwy', 'iwindy')):
        e.loc[ok, f'f_{v}'] = e.loc[ok, f'r{w}{src}']
    first = first.where(~ok, w)
E = pd.DataFrame({'survey': 'ELSA', 'country': 'United Kingdom', 'sex': e.ragender.map({1: 'Male', 2: 'Female'}), 'age': e.f_agey, 'year': e.f_iwy, 'ever': e.f_hipe})
X = pd.concat([S, E]).dropna()
X = X[X.age.between(70, 99)].copy()
X['band'] = pd.cut(X.age, [70, 75, 80, 85, 90, 100], right=False, labels=['70-74', '75-79', '80-84', '85-89', '90+']).astype(str)
X['gbd_cum'] = cumrisk(X.country.values, X.year.values, X.sex.values, X.age.values)
X = X.dropna(subset=['gbd_cum'])
T = X.groupby(['survey', 'sex', 'band']).agg(n=('ever', 'size'), ever_pct=('ever', lambda s: 100 * s.mean()), gbd_implied_pct=('gbd_cum', lambda s: 100 * s.mean())).reset_index()
# survivor-bias bound: if fractured persons die at hazard ratio 2 for ~half the time since fracture, observed prevalence among survivors
# understates cumulative incidence by at most ~1/0.6; report the corrected observed value
T['gbd_over_observed'] = T.gbd_implied_pct / T.ever_pct
# relative survival of fractured vs never-fractured people that would reconcile the two figures if differential survival were the only reason
p_, c_ = T.ever_pct / 100, T.gbd_implied_pct / 100
T['required_relative_survival'] = (p_ / (1 - p_)) / (c_ / (1 - c_))
T.to_csv(HERE / 'results/ever_hip_fracture_vs_gbd.csv', index=False)
pd.set_option('display.width', 250)
print(T.round(1).to_string(index=False))
