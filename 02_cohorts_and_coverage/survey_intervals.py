"""Build survey intervals at ages 65+ at the midpoint. MHAS and LASI use 2-year recall windows and include ancillary
fracture or surgery outcomes. Other surveys use intervals between interviews.
Common output: survey, country, sex, age, year_mid, pt (years), event (0/1), wt. Usage: survey_intervals.py <survey> <base_dir>
The second argument is required by the command line. Cohort files are located through paths.COHORTS."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys, re
from pathlib import Path
import numpy as np, pandas as pd, pyreadstat
HERE = paths.STAGE2
which, B = sys.argv[1], Path(sys.argv[2])

def read(path, cols):
    _, m = pyreadstat.read_dta(str(path), metadataonly=True)
    use = [c for c in cols if c in m.column_names]
    missing = sorted(set(cols) - set(use))
    d, _ = pyreadstat.read_dta(str(path), usecols=use, apply_value_formats=False)
    return d, missing

def ym(y, m):
    return y + (m.fillna(6) - 0.5) / 12

def build(d, waves, ev, iwy, iwm, age, stat, wt=None, sex='ragender', country=None, prev_ok=None, pid=None):
    rows = []
    for i, w in enumerate(waves[1:], start=1):
        if ev(w) not in d: continue
        t_prev = pd.Series(np.nan, index=d.index)
        for pw in waves[:i]:
            ok = (d[stat(pw)] == 1) & d[iwy(pw)].notna()
            t_prev = t_prev.where(~ok, ym(d[iwy(pw)], d[iwm(pw)]))
        t_cur = ym(d[iwy(w)], d[iwm(w)])
        pt = t_cur - t_prev
        e = d[ev(w)]
        sel = (d[stat(w)] == 1) & e.isin([0, 1]) & pt.between(0.5, 8)
        if prev_ok is not None: sel &= prev_ok(w)
        rows.append(pd.DataFrame({'wave': w, 'sex': d[sex].map({1: 'Male', 2: 'Female'}), 'age': d[age(w)] - pt / 2,
                                  'year_mid': (t_cur + t_prev) / 2, 'pt': pt, 'event': e,
                                  'wt': d[wt(w)] if wt else np.nan, 'country': d[country] if country in d.columns else country,
                                  'pid': d[pid].astype(str) if pid else np.arange(len(d)).astype(str)})[sel])
    return pd.concat(rows)

if which == 'ELSA':
    f = paths.COHORTS['ELSA'] / 'h_elsa_g3.dta'
    W = list(range(1, 10))
    cols = ['idauniq', 'ragender'] + [f'r{w}{v}' for w in W for v in ('iwindy', 'iwindm', 'agey', 'iwstat', 'cwtresp', 'hips')]
    d, miss = read(f, cols); print('missing', miss[:10])
    X = build(d, W, lambda w: f'r{w}hips', lambda w: f'r{w}iwindy', lambda w: f'r{w}iwindm', lambda w: f'r{w}agey', lambda w: f'r{w}iwstat',
              wt=lambda w: f'r{w}cwtresp', country='United Kingdom', pid='idauniq')
elif which == 'HRS':
    R = paths.COHORTS['HRS']
    fat = {8: ('k', '2006 RAND HRS Fat File/h06f4a.dta'), 9: ('l', '2008 RAND HRS Fat File/h08f3a.dta'), 10: ('m', '2010 RAND HRS Fat File/hd10f6a.dta'),
           11: ('n', '2012 RAND HRS Fat File/h12f3a.dta'), 12: ('o', '2014 RAND HRS Fat File/h14f2b.dta'), 13: ('p', '2016 RAND HRS Fat File/h16f2c.dta'),
           14: ('q', '2018 RAND HRS Fat File/h18f2b.dta'), 15: ('r', '2020 RAND HRS Fat File/h20f1a.dta')}
    W = list(range(7, 16))
    cols = ['hhidpn', 'ragender'] + [f'r{w}{v}' for w in W for v in ('iwendy', 'iwendm', 'agey_e', 'iwstat', 'wtresp')]
    d, miss = read(R / 'RAND HRS Longitudinal File 2020/randhrs1992_2020v2.dta', cols); print('missing', miss[:10])
    for w, (p, fn) in fat.items():
        x, _ = read(R / fn, ['hhid', 'pn', f'{p}c082', f'{p}z110'])
        x['hhidpn'] = x.hhid.astype(int) * 1000 + x.pn.astype(int)
        x[f'hip{w}'] = x[f'{p}c082'].map({1: 1, 5: 0})
        x[f'pre{w}'] = x[f'{p}z110']
        d = d.merge(x[['hhidpn', f'hip{w}', f'pre{w}']], on='hhidpn', how='left')
        print(w, 'fat rows', len(x), 'c082 yes', int((x[f'{p}c082'] == 1).sum()))
    X = build(d, W, lambda w: f'hip{w}', lambda w: f'r{w}iwendy', lambda w: f'r{w}iwendm', lambda w: f'r{w}agey_e', lambda w: f'r{w}iwstat',
              wt=lambda w: f'r{w}wtresp', country='United States of America', prev_ok=lambda w: d[f'pre{w}'].notna(), pid='hhidpn')
elif which == 'SHARE':
    f = paths.COHORTS['SHARE'] / 'H_SHARE_f2.dta'
    W = [1, 2, 4, 5, 6, 7, 8]
    cols = ['mergeid', 'isocountry', 'ragender'] + [f'r{w}{v}' for w in W for v in ('iwy', 'iwm', 'agey', 'iwstat', 'wtresp')] + [f'r{w}hip' for w in W[1:]]
    d, miss = read(f, cols); print('missing', miss[:10])
    NUM = {40: 'Austria', 56: 'Belgium', 100: 'Bulgaria', 756: 'Switzerland', 196: 'Cyprus', 203: 'Czechia', 276: 'Germany', 208: 'Denmark',
           233: 'Estonia', 724: 'Spain', 246: 'Finland', 250: 'France', 300: 'Greece', 191: 'Croatia', 348: 'Hungary', 372: 'Ireland',
           376: 'Israel', 380: 'Italy', 440: 'Lithuania', 442: 'Luxembourg', 428: 'Latvia', 470: 'Malta', 528: 'Netherlands', 616: 'Poland',
           620: 'Portugal', 642: 'Romania', 752: 'Sweden', 705: 'Slovenia', 703: 'Slovakia'}
    d['cname'] = d.isocountry.map(NUM)
    X = build(d, W, lambda w: f'r{w}hip', lambda w: f'r{w}iwy', lambda w: f'r{w}iwm', lambda w: f'r{w}agey', lambda w: f'r{w}iwstat',
              wt=lambda w: f'r{w}wtresp', country='cname', pid='mergeid')
elif which == 'KLoSA':
    f = paths.COHORTS['KLoSA'] / 'H_KLoSA/H_KLoSA_e2.dta'
    W = list(range(1, 9))
    cols = ['pid', 'ragender'] + [f'r{w}{v}' for w in W for v in ('iwy', 'iwm', 'agey', 'iwstat', 'wtresp')]
    d, miss = read(f, cols); print('missing', miss[:10])
    hk, _ = pyreadstat.read_dta(str(f), usecols=[f'r{w}hipe_k' for w in W], apply_value_formats=False, user_missing=True)
    for w in W:
        d[f'r{w}hipe_k'] = hk[f'r{w}hipe_k'].map(lambda v: 0 if v == 'f' else (v if v in (0, 1) else np.nan))
        print('KLoSA wave', w, d[f'r{w}hipe_k'].value_counts(dropna=False).to_dict())
    for i, w in enumerate(W[1:], start=1):   # incident = ever(w)=1 and ever at last interview with a valid fracture history = 0
        last = pd.Series(np.nan, index=d.index)
        for pw in W[:i]:
            ok = (d[f'r{pw}iwstat'] == 1) & d[f'r{pw}hipe_k'].isin([0, 1])
            last = last.where(~ok, d[f'r{pw}hipe_k'])
        d[f'inc{w}'] = np.where((last == 0) & d[f'r{w}hipe_k'].isin([0, 1]), d[f'r{w}hipe_k'], np.nan)
    X = build(d, W, lambda w: f'inc{w}', lambda w: f'r{w}iwy', lambda w: f'r{w}iwm', lambda w: f'r{w}agey', lambda w: f'r{w}iwstat',
              wt=lambda w: f'r{w}wtresp', country='Republic of Korea', pid='pid')
elif which == 'MHAS':
    f = paths.COHORTS['MHAS'] / 'H_MHAS_c2.dta'
    cols = ['unhhidnp', 'ragender', 'r5hip', 'r5agey', 'r5iwstat', 'r5wtresp', 'r5iwy', 'r5iwm', 'r3hip_m', 'r4hip_m', 'r5hip_m', 'r3agey', 'r4agey', 'r3iwstat', 'r4iwstat', 'r3iwy', 'r4iwy']
    d, miss = read(f, cols); print('missing', miss)
    rows = []
    for w, ev, kind in [(5, 'r5hip', 'hip'), (3, 'r3hip_m', 'any_bone'), (4, 'r4hip_m', 'any_bone'), (5, 'r5hip_m', 'any_bone')]:
        sel = (d[f'r{w}iwstat'] == 1) & d[ev].isin([0, 1])
        rows.append(pd.DataFrame({'wave': w, 'kind': kind, 'sex': d.ragender.map({1: 'Male', 2: 'Female'}), 'age': d[f'r{w}agey'] - 1,
                                  'year_mid': d[f'r{w}iwy'] - 1, 'pt': 2.0, 'event': d[ev], 'wt': d.get(f'r{w}wtresp'), 'country': 'Mexico',
                                  'pid': d.unhhidnp.astype(str)})[sel])
    X = pd.concat(rows)
elif which == 'CHARLS':
    C = paths.COHORTS['CHARLS']
    W = [1, 2, 3, 4]
    cols = ['ID', 'ragender'] + [f'r{w}{v}' for w in W for v in ('iwy', 'iwm', 'agey', 'iwstat', 'wtresp')]
    d, miss = read(C / 'Harmonized_CHARLS_D/H_CHARLS_D_Data.dta', cols); print('missing', miss)
    for w, fn, var in [(2, '2013charls/Health_Status_and_Functioning.dta', 'da025'), (3, '2015charls/Health_Status_and_Functioning.dta', 'da025'),
                       (4, '2018charls/Health_Status_and_Functioning.dta', 'da025_w4')]:
        x, _ = read(C / fn, ['ID', var]); x[f'hip{w}'] = x[var].map({1: 1, 2: 0})
        m = d.merge(x[['ID', f'hip{w}']], on='ID', how='left', indicator=True)
        print(w, 'raw rows', len(x), 'matched', int((m._merge == 'both').sum()), 'yes', int((x[var] == 1).sum()))
        d = m.drop(columns='_merge')
    X = build(d, W, lambda w: f'hip{w}', lambda w: f'r{w}iwy', lambda w: f'r{w}iwm', lambda w: f'r{w}agey', lambda w: f'r{w}iwstat',
              wt=lambda w: f'r{w}wtresp', country='China', pid='ID')
elif which == 'LASI':
    L = paths.COHORTS['LASI']
    h, miss = read(L / 'Harmonized LASI (A.3)/H_LASI_a3.dta', ['prim_key', 'ragender', 'r1agey', 'r1iwstat', 'r1wtresp', 'r1iwy', 'r1iwm']); print('missing', miss)
    x, _ = read(L / 'LASI Wave 1 (Version B) Data/lasi_w1b_ind_bm.dta', ['prim_key', 'ht104', 'ht105', 'ht105as3', 'ht105as7'])
    d = h.merge(x, on='prim_key', how='inner'); print('merged', len(d), 'of', len(h), len(x))
    rows = []
    for ev, kind in [('ht104', 'any_bone'), ('ht105as3', 'hip_surgery')]:
        e = d[ev].map({1: 1, 2: 0, 0: 0})
        if kind == 'hip_surgery':
            e = np.where(d.ht105 == 2, 0, e)   # no bone/joint surgery -> 0
        rows.append(pd.DataFrame({'wave': 1, 'kind': kind, 'sex': d.ragender.map({1: 'Male', 2: 'Female'}), 'age': d.r1agey - 1,
                                  'year_mid': d.r1iwy - 1, 'pt': 2.0, 'event': e, 'wt': d.r1wtresp, 'country': 'India', 'pid': d.prim_key.astype(str)}))
    X = pd.concat(rows); X = X[X.event.isin([0, 1]) & X.age.notna()]
X = X[X.age >= 65].copy()
X['survey'] = which
X['band'] = np.where(X.age < 75, '65-74', np.where(X.age < 85, '75-84', '85+'))
X.to_csv(HERE / f'derived/{which.lower()}_intervals.csv', index=False)
grp = ['kind'] if 'kind' in X else []
print(which, 'intervals', len(X), 'events', int(X.event.sum()), 'py', round(X.pt.sum()))
print(X.groupby(grp + ['wave']).agg(n=('event', 'size'), ev=('event', 'sum'), py=('pt', 'sum'), ymid=('year_mid', 'median')).round(1).to_string())
