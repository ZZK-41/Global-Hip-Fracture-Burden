"""KLoSA exit (post-death proxy) interviews, waves 2-8: hip fracture in a fall since the previous interview (C304 any fracture -> C305 hip).
Decedent intervals run from the last core interview to death. As for survivors, persons with a hip fracture reported by their last
core interview are excluded. Usage: python3 -I klosa_exit_intervals.py <KLoSA Raw_data directory>"""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import re, sys, glob
import numpy as np, pandas as pd, pyreadstat
RAW = Path(sys.argv[1]); HERE = paths.STAGE2
W = list(range(1, 9))
cols = ['pid', 'ragender', 'rabyear', 'rabmonth'] + [f'r{w}{v}' for w in W for v in ('iwy', 'iwm', 'iwstat')]
h, _ = pyreadstat.read_dta(str(RAW / 'H_KLoSA/H_KLoSA_e2.dta'), usecols=cols, apply_value_formats=False)
hk, _ = pyreadstat.read_dta(str(RAW / 'H_KLoSA/H_KLoSA_e2.dta'), usecols=['pid'] + [f'r{w}hipe_k' for w in W], apply_value_formats=False, user_missing=True)
for w in W: h[f'r{w}hipe_k'] = hk[f'r{w}hipe_k'].map(lambda v: 0 if v == 'f' else (v if v in (0, 1) else np.nan))
rows, audit = [], []
for w in range(2, 9):
    fs = sorted(glob.glob(str(RAW / f'wave{w}' / '*[eE]xit_e.dta'))) or sorted(glob.glob(str(RAW / f'wave{w}' / '*[eE]xit_e_CN.dta')))
    if not fs: audit.append(dict(exit_wave=w, note='no file')); continue
    try:
        x, m = pyreadstat.read_dta(fs[0], apply_value_formats=False)
    except UnicodeDecodeError:
        x, m = pyreadstat.read_dta(fs[0], apply_value_formats=False, encoding='gb18030')
    pick = lambda pat: next(c for c in x.columns if re.search(pat, c, re.I))
    x = x.rename(columns={pick(r'a010y$'): 'dy', pick(r'a010m$'): 'dm', pick(r'c304$'): 'anyfx', pick(r'c305$'): 'hipfx'})[['pid', 'dy', 'dm', 'anyfx', 'hipfx']]
    x['event'] = np.where(x.anyfx == 5, 0.0, np.where((x.anyfx == 1) & (x.hipfx == 1), 1.0, np.where((x.anyfx == 1) & (x.hipfx == 5), 0.0, np.nan)))
    d = x.merge(h, on='pid', how='left')
    t0 = pd.Series(np.nan, index=d.index); free = pd.Series(np.nan, index=d.index)
    for pw in range(1, w):                      # most recent core interview before the exit wave
        ok = d[f'r{pw}iwstat'] == 1
        t0 = t0.where(~ok, d[f'r{pw}iwy'] + (d[f'r{pw}iwm'].where(d[f'r{pw}iwm'].between(1, 12), 6.5) - 0.5) / 12)
        free = free.where(~ok, d[f'r{pw}hipe_k'])
    t1 = d.dy.where(d.dy.between(2005, 2022)) + (d.dm.where(d.dm.between(1, 12), 6.5) - 0.5) / 12
    X = pd.DataFrame(dict(wave=w, sex=d.ragender.map({1: 'Male', 2: 'Female'}), pt=t1 - t0, year_mid=(t0 + t1) / 2, event=d.event, wt=np.nan,
                          country='Republic of Korea', pid=d.pid.astype(str), survey='KLoSA exit'))
    X['age'] = X.year_mid - (d.rabyear.where(d.rabyear.between(1880, 1990)) + (d.rabmonth.where(d.rabmonth.between(1, 12), 6.5) - 0.5) / 12)
    ok = X.event.notna() & X.pt.between(1 / 24, 8) & X.age.notna() & X.sex.notna() & (free == 0)
    audit.append(dict(exit_wave=w, file=Path(fs[0]).name, exit_interviews=len(d), hip_item=int(X.event.notna().sum()), no_prior_hip=int((free == 0).sum()),
                      valid_interval=int(ok.sum()), age65=int((ok & (X.age >= 65)).sum()), events_65=int(X.event[ok & (X.age >= 65)].sum())))
    rows.append(X[ok & (X.age >= 65)])
E = pd.concat(rows, ignore_index=True)
hs, _ = pyreadstat.read_dta(str(RAW / 'H_KLoSA/H_KLoSA_e2.dta'), usecols=['pid'] + [f'r{w}agey' for w in W], apply_value_formats=False)
h = h.merge(hs, on='pid', how='left')
for a_ in audit:
    w = a_['exit_wave']
    if 'file' not in a_: continue
    dead = h[(h[f'r{w}iwstat'] == 5) & (h[f'r{w-1}iwstat'] == 1) & (h[f'r{w-1}agey'] >= 65)]
    a_['deaths_65_after_core'] = len(dead)
    a_['deaths_with_exit_interval'] = int(dead.pid.astype('int64').astype(str).isin(set(E[E.wave == w].pid)).sum())
E['band'] = pd.cut(E.age, [65, 75, 85, 200], right=False, labels=['65-74', '75-84', '85+']).astype(str)
E.to_csv(HERE / 'derived/klosa_exit_intervals.csv', index=False)
A = pd.DataFrame(audit); A.to_csv(HERE / 'results/klosa_exit_audit.csv', index=False)
print(A.to_string(index=False))
print('decedent intervals', len(E), 'events', int(E.event.sum()), 'py', round(E.pt.sum()), 'from 2010:', int(E[E.year_mid >= 2010].event.sum()), 'events')
