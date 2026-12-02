"""HRS exit (proxy, post-death) interviews 2010-2020: hip fracture between the last core interview and death (item C082,
'Did he/she fracture his/her hip since [previous wave interview]?'). Builds decedent person-intervals in the same layout as
derived/hrs_intervals.csv so survivors and decedents together cover the follow-up of the cohort. As for survivors, the
previous-wave hip status (Z110) must be known, so the item was asked as 'since the previous interview'.
Usage: python3 -I hrs_exit_intervals.py <HRS Raw_data directory>"""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import re, sys
import numpy as np, pandas as pd
RAW = Path(sys.argv[1]); HERE = paths.STAGE2
PFX = {'10': 'W', '12': 'X', '14': 'Y', '16': 'Z', '18': 'XQ', '20': 'XR'}

def read(yy, sect, want):
    base = RAW / f'20{yy} HRS' / f'20{yy} HRS Exit'
    spec = {}
    for line in open(base / f'x{yy}sta' / f'X{yy}{sect}.dct', encoding='latin-1'):
        m = re.match(r'\s*_column\((\d+)\)\s+\S+\s+(\S+)\s+%(\d+)', line)
        if m: spec[m.group(2)] = (int(m.group(1)) - 1, int(m.group(1)) - 1 + int(m.group(3)))
    names = ['HHID', 'PN'] + want
    d = pd.read_fwf(base / f'x{yy}da' / f'X{yy}{sect}.da', colspecs=[spec[n] for n in names], names=names, dtype=str, header=None)
    for v in want: d[v] = pd.to_numeric(d[v], errors='coerce')
    return d

rows, audit = [], []
for yy, p in PFX.items():
    a = read(yy, 'A_R', [p + 'A121', p + 'A123', p + 'A009'])
    c = read(yy, 'C_R', [p + 'C082'])
    r = read(yy, 'PR_R', [p + 'Z092', p + 'Z093', p + 'X004', p + 'X067_R', p + 'X060_R', p + 'Z110'])
    d = a.merge(c, on=['HHID', 'PN'], how='outer').merge(r, on=['HHID', 'PN'], how='left')
    n0 = len(d)
    ev = d[p + 'C082'].map({1: 1.0, 5: 0.0})
    dm = d[p + 'A121'].where(d[p + 'A121'].between(1, 12), 6.5); dy = d[p + 'A123'].where(d[p + 'A123'].between(2000, 2023))
    pm = d[p + 'Z092'].where(d[p + 'Z092'].between(1, 12), 6.5); py_ = d[p + 'Z093'].where(d[p + 'Z093'].between(1990, 2022))
    bm = d[p + 'X004'].where(d[p + 'X004'].between(1, 12), 6.5); by = d[p + 'X067_R'].where(d[p + 'X067_R'].between(1880, 1990))
    t1 = dy + (dm - 0.5) / 12; t0 = py_ + (pm - 0.5) / 12
    X = pd.DataFrame(dict(wave=(2000 + int(yy) - 1990) // 2, sex=d[p + 'X060_R'].map({1: 'Male', 2: 'Female'}), pt=t1 - t0,
                          year_mid=(t0 + t1) / 2, event=ev, wt=np.nan, country='United States of America',
                          pid=(d.HHID.astype(int) * 1000 + d.PN.astype(int)).astype(str), survey='HRS exit',
                          proxy=d[p + 'A009']))
    X['age'] = X.year_mid - (by + (bm - 0.5) / 12)
    ok = X.event.notna() & X.pt.between(1 / 24, 8) & X.age.notna() & X.sex.notna() & d[p + 'Z110'].notna().values   # as for survivors: previous-wave hip status known
    audit.append(dict(exit_wave=f'20{yy}', exit_interviews=n0, hip_item_answered=int(X.event.notna().sum()),
                      valid_interval=int(ok.sum()), age65=int((ok & (X.age >= 65)).sum()), events_65=int(X.event[ok & (X.age >= 65)].sum()),
                      death_month_imputed=int((d[p + 'A121'].between(1, 12) == False).sum())))
    rows.append(X[ok & (X.age >= 65)])
E = pd.concat(rows, ignore_index=True)
# coverage: deaths after a core interview at 65+ (RAND longitudinal iwstat 5 at wave w, 1 at w-1) that have a valid exit interval
import pyreadstat
L, _ = pyreadstat.read_dta(str(RAW / 'RAND HRS Longitudinal File 2020/randhrs1992_2020v2.dta'), usecols=['hhidpn'] + [f'r{w}iwstat' for w in range(9, 16)]
                           + [f'r{w}agey_e' for w in range(9, 16)], apply_value_formats=False)
for a_ in audit:
    w = (int(a_['exit_wave']) - 1990) // 2
    dead = L[(L[f'r{w}iwstat'] == 5) & (L[f'r{w-1}iwstat'] == 1) & (L[f'r{w-1}agey_e'] >= 65)]
    a_['deaths_65_after_core'] = len(dead)
    a_['deaths_with_exit_interval'] = int(dead.hhidpn.astype('int64').astype(str).isin(set(E[E.wave == w].pid)).sum())
E['band'] = pd.cut(E.age, [65, 75, 85, 200], right=False, labels=['65-74', '75-84', '85+']).astype(str)
E = E[['wave', 'sex', 'age', 'year_mid', 'pt', 'event', 'wt', 'country', 'pid', 'survey', 'band', 'proxy']]
E.to_csv(HERE / 'derived/hrs_exit_intervals.csv', index=False)
A = pd.DataFrame(audit); A.to_csv(HERE / 'results/hrs_exit_audit.csv', index=False)
print(A.to_string(index=False))
print('decedent intervals', len(E), 'events', int(E.event.sum()), 'py', round(E.pt.sum()), 'median pt', round(E.pt.median(), 2), 'median age', round(E.age.median(), 1))
