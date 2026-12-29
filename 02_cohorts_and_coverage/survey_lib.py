"""Exploratory: self-reported incident hip fracture in harmonised ageing surveys vs (a) GBD 2023 'Fracture of hip' incidence and
(b) hospital discharge rates (Eurostat S72, SHARE/ELSA countries). Expected events = person-years x reference rate by country,
rounded midpoint year (clipped to 2010-2023 for GBD), sex and 5-year age group (65-69 ... 95+).
O/E uses a person-cluster bootstrap (1,000 draws by default)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import numpy as np, pandas as pd
ROOT = paths.CODE
P1 = paths.STAGE1_IN
HERE = paths.STAGE2
H1 = paths.GBD_EXTRACT
AGE = {18: 65, 19: 70, 20: 75, 30: 80, 31: 85, 32: 90, 235: 95}
rng = np.random.default_rng(20261124)

g = pd.read_csv(H1); g = g[(g.cause_id == 687) & g.age_id.isin(AGE) & g.sex_name.isin(['Female', 'Male'])]
g = g.pivot_table(index=['location_name', 'sex_name', 'age_id', 'year'], columns='metric_name', values='val').reset_index()
g = g.assign(country=g.location_name, sex=g.sex_name, a5=g.age_id.map(AGE), g_rate=g.Rate / 1e5)[['country', 'year', 'sex', 'a5', 'g_rate']]
p = pd.read_csv(P1 / 'derived/panel_eurostat_gbd2023.csv')
p = p[p.discharges_S72.notna() & (p.wpp_pop > 0)]
h = p.assign(a5=p.age_start, h_rate=p.discharges_S72 / p.wpp_pop)[['country', 'year', 'sex', 'a5', 'h_rate']]

def load(name, kind=None):
    X = pd.read_csv(HERE / f'derived/{name}_intervals.csv', dtype={'pid': str})
    if kind is not None: X = X[X.kind == kind]
    X = X[X.country.notna() & X.sex.notna() & X.year_mid.notna() & X.age.notna() & X.pt.notna()].copy()
    X['a5'] = (np.floor(X.age / 5) * 5).clip(65, 95).astype(int)
    X['year'] = X.year_mid.round().astype(int)
    X['gy'] = X.year.clip(2010, 2023)
    X = X.merge(g.rename(columns={'year': 'gy'}), on=['country', 'gy', 'sex', 'a5'], how='left')
    X = X.merge(h, on=['country', 'year', 'sex', 'a5'], how='left')
    X['Eg'] = X.pt * X.g_rate; X['Eh'] = X.pt * X.h_rate
    if 'pid' not in X: X['pid'] = np.arange(len(X)).astype(str)
    return X

def oe(X, ecol, B=1000, weighted=False):
    X = X.dropna(subset=[ecol])
    if len(X) == 0: return dict(O=np.nan, E=np.nan, OE=np.nan, lo=np.nan, hi=np.nan)
    w = X.wt.fillna(0).values if weighted else np.ones(len(X))
    if weighted and (w > 0).sum() == 0: return dict(O=np.nan, E=np.nan, OE=np.nan, lo=np.nan, hi=np.nan)
    o, e = (w * X.event.values), (w * X[ecol].values)
    pid = pd.factorize(X.pid)[0]; npid = pid.max() + 1
    po = np.bincount(pid, o, npid); pe = np.bincount(pid, e, npid)
    est = po.sum() / pe.sum()
    bs = []
    for _ in range(B):
        k = rng.integers(0, npid, npid); bs.append(po[k].sum() / pe[k].sum())
    return dict(O=float(X.event.sum()), E=float(X[ecol].sum()), OE=float(est), lo=float(np.quantile(bs, .025)), hi=float(np.quantile(bs, .975)))

