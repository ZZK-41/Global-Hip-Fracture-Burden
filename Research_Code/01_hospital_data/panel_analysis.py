"""Analyses B (trend concordance) and C (rolling-origin backtest) on the Eurostat x GBD 2023 panel.
Pre-specification: 00_prespecification_eurostat_panel.md (incl. amendment 1)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import json
import numpy as np, pandas as pd
import statsmodels.api as sm

HERE = paths.STAGE1
D = HERE / 'derived'; OUT = HERE / 'results'; OUT.mkdir(exist_ok=True)
KEYS = ['country', 'sex', 'age_start']
CLIP = 0.10
MIN_VOLUME = 500
rng = np.random.default_rng(20261123)

panel = pd.read_csv(D / 'panel_eurostat_gbd2023.csv')
panel['obs_rate'] = panel.discharges_S72 / panel.wpp_pop
panel['gbd_rate'] = panel.gbd_inc / panel.gbd_pop

# ---- series breaks (amendment 1) ----
tot = panel.groupby(['country', 'year']).agg(d=('discharges_S72', 'sum'), pop=('wpp_pop', 'sum'), cells=('age_start', 'size'),
                                             flag=('eurostat_flag', lambda x: (x == 'b').any())).reset_index()
zero = panel[panel.discharges_S72 <= 0].groupby(['country', 'year']).size().rename('zeros')
tot = tot.merge(zero, on=['country', 'year'], how='left')
tot = tot[(tot.cells == 14) & tot.zeros.isna()].sort_values(['country', 'year'])
tot['lr'] = np.log(tot.d / tot['pop'])
tot['dlog'] = tot.groupby('country').lr.diff()
tot['prev'] = tot.groupby('country').year.shift()
breaks = {c: set() for c in tot.country.unique()}   # year b means a break between b-1 (or previous obs) and b
for r in tot.itertuples():
    if (abs(r.dlog) > 0.10 if pd.notna(r.dlog) else False) or r.flag:
        breaks[r.country].add(int(r.year))
tot[(tot.dlog.abs() > 0.10) | tot.flag][['country', 'prev', 'year', 'dlog', 'flag']].rename(columns={'prev': 'prev_year'}).to_csv(
    D / 'series_breaks.csv', index=False)   # breaks applied below (descriptive copy)
volume = tot[tot.year.between(2015, 2019)].groupby('country').d.mean()
eligible = sorted(volume[volume >= MIN_VOLUME].index)
complete = {c: set(tot[tot.country == c].year.astype(int)) for c in tot.country.unique()}

def window_ok(c, y0, y1):
    """All years y0..y1 present with 14 cells and no break inside (y0, y1]."""
    yrs = set(range(y0, y1 + 1))
    return yrs <= complete.get(c, set()) and not any(y0 < b <= y1 for b in breaks.get(c, ()))

cell = panel.set_index(['country', 'year', 'sex', 'age_start']).sort_index()

def slope(years, values):
    y = np.log(np.asarray(values, float)); x = np.asarray(years, float)
    x = x - x.mean()
    return float((x * (y - y.mean())).sum() / (x ** 2).sum())

# ================= Analysis B: trend concordance 2010-2019 =================
def longest_segment(c, lo=2010, hi=2019):
    best = None
    for a in range(lo, hi + 1):
        for b in range(hi, a - 1, -1):
            if window_ok(c, a, b):
                if best is None or (b - a) > (best[1] - best[0]):
                    best = (a, b)
                break
    return best

brows = []
for c in eligible:
    seg = longest_segment(c)
    if seg is None or seg[1] - seg[0] + 1 < 8:
        continue
    yrs = list(range(seg[0], seg[1] + 1))
    sub = panel[(panel.country == c) & panel.year.isin(yrs)]
    for (sx, a), g in sub.groupby(['sex', 'age_start']):
        g = g.sort_values('year')
        brows.append(dict(country=c, sex=sx, age_start=a, first=seg[0], last=seg[1], n_years=len(yrs),
                          weight=g.discharges_S72.mean(),
                          obs_slope=slope(g.year, g.obs_rate), gbd_slope=slope(g.year, g.gbd_rate),
                          gbd_num_slope=slope(g.year, g.gbd_inc), gbd_pop_slope=slope(g.year, g.gbd_pop),
                          wpp_pop_slope=slope(g.year, g.wpp_pop), obs_count_slope=slope(g.year, g.discharges_S72),
                          level_ratio=g.gbd_inc.sum() / g.discharges_S72.sum()))
B = pd.DataFrame(brows)
B.to_csv(OUT / 'B_cell_trends_2010_2019.csv', index=False)

def wcorr(x, y, w):
    w = np.asarray(w, float); mx, my = np.average(x, weights=w), np.average(y, weights=w)
    return float(np.average((x - mx) * (y - my), weights=w) / np.sqrt(np.average((x - mx) ** 2, weights=w) * np.average((y - my) ** 2, weights=w)))

# country-level age-standardised slope: weight cells by the pooled European 65+ discharge structure
std_w = B.groupby(['sex', 'age_start']).weight.sum(); std_w = std_w / std_w.sum()
Bc = B.assign(sw=B.set_index(['sex', 'age_start']).index.map(std_w))
country_B = Bc.groupby('country').apply(lambda g: pd.Series(dict(
    obs_slope=np.average(g.obs_slope, weights=g.sw), gbd_slope=np.average(g.gbd_slope, weights=g.sw),
    gbd_num_slope=np.average(g.gbd_num_slope, weights=g.sw), gbd_pop_slope=np.average(g.gbd_pop_slope, weights=g.sw),
    wpp_pop_slope=np.average(g.wpp_pop_slope, weights=g.sw), level_ratio=g.level_ratio.mean(),
    first=g['first'].iloc[0], last=g['last'].iloc[0], volume=g.weight.sum())), include_groups=False).reset_index()
country_B.to_csv(OUT / 'B_country_trends_2010_2019.csv', index=False)

boot_rc = []
cs = country_B.country.values
for _ in range(2000):
    s = rng.choice(len(cs), len(cs), replace=True)
    x, y = country_B.obs_slope.values[s], country_B.gbd_slope.values[s]
    boot_rc.append(np.corrcoef(x, y)[0, 1])
summary_B = dict(
    countries=int(B.country.nunique()), cells=int(len(B)),
    cell_weighted_corr=wcorr(B.obs_slope, B.gbd_slope, B.weight),
    cell_sign_agreement=float(((np.sign(B.obs_slope) == np.sign(B.gbd_slope))).mean()),
    cell_sign_agreement_weighted=float(np.average(np.sign(B.obs_slope) == np.sign(B.gbd_slope), weights=B.weight)),
    country_corr=float(np.corrcoef(country_B.obs_slope, country_B.gbd_slope)[0, 1]),
    country_corr_ci=[float(np.nanpercentile(boot_rc, 2.5)), float(np.nanpercentile(boot_rc, 97.5))],
    country_spearman=float(country_B[['obs_slope', 'gbd_slope']].corr(method='spearman').iloc[0, 1]),
    median_obs_slope=float(country_B.obs_slope.median()), median_gbd_slope=float(country_B.gbd_slope.median()),
    countries_obs_decline=int((country_B.obs_slope < 0).sum()), countries_gbd_decline=int((country_B.gbd_slope < 0).sum()),
    gbd_pop_vs_wpp_pop_corr=float(np.corrcoef(B.gbd_pop_slope, B.wpp_pop_slope)[0, 1]),
    mean_abs_gbdpop_minus_wpp=float((B.gbd_pop_slope - B.wpp_pop_slope).abs().mean()),
    regression_obs_on_gbd_cell=None)
X = sm.add_constant(B.gbd_slope); fit = sm.WLS(B.obs_slope, X, weights=B.weight).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(B.country)[0]})
summary_B['regression_obs_on_gbd_cell'] = dict(slope=float(fit.params.iloc[1]), ci=[float(v) for v in fit.conf_int().iloc[1]], intercept=float(fit.params.iloc[0]))
(OUT / 'B_summary.json').write_text(json.dumps(summary_B, indent=1))

# ================= Analysis C: rolling-origin backtest =================
MODELS = ['carry_count', 'fixed', 'gbd_full', 'gbd_half', 'gbd_wpp_full', 'local_full', 'local_half']

def forecasts(c, A, T):
    h = T - A
    if not (window_ok(c, A - 4, T) and A - 4 >= 2010):
        return None
    rows = []
    for (sx, a), g in panel[(panel.country == c) & panel.year.between(A - 4, T)].groupby(['sex', 'age_start']):
        g = g.set_index('year')
        gy = list(range(A - 4, A)); ly = list(range(A - 3, A + 1))
        b_gbd = slope(gy, g.loc[gy, 'gbd_rate']); b_gbdw = slope(gy, g.loc[gy, 'gbd_inc']) - slope(gy, g.loc[gy, 'wpp_pop'])
        b_loc = slope(ly, g.loc[ly, 'obs_rate'])
        F = g.loc[A, 'discharges_S72'] / g.loc[A, 'wpp_pop'] * g.loc[T, 'wpp_pop']
        cb = lambda b: float(np.clip(b, -CLIP, CLIP))
        pred = dict(carry_count=g.loc[A, 'discharges_S72'], fixed=F, gbd_full=F * np.exp(h * cb(b_gbd)),
                    gbd_half=F * np.exp(0.5 * h * cb(b_gbd)), gbd_wpp_full=F * np.exp(h * cb(b_gbdw)),
                    local_full=F * np.exp(h * cb(b_loc)), local_half=F * np.exp(0.5 * h * cb(b_loc)))
        rows.append(dict(country=c, anchor=A, target=T, h=h, sex=sx, age_start=a, observed=g.loc[T, 'discharges_S72'],
                         beta_gbd=b_gbd, beta_gbd_wpp=b_gbdw, beta_local=b_loc,
                         clipped_gbd=abs(b_gbd) > CLIP, clipped_local=abs(b_loc) > CLIP, **pred))
    return pd.DataFrame(rows) if len(rows) == 14 else None

designs = {'h2_pre': (2, range(2016, 2020)), 'h1_pre': (1, range(2015, 2020)), 'h3_pre': (3, range(2017, 2020)),
           'h5_pre': (5, range(2019, 2020)), 'h1_2023': (1, [2023]), 'h2_2023': (2, [2023]),
           'h1_covid': (1, [2020, 2021]), 'h2_covid': (2, [2020, 2021])}
cells = []
for name, (h, targets) in designs.items():
    for c in eligible:
        for T in targets:
            f = forecasts(c, T - h, T)
            if f is not None:
                cells.append(f.assign(design=name))
C = pd.concat(cells, ignore_index=True)
C.to_csv(OUT / 'C_cell_forecasts.csv', index=False)

def score(g):
    o = g.observed.sum(); r = {'observed': o}
    for m in MODELS:
        r[f'WAPE_{m}'] = 100 * (g[m] - g.observed).abs().sum() / o
        r[f'totAPE_{m}'] = 100 * abs(g[m].sum() - o) / o
        r[f'bias_{m}'] = 100 * (g[m].sum() - o) / o
    return pd.Series(r)
S = C.groupby(['design', 'country', 'target']).apply(score, include_groups=False).reset_index()
S.to_csv(OUT / 'C_country_target_scores.csv', index=False)

def boot_mean(x):
    x = np.asarray(x, float); bs = [rng.choice(x, len(x), replace=True).mean() for _ in range(2000)]
    return float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))

summ = []
for name, g in S.groupby('design'):
    cm = g.groupby('country').mean(numeric_only=True)       # within-country average over targets
    for m in MODELS:
        if m == 'fixed':
            continue
        for metric in ['WAPE', 'totAPE']:
            dlt = cm[f'{metric}_{m}'] - cm[f'{metric}_fixed']
            lo, hi = boot_mean(dlt)
            summ.append(dict(design=name, model=m, metric=metric, countries=len(cm), country_targets=len(g),
                             fixed_median=float(cm[f'{metric}_fixed'].median()), model_median=float(cm[f'{metric}_{m}'].median()),
                             delta_median=float(dlt.median()), delta_mean=float(dlt.mean()), delta_mean_lo=lo, delta_mean_hi=hi,
                             share_countries_improved=float((dlt < 0).mean()),
                             share_country_targets_improved=float(((g[f'{metric}_{m}'] - g[f'{metric}_fixed']) < 0).mean())))
summary_C = pd.DataFrame(summ)
summary_C.to_csv(OUT / 'C_summary.csv', index=False)

# ---- realisation coefficients (Poisson with offset, country-clustered SE) ----
def realisation(df, terms, label):
    y = df.observed.values; off = np.log(df.fixed.values)
    X = np.column_stack([df.h.values * np.clip(df[t].values, -CLIP, CLIP) for t in terms])
    X = sm.add_constant(X, has_constant='add')
    fit = sm.GLM(y, X, family=sm.families.Poisson(), offset=off).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(df.country)[0]})
    out = dict(label=label, n_cells=len(df), countries=int(df.country.nunique()))
    for i, t in enumerate(terms, start=1):
        out[f'gamma_{t}'] = float(fit.params[i]); lo, hi = fit.conf_int()[i]; out[f'gamma_{t}_lo'] = float(lo); out[f'gamma_{t}_hi'] = float(hi)
    out['intercept'] = float(fit.params[0])
    return out

real = []
for dname in ['h2_pre', 'h1_pre', 'h3_pre']:
    df = C[C.design == dname]
    real.append(realisation(df, ['beta_gbd'], f'{dname}: GBD'))
    real.append(realisation(df, ['beta_gbd_wpp'], f'{dname}: GBD numerator / WPP'))
    real.append(realisation(df, ['beta_local'], f'{dname}: local'))
    real.append(realisation(df, ['beta_gbd', 'beta_local'], f'{dname}: joint'))
df = C[C.design == 'h2_pre']
for lab, mask in {'65-79': df.age_start < 80, '80-89': df.age_start.between(80, 89), '90+': df.age_start >= 90,
                  'Female': df.sex == 'Female', 'Male': df.sex == 'Male'}.items():
    real.append(realisation(df[mask], ['beta_gbd'], f'h2_pre GBD, {lab}'))
R = pd.DataFrame(real)
R.to_csv(OUT / 'C_realisation_coefficients.csv', index=False)

meta = dict(eligible_countries=eligible, breaks={k: sorted(v) for k, v in breaks.items() if v},
            designs={k: dict(n_country_targets=int(S[S.design == k].shape[0]), countries=int(S[S.design == k].country.nunique()))
                     for k in designs},
            clipping_rate_gbd=float(C.clipped_gbd.mean()), clipping_rate_local=float(C.clipped_local.mean()))
(OUT / 'C_meta.json').write_text(json.dumps(meta, indent=1, ensure_ascii=False))
pd.set_option('display.width', 250)
print(json.dumps(summary_B, indent=1))
print(summary_C[summary_C.metric == 'WAPE'].round(3).to_string(index=False))
print(summary_C[summary_C.metric == 'totAPE'].round(3).to_string(index=False))
print(R.round(3).to_string(index=False))
print(json.dumps(meta['designs'], indent=0), meta['clipping_rate_gbd'], meta['clipping_rate_local'])
