"""Analysis A: level validity of GBD 2023 hip-fracture incidence against Eurostat S72 discharges, 2015-2019.
A1 ratios by country and by pooled age-sex stratum. A2 cross-country association of age-standardised rates.
A3 leave-one-country-out predictions for 14 cells: (i) GBD counts multiplied by the age-sex-specific observed-to-GBD count
ratio from the other countries, (ii) pooled discharge rates from the other countries multiplied by the held-out population,
and (iii) uncalibrated GBD counts. Scored by cell-level WAPE and log error of the 65+ total."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import json
import numpy as np, pandas as pd

HERE = paths.STAGE1
D, OUT = HERE / 'derived', HERE / 'results'
rng = np.random.default_rng(7)
p = pd.read_csv(D / 'panel_eurostat_gbd2023.csv')
brk = pd.read_csv(D / 'series_breaks.csv') if (D / 'series_breaks.csv').exists() else None
q = p[p.year.between(2015, 2019) & p.gbd_inc.notna()].copy()
# keep country-years with all 14 cells
full = q.groupby(['country', 'year']).age_start.transform('size') == 14
nozero = q.groupby(['country', 'year']).discharges_S72.transform('min') > 0   # zero-cell rule
q = q[full & nozero]
cells = q.groupby(['country', 'sex', 'age_start'], as_index=False).agg(obs=('discharges_S72', 'sum'), gbd=('gbd_inc', 'sum'),
                                                                       pop=('wpp_pop', 'sum'), gbd_pop=('gbd_pop', 'sum'),
                                                                       years=('year', 'nunique'))
vol = cells.groupby('country').obs.sum() / cells.groupby('country').years.max()
keep = vol[vol >= 500].index
cells = cells[cells.country.isin(keep)]
cells['r_obs'] = cells.obs / cells['pop']; cells['r_gbd'] = cells.gbd / cells.gbd_pop
# A1
ctry = cells.groupby('country').agg(obs=('obs', 'sum'), gbd=('gbd', 'sum'), years=('years', 'max'))
ctry['ratio'] = ctry.gbd / ctry.obs
agesex = cells.groupby(['sex', 'age_start']).agg(obs=('obs', 'sum'), gbd=('gbd', 'sum')); agesex['ratio'] = agesex.gbd / agesex.obs
# A2 age-standardised rates (standard = pooled population of included countries)
std = cells.groupby(['sex', 'age_start'])['pop'].sum(); std = std / std.sum()
cells['w'] = cells.set_index(['sex', 'age_start']).index.map(std)
asr = cells.groupby('country').apply(lambda g: pd.Series(dict(asr_obs=1e5 * (g.r_obs * g.w).sum(), asr_gbd=1e5 * (g.r_gbd * g.w).sum())),
                                     include_groups=False)
ctry = ctry.join(asr)
lc = np.log(ctry[['asr_obs', 'asr_gbd']])
pear = float(np.corrcoef(lc.asr_obs, lc.asr_gbd)[0, 1])
spear = float(ctry[['asr_obs', 'asr_gbd']].corr(method='spearman').iloc[0, 1])
boot = []
idx = np.arange(len(ctry))
for _ in range(2000):
    s = rng.choice(idx, len(idx), replace=True)
    boot.append(np.corrcoef(lc.asr_obs.values[s], lc.asr_gbd.values[s])[0, 1])
# A3 leave-one-country-out
rows = []
for c in ctry.index:
    tr, te = cells[cells.country != c], cells[cells.country == c].copy()
    k = tr.groupby(['sex', 'age_start']).apply(lambda g: g.obs.sum() / g.gbd.sum(), include_groups=False)
    pooled = tr.groupby(['sex', 'age_start']).apply(lambda g: g.obs.sum() / g['pop'].sum(), include_groups=False)
    ix = te.set_index(['sex', 'age_start']).index
    te['pred_gbd_cal'] = te.gbd * ix.map(k).values
    te['pred_pooled'] = te['pop'] * ix.map(pooled).values
    te['pred_gbd_raw'] = te.gbd
    r = dict(country=c, observed=te.obs.sum())
    for m in ['pred_gbd_cal', 'pred_pooled', 'pred_gbd_raw']:
        r[f'WAPE_{m}'] = 100 * (te[m] - te.obs).abs().sum() / te.obs.sum()
        r[f'logerr_total_{m}'] = float(np.log(te[m].sum() / te.obs.sum()))
    rows.append(r)
L = pd.DataFrame(rows).set_index('country')
L['delta_WAPE_gbdcal_minus_pooled'] = L.WAPE_pred_gbd_cal - L.WAPE_pred_pooled
dl = L.delta_WAPE_gbdcal_minus_pooled.values
bs = [rng.choice(dl, len(dl), replace=True).mean() for _ in range(2000)]
summary = dict(
    countries=int(len(ctry)), period='2015-2019 pooled (complete country-years)',
    ratio_median=float(ctry.ratio.median()), ratio_iqr=[float(ctry.ratio.quantile(.25)), float(ctry.ratio.quantile(.75))],
    ratio_min=[ctry.ratio.idxmin(), float(ctry.ratio.min())], ratio_max=[ctry.ratio.idxmax(), float(ctry.ratio.max())],
    pooled_ratio=float(ctry.gbd.sum() / ctry.obs.sum()),
    asr_log_pearson=pear, asr_log_pearson_ci=[float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))], asr_spearman=spear,
    asr_obs_range=[float(ctry.asr_obs.min()), float(ctry.asr_obs.max())], asr_gbd_range=[float(ctry.asr_gbd.min()), float(ctry.asr_gbd.max())],
    loo_median_WAPE_gbd_cal=float(L.WAPE_pred_gbd_cal.median()), loo_median_WAPE_pooled=float(L.WAPE_pred_pooled.median()),
    loo_median_abs_logerr_gbd_cal=float(L.logerr_total_pred_gbd_cal.abs().median()),
    loo_median_abs_logerr_pooled=float(L.logerr_total_pred_pooled.abs().median()),
    loo_mean_delta_WAPE=float(dl.mean()), loo_mean_delta_WAPE_ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
    loo_share_countries_gbd_better=float((dl < 0).mean()),
    loo_share_total_within_25pct_gbd_cal=float((L.logerr_total_pred_gbd_cal.abs() < np.log(1.25)).mean()),
    loo_share_total_within_25pct_pooled=float((L.logerr_total_pred_pooled.abs() < np.log(1.25)).mean()))
ctry.join(L.drop(columns='observed')).to_csv(OUT / 'A_country_level.csv')
agesex.to_csv(OUT / 'A_agesex_ratio.csv')
(OUT / 'A_summary.json').write_text(json.dumps(summary, indent=1))
pd.set_option('display.width', 250)
print(json.dumps(summary, indent=1))
print(ctry.join(L[['WAPE_pred_gbd_cal', 'WAPE_pred_pooled', 'logerr_total_pred_gbd_cal', 'logerr_total_pred_pooled']]).sort_values('asr_obs').round(2).to_string())
