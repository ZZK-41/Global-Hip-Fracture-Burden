"""Final analysis, step 0: GBD 2023 hip fracture incidence over the 204 countries and territories of GBD 2023.
Inputs: country extract H1 (incidence, Fracture of hip, injuries cause 687, Number and Rate, ages 50-54 ... 95+, 2010-2023) and
the GBD location hierarchy. World figures are sums over the 204 countries and territories (the published GBD Global aggregate is not
used, so that every total is the sum of the country estimates that are recalibrated). Regions are the seven GBD super-regions.
Outputs (results/): gbd204_summary.json (world counts 50+ and 65+, decomposition of the 2010-19 change into population and
within-location rate change, pooled age-sex rate trends, location-level trend summary by super-region) and derived/gbd2023_location_trend_65plus_2010_2019.csv (location-level trends
without location_id 8, which enters totals only)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import common as cm
HERE = cm.HERE
h = cm.load_h1()
locs = h[['location_id', 'location_name', 'super_region']].drop_duplicates(); assert len(locs) == 204 and locs.location_id.is_unique
# ---- counts and decomposition
w = h.pivot_table(index=['location_id', 'sex_name', 'age_name', 'year'], columns='metric_name', values='val').reset_index()
assert (w.Rate > 0).all(); w['pop'] = 1e5 * w.Number / w.Rate; w['a0'] = w.age_name.str[:2].astype(int)
x = w.groupby(['sex_name', 'a0', 'year'])[['Number', 'pop']].sum().reset_index(); x['Rate'] = 1e5 * x.Number / x['pop']
K = ['location_id', 'sex_name', 'a0']
def dec(y0, y1, amin):
    a = w[(w.year == y0) & (w.a0 >= amin)].set_index(K); b = w[(w.year == y1) & (w.a0 >= amin)].set_index(K)
    c0, c1 = a.Number.sum(), b.Number.sum(); cf = (a.Rate / 1e5 * b['pop']).sum()     # each location's y0 rates on its y1 population
    wa = x[(x.year == y0) & (x.a0 >= amin)].set_index(['sex_name', 'a0']); wb = x[(x.year == y1) & (x.a0 >= amin)].set_index(['sex_name', 'a0'])
    std = wa['pop'] / wa['pop'].sum()
    return dict(count_y0=float(c0), count_y1=float(c1), count_change_pct=100 * (c1 / c0 - 1), population_component_pct=100 * (cf / c0 - 1),
                within_location_rate_component_pct=100 * (c1 / cf - 1), age_std_rate_change_pct=100 * ((wb.Rate * std).sum() / (wa.Rate * std).sum() - 1))
lo_up = h[h.metric_name == 'Number']
ui = {int(y): dict(val=float(d.val.sum()), lower_sum=float(d.lower.sum()), upper_sum=float(d.upper.sum())) for y, d in
      lo_up[lo_up.age_id.isin([18, 19, 20, 30, 31, 32, 235])].groupby('year') if y in (2010, 2019, 2023)}
# ---- pooled 204-location age-sex rate trend, 2010-19 (refitted in burden_final.py for the GBD-trend scenario)
p = x[(x.a0 >= 65) & x.year.between(2010, 2019)]
tr = {f'{s} {a}': float(100 * (np.exp(np.polyfit(d.year - 2015, np.log(d.Rate), 1)[0]) - 1)) for (s, a), d in p.groupby(['sex_name', 'a0'])}
# ---- location-level trend in the age-standardised 65+ rate, 2010-19 (own pooled population as standard), summarised by super-region
tc = []
for loc, d in w[(w.a0 >= 65) & w.year.between(2010, 2019)].groupby('location_id'):
    std = d.groupby(['sex_name', 'a0'])['pop'].sum(); std = std / std.sum()
    asr = d.assign(wt=d.set_index(['sex_name', 'a0']).index.map(std)).groupby('year').apply(lambda q: (q.Rate * q.wt).sum(), include_groups=False)
    tc.append(dict(location_id=loc, trend_pct_yr=100 * (np.exp(np.polyfit(asr.index - 2015, np.log(asr.values), 1)[0]) - 1), n2019=float(d[d.year == 2019].Number.sum())))
tc = pd.DataFrame(tc).merge(locs, on='location_id', validate='one_to_one')
tc[tc.location_id != cm.AGGREGATE_ONLY][['location_id', 'location_name', 'super_region', 'trend_pct_yr', 'n2019']].to_csv(HERE / 'derived/gbd2023_location_trend_65plus_2010_2019.csv', index=False)
by_sr = {}
for sr, d in tc.groupby('super_region'):
    by_sr[sr] = dict(locations=int(len(d)), rising=int((d.trend_pct_yr > 0).sum()), share_of_2019_count_rising=float(d[d.trend_pct_yr > 0].n2019.sum() / d.n2019.sum()),
                     count_weighted_mean_pct_yr=float(np.average(d.trend_pct_yr, weights=d.n2019)))
EX = ('China', 'United States of America', 'Germany', 'United Kingdom', 'Japan', 'India', 'Brazil', 'Russian Federation')
out = dict(locations=int(len(locs)), super_region_locations=locs.super_region.value_counts().sort_index().to_dict(),
           count_50plus={int(y): float(x[(x.year == y) & (x.a0 >= 50)].Number.sum()) for y in (2010, 2019, 2023)},
           count_65plus={int(y): float(x[(x.year == y) & (x.a0 >= 65)].Number.sum()) for y in (2010, 2019, 2023)},
           count_65plus_ui_sums=ui,
           decomposition_65plus_2010_2019=dec(2010, 2019, 65), decomposition_65plus_2019_2023=dec(2019, 2023, 65), decomposition_50plus_2010_2019=dec(2010, 2019, 50),
           pooled_age_sex_trend_65plus_2010_2019_pct_yr=tr,
           location_trend_2010_2019=dict(locations=int(len(tc)), rising=int((tc.trend_pct_yr > 0).sum()), median_pct_yr=float(tc.trend_pct_yr.median()),
                                         share_of_2019_count_in_rising=float(tc[tc.trend_pct_yr > 0].n2019.sum() / tc.n2019.sum()),
                                         examples={c: float(tc.set_index('location_name').trend_pct_yr[c]) for c in EX}, by_super_region=by_sr))
(HERE / 'results/gbd204_summary.json').write_text(json.dumps(out, indent=1))
print(json.dumps({k: v for k, v in out.items() if k != 'pooled_age_sex_trend_65plus_2010_2019_pct_yr'}, indent=1))
print('pooled trend range %/yr:', round(min(tr.values()), 2), round(max(tr.values()), 2))
