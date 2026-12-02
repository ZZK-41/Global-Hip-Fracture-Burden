"""Registry trends (Sing et al. 2023 JBMR, Table S4; AAPC of age-standardised incidence, 50+, US Medicare 65+) vs GBD 2023 over the
identical registry window, now possible for all 30 site-sex pairs because extract covers 2000-2023 for all 15 sites.
Same GBD method as Stage 1 (registry_trends_sing.py): direct standardisation to the site's pooled GBD population over the window,
log-linear AAPC. Registry values are taken from the Stage 1 parse of Table S4."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import wilcoxon, binomtest
HERE = paths.STAGE3; ROOT = paths.CODE
P1 = (paths.STAGE1_IN / 'results')
S = pd.read_csv(P1 / 'registry_trends_sing2023_vs_gbd2023.csv')
LOC = {'New Zealand': 'New Zealand', 'Japan': 'Japan', 'Singapore': 'Singapore', 'South Korea': 'Republic of Korea', 'Thailand': 'Thailand',
       'Denmark': 'Denmark', 'Finland': 'Finland', 'UK': 'United Kingdom', 'France': 'France', 'Germany': 'Germany', 'Italy': 'Italy',
       'The Netherlands': 'Netherlands', 'Spain': 'Spain', 'Canada': 'Canada', 'US (Medicare)': 'United States of America'}
assert set(S.site) == set(LOC)
g = pd.read_csv(HERE / 'derived/gbd2023_hip_femur_50loc_2000_2023.csv.gz')
g = g[(g.rei_name == 'Fracture of hip') & g.sex_name.isin(['Female', 'Male']) & (g.age_name != 'All ages')]
g = g.pivot_table(index=['location_name', 'sex_name', 'age_id', 'year'], columns='metric_name', values='val').reset_index()
g['pop'] = 1e5 * g.Number / g.Rate
out = []
for r in S.itertuples():
    y0, y1 = map(int, r.registry_window.split('-'))
    x = g[(g.location_name == LOC[r.site]) & (g.sex_name == r.sex) & g.year.between(y0, y1)]
    if r.site == 'US (Medicare)': x = x[x.age_id.isin([18, 19, 20, 30, 31, 32, 235])]
    assert x.year.nunique() == y1 - y0 + 1
    std = x.groupby('age_id')['pop'].sum(); std = std / std.sum()
    asr = x.assign(w=x.age_id.map(std)).groupby('year').apply(lambda q: (q.Rate * q.w).sum(), include_groups=False)
    tt = np.array(asr.index, float); b = np.polyfit(tt - tt.mean(), np.log(asr.values), 1)[0]
    out.append(dict(site=r.site, sex=r.sex, window=r.registry_window, registry_aapc=r.registry_aapc, registry_lo=r.registry_lo, registry_hi=r.registry_hi,
                    gbd_aapc=100 * (np.exp(b) - 1), phase1_gbd_window=r.gbd_window, phase1_gbd_aapc=r.gbd_aapc))
R = pd.DataFrame(out)
R['gap'] = R.gbd_aapc - R.registry_aapc
R['gbd_outside_registry_ci'] = (R.gbd_aapc < R.registry_lo) | (R.gbd_aapc > R.registry_hi)
same = R.window == R.phase1_gbd_window
rep = float((R[same].gbd_aapc - R[same].phase1_gbd_aapc).abs().max())
R.to_csv(HERE / 'results/registry_trends_identical_windows.csv', index=False)
summ = dict(pairs=len(R), sites=int(R.site.nunique()), registry_declining=int((R.registry_aapc < 0).sum()), gbd_declining=int((R.gbd_aapc < 0).sum()),
            gbd_more_positive=int((R.gap > 0).sum()), median_gap_pp=float(R.gap.median()), wilcoxon_p=float(wilcoxon(R.gap).pvalue),
            sign_test_p=float(binomtest(int((R.gap > 0).sum()), len(R)).pvalue), gbd_outside_registry_95ci=int(R.gbd_outside_registry_ci.sum()),
            pairs_with_new_window=int((~same).sum()), new_window_pairs_gbd_more_positive=int((R[~same].gap > 0).sum()),
            max_abs_diff_vs_phase1_on_unchanged_windows=rep,
            sites_both_sexes_gbd_more_positive=int((R.groupby('site').gap.min() > 0).sum()),
            site_level_sign_test_p=float(binomtest(int((R.groupby('site').gap.min() > 0).sum()), int(R.site.nunique())).pvalue),
            sites_not_both=sorted(R.groupby('site').gap.min()[lambda s: s <= 0].index.tolist()),
            by_region={k: f"{int((d.gap > 0).sum())}/{len(d)}" for k, d in R.assign(region=R.site.map(lambda s: 'Asia-Pacific' if s in ('New Zealand', 'Japan', 'Singapore', 'South Korea', 'Thailand') else 'North America' if s in ('Canada', 'US (Medicare)') else 'Europe')).groupby('region')})
(HERE / 'results/registry_trends_identical_windows.json').write_text(json.dumps(summ, indent=1))
pd.set_option('display.width', 220)
print(R[~same].round(2).to_string(index=False)); print(json.dumps(summ, indent=1))
