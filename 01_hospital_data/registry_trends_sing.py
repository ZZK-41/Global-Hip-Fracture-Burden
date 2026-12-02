"""Exploratory external check (added after main analyses): GBD 2023 age-standardised hip-fracture trends vs curated registry
trends reported by Sing et al. 2023 JBMR (Table S4: AAPC of age-standardised incidence, by sex, 50+; US Medicare 65+).
GBD: Injuries x Fracture of hip, direct standardisation with the site's own pooled GBD population as standard,
log-linear AAPC over the registry window restricted to GBD years on file (2005-2009 file for 8 sites; 2010-2023 for all)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import re, zipfile, json
import numpy as np, pandas as pd
import docx
HERE = paths.STAGE1; ROOT = paths.CODE
d = docx.Document(paths.LITERATURE / 'sing2023_jbmr4821_supplement.docx')
t = d.tables[4]
num = lambda s: float(s.replace('·', '.').replace('−', '-'))
rows, site, years = [], None, None
for r in t.rows[1:]:
    c = [x.text.strip() for x in r.cells]
    if c[0] and not c[1]:
        continue                                   # region header
    if c[0]:
        site, years = c[0], c[1]
    if c[2] in ('Female', 'Male'):
        m = re.match(r'(-?[\d·]+)\s*\((-?[\d·]+),\s*(-?[\d·]+)\)', c[3])
        if m:
            rows.append(dict(site=site, years=years, sex=c[2], aapc=num(m[1]), lo=num(m[2]), hi=num(m[3])))
S = pd.DataFrame(rows)
LOC = {'New Zealand': 'New Zealand', 'Japan': 'Japan', 'Singapore': 'Singapore', 'South Korea': 'Republic of Korea',
       'Thailand': 'Thailand', 'Denmark': 'Denmark', 'Finland': 'Finland', 'UK': 'United Kingdom',
       'France': 'France', 'Germany': 'Germany', 'Italy': 'Italy', 'The Netherlands': 'Netherlands', 'Spain': 'Spain', 'Canada': 'Canada',
       'US (Medicare)': 'United States of America'}
S = S[S.site.isin(LOC)].assign(location=lambda x: x.site.map(LOC))
S[['y0', 'y1']] = S.years.str.split('-', expand=True).astype(int)
z = zipfile.ZipFile(paths.GBD_DOWNLOADS / 'IHME-GBD_2023_DATA-a1a3fe90-1.zip')
early = pd.read_csv(z.open([n for n in z.namelist() if n.endswith('.csv')][0]))
h1 = pd.read_csv(paths.GBD_EXTRACT)
g = pd.concat([early, h1])
g = g[(g.cause_id == 687) & (g.rei_name == 'Fracture of hip') & g.sex_name.isin(['Female', 'Male'])]
g = g.drop_duplicates(['location_name', 'sex_name', 'age_id', 'year', 'metric_name'])
g = g.pivot_table(index=['location_name', 'sex_name', 'age_id', 'year'], columns='metric_name', values='val').reset_index()
g['pop'] = 1e5 * g.Number / g.Rate
out = []
for r in S.itertuples():
    x = g[(g.location_name == r.location) & (g.sex_name == r.sex)]
    if r.site == 'US (Medicare)':
        x = x[x.age_id.isin([18, 19, 20, 30, 31, 32, 235])]
    yrs = sorted(set(range(r.y0, r.y1 + 1)) & set(x.year))
    if len(yrs) < 4:
        out.append(dict(site=r.site, sex=r.sex, note='insufficient GBD years')); continue
    x = x[x.year.isin(yrs)]
    std = x.groupby('age_id')['pop'].sum(); std = std / std.sum()
    asr = x.assign(w=x.age_id.map(std)).groupby('year').apply(lambda q: (q.Rate * q.w).sum(), include_groups=False)
    tt = np.array(asr.index, float); b = np.polyfit(tt - tt.mean(), np.log(asr.values), 1)[0]
    out.append(dict(site=r.site, sex=r.sex, registry_window=r.years, gbd_window=f'{yrs[0]}-{yrs[-1]}', registry_aapc=r.aapc,
                    registry_lo=r.lo, registry_hi=r.hi, gbd_aapc=100 * (np.exp(b) - 1)))
R = pd.DataFrame(out).dropna(subset=['gbd_aapc'])
R['gap'] = R.gbd_aapc - R.registry_aapc
R['same_sign'] = np.sign(R.gbd_aapc) == np.sign(R.registry_aapc)
R['gbd_outside_registry_ci'] = (R.gbd_aapc < R.registry_lo) | (R.gbd_aapc > R.registry_hi)
R.to_csv(HERE / 'results/registry_trends_sing2023_vs_gbd2023.csv', index=False)
from scipy.stats import wilcoxon
summ = dict(site_sex=len(R), sites=int(R.site.nunique()), registry_declining=int((R.registry_aapc < 0).sum()), gbd_declining=int((R.gbd_aapc < 0).sum()),
            sign_agreement=float(R.same_sign.mean()), gbd_more_positive=int((R.gap > 0).sum()), median_gap_pp=float(R.gap.median()),
            mean_gap_pp=float(R.gap.mean()), wilcoxon_p=float(wilcoxon(R.gap).pvalue), gbd_outside_registry_95ci=int(R.gbd_outside_registry_ci.sum()),
            pearson_r=float(np.corrcoef(R.registry_aapc, R.gbd_aapc)[0, 1]))
(HERE / 'results/registry_trends_summary.json').write_text(json.dumps(summ, indent=1))
pd.set_option('display.width', 250)
print(R.round(2).to_string(index=False)); print(json.dumps(summ, indent=1))
