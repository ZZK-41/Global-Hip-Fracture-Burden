"""Final analysis, step 0: corrected copies of two inherited result files (the Stage 1 and Stage 2 originals are left unchanged).
Ecuador, national hip fracture discharges (INEC, S72.0-S72.2, ages 65+): the Stage 1 national-series script summed the rows of all three
INEC sectors ('all', 'public', 'private'), and 'all' equals public + private in every cell, so discharges were counted twice
(Stage 1 ratio 2.33). Here only sector 'all' is used, for 2022-23 (2020-21 are pandemic years; GBD estimates end in 2023).
The ratio is computed exactly as in Stage 1: sum over sex and age band of (GBD rate x WPP 2024 population) / sum of observed discharges.
Writes results/national_series_summary.csv (Stage 1 hip_specific_summary.csv with the Ecuador row replaced),
results/national_ratios_2019.csv (Stage 2 global_coverage_2019.csv with the Ecuador ratio replaced; 203 rows, location 8 absent),
and results/national_corrections.json."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import common as cm
HERE = cm.HERE; ROOT = cm.ROOT
INEC = paths.NATIONAL / 'hip_external/ecuador_inec/clinical.csv'
YEARS = [2022, 2023]
AGE = {18: 65, 19: 70, 20: 75, 30: 80, 31: 85, 32: 90, 235: 95}
g = pd.read_csv(cm.H1); g = g[(g.cause_id == 687) & g.age_id.isin(AGE) & g.sex_name.isin(['Female', 'Male']) & (g.location_name == 'Ecuador') & g.year.isin(YEARS)]
g = g.pivot_table(index=['sex_name', 'age_id', 'year'], columns='metric_name', values='val').reset_index()
g['age5'] = g.age_id.map(AGE); g['gpop'] = 1e5 * g.Number / g.Rate
w = pd.read_csv(cm.WPP, usecols=['Location', 'Time', 'AgeGrpStart', 'PopMale', 'PopFemale'], low_memory=False)
w = w[(w.Location == 'Ecuador') & w.Time.isin(YEARS) & (w.AgeGrpStart >= 65)].assign(age5=lambda q: q.AgeGrpStart.clip(upper=95))
w = w.groupby(['Time', 'age5'])[['PopMale', 'PopFemale']].sum().reset_index().melt(id_vars=['Time', 'age5'], var_name='sex', value_name='pop')
w = w.assign(sex=w.sex.map({'PopMale': 'Male', 'PopFemale': 'Female'}), pop=w['pop'] * 1000).rename(columns={'Time': 'year'})
g = g.rename(columns={'sex_name': 'sex'}).merge(w, on=['year', 'sex', 'age5'], validate='one_to_one')
g['band'] = np.select([g.age5 < 75, g.age5 < 85], ['65-74', '75-84'], '85+')
gb = g.groupby(['year', 'sex', 'band'], as_index=False).agg(ginc=('Number', 'sum'), gpop=('gpop', 'sum'), wpp=('pop', 'sum'))
e = pd.read_csv(INEC); e = e[e.measure == 'hospital_count']
chk = e.pivot_table(index=['year', 'sex', 'age'], columns='sector', values='value', aggfunc='sum')
assert (chk['all'] == chk['public'] + chk['private']).all(), 'INEC sector rows: all != public + private'
o = e[(e.sector == 'all') & e.year.isin(YEARS)].rename(columns={'age': 'band', 'value': 'count'})[['year', 'sex', 'band', 'count']]
m = o.merge(gb, on=['year', 'sex', 'band'], validate='one_to_one'); assert len(m) == 2 * 3 * len(YEARS)
ratio = float((m.ginc / m.gpop * m.wpp).sum() / m['count'].sum()); cases = float(m.groupby('year')['count'].sum().mean())
HS = pd.read_csv(cm.P1 / 'results/hip_specific_summary.csv'); old = HS.loc[HS.country == 'Ecuador'].iloc[0].to_dict()
HS.loc[HS.country == 'Ecuador', ['level_years', 'gbd_to_hospital_ratio', 'mean_annual_cases']] = [f'{YEARS[0]}-{YEARS[-1]}', ratio, cases]
HS.to_csv(HERE / 'results/national_series_summary.csv', index=False)
CV = pd.read_csv(cm.P2 / 'results/global_coverage_2019.csv'); assert len(CV) == 203
old_cv = float(CV.loc[CV.location_name == 'Ecuador', 'ratio'].iloc[0]); CV.loc[CV.location_name == 'Ecuador', 'ratio'] = ratio
CV.to_csv(HERE / 'results/national_ratios_2019.csv', index=False)
J = dict(ecuador=dict(reason='Phase 1 summed INEC sector rows all + public + private (all = public + private), doubling observed discharges; '
                             'corrected with sector all only, 2022-23 (2020-21 pandemic years excluded)',
                      phase1_years=old['level_years'], phase1_ratio=float(old['gbd_to_hospital_ratio']), phase1_mean_annual_cases=float(old['mean_annual_cases']),
                      years=f'{YEARS[0]}-{YEARS[-1]}', ratio=ratio, mean_annual_cases=cases, phase2_national_ratio=old_cv,
                      median_46_before=float(pd.read_csv(cm.P2 / 'results/global_coverage_2019.csv').ratio.median()), median_46_after=float(CV.ratio.median()),
                      national_series_median_before=float(pd.read_csv(cm.P1 / 'results/hip_specific_summary.csv').gbd_to_hospital_ratio.median()),
                      national_series_median_after=float(HS.gbd_to_hospital_ratio.median())))
(HERE / 'results/national_corrections.json').write_text(json.dumps(J, indent=1))
print(json.dumps(J, indent=1))
