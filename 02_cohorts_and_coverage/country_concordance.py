"""Countries with two or more independent sources: GBD 2023 / observed ratio from each source side by side.
Sources: Eurostat S72 2015-19 (Stage 1), national S72.0-2 series (Stage 1), OECD all-age S72 lower bound (Stage 1 Table S2), US NIS all-age
lower bound, Sing 2023 registry sites (GBD 2023, ages 50+, 2018 except Canada, 2017), cohorts incl. decedents (HRS, KLoSA) or survivor x decedent factor
(ELSA, SHARE countries with >=40 events from 2010)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import json
import numpy as np, pandas as pd
HERE = paths.STAGE2; ROOT = paths.CODE
R = HERE / 'results'; P1 = (paths.STAGE1_IN / 'results'); T1 = (paths.STAGE1 / 'tables')
SM = json.load(open(R / 'survey_survivorship_measured.json')); FAC = max(SM['HRS']['factor'], SM['KLoSA']['factor'])
rec = []
def add(c, src, r): rec.append(dict(country=c, source=src, ratio=float(r)))
for c, r in pd.read_csv(T1 / 'TableS1_country_results.csv').set_index('country').gbd_to_observed_ratio.items(): add(c, 'Eurostat S72', r)
hs = pd.read_csv(P1 / 'hip_specific_summary.csv')
for r in hs.itertuples(): add(r.country.replace(' (public sector)', ''), 'national S72.0-2', r.gbd_to_hospital_ratio)
o = pd.read_csv(T1 / 'TableS2_outside_europe_level_lower_bound.csv')
for r in o[o.outside_eurostat_panel].itertuples(): add(r.country, 'OECD all-age S72 (lower bound)', r.lower_bound_ratio)
add('United States of America', 'NIS all-age S72.0-2 (lower bound)', json.load(open(R / 'us_hrs_vs_nis.json'))['gbd65_over_nis'])
sg = pd.read_csv(P1 / 'vintage_gbd2019_vs_2023_sing_sites.csv').dropna(subset=['ratio_gbd2023_to_obs'])
for r in sg.itertuples(): add(r.location, 'registry (Sing 2023, 50+)', r.ratio_gbd2023_to_obs)
add('United States of America', 'cohort: HRS incl. decedents', SM['HRS']['cohort_gbd_over_survey'])
add('Republic of Korea', 'cohort: KLoSA incl. decedents', SM['KLoSA']['cohort_gbd_over_survey'])
sv = pd.read_csv(R / 'survey_vs_gbd_hospital.csv').set_index('survey')
add('United Kingdom', 'cohort: ELSA x decedent factor', 1 / (sv.loc['ELSA', 'OE_gbd_2010on'] * FAC))
sh = pd.read_csv(R / 'share_by_country.csv'); sh = sh[sh.events >= 40]
for r in sh.itertuples(): add(r.country, 'cohort: SHARE x decedent factor', 1 / (r.OE_gbd * FAC))
D = pd.DataFrame(rec)
n = D.groupby('country').source.nunique(); D = D[D.country.isin(n[n >= 2].index)]
W = D.pivot_table(index='country', columns='source', values='ratio')
W['sources'] = W.notna().sum(axis=1); W['min'] = W.drop(columns='sources').min(axis=1); W['max'] = W.drop(columns=['sources', 'min']).max(axis=1)
W = W.sort_values('min', ascending=False)
W.to_csv(R / 'country_concordance.csv')
summ = dict(countries=int(len(W)), all_sources_above_2=int((W['min'] > 2).sum()), all_sources_above_1=int((W['min'] > 1).sum()),
            lowest=[str(W['min'].idxmin()), float(W['min'].min())])
json.dump(summ, open(R / 'country_concordance.json', 'w'), indent=1)
pd.set_option('display.width', 250); print(W.round(2).to_string()); print(summ)
