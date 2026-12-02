"""Post hoc, conservative level check outside the Eurostat panel. Two free national sources:
(1) OECD 'Hospital discharges by diagnostic categories', ICD-10 S72 (all femur), ALL AGES, both sexes (raw/oecd/QUERY.txt);
(2) AHRQ HCUP NIS published national weighted principal-diagnosis S72.0-S72.2 discharges, all ages (raw/national_sources).
GBD 2023 Fracture of hip (Injuries) incidence at ages 65+ divided by an all-age (and, for OECD, all-femur) hospital count is a
LOWER BOUND of the 65+ hip-specific GBD/hospital ratio, because the denominator contains younger patients and non-hip fractures."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import json
import numpy as np, pandas as pd
HERE = paths.STAGE1; ROOT = paths.CODE
ISO = {'AUS': 'Australia', 'CAN': 'Canada', 'CHL': 'Chile', 'COL': 'Colombia', 'CRI': 'Costa Rica', 'ISR': 'Israel', 'JPN': 'Japan',
       'KOR': 'Republic of Korea', 'MEX': 'Mexico', 'NZL': 'New Zealand', 'USA': 'United States of America', 'ARG': 'Argentina',
       'DEU': 'Germany', 'FRA': 'France', 'ESP': 'Spain', 'ITA': 'Italy', 'GBR': 'United Kingdom', 'NLD': 'Netherlands', 'CZE': 'Czechia',
       'POL': 'Poland', 'AUT': 'Austria', 'SWE': 'Sweden', 'DNK': 'Denmark', 'FIN': 'Finland', 'NOR': 'Norway', 'CHE': 'Switzerland',
       'BEL': 'Belgium', 'PRT': 'Portugal', 'HUN': 'Hungary', 'IRL': 'Ireland', 'SVN': 'Slovenia', 'SVK': 'Slovakia', 'TUR': 'Türkiye',
       'LTU': 'Lithuania', 'LVA': 'Latvia', 'EST': 'Estonia', 'GRC': 'Greece', 'HRV': 'Croatia', 'ROU': 'Romania', 'BGR': 'Bulgaria',
       'LUX': 'Luxembourg', 'ISL': 'Iceland', 'MLT': 'Malta', 'CYP': 'Cyprus', 'SRB': 'Serbia'}
O = pd.read_csv(paths.RAW / 'oecd/oecd_hosp_discharge_femur_DICDB904_2010_2023.csv', low_memory=False)
O = O[(O.UNIT_MEASURE == 'DSC') & O.TIME_PERIOD.between(2015, 2019) & O.OBS_VALUE.notna()]
O = O.assign(country=O.REF_AREA.map(ISO)).dropna(subset=['country'])
g = pd.read_csv(paths.GBD_EXTRACT)
g = g[(g.cause_id == 687) & (g.metric_name == 'Number') & g.sex_name.isin(['Male', 'Female']) & ~g.age_name.isin(['50-54 years', '55-59 years', '60-64 years'])]
g65 = g.groupby(['location_name', 'year']).val.sum().rename('gbd_65plus').reset_index().rename(columns={'location_name': 'country', 'year': 'TIME_PERIOD'})
m = O.merge(g65, on=['country', 'TIME_PERIOD'], validate='one_to_one')
r = m.groupby(['REF_AREA', 'country']).agg(years=('TIME_PERIOD', 'nunique'), oecd_S72_allages=('OBS_VALUE', 'sum'), gbd_65plus=('gbd_65plus', 'sum')).reset_index()
r['lower_bound_ratio'] = r.gbd_65plus / r.oecd_S72_allages
A = pd.read_csv(HERE / 'results/A_country_level.csv')[['country', 'ratio']].rename(columns={'ratio': 'eurostat_65plus_ratio'})
r = r.merge(A, on='country', how='left')
r['outside_eurostat_panel'] = r.eurostat_65plus_ratio.isna()
N = pd.read_csv(paths.NATIONAL / 'hip_external/us_ahrq/principal_us_allages.csv')
n = N[(N.definition == 'S720_S721_S722') & N.year.between(2015, 2019)][['year', 'published_weighted_subtotal']]
us = n.merge(g65[g65.country == 'United States of America'].rename(columns={'TIME_PERIOD': 'year'}), on='year')
us_ratio = float(us.gbd_65plus.sum() / us.published_weighted_subtotal.sum())
r.sort_values('lower_bound_ratio').to_csv(HERE / 'results/outside_europe_level_lower_bound.csv', index=False)
out = r[r.outside_eurostat_panel]; ins = r[~r.outside_eurostat_panel]
s = dict(oecd_countries_outside_panel=int(len(out)), outside_min=[out.loc[out.lower_bound_ratio.idxmin(), 'country'], float(out.lower_bound_ratio.min())],
         outside_median=float(out.lower_bound_ratio.median()), outside_all_above_1=bool((out.lower_bound_ratio > 1).all()),
         panel_countries_checked=int(len(ins)), panel_lower_bound_below_eurostat_ratio=int((ins.lower_bound_ratio < ins.eurostat_65plus_ratio).sum()),
         usa_nis_years=[int(us.year.min()), int(us.year.max())], usa_gbd65_to_nis_allages_hip=us_ratio)
(HERE / 'results/outside_europe_level_lower_bound.json').write_text(json.dumps(s, indent=1, ensure_ascii=False))
pd.set_option('display.width', 250); print(r.sort_values('lower_bound_ratio').round(2).to_string(index=False)); print(json.dumps(s, indent=1, ensure_ascii=False))
