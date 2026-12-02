"""Shared constants and helpers for the final analysis (imported with an explicit sys.path entry; scripts run with python3 -I).
Study rule: location_id 8 enters world and super-region totals only; no file written by these scripts contains a row for it."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import json
from pathlib import Path
import pandas as pd
HERE = paths.STAGE4; ROOT = paths.CODE
H1 = paths.GBD_EXTRACT
HIER, META = paths.GBD_HIERARCHY, paths.GBD_METADATA
WPP = paths.WPP
P1 = paths.STAGE1_IN; P2 = paths.STAGE2_IN; P3 = paths.STAGE3_IN
AGGREGATE_ONLY = 8
WORLD = 'World (204 countries and territories)'
# GBD super-regions, Lancet spelling (GBD names: 'Southeast Asia, East Asia, and Oceania', 'High-income', ...)
SUPER = {64: 'High-income', 31: 'Central Europe, eastern Europe, and central Asia', 103: 'Latin America and the Caribbean',
         137: 'North Africa and the Middle East', 158: 'South Asia', 4: 'Southeast Asia, east Asia, and Oceania', 166: 'Sub-Saharan Africa'}
GBD_NAME = {64: 'High-income', 31: 'Central Europe, Eastern Europe, and Central Asia', 103: 'Latin America and Caribbean',
            137: 'North Africa and Middle East', 158: 'South Asia', 4: 'Southeast Asia, East Asia, and Oceania', 166: 'Sub-Saharan Africa'}
def superregion_of():
    """location_id -> super-region label, from the GBD results hierarchy (path Global -> super-region -> region -> location)."""
    paths = {}
    def walk(node, path):
        p = path + [node['id']]; paths[node['id']] = p
        for c in node.get('children', []): walk(c, p)
    for n in json.load(open(HIER))['data']['locations']: walk(n, [])
    names = {int(k): v['name'] for k, v in json.load(open(META))['data']['location'].items() if k.isdigit()}
    assert all(names[k] == v for k, v in GBD_NAME.items())
    return {i: SUPER[p[1]] for i, p in paths.items() if len(p) == 4 and p[0] == 1 and p[1] in SUPER}
def load_h1():
    """GBD 2023 incidence, Fracture of hip, injuries (cause 687), females and males, ages 50-54 ... 95+, 2010-2023, 204 locations."""
    h = pd.read_csv(H1); h = h[(h.cause_id == 687) & h.sex_name.isin(['Female', 'Male'])].copy()
    sr = superregion_of(); h['super_region'] = h.location_id.map(sr)
    assert h.location_id.nunique() == 204 and h.super_region.notna().all()
    return h
# GBD 2023 non-fatal injury inputs for the countries of the population-based studies (GBD Sources Tool pages saved in raw_sources/;
# Stage 2 page for India, Stage 3 page for The Gambia), read by title. Value: (short code for table 1, detail for the appendix).
# 'Related data' = national hospital or health-management data that cover the study area in overlapping years are listed as an input.
LMIC_INPUTS = {'India': ('No', '18 inputs; hospital inpatient data from 2014–17 only'), 'Gambia': ('No', 'None'),
               'Zimbabwe': ('No', '1 input (household survey)'), 'South Africa': ('No', '4 inputs (surveys)'),
               'Republic of Moldova': ('No', 'None'), 'Kazakhstan': ('No', '1 input (household survey)'), 'Ukraine': ('No', '1 input (household survey)'),
               'Thailand': ('No', '2 inputs (surveys)'), 'Uzbekistan': ('No', 'None'), 'Belarus': ('No', 'None'),
               'Armenia': ('No', '1 input (hospital data, 2016)'), 'Argentina': ('No', '4 inputs; public hospital discharges, 2008–12'),
               'Botswana': ('Related data', '1 input (health management data, 2008–09)'),
               'Iran (Islamic Republic of)': ('Related data', '11 inputs; national hospital data, 2001–10'),
               'Brazil': ('Related data', '33 inputs; national hospital information system, 2000–19'),
               'Ecuador': ('Earlier years only', '8 inputs; the same discharge system, 1993–2018'),
               'China': ('No', '23 inputs; no hospital or claims data')}
