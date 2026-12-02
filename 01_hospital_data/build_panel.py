"""Country x year x sex x 5-year-age panel (65-69 ... 95+):
Eurostat S72 inpatient discharges (principal diagnosis), UN WPP 2024 mid-year population (estimates to 2023),
GBD 2023 'Fracture of hip' incidence (Injuries and Falls; Number and Rate -> implied GBD population)."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
from pathlib import Path
import hashlib, json
import numpy as np, pandas as pd

HERE = paths.STAGE1
ROOT = paths.CODE
RAW = paths.STAGE1 / 'derived' / 'eurostat'   # JSON copied and parsed here by run_all.sh
OUT = HERE / 'derived'; OUT.mkdir(exist_ok=True)
H1 = paths.GBD_EXTRACT
WPP = paths.WPP

GEO = {'AT':'Austria','BE':'Belgium','BG':'Bulgaria','CH':'Switzerland','CY':'Cyprus','CZ':'Czechia','DE':'Germany',
       'DK':'Denmark','EE':'Estonia','EL':'Greece','ES':'Spain','FI':'Finland','FR':'France','HR':'Croatia','HU':'Hungary',
       'IE':'Ireland','IS':'Iceland','IT':'Italy','LT':'Lithuania','LU':'Luxembourg','LV':'Latvia','MT':'Malta',
       'NL':'Netherlands','NO':'Norway','PL':'Poland','PT':'Portugal','RO':'Romania','RS':'Serbia','SE':'Sweden',
       'SI':'Slovenia','SK':'Slovakia','TR':'Türkiye','UK':'United Kingdom'}
AGE = {'Y65-69':65,'Y70-74':70,'Y75-79':75,'Y80-84':80,'Y85-89':85,'Y90-94':90,'Y_GE95':95}
GBD_AGE = {18:65, 19:70, 20:75, 30:80, 31:85, 32:90, 235:95}
SEX = {'F':'Female','M':'Male'}
KEYS = ['country','year','sex','age_start']

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def eurostat_discharges():
    a = pd.read_csv(RAW/'hlth_co_disch1_S72.csv').assign(dataset='hlth_co_disch1')
    b = pd.read_csv(RAW/'hlth_tinpat1_S72.csv').assign(dataset='hlth_tinpat1')
    d = pd.concat([a, b], ignore_index=True)
    d = d[d.geo.isin(GEO) & d.age.isin(AGE) & d.sex.isin(SEX) & d.time.between(2000, 2023)]
    d = d.assign(country=d.geo.map(GEO), age_start=d.age.map(AGE), sex=d.sex.map(SEX), year=d.time.astype(int))
    d = d.rename(columns={'value':'discharges_S72', 'flag':'eurostat_flag'})
    assert not d.duplicated(KEYS).any()
    return d[['country','geo',*KEYS[1:],'discharges_S72','eurostat_flag','dataset']]

def wpp_population():
    w = pd.read_csv(WPP, usecols=['Location','LocTypeName','Time','AgeGrpStart','PopMale','PopFemale'], low_memory=False)
    w = w[(w.LocTypeName=='Country/Area') & w.Location.isin(GEO.values()) & w.Time.between(2000, 2026) & (w.AgeGrpStart>=65)]
    w['age_start'] = w.AgeGrpStart.clip(upper=95)
    w = w.groupby(['Location','Time','age_start'], as_index=False)[['PopMale','PopFemale']].sum()
    w = w.melt(id_vars=['Location','Time','age_start'], var_name='sex', value_name='wpp_pop_thousands')
    w['sex'] = w.sex.map({'PopMale':'Male','PopFemale':'Female'})
    w['wpp_pop'] = 1000*w.wpp_pop_thousands
    return w.rename(columns={'Location':'country','Time':'year'})[[*KEYS,'wpp_pop']]

def gbd2023():
    g = pd.read_csv(H1)
    g = g[g.cause_id.isin([687, 697]) & g.age_id.isin(GBD_AGE) & g.sex_name.isin(['Female','Male']) & g.location_name.isin(GEO.values())]
    g = g.pivot_table(index=['location_name','sex_name','age_id','year','cause_name'], columns='metric_name', values='val').reset_index()
    g['pop'] = 1e5*g.Number/g.Rate
    wide = g.pivot_table(index=['location_name','sex_name','age_id','year'], columns='cause_name', values=['Number','pop'])
    wide.columns = [f'{a}_{b}' for a, b in wide.columns]
    wide = wide.reset_index().rename(columns={'location_name':'country','sex_name':'sex','Number_Injuries':'gbd_inc',
                                              'Number_Falls':'gbd_inc_falls','pop_Injuries':'gbd_pop'})
    wide['age_start'] = wide.age_id.map(GBD_AGE)
    assert (abs(wide.gbd_pop/wide.pop_Falls - 1) < 1e-6).all()
    return wide[[*KEYS,'gbd_inc','gbd_inc_falls','gbd_pop']]

if __name__ == '__main__':
    d, w, g = eurostat_discharges(), wpp_population(), gbd2023()
    panel = d.merge(w, on=KEYS, how='left', validate='one_to_one').merge(g, on=KEYS, how='left', validate='one_to_one')
    assert panel.wpp_pop.notna().all()
    panel.to_csv(OUT/'panel_eurostat_gbd2023.csv', index=False)
    w.to_csv(OUT/'wpp2024_65plus_5y.csv', index=False)
    receipt = {'inputs': {p.name: sha(p) for p in [RAW/'hlth_co_disch1_S72.json', RAW/'hlth_tinpat1_S72.json', H1, WPP]},
               'rows': len(panel), 'countries': int(panel.country.nunique()),
               'gbd_years': [int(panel.dropna(subset=['gbd_inc']).year.min()), int(panel.dropna(subset=['gbd_inc']).year.max())]}
    (OUT/'panel_receipt.json').write_text(json.dumps(receipt, indent=1, ensure_ascii=False))
    print(panel.shape, 'missing gbd (years<2010 expected):', panel.gbd_inc.isna().sum(), panel[panel.gbd_inc.isna()].year.max())
    print(receipt)
