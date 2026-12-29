"""Stage 3: combine and check the three GBD 2023 downloads.
Usage: python3 -I gbd_extract.py <zip f840f4ef> <zip 772954e6> <zip dd43974f>   (input archives are read-only)
  f840f4ef: Injuries x Fracture of hip, 2010-2021 (GBD 2023)
  772954e6: Injuries x Fracture of hip and Fracture of femur, other than femoral neck, 2000-2010
  dd43974f: the same two natures of injury, 2010-2023
All: incidence, Number and Rate, 51 locations (incl. Global, England, Scotland), ages 50-54 ... 95+ and All ages, male and female.
Initial grid and location checks include the Global rows. They are removed before checking overlap and building the
50-location extract. Location 8 is excluded from this Stage 3 comparison. Outputs include
derived/gbd2023_hip_femur_50loc_2000_2023.csv.gz and results/gbd_extract_checks.json."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import sys, json, zipfile
from pathlib import Path
import numpy as np, pandas as pd
HERE = paths.STAGE3; ROOT = paths.CODE
H1 = paths.GBD_EXTRACT
KEY = ['location_id', 'sex_name', 'age_id', 'rei_name', 'metric_name', 'year']
def read(p):
    z = zipfile.ZipFile(p); names = z.namelist()
    csv = [n for n in names if n.endswith('.csv')]; assert len(csv) == 1, names
    cit = [n for n in names if 'citation' in n.lower()]
    return pd.read_csv(z.open(csv[0])), (z.read(cit[0]).decode('utf-8', 'replace') if cit else '')
F = {}
for a in sys.argv[1:4]:
    tag = Path(a).name.split('-')[2]; F[tag] = read(a)
chk = {}
for tag, (d, cit) in F.items():
    grid = d.location_id.nunique() * d.age_id.nunique() * d.sex_name.nunique() * d.year.nunique() * d.rei_name.nunique() * d.metric_name.nunique()
    chk[tag] = dict(rows=len(d), grid_complete=bool(len(d) == grid and not d.duplicated(KEY).any()), locations=int(d.location_id.nunique()),
                    has_location_8=bool((d.location_id == 8).any()), years=[int(d.year.min()), int(d.year.max())], ages=int(d.age_id.nunique()),
                    rei=sorted(d.rei_name.unique()), measure=sorted(d.measure_name.unique()), cause=sorted(d.cause_name.unique()),
                    citation_gbd2023=('GBD 2023' in cit or 'Global Burden of Disease Study 2023' in cit), citation_gbd2021=('GBD 2021' in cit))
f, e, m = (F[k][0] for k in ('f840f4ef', '772954e6', 'dd43974f'))
assert set(f.location_name) == set(e.location_name) == set(m.location_name)
f, e, m = (d[d.location_name != 'Global'] for d in (f, e, m))   # Global aggregate not used (includes location_id 8)
assert f.location_name.nunique() == 50
def maxrel(a, b, cols=('val', 'lower', 'upper')):
    j = a.merge(b, on=KEY, suffixes=('_a', '_b'), validate='one_to_one')
    return len(j), float(max((np.abs(j[c + '_a'] - j[c + '_b']) / np.abs(j[c + '_b']).clip(lower=1e-12)).max() for c in cols))
chk['overlap_2010_772954e6_vs_dd43974f'] = dict(zip(('cells', 'max_rel_diff'), maxrel(e[e.year == 2010], m[m.year == 2010])))
chk['f840f4ef_vs_dd43974f_hip_2010_2021'] = dict(zip(('cells', 'max_rel_diff'), maxrel(f, m[(m.rei_name == 'Fracture of hip') & m.year.between(2010, 2021)])))
h = pd.read_csv(H1); h = h[(h.cause_id == 687) & h.sex_name.isin(['Female', 'Male']) & (h.location_id != 8)]
mh = m[(m.rei_name == 'Fracture of hip') & m.location_id.isin(h.location_id) & m.age_id.isin(h.age_id)]
chk['dd43974f_vs_earlier_H1_extract_hip_2010_2023'] = dict(zip(('cells', 'max_rel_diff'), maxrel(mh, h[h.location_id.isin(mh.location_id)][KEY + ['val', 'lower', 'upper']])))
C = pd.concat([e[e.year < 2010], m], ignore_index=True)
cols = ['location_id', 'location_name', 'sex_name', 'age_id', 'age_name', 'rei_name', 'metric_name', 'year', 'val', 'lower', 'upper']
C = C[cols].sort_values(KEY).reset_index(drop=True)
assert not C.duplicated(KEY).any() and C.year.nunique() == 24 and (C.location_id != 8).all()
C.to_csv(HERE / 'derived/gbd2023_hip_femur_50loc_2000_2023.csv.gz', index=False, compression={'method': 'gzip', 'mtime': 0})
chk['combined'] = dict(rows=len(C), years=[int(C.year.min()), int(C.year.max())], global_aggregate_dropped=True, locations=sorted(C.location_name.unique()))
(HERE / 'results/gbd_extract_checks.json').write_text(json.dumps(chk, indent=1, ensure_ascii=False))
print(json.dumps({k: v for k, v in chk.items() if k != 'combined'}, indent=1, ensure_ascii=False)); print('combined rows', len(C))
