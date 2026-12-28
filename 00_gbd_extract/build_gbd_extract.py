"""Build the GBD 2023 analysis extract from the zip files downloaded from the GBD Results Tool.
Query (GBD 2023; see Research_Data/EXTERNAL_INPUTS.md): measure Incidence; causes Injuries (687) and Falls (697); nature of injury
Fracture of hip (rei 260); 204 countries and territories; sexes Male and Female; ages 50-54 to 95+ years (age ids 15-20, 30-32, 235);
years 2010-2023; metrics Number and Rate. The Results Tool splits large requests, so several zip files may be needed.
The script stacks the CSV files, checks that duplicate cells agree, keeps one row per cell, checks that the grid is complete
(228 480 cells), and writes paths.GBD_EXTRACT. Usage: python3 -I build_gbd_extract.py [zip ...]  (default: every zip in
paths.GBD_DOWNLOADS / 'extract_2010_2023', the folder for the downloads of this query)."""
import sys, io, zipfile, itertools
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'config')); import paths
import pandas as pd
KEY = ['population_group_id', 'location_id', 'year', 'age_id', 'sex_id', 'cause_id', 'rei_id', 'measure_id', 'metric_id']
AGES = [15, 16, 17, 18, 19, 20, 30, 31, 32, 235]; YEARS = list(range(2010, 2024)); CAUSES = [687, 697]
zips = [Path(a) for a in sys.argv[1:]] or sorted((paths.GBD_DOWNLOADS / 'extract_2010_2023').glob('*.zip'))
assert zips, 'no GBD downloads found; see Research_Data/EXTERNAL_INPUTS.md'
parts = []
for z in zips:
    with zipfile.ZipFile(z) as zf:
        assert zf.testzip() is None, f'corrupt zip: {z}'
        for name in zf.namelist():
            if not name.lower().endswith('.csv'): continue
            assert 'GBD_2023' in name, f'not a GBD 2023 file: {name}'
            d = pd.read_csv(io.BytesIO(zf.read(name)))
            if 'population_group_id' not in d: d['population_group_id'] = 1
            d = d[(d.rei_id == 260) & d.cause_id.isin(CAUSES) & (d.measure_id == 6) & d.age_id.isin(AGES) & d.sex_id.isin([1, 2]) & d.year.isin(YEARS) & d.metric_id.isin([1, 3])]
            if len(d): d['source_csv'] = name; parts.append(d)
assert parts, 'no matching GBD 2023 rows found'
d = pd.concat(parts, ignore_index=True)
for c in KEY: d[c] = pd.to_numeric(d[c], errors='raise').astype('int64')
dup = d[d.duplicated(KEY, keep=False)]
if len(dup):
    spread = dup.groupby(KEY)[['val', 'lower', 'upper']].agg(lambda s: s.max() - s.min()).max().max()
    assert spread == 0, f'duplicate cells disagree (max difference {spread})'
u = d.drop_duplicates(KEY).sort_values(KEY).reset_index(drop=True)
locs = sorted(u.location_id.unique()); assert len(locs) == 204, f'{len(locs)} locations; 204 countries and territories expected'
expected = set(itertools.product([1], locs, YEARS, AGES, [1, 2], CAUSES, [260], [6], [1, 3]))
observed = set(u[KEY].itertuples(index=False, name=None))
assert expected == observed, f'grid incomplete: {len(expected - observed)} missing, {len(observed - expected)} extra'
u.to_csv(paths.GBD_EXTRACT, index=False, compression={'method': 'gzip', 'mtime': 0})
print(f'{paths.GBD_EXTRACT.name}: {len(u)} rows, {len(locs)} locations, from {len(zips)} zip files')
