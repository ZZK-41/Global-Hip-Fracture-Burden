"""Fetch IHME GBD 2023 Sources Tool listings (non-fatal component 5, cause Injuries 687) for selected countries and
extract the latest year mentioned in the titles or citations of potential hospital or claims sources. Public metadata only."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import json, re, sys, time, subprocess
from pathlib import Path
HERE = paths.STAGE1
RAW = paths.IHME_SOURCES
RAW.mkdir(parents=True, exist_ok=True)
LOC = {'Austria':75,'Belgium':76,'Switzerland':94,'Cyprus':77,'Czechia':47,'Germany':81,'Denmark':78,'Spain':92,'Finland':79,
       'France':80,'Croatia':46,'Hungary':48,'Ireland':84,'Italy':86,'Lithuania':60,'Luxembourg':87,'Latvia':59,'Malta':88,
       'Netherlands':89,'Norway':90,'Poland':51,'Portugal':91,'Romania':52,'Serbia':53,'Slovakia':54,'Slovenia':55,'Sweden':93,
       'Türkiye':155,'United Kingdom':95,'Chile':98,'Canada':101,'Mexico':130,'Thailand':18,'Ecuador':122}
rows = []
for name, lid in LOC.items():
    url = f'https://sources.healthdata.org/collection/sources-2023?components=5&locations={lid}&causes=687'
    out = RAW / f'sources2023_{lid}.html'
    if not out.exists():
        subprocess.run(['curl', '-s', '-m', '60', '-o', str(out), url], check=False)
        time.sleep(1)
    s = out.read_text(encoding='utf-8', errors='ignore')
    m = re.search(r'window\.sources = (\[.*?\]);\s*\n', s, re.S)
    src = json.loads(m.group(1)) if m else []
    for r in src:
        title = (r.get('primary_title') or r.get('title') or '')
        cit = r.get('citation') or ''
        yrs = [int(y) for y in re.findall(r'(?<!\d)(19[89]\d|20[0-2]\d)(?!\d)', title + ' ' + cit)]
        rows.append(dict(country=name, nid=r.get('nid'), type=r.get('primary_type'), title=title, metadata_count=r.get('metadata_count'),
                         max_year_in_title=max(yrs) if yrs else None,
                         hospital_like=bool(re.search(r'hospital|discharge|inpatient|claims|insurance|morbidity|admission|DRG|CMBD|PMSI|episode|patient regist|medical regist', title + cit, re.I))))
import pandas as pd
D = pd.DataFrame(rows)
D.to_csv(HERE / 'derived' / 'gbd2023_injury_sources.csv', index=False)
h = D[D.hospital_like]
summ = D.groupby('country').agg(sources=('nid', 'nunique')).join(
    h.groupby('country').agg(hospital_sources=('nid', 'nunique'), latest_hospital_year=('max_year_in_title', 'max'),
                             hospital_metadata_rows=('metadata_count', 'sum')))
summ.to_csv(HERE / 'derived' / 'gbd2023_injury_sources_summary.csv')
pd.set_option('display.width', 250)
print(summ.sort_values('latest_hospital_year').to_string())
