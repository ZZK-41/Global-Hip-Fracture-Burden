"""Parse Eurostat JSON-stat (demo_pjan population 1 Jan, demo_magec deaths) to long CSV."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import json, sys, itertools
import pandas as pd
def parse(path):
    d = json.load(open(path))
    ids, size = d['id'], d['size']
    cats = [sorted(d['dimension'][k]['category']['index'].items(), key=lambda kv: kv[1]) for k in ids]
    val, st = d.get('value', {}), d.get('status', {})
    rows = []
    strides = [1] * len(size)
    for i in range(len(size) - 2, -1, -1):
        strides[i] = strides[i + 1] * size[i + 1]
    for k, v in val.items():
        k = int(k); rec = {}
        for j, dim in enumerate(ids):
            rec[dim] = cats[j][(k // strides[j]) % size[j]][0]
        rec['value'] = v; rec['flag'] = st.get(str(k), '')
        rows.append(rec)
    return pd.DataFrame(rows)
out = []
for path, name in zip(sys.argv[1:-1:2], sys.argv[2:-1:2]):
    x = parse(path); x['measure'] = name; out.append(x)
df = pd.concat(out)
df = df[df.geo.str.len() == 2]
df['age'] = df.age.str.replace('Y_OPEN', 'Y100').str[1:].astype(int)
df['year'] = df.time.astype(int)
df[['measure', 'geo', 'sex', 'age', 'year', 'value', 'flag']].to_csv(sys.argv[-1], index=False)
print(df.groupby('measure').agg(n=('value', 'size'), geos=('geo', 'nunique'), y0=('year', 'min'), y1=('year', 'max')))
