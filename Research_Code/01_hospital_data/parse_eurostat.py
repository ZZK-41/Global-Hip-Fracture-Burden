"""Parse Eurostat JSON-stat 2.0 files into tidy CSV."""
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1] / 'config')); import paths  # package layout
import json, sys, itertools
import pandas as pd

def tidy(path):
    d = json.load(open(path))
    ids, sizes = d['id'], d['size']
    cats = []
    for k in ids:
        idx = d['dimension'][k]['category']['index']
        inv = sorted(idx.items(), key=lambda kv: kv[1])
        cats.append([c for c, _ in inv])
    vals = d.get('value', {})
    status = d.get('status', {})
    rows = []
    # strides
    strides = [1]*len(sizes)
    for i in range(len(sizes)-2, -1, -1):
        strides[i] = strides[i+1]*sizes[i+1]
    for flat_s, v in vals.items():
        flat = int(flat_s)
        rec = {}
        rem = flat
        for i, k in enumerate(ids):
            pos = rem // strides[i]; rem = rem % strides[i]
            rec[k] = cats[i][pos]
        rec['value'] = v
        rec['flag'] = status.get(flat_s, '')
        rows.append(rec)
    df = pd.DataFrame(rows)
    geo_labels = d['dimension']['geo']['category']['label']
    df['geo_name'] = df.geo.map(geo_labels)
    return df, d.get('updated')

if __name__ == '__main__':
    for p in sys.argv[1:]:
        df, upd = tidy(p)
        out = p.replace('.json', '.csv')
        df.to_csv(out, index=False)
        print(p, 'updated', upd, df.shape, 'geos', df.geo.nunique(), 'years', df.time.min(), df.time.max())
