"""Compare the reproduced results (output/stage4/results and, if rerun, stages 1-3) with the reference result files in Research_Data.
Numeric values use relative tolerance 1e-9 and absolute tolerance 1e-12. Text values must be identical.
Usage: python3 -I compare_results.py"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'config')); import paths
import numpy as np, pandas as pd
# Use the reference manifest so that a missing output cannot silently pass.
manifest = paths.DATA / 'checksums_sha256.txt'
refs = [Path(line.split(None, 1)[1]) for line in manifest.read_text(encoding='utf-8').splitlines()
        if line.strip() and not line.startswith('#')]
refs = [p for p in refs if p.suffix in ('.csv', '.json')]
final = [p for p in refs if p.parent == Path('results')]
if len(set(final)) != 13 or len(final) != 13:
    sys.exit('Expected 13 distinct stage 4 CSV/JSON files in checksums_sha256.txt')
pairs = [(paths.DATA / p, paths.STAGE4 / p) for p in sorted(final)]
for i in (1, 2, 3):
    stage = f'stage{i}'
    if (paths.WORK / stage / 'COMPLETED').is_file():
        items = [p for p in refs if p.parts[:2] == ('intermediate', stage)]
        if not items:
            sys.exit(f'No reference files for {stage} in checksums_sha256.txt')
        for p in sorted(items):
            pairs.append((paths.DATA / p, paths.WORK / p.relative_to('intermediate')))

def flat(x, pre=''):
    if isinstance(x, dict):
        out = {}
        for k, v in x.items(): out.update(flat(v, f'{pre}{k}.'))
        return out
    if isinstance(x, list): return flat({str(i): v for i, v in enumerate(x)}, pre)
    return {pre[:-1]: x}
fails, n = [], 0
for ref, new in pairs:
    if not ref.is_file(): fails.append(f'missing: {ref}'); continue
    if not new.is_file(): fails.append(f'missing: {new}'); continue
    n += 1
    if ref.suffix == '.csv':
        a, b = pd.read_csv(ref), pd.read_csv(new)
        if list(a.columns) != list(b.columns) or len(a) != len(b): fails.append(f'{ref.name}: shape or columns differ'); continue
        for c in a.columns:
            if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
                if not np.allclose(a[c].to_numpy(float), b[c].to_numpy(float), rtol=1e-9, atol=1e-12, equal_nan=True): fails.append(f'{ref.name}: column {c} differs')
            elif not a[c].astype(str).equals(b[c].astype(str)): fails.append(f'{ref.name}: column {c} differs')
    elif ref.suffix == '.json':
        fa, fb = flat(json.load(open(ref))), flat(json.load(open(new)))
        if set(fa) != set(fb): fails.append(f'{ref.name}: keys differ'); continue
        for k in fa:
            x, y = fa[k], fb[k]
            if isinstance(x, (int, float)) and isinstance(y, (int, float)) and not isinstance(x, bool):
                if not np.isclose(x, y, rtol=1e-9, atol=1e-12, equal_nan=True): fails.append(f'{ref.name}: {k} {x} vs {y}')
            elif x != y: fails.append(f'{ref.name}: {k} differs')
print('\n'.join(fails) if fails else f'all {n} CSV/JSON files agree with the reference results')
sys.exit(1 if fails else 0)
