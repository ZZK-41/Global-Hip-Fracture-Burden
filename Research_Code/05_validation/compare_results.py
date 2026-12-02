"""Compare the reproduced results (output/stage4/results and, if rerun, stages 1-3) with the published result files in Research_Data.
Numeric columns must agree to a relative tolerance of 1e-9; text columns must be identical.
Usage: python3 -I compare_results.py"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'config')); import paths
import numpy as np, pandas as pd
pairs = [(paths.DATA / 'results' / p.name, p) for p in sorted((paths.STAGE4 / 'results').glob('*')) if (paths.DATA / 'results' / p.name).exists()]
for i in (1, 2, 3):
    if (paths.WORK / f'stage{i}' / 'COMPLETED').exists():
        for p in sorted((paths.INTERMEDIATE / f'stage{i}').rglob('*.*')):
            pairs.append((p, paths.WORK / f'stage{i}' / p.relative_to(paths.INTERMEDIATE / f'stage{i}')))
def flat(x, pre=''):
    if isinstance(x, dict):
        out = {}
        for k, v in x.items(): out.update(flat(v, f'{pre}{k}.'))
        return out
    if isinstance(x, list): return flat({str(i): v for i, v in enumerate(x)}, pre)
    return {pre[:-1]: x}
fails, n = [], 0
for ref, new in pairs:
    if not new.exists(): fails.append(f'missing: {new}'); continue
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
print('\n'.join(fails) if fails else f'all {n} files agree with the published results')
sys.exit(1 if fails else 0)
