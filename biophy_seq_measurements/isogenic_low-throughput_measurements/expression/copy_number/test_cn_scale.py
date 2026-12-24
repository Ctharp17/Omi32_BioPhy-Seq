"""Plain-assert tests for cn_scale. Run: python biophy_seq_measurements/isogenic_low-throughput_measurements/expression/copy_number/test_cn_scale.py"""
import sys, tempfile, csv
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import cn_scale as cn

ref = cn.load_reference()
L = ref['log10_copies']
assert ref['geno'] == cn.REF_GENO and ref['antibody'] == '5173'
assert abs(ref['copies'] - 10 ** L) < 1e-6 * ref['copies']

# round trip L + (x - x_ref); 5173 itself lands at exactly L
df = pd.DataFrame({'geno': ['0000000000000', '1010001000100', '1111111111111'], 'x': [4.3, 4.2, 4.25]})
xr = cn.ref_value(df, 'x'); assert xr == 4.2
for x in df['x']:
    assert abs((x + cn.offset(xr)) - (L + (x - xr))) < 1e-12
assert abs((xr + cn.offset(xr)) - L) < 1e-12
# delta panel: d + K equals native conversion
xg = 4.3; K = cn.shift_from_germline(xg, xr)
for x in df['x']:
    assert abs(((x - xg) + K) - (x + cn.offset(xr))) < 1e-12

# shifted_axis keeps span and puts ticks on multiples of step inside the window
lo, hi, ticks = cn.shifted_axis(-0.3, 0.3, 0.2, K)
assert abs((hi - lo) - 0.6) < 1e-12 and ticks and all(lo - 1e-9 <= t <= hi + 1e-9 for t in ticks)
assert all(abs(t / 0.2 - round(t / 0.2)) < 1e-8 for t in ticks)
assert len(ticks) in (3, 4)

# ref_value raises on 0 or 2 matches (and ignores NaN)
for bad in (pd.DataFrame({'geno': ['0000000000000'], 'x': [1.0]}),
            pd.DataFrame({'geno': ['1010001000100', '1010001000100'], 'x': [1.0, 2.0]}),
            pd.DataFrame({'geno': ['1010001000100'], 'x': [np.nan]})):
    try:
        cn.ref_value(bad, 'x'); raise SystemExit('ref_value did not raise')
    except ValueError:
        pass
assert cn.ref_value(pd.DataFrame({'geno': ['1010001000100', '1010001000100'], 'x': [1.0, np.nan]}), 'x') == 1.0
# geno restored from an int-like string
assert cn.ref_value(pd.DataFrame({'geno': ['1010001000100'], 'x': [2.0]}), 'x') == 2.0

# record: appends, replaces on same notebook+panel
with tempfile.TemporaryDirectory() as d:
    cn.record('nb', 'p1', 'ds', 4.2, 0.1, d, x_gl=4.3, x_omi=4.25)
    cn.record('nb', 'p2', 'ds', 4.2, 0.1, d)
    cn.record('nb', 'p1', 'ds', 4.2, 0.2, d)
    rows = list(csv.DictReader(open(Path(d) / 'ANCHOR_USED.csv')))
    assert [r['panel'] for r in rows] == ['p2', 'p1'] and float(rows[1]['shift']) == 0.2
print('test_cn_scale: all asserts passed (L = %.4f)' % L)
