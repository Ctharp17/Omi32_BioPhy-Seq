"""Absolute copy-number display helper (display mask only).

Converts log10 expression values to log10 IgG copies per cell by adding a constant that anchors
variant 5173 (1010001000100) to its bead-calibrated copy number L, read at run time from
analysis/reference_copy_number.csv (written by
copy_number/reference_copy_number.ipynb). Nothing here is hard-coded.

    log10 copies(v) = L + (x_v - x_5173)             x on a dataset's native log10 scale
    log10 copies(v) = d_v + K,  K = L + x_gl - x_5173   d_v = x_v - x_gl (delta from germline)

"""
import csv
import os
from pathlib import Path

import numpy as np
import pandas as pd

REF_GENO = '1010001000100'          # 5173
_REPO = Path(__file__).resolve().parents[3]
REF_CSV = Path(__file__).resolve().parent / 'analysis' / 'reference_copy_number.csv'
ABS_EXPR_LABEL = 'expression\n(log$_{10}$ copy #$_{\\mathit{app}}$)'   # one place to change units text

_ANCHOR_COLS = ['notebook', 'panel', 'dataset', 'x_5173', 'shift', 'shift_kind', 'L', 'runs',
                'reference_created', 'germline_abs', 'omi32_abs', 'x_5173_abs']


def load_reference() -> dict:
    """{'log10_copies', 'copies', 'antibody', 'geno', 'runs', 'created'} from REF_CSV.
    
    """
    df = pd.read_csv(REF_CSV, dtype={'reference_geno': str, 'reference_antibody': str})
    assert len(df) == 1, f'{REF_CSV} must have exactly one row'
    r = df.iloc[0]
    geno = str(r['reference_geno']).zfill(13)
    assert geno == REF_GENO, f'reference geno {geno} != {REF_GENO}'
    return {'log10_copies': float(r['log10_igg_copies']), 'copies': float(r['igg_copies']),
            'antibody': str(r['reference_antibody']), 'geno': geno,
            'runs': str(r['runs']), 'created': str(r['created'])}


def ref_value(df, value_col, geno_col='geno') -> float:
    """x_5173 in df: the one non-NaN value_col at REF_GENO. Raises unless exactly one."""
    g = df[geno_col].astype(str).str.zfill(13)
    vals = df.loc[g == REF_GENO, value_col]
    vals = vals[np.isfinite(vals.astype(float))]
    if len(vals) != 1:
        raise ValueError(f'expected exactly one non-NaN {value_col!r} for {REF_GENO}, found {len(vals)}')
    return float(vals.iloc[0])


def offset(x_ref) -> float:
    """L - x_ref (add to native log10 values)."""
    return load_reference()['log10_copies'] - float(x_ref)


def shift_from_germline(x_gl, x_ref) -> float:
    """K = L + x_gl - x_ref (add to delta-from-germline values)."""
    return load_reference()['log10_copies'] + float(x_gl) - float(x_ref)


def shifted_axis(lo, hi, step, shift):
    """Window (lo+shift, hi+shift) - same span and clipping as the delta panel - and ticks at
    multiples of `step` inside it."""
    lo2, hi2 = lo + shift, hi + shift
    k0 = int(np.ceil(lo2 / step - 1e-9))
    k1 = int(np.floor(hi2 / step + 1e-9))
    ticks = [round(k * step, 10) for k in range(k0, k1 + 1)]
    return lo2, hi2, ticks


def record(notebook, panel, dataset, x_ref, shift, out_dir, shift_kind='offset',
           x_gl=None, x_omi=None):
    """Append (or replace, keyed on notebook+panel) a row in out_dir/ANCHOR_USED.csv.
    shift_kind: 'offset' (native values: abs = x + shift) or 'from_germline' (delta panels).
    x_gl / x_omi: native values of germline / Omi-32 in this dataset, for ANCHOR_REPORT.md."""
    ref = load_reference()
    L = ref['log10_copies']
    row = {'notebook': notebook, 'panel': panel, 'dataset': dataset, 'x_5173': float(x_ref),
           'shift': float(shift), 'shift_kind': shift_kind, 'L': L, 'runs': ref['runs'],
           'reference_created': ref['created'],
           'germline_abs': (L + x_gl - x_ref) if x_gl is not None else '',
           'omi32_abs': (L + x_omi - x_ref) if x_omi is not None else '',
           'x_5173_abs': L}
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / 'ANCHOR_USED.csv'
    rows = []
    if path.exists():
        with open(path, newline='') as f:
            rows = [r for r in csv.DictReader(f) if not (r['notebook'] == notebook and r['panel'] == panel)]
    rows.append({k: row[k] for k in _ANCHOR_COLS})
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=_ANCHOR_COLS)
        w.writeheader()
        w.writerows(rows)
    return path
