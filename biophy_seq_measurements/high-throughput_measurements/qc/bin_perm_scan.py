"""bin_perm_scan.py - follow-up to bin_swap_diagnostic.py for rep j concentration 5.

Shows: (1) the rank correlation of rep j c5 with c4 and c6 under all 24 relabellings of the four
bins (the 2<->4 transposition, bin order (1, 4, 3, 2), restores it to +0.858); (2) a
cross-concentration scan asking whether the c5 libraries match any other concentration in any
replicate (only |rho| > 0.35 is printed; none are); (3) read depth per bin at c3-c7 in rep j.

Reads: the UNCORRECTED assembled count table (default
results_Omi-32/raw_outputs/20260910_psr_rep3-4_binfix_FINAL/count_table.tsv, or the path given as
the first argument). The replicate list is j and l.

Expected output: (1,4,3,2) = +0.858 / +0.858; identity = -0.190 / -0.211; 1<->4 swap
(4,2,3,1) = -0.460 / -0.446; section 2 prints no rows; section 3 prints c3-c7 with c5 bin2 =
7,014,363 and bin4 = 4,943,199 reads.

Usage: python3 bin_perm_scan.py [path/to/count_table.tsv]
"""
import os, re, itertools
import numpy as np
import pandas as pd

import sys
# The UNCORRECTED assembled count table ships in the repo at this path (the correction is applied at run time into count_table_corrected.tsv, which is not shipped).
# Usage: python3 <script> [path/to/count_table.tsv]
_HERE = os.path.dirname(os.path.abspath(__file__))
CT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(_HERE, "..", "results_Omi-32", "raw_outputs", "20260910_psr_rep3-4_binfix_FINAL", "count_table.tsv")
MIN_TOTAL = 50
REP, CONC = "j", 5


def spearman(x, y):
    rx = pd.Series(x).rank().to_numpy(); ry = pd.Series(y).rank().to_numpy()
    rx -= rx.mean(); ry -= ry.mean()
    d = np.sqrt((rx**2).sum() * (ry**2).sum())
    return float((rx * ry).sum() / d) if d else np.nan


df = pd.read_csv(CT, sep="\t", dtype={"geno": str})
pat = re.compile(r"^Omi32_([a-z])_(\d+)_(\d+)$")
cols = {c: pat.match(c).groups() for c in df.columns[1:] if pat.match(c)}
cols = {c: (r, int(k), int(b)) for c, (r, k, b) in cols.items()}


def com(rep, conc, order=None):
    sel = {b: c for c, (r, k, b) in cols.items() if r == rep and k == conc}
    bins = sorted(sel)
    if len(bins) != 4:
        return None, None
    names = [sel[b] for b in bins]
    if order is not None:
        names = [sel[b] for b in order]
    M = np.column_stack([df[n].to_numpy(float) for n in names])
    tot = M.sum(axis=1); keep = tot >= MIN_TOTAL
    F = M[keep] / tot[keep][:, None]
    return np.where(keep)[0], F @ np.array(bins, float)


def rho_vs(idx, vals, rep, conc):
    i1, c1 = com(rep, conc)
    if i1 is None:
        return np.nan, 0
    common = np.intersect1d(idx, i1)
    if len(common) < 100:
        return np.nan, len(common)
    a = pd.Series(vals, index=idx).loc[common].to_numpy()
    b = pd.Series(c1, index=i1).loc[common].to_numpy()
    return spearman(a, b), len(common)


print("=" * 72)
print(f"1. All 24 bin relabellings of rep {REP} concentration {CONC}")
print("=" * 72)
print(f"{'bin order':>14} {'rho vs c4':>10} {'rho vs c6':>10} {'mean':>8}")
res = []
for perm in itertools.permutations([1, 2, 3, 4]):
    i0, c0 = com(REP, CONC, order=list(perm))
    r4, _ = rho_vs(i0, c0, REP, 4)
    r6, _ = rho_vs(i0, c0, REP, 6)
    res.append((perm, r4, r6, np.mean([r4, r6])))
for perm, r4, r6, m in sorted(res, key=lambda t: -t[3]):
    tag = "  <- identity" if perm == (1, 2, 3, 4) else ("  <- 1<->4 swap" if perm == (4, 2, 3, 1) else "")
    print(f"{str(perm):>14} {r4:>+10.3f} {r6:>+10.3f} {m:>+8.3f}{tag}")

print()
print("=" * 72)
print(f"2. Does rep {REP} conc {CONC} match a different concentration?")
print("=" * 72)
i0, c0 = com(REP, CONC)
print(f"{'against':>22} {'rho':>8} {'n':>7}")
for rep in ["j", "l"]:
    for conc in range(1, 14):
        if rep == REP and conc == CONC:
            continue
        r, n = rho_vs(i0, c0, rep, conc)
        if not np.isnan(r) and abs(r) > 0.35:
            print(f"{rep + ' c' + str(conc):>22} {r:>+8.3f} {n:>7}")
print("  (only |rho| > 0.35 shown)")

print()
print("=" * 72)
print("3. Read depth at rep j concentration 5 vs neighbours")
print("=" * 72)
for conc in [3, 4, 5, 6, 7]:
    sel = {b: c for c, (r, k, b) in cols.items() if r == REP and k == conc}
    tots = {b: int(df[sel[b]].sum()) for b in sorted(sel)}
    print(f"  c{conc}: " + "  ".join(f"bin{b}={t:>9,}" for b, t in tots.items()))
