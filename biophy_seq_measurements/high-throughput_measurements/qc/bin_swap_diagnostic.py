"""
bin_swap_diagnostic.py - localise the rep j concentration 5 problem, and test a 1<->4 bin swap.

Shows: for every (replicate, concentration) the centre-of-mass (COM) rank correlation with its
neighbouring concentrations. COM = sum_b b * f_b is a per-genotype proxy for where a variant sits
in the fluorescence distribution, and it should vary smoothly with concentration. Rep j
concentration 5 is the one cell that anti-correlates with both neighbours; a 1<->4 swap there
makes it worse, which is what bin_perm_scan.py then follows up.

Reads: the UNCORRECTED assembled count table (default
results_Omi-32/raw_outputs/20260910_psr_rep3-4_binfix_FINAL/count_table.tsv, or the path given as
the first argument). Replicates are taken from the column names (Omi32_<rep>_<conc>_<bin>).

Expected output (replicates j and l): rep j c5 as-is -0.201 (c4 -0.190, c6 -0.211); the 1<->4 swap
gives -0.453; the baseline over the other 25 (rep, concentration) cells is median +0.592,
5th percentile +0.071.

Usage: python3 bin_swap_diagnostic.py [path/to/count_table.tsv]


Method notes (original header):

Test whether rep j concentration 5 bins 1 and 4 were swapped at the sequencing stage.

Logic: within one (replicate, concentration), each genotype's reads distribute across the
4 sort bins. Summarize that as a center of mass, COM = sum_b b * f_b. COM is a per-genotype
proxy for where that variant sits in the fluorescence distribution, and it should vary
smoothly across adjacent concentrations. If two bins were swapped in sequencing, the
genotype ordering at that concentration is scrambled relative to its neighbors, so the
rank correlation with concentration c-1 and c+1 drops. Undoing the swap should restore it.

Reports every (replicate, concentration) so rep j conc 5 is judged against a baseline
rather than in isolation.
"""
import os, re
import numpy as np
import pandas as pd

import sys
# The UNCORRECTED assembled count table ships in the repo at this path (the correction is applied at run time into count_table_corrected.tsv, which is not shipped).
# Usage: python3 <script> [path/to/count_table.tsv]
_HERE = os.path.dirname(os.path.abspath(__file__))
CT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(_HERE, "..", "results_Omi-32", "raw_outputs", "20260910_psr_rep3-4_binfix_FINAL", "count_table.tsv")
MIN_TOTAL = 50          # min reads for a genotype at a concentration to be used
SWAP = ("j", 5, 1, 4)   # replicate, concentration, bin_a, bin_b


def spearman(x, y):
    """Rank correlation without scipy."""
    rx = pd.Series(x).rank().to_numpy()
    ry = pd.Series(y).rank().to_numpy()
    rx = rx - rx.mean(); ry = ry - ry.mean()
    d = np.sqrt((rx**2).sum() * (ry**2).sum())
    return float((rx * ry).sum() / d) if d else np.nan


def load():
    df = pd.read_csv(CT, sep="\t", dtype={"geno": str})
    pat = re.compile(r"^Omi32_([a-z])_(\d+)_(\d+)$")
    cols = {}
    for c in df.columns[1:]:
        m = pat.match(c)
        if m:
            cols[c] = (m.group(1), int(m.group(2)), int(m.group(3)))
    return df, cols


def com_matrix(df, cols, rep, conc, swap=False):
    """Per-genotype center of mass across bins. Returns (geno_index, com) for kept genos."""
    sel = {b: c for c, (r, k, b) in cols.items() if r == rep and k == conc}
    bins = sorted(sel)
    if len(bins) != 4:
        return None, None
    if swap:
        _, _, a, b = SWAP
        sel = dict(sel)
        sel[a], sel[b] = sel[b], sel[a]
    M = np.column_stack([df[sel[b]].to_numpy(float) for b in bins])
    tot = M.sum(axis=1)
    keep = tot >= MIN_TOTAL
    F = M[keep] / tot[keep][:, None]
    com = F @ np.array(bins, dtype=float)
    return np.where(keep)[0], com


def neighbour_corr(df, cols, rep, conc, swap_at=None):
    """Mean rank correlation of this concentration's COM with c-1 and c+1."""
    out = []
    i0, c0 = com_matrix(df, cols, rep, conc, swap=(swap_at == conc))
    if i0 is None:
        return np.nan, []
    for other in (conc - 1, conc + 1):
        i1, c1 = com_matrix(df, cols, rep, other, swap=(swap_at == other))
        if i1 is None:
            continue
        common = np.intersect1d(i0, i1)
        if len(common) < 100:
            continue
        a = pd.Series(c0, index=i0).loc[common].to_numpy()
        b = pd.Series(c1, index=i1).loc[common].to_numpy()
        out.append((other, spearman(a, b), len(common)))
    vals = [v for _, v, _ in out]
    return (float(np.mean(vals)) if vals else np.nan), out


def main():
    df, cols = load()
    reps = sorted({r for r, _, _ in cols.values()})
    concs = sorted({k for _, k, _ in cols.values()})
    print(f"count table: {len(df)} genotypes, reps={reps}, concentrations={concs}")
    print(f"genotype filter: >= {MIN_TOTAL} reads summed over the 4 bins\n")

    print(f"{'rep':>4} {'conc':>5} {'mean rho vs neighbours':>24} {'detail'}")
    print("-" * 78)
    rows = []
    for rep in reps:
        for conc in concs:
            mean_rho, detail = neighbour_corr(df, cols, rep, conc)
            if np.isnan(mean_rho):
                continue
            det = "  ".join(f"c{o}:{v:+.3f}(n={n})" for o, v, n in detail)
            flag = ""
            rows.append((rep, conc, mean_rho))
            print(f"{rep:>4} {conc:>5} {mean_rho:>24.3f}   {det}{flag}")
        print()

    rep, conc, a, b = SWAP
    print("=" * 78)
    print(f"SWAP TEST — rep {rep}, concentration {conc}, bins {a} <-> {b}")
    print("=" * 78)
    before, det_b = neighbour_corr(df, cols, rep, conc)
    after, det_a = neighbour_corr(df, cols, rep, conc, swap_at=conc)
    print(f"  as-is    mean rho = {before:+.3f}   " +
          "  ".join(f"c{o}:{v:+.3f}" for o, v, _ in det_b))
    print(f"  swapped  mean rho = {after:+.3f}   " +
          "  ".join(f"c{o}:{v:+.3f}" for o, v, _ in det_a))
    print(f"  change   {after - before:+.3f}")

    peers = [r for r in rows if not (r[0] == rep and r[1] == conc)]
    med = float(np.median([v for _, _, v in peers]))
    lo = float(np.percentile([v for _, _, v in peers], 5))
    print(f"\n  baseline across all other (rep, conc): median {med:+.3f}, 5th pct {lo:+.3f}")
    print("\n  Reading: if the swap is real, 'as-is' should sit well below the baseline")
    print("  and 'swapped' should land back inside it. If 'as-is' is already normal,")
    print("  the libraries were not swapped and the sample sheet should not be edited.")


if __name__ == "__main__":
    main()
