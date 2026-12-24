"""
19a_cao_rederive.py -- SPEC_19b: surface the FULL cached Cao mutation calls
(dest residues + alleles already computed, no ANARCI/IgBLAST re-run) and
extend the per-allele S5F tables to the handful of Cao focal-tier alleles not
already in the canonical tables. Unblocks Cao's participation in
19_donor_aware_enrichment.py at full resolution (position + substitution,
germline + family), antibody/clonotype-level (Cao has no donor column).

Does NOT modify any prior script or overwrite any canonical output.
Reuses, by dynamic import (seqproc._load_module), without modification:
  code/06d_coupling.py      -- _compute_clonotype_no_donor
  code/08_targeting_null.py -- compute_propensities (the S5F model itself --
                                NOT reimplemented here)

Inputs:
    qc/seqproc_cao-main_status.tsv     (cached full Cao mutation calls --
                                         the expensive IgBLAST+ANARCI step)
    qc/seqproc_cao-batch1_status.tsv   (optional, parity only)
    result/shm_targeting_null.tsv      (canonical S5F position table)
    qc/s5f_per_substitution_E.tsv      (canonical S5F per-substitution table)

Outputs:
    result/standardized_cao_main_full.tsv     (NEW -- does not overwrite
                                                standardized_cao_main.tsv)
    result/standardized_cao_batch1_full.tsv   (NEW, parity only)
    result/shm_targeting_null_cao_ext.tsv     (extension, NOT merged into
                                                the canonical file)
    qc/s5f_per_substitution_E_cao_ext.tsv     (extension, ditto)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

d06 = seqproc._load_module("d06", "06d_coupling.py")
d08 = seqproc._load_module("d08", "08_targeting_null.py")
_compute_clonotype_no_donor = d06._compute_clonotype_no_donor
compute_propensities = d08.compute_propensities

FULL_COLS = ['id', 'chain', 'status', 'germline_gene', 'germline_allele', 'n_mutations',
             'mutations', 'covered_positions', 'cdr3_aa', 'v_gene_raw', 'j_gene_raw',
             'has_51', 'has_55', 'has_58', 'has_28', 'has_32', 'clonotype']


# ====================================================================== Step 1 =

def widen_status_file(status_path, out_path, label):
    if not status_path.exists():
        print(f"SKIP {label}: {status_path} absent (optional parity dataset)")
        return None
    status = pd.read_csv(status_path, sep='\t', dtype=str, keep_default_na=False)
    n_total = len(status)
    status = status[status['status'].isin(['ok', 'no_allele_fallback'])].copy()
    status = status.reset_index(drop=True)
    status['clonotype'] = _compute_clonotype_no_donor(status)

    out = status[FULL_COLS[:-1] + ['clonotype']].copy()
    # has_* columns are '' for the chain's non-applicable positions (e.g. has_28
    # on an HC row) -- carried through exactly as the status file has them,
    # never coerced to 0/False (that would misrepresent "not this chain's node"
    # as "observed germline").
    out.to_csv(out_path, sep='\t', index=False)
    print(f"wrote: {out_path} ({len(out)} rows; status file had {n_total} total, "
          f"{len(out)} ok/no_allele_fallback)")

    for chain, germline_gene in [('HC', 'IGHV3-33'), ('LC', 'IGKV3-20')]:
        n = ((out['chain'] == chain) & (out['germline_gene'] == germline_gene)).sum()
        print(f"  {label} {germline_gene} ({chain}) antibodies: {n}")

    return out


def spot_check(full_df, narrow_path):
    """Verify 2: the widening is lossless -- for one Cao IGHV3-33 antibody,
    its mutations string + germline_allele reproduce the same has_* booleans
    already in standardized_cao_main.tsv."""
    if not narrow_path.exists():
        print(f"SKIP spot-check: {narrow_path} absent")
        return
    narrow = pd.read_csv(narrow_path, sep='\t', dtype=str, keep_default_na=False)
    cand = full_df[(full_df['chain'] == 'HC') & (full_df['germline_gene'] == 'IGHV3-33')]
    if len(cand) == 0:
        print("SKIP spot-check: no IGHV3-33 antibody found")
        return
    row = cand.iloc[0]
    narrow_row = narrow[(narrow['id'] == row['id']) & (narrow['chain'] == 'HC')]
    if len(narrow_row) == 0:
        print(f"SPOT-CHECK WARNING: {row['id']} not found in {narrow_path}")
        return
    narrow_row = narrow_row.iloc[0]
    ok = True
    for pos in ('51', '55', '58'):
        full_val = row[f'has_{pos}']
        narrow_val = narrow_row[f'has_{pos}']
        full_bool = full_val not in ('', 'nan') and float(full_val) == 1.0
        narrow_bool = narrow_val not in ('', 'nan') and float(narrow_val) == 1.0
        if full_bool != narrow_bool:
            ok = False
            print(f"  MISMATCH at {pos}: full={full_val} narrow={narrow_val}")
    print(f"spot-check ({row['id']}, IGHV3-33): has_51/55/58 reconcile with "
          f"standardized_cao_main.tsv -- {'OK' if ok else 'MISMATCH'}")


# ====================================================================== Step 2 =

def missing_focal_alleles(full_df):
    """Alleles present in the Cao family tiers (IGHV3-/IGKV3-/IGKV3D-) but
    absent from the canonical S5F position table -- the ONLY alleles that
    need extending (per spec: keep the extension to what's actually needed)."""
    canonical = pd.read_csv(cfg.RESULT / 'shm_targeting_null.tsv', sep='\t',
                             dtype={'kabat_pos': str})
    canon_alleles = set(canonical['germline_allele'].unique())

    out = []
    for chain, prefixes in [('HC', ['IGHV3-']), ('LC', ['IGKV3-', 'IGKV3D-'])]:
        sub = full_df[(full_df['chain'] == chain) &
                       (full_df['germline_gene'].apply(lambda g, ps=prefixes: any(g.startswith(p) for p in ps)))]
        for allele in sorted(sub['germline_allele'].unique()):
            if allele and allele not in canon_alleles:
                out.append((allele, chain))
    return out


def resolve_and_compute(allele, chain):
    """compute_propensities verbatim (no reimplementation); if the allele
    isn't directly in the IMGT nt/Kabat reference, apply the standard Wu
    D-duplicate-gene merge (IGKV3D-X -> IGKV3-X), then fall back to the
    gene's *01 allele. Returns (props_df_or_None, resolved_allele, how).
    """
    d = compute_propensities(allele, chain)
    if d is not None:
        return d, allele, 'direct'

    if 'V3D-' in allele:
        merged = allele.replace('V3D-', 'V3-')
        d = compute_propensities(merged, chain)
        if d is not None:
            return d, merged, 'merged'

    gene = allele.split('*')[0]
    fallback_allele = gene + '*01'
    d = compute_propensities(fallback_allele, chain)
    if d is not None:
        return d, fallback_allele, 'rep_allele_fallback'

    return None, None, 'absent_from_reference'


def build_extension(missing):
    pos_rows, sub_rows, mapped_from = [], [], {}
    for allele, chain in missing:
        d, resolved, how = resolve_and_compute(allele, chain)
        if d is None:
            print(f"  {allele} ({chain}): ABSENT from IMGT reference even after merge/fallback "
                  f"-- no propensities computed, Cao antibodies on this allele flag "
                  f"'rep_allele_fallback' with no usable E in 19_donor_aware_enrichment.py")
            mapped_from[allele] = ('absent_from_reference', None)
            continue
        print(f"  {allele} ({chain}): {how} -> resolved to {resolved}")
        mapped_from[allele] = (how, resolved)

        pos_df = d.drop(columns=['per_substitution']).copy()
        pos_df['germline_allele'] = allele  # label under the ORIGINAL Cao allele name
        pos_df['mapped_from'] = resolved if how != 'direct' else ''
        pos_rows.append(pos_df)

        for _, r in d.iterrows():
            for dest_aa, e in r['per_substitution'].items():
                sub_rows.append({'germline_allele': allele, 'chain': chain,
                                  'kabat_pos': r['kabat_pos'], 'germline_aa': r['germline_aa'],
                                  'dest_aa': dest_aa, 'E_replacement': e,
                                  'mapped_from': resolved if how != 'direct' else ''})

    pos_ext = pd.concat(pos_rows, ignore_index=True) if pos_rows else pd.DataFrame()
    sub_ext = pd.DataFrame(sub_rows)
    return pos_ext, sub_ext, mapped_from


# ========================================================================= main =

def main():
    cfg.ensure_dirs()
    status_main_path = cfg.QC / 'seqproc_cao-main_status.tsv'
    if not status_main_path.exists():
        print(f"STOP: {status_main_path} is absent (fresh checkout) -- run "
              f"`python3 code/cao_adapter.py` first. Not triggering the ANARCI "
              f"re-run from here.")
        sys.exit(1)

    print("=" * 70)
    print("Step 1 -- richer standardized Cao table (no re-run)")
    full_main = widen_status_file(status_main_path, cfg.RESULT / 'standardized_cao_main_full.tsv',
                                   'cao_main')
    spot_check(full_main, cfg.RESULT / 'standardized_cao_main.tsv')

    widen_status_file(cfg.QC / 'seqproc_cao-batch1_status.tsv',
                       cfg.RESULT / 'standardized_cao_batch1_full.tsv', 'cao_batch1')

    print("\n" + "=" * 70)
    print("Step 2 -- extend S5F tables to Cao's focal-tier alleles")
    missing = missing_focal_alleles(full_main)
    print(f"alleles present in Cao's IGHV3-/IGKV3- family tiers but absent from "
          f"canonical shm_targeting_null.tsv: {missing}")
    germline_tier_alleles = {'IGHV3-33*01', 'IGKV3-20*01'}
    for allele, chain in missing:
        assert allele not in germline_tier_alleles, (
            f"{allele} is a germline-tier allele and should already be canonical -- "
            f"something is wrong upstream")

    pos_ext, sub_ext, mapped_from = build_extension(missing)
    pos_ext_path = cfg.RESULT / 'shm_targeting_null_cao_ext.tsv'
    sub_ext_path = cfg.QC / 's5f_per_substitution_E_cao_ext.tsv'
    pos_ext.to_csv(pos_ext_path, sep='\t', index=False)
    sub_ext.to_csv(sub_ext_path, sep='\t', index=False)
    print(f"wrote: {pos_ext_path} ({len(pos_ext)} rows)")
    print(f"wrote: {sub_ext_path} ({len(sub_ext)} rows)")

    print("\n" + "=" * 70)
    print("Verify 2 -- resolution summary (computed / merged / rep_allele_fallback):")
    for allele, (how, resolved) in mapped_from.items():
        print(f"  {allele}: {how}" + (f" -> {resolved}" if resolved else ""))

    print("\nVerify 3 -- canonical tables byte-unchanged (extension is separate files):")
    import hashlib
    for p in (cfg.RESULT / 'shm_targeting_null.tsv', cfg.QC / 's5f_per_substitution_E.tsv'):
        h = hashlib.md5(p.read_bytes()).hexdigest()
        print(f"  {p.name}: md5={h} (not touched by this script)")

    print("\nDone.")


if __name__ == "__main__":
    main()
