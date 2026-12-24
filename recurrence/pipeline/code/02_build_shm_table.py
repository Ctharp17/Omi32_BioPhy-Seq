"""
02_build_shm_table.py

Core change from the Wu lab pipeline: re-run their SHM-calling logic over the
FULL 8,048-antibody table instead of the 1,292 antibodies that survive their
CDR-H3 public-clonotype gate.

Before doing that, this script proves the port is faithful: it replicates
their SHM_analysis.py bug-for-bug, restricted to their own 1,292-antibody
subset, and diffs the result against their checked-in result/SHM_antibody.tsv.
If that regression test fails, this script stops and does not build the full
table -- a mismatch means our port has a bug, not that their file is wrong.

The full-table build then fixes two silent failures documented in the
regression-test section below and records an explicit `status` for every
antibody x chain row instead. It also flags (never drops) antibodies whose
V-region differences aren't natural human SHM (humanized-mouse/transgenic-
mouse origin, phage display) and pooled-donor IDs, so the primary analysis
can exclude them while a sensitivity run can put them back. See
NON_SOMATIC_ORIGINS / NON_SOMATIC_DONOR_IDS / POOLED_DONOR_IDS in
00_config.py for the exact criteria.

Inputs:
    wu-lab_ab-analysis/data/SARS-CoV-2-Abs.xlsx              (8,048 antibodies)
    wu-lab_ab-analysis/result/SARS-CoV-2-Ab_{H,KL}.csv        (ANARCI Kabat numbering, antibodies)
    wu-lab_ab-analysis/result/Human_IGV_gene_kabat_num_{H,KL}.csv (ANARCI Kabat numbering, germlines)
    wu-lab_ab-analysis/result/Ab_info_CDRH3_clustering.tsv    (1,292-antibody regression-test subset)
    wu-lab_ab-analysis/result/SHM_antibody.tsv                (regression-test expected output)

Outputs:
    result/shm_calls_full.tsv   one row per antibody x chain, all 8,048 antibodies
    qc/regression_test_diff.tsv (only written if the regression test fails)
"""

import csv
import re
import sys

import pandas as pd

from config_import import cfg

# ---------------------------------------------------------------- helpers --

def position_to_integer(pos):
    """'52A' -> 52. Matches Wu lab's SHM_analysis.py exactly."""
    try:
        return int(pos)
    except ValueError:
        return int(pos[:-1])


def is_kabat_position_column(col):
    """Same filter Wu lab's compare_ref_and_Ab applies inline: keep only
    real Kabat position columns, drop ANARCI metadata columns. A column is
    metadata if it contains '-' or '_', or is literally 'score' or 'Id'.
    (No real Kabat label contains '-' or '_', so this is exact, not a guess.)
    """
    return '-' not in col and '_' not in col and col not in ('score', 'Id')


def load_kabat_csv(path):
    """Read an ANARCI Kabat-numbering CSV into {Id: {pos: aa}}.

    Returns the dict plus the ordered list of Kabat position columns (in
    file order), which the caller uses to iterate positions consistently.
    """
    table = {}
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh)
        pos_cols = [c for c in reader.fieldnames if is_kabat_position_column(c)]
        for row in reader:
            table[row['Id']] = row
    return table, pos_cols


def resolve_germline_key(raw_call, ref_dict):
    """Turn a raw 'Heavy V Gene' / 'Light V Gene' cell into a lookup key.

    raw_call is the first comma-separated allele call, e.g. 'IGHV3-53*01' or
    (bug case) 'IGHV3-53' with no allele designator at all. Falls back to the
    *01 allele when no '*' is present, and reports whether that happened.

    Returns (key, used_fallback, found) where `found` is whether `key` is
    actually present in ref_dict.

    A raw call with a '*' but no allele digits after it (e.g. 'IGHV3-30-3*',
    seen 6x in the full table) carries exactly the same information as one
    with no '*' at all (e.g. 'IGHV3-30-3') -- both mean "gene known, allele
    unknown" -- so both get the same *01 fallback. Only a call where the
    fallback key itself isn't in the reference (e.g. 'IGHV4/OR15-*01', where
    the raw call is missing the gene-number suffix entirely, not just the
    allele) ends up 'germline_not_in_reference'.
    """
    used_fallback = False
    key = raw_call
    if not re.search(r'\*\d', raw_call):
        key = raw_call.rstrip('*') + '*01'
        used_fallback = True
    return key, used_fallback, key in ref_dict


def compare_positions(ref_row, ab_row, pos_cols, cutoff):
    """The one piece of logic shared by the legacy (bug-preserving) and fixed
    pipelines: for each Kabat position below `cutoff`, decide whether it is
    'covered' (both germline and antibody have a real residue there) and
    whether it is a mutation. Mirrors Wu lab's compare_ref_and_Ab exactly,
    including which residues get silently skipped (germline gap, antibody 'X').

    Returns (covered_positions, mutations) as ordered lists of Kabat labels
    (covered_positions) and 'G{kabat}M' strings (mutations), using the same
    lower-cased insertion-code convention Wu lab uses (e.g. '52a' not '52A').
    """
    covered = []
    mutations = []
    for pos in pos_cols:
        if position_to_integer(pos) >= cutoff:
            continue
        ref_aa = ref_row.get(pos, '') or '-'
        ab_aa = ab_row.get(pos, '') or '-'
        if ref_aa == '-':
            continue
        if ab_aa == 'X':
            continue
        label = pos.lower()
        if ab_aa == '-':
            continue  # antibody not covered at this position (e.g. truncated)
        covered.append(label)
        if ab_aa != ref_aa:
            mutations.append(f"{ref_aa}{label}{ab_aa}")
    return covered, mutations


# ------------------------------------------------- legacy (bug-preserving) --
# This section exists ONLY to run the regression test. It reproduces Wu
# lab's SHM_analysis.py exactly, including both bugs we are fixing elsewhere
# in this script:
#   bug 1: `if '*' in HV` (and LV) silently drops the chain's row entirely
#          when the germline call has no allele designator.
#   bug 2: a germline call with a '*' that isn't in the reference (e.g. the
#          malformed 'IGHV3-30-3*' calls) silently produces zero mutations,
#          because Ab_ref_dict is a defaultdict(dict).
# Do not "fix" this section -- fixing it would defeat the point of the test.

def build_legacy_shm_rows(ab_info_rows, ab_kabat, ref_kabat):
    """Reproduce Wu lab's call_SHM(), restricted to the antibodies in
    ab_info_rows (already the 1,292-row CDRH3-clustering subset).
    Returns rows as (ID, clonotype, chain, SHM) tuples, in the same order
    their script would emit them.
    """
    rows = []
    for info in ab_info_rows:
        HV = info['Heavy V Gene'].rsplit(',')[0]
        LV = info['Light V Gene'].rsplit(',')[0]
        if HV == '' or LV == '':
            continue
        cluster = info['cluster']
        clonotype = HV.rsplit('*')[0] + '_' + LV.rsplit('*')[0] + '_c' + cluster
        ID = info['Patient ID'] + '|' + info['Name']

        if ID + '__HC' in ab_kabat['HC'] and '*' in HV:
            ab_row = ab_kabat['HC'][ID + '__HC']
            ref_row = ref_kabat['HC'].get(HV, {})  # defaultdict(dict) bug, reproduced
            _, mutations = compare_positions(
                ref_row, ab_row, ref_kabat['HC_pos_cols'], cfg.POS_CUTOFF['HC'])
            rows.append((ID, clonotype, 'HC', ','.join(mutations)))

        if ID + '__LC' in ab_kabat['LC'] and '*' in LV:
            ab_row = ab_kabat['LC'][ID + '__LC']
            ref_row = ref_kabat['LC'].get(LV, {})
            _, mutations = compare_positions(
                ref_row, ab_row, ref_kabat['LC_pos_cols'], cfg.POS_CUTOFF['LC'])
            rows.append((ID, clonotype, 'LC', ','.join(mutations)))
    return rows


def run_regression_test(ab_kabat, ref_kabat):
    """Reproduce result/SHM_antibody.tsv from the 1,292-antibody subset and
    diff it against the checked-in file, line for line. Prints PASS/FAIL.
    Exits non-zero on failure without building the full table -- per Cole's
    instruction, a mismatch here means our port has a bug.
    """
    ab_info_path = cfg.WULAB / 'result' / 'Ab_info_CDRH3_clustering.tsv'
    expected_path = cfg.WULAB / 'result' / 'SHM_antibody.tsv'

    with open(ab_info_path, newline='') as fh:
        ab_info_rows = list(csv.DictReader(fh, delimiter='\t'))

    got_rows = build_legacy_shm_rows(ab_info_rows, ab_kabat, ref_kabat)

    with open(expected_path, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        expected_rows = [(r['ID'], r['clonotype'], r['chain'], r['SHM']) for r in reader]

    print(f"\n=== REGRESSION TEST: {ab_info_path.name} -> compare to {expected_path.name} ===")
    print(f"expected rows: {len(expected_rows)}, got rows: {len(got_rows)}")

    mismatches = []
    n = max(len(expected_rows), len(got_rows))
    for i in range(n):
        exp = expected_rows[i] if i < len(expected_rows) else None
        got = got_rows[i] if i < len(got_rows) else None
        if exp != got:
            mismatches.append((i, exp, got))

    if not mismatches:
        print("PASS: our port reproduces SHM_antibody.tsv exactly "
              f"({len(got_rows)} rows).")
        return True

    print(f"FAIL: {len(mismatches)} mismatching row(s) out of {n}.")
    diff_path = cfg.QC / 'regression_test_diff.tsv'
    with open(diff_path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['row_index', 'expected_ID', 'expected_clonotype', 'expected_chain',
                    'expected_SHM', 'got_ID', 'got_clonotype', 'got_chain', 'got_SHM'])
        for i, exp, got in mismatches:
            exp = exp or ('', '', '', '')
            got = got or ('', '', '', '')
            w.writerow([i, *exp, *got])
    print(f"wrote diff of all mismatches: {diff_path}")
    print("First 5 mismatches:")
    for i, exp, got in mismatches[:5]:
        print(f"  row {i}: expected={exp}  got={got}")
    return False


# --------------------------------------------------------- fixed pipeline --
# Runs over all 8,048 antibodies, with an explicit status per antibody x
# chain instead of the two silent failures above.

STATUS_COLUMNS = ['ID', 'donor', 'is_pooled', 'is_natural_somatic', 'exclusion_reason',
                   'is_healthy_donor_control', 'chain', 'status',
                   'used_allele_fallback', 'germline_allele', 'germline_gene',
                   'epitope', 'source', 'n_mutations', 'mutations', 'covered_positions']


def classify_and_call(raw_gene_call, has_seq, ab_id_key, ab_kabat_chain,
                       ref_kabat_chain, ref_pos_cols, cutoff):
    """Determine status, resolved germline identity, and (if possible) the
    mutation call for one antibody x chain.

    Returns a dict with keys: status, used_allele_fallback, germline_allele,
    germline_gene, n_mutations, mutations, covered_positions.
    """
    first_call = raw_gene_call.split(',')[0] if raw_gene_call else ''
    germline_gene = first_call.split('*')[0] if first_call else ''

    if not has_seq:
        return dict(status='no_sequence', used_allele_fallback=False,
                     germline_allele='', germline_gene=germline_gene,
                     n_mutations='', mutations='', covered_positions='')

    if ab_id_key not in ab_kabat_chain:
        return dict(status='not_numbered', used_allele_fallback=False,
                     germline_allele='', germline_gene=germline_gene,
                     n_mutations='', mutations='', covered_positions='')

    if first_call == '':
        # Numbered, but the master table has no germline call at all for
        # this chain. Never observed in the full 8,048-antibody table as of
        # this writing, but handled explicitly rather than assumed away.
        return dict(status='germline_not_in_reference', used_allele_fallback=False,
                     germline_allele='', germline_gene='',
                     n_mutations='', mutations='', covered_positions='')

    key, used_fallback, found = resolve_germline_key(first_call, ref_kabat_chain)
    if not found:
        return dict(status='germline_not_in_reference', used_allele_fallback=used_fallback,
                     germline_allele=key, germline_gene=germline_gene,
                     n_mutations='', mutations='', covered_positions='')

    ref_row = ref_kabat_chain[key]
    ab_row = ab_kabat_chain[ab_id_key]
    covered, mutations = compare_positions(ref_row, ab_row, ref_pos_cols, cutoff)
    status = 'no_allele_fallback' if used_fallback else 'ok'
    return dict(status=status, used_allele_fallback=used_fallback,
                 germline_allele=key, germline_gene=germline_gene,
                 n_mutations=len(mutations), mutations=','.join(mutations),
                 covered_positions=','.join(covered))


def natural_somatic_status(origin, donor):
    """(is_natural_somatic, exclusion_reason, is_healthy_donor_control) for
    one antibody. Origin-based exclusions and the PatientPhageLib1 donor-ID
    exclusion are independent checks -- PatientPhageLib1's Origin field
    misleadingly reads as a normal human patient, so Origin alone can't be
    trusted here.
    """
    if origin in cfg.NON_SOMATIC_ORIGINS:
        return False, 'non_human_origin', False
    if donor in cfg.NON_SOMATIC_DONOR_IDS:
        return False, 'phage_display_library', False
    is_control = (origin == cfg.HEALTHY_DONOR_ORIGIN)
    return True, '', is_control


def build_full_table(master, ab_kabat, ref_kabat):
    rows = []
    for _, row in master.iterrows():
        ID = row['ID']
        donor = row['Patient ID']
        is_pooled = donor in cfg.POOLED_DONOR_IDS
        origin = row['Origin'] if pd.notna(row['Origin']) else ''
        is_natural_somatic, exclusion_reason, is_healthy_donor_control = \
            natural_somatic_status(origin, donor)
        epitope = row['Protein + Epitope'] if pd.notna(row['Protein + Epitope']) else ''
        source = row['Sources'] if pd.notna(row['Sources']) else ''

        for chain, gene_col, seq_col, cutoff in (
            ('HC', 'Heavy V Gene', 'VH', cfg.POS_CUTOFF['HC']),
            ('LC', 'Light V Gene', 'VL', cfg.POS_CUTOFF['LC']),
        ):
            raw_call = row[gene_col] if pd.notna(row[gene_col]) else ''
            has_seq = pd.notna(row[seq_col])
            id_key = ID + '__' + chain
            result = classify_and_call(
                raw_call, has_seq, id_key,
                ab_kabat[chain], ref_kabat[chain], ref_kabat[f'{chain}_pos_cols'], cutoff)
            rows.append({
                'ID': ID, 'donor': donor, 'is_pooled': is_pooled,
                'is_natural_somatic': is_natural_somatic, 'exclusion_reason': exclusion_reason,
                'is_healthy_donor_control': is_healthy_donor_control,
                'chain': chain, 'epitope': epitope, 'source': source, **result,
            })
    return rows


# ------------------------------------------------------------------ main --

def main():
    cfg.ensure_dirs()

    print("loading ANARCI Kabat numbering (antibodies)...")
    ab_h, _ = load_kabat_csv(cfg.ANARCI_AB_H)
    ab_l, _ = load_kabat_csv(cfg.ANARCI_AB_L)

    print("loading ANARCI Kabat numbering (germline references)...")
    ref_h, ref_h_pos_cols = load_kabat_csv(cfg.ANARCI_REF_H)
    ref_l, ref_l_pos_cols = load_kabat_csv(cfg.ANARCI_REF_L)

    ab_kabat = {'HC': ab_h, 'LC': ab_l}
    ref_kabat = {'HC': ref_h, 'LC': ref_l,
                 'HC_pos_cols': ref_h_pos_cols, 'LC_pos_cols': ref_l_pos_cols}

    passed = run_regression_test(ab_kabat, ref_kabat)
    if not passed:
        sys.exit("\nSTOP: regression test failed. This is a bug in the port, "
                 "not a reason to adjust the expected output. Not building "
                 "the full table.")

    print("\n=== building full-table SHM calls (8,048 antibodies x 2 chains) ===")
    master = pd.read_excel(cfg.AB_TABLE)
    master['Patient ID'] = master['Patient ID'].astype(str)
    master['Name'] = master['Name'].astype(str)
    master['ID'] = master['Patient ID'] + '|' + master['Name']
    assert master['ID'].is_unique, "Patient ID|Name is not unique in the master table"

    rows = build_full_table(master, ab_kabat, ref_kabat)

    out_path = cfg.RESULT / 'shm_calls_full.tsv'
    with open(out_path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=STATUS_COLUMNS, delimiter='\t')
        w.writeheader()
        w.writerows(rows)

    n_antibodies = len(master)
    print(f"\nwrote {len(rows)} rows ({n_antibodies} antibodies x 2 chains) to {out_path}")

    for chain in ('HC', 'LC'):
        counts = pd.Series([r['status'] for r in rows if r['chain'] == chain]).value_counts()
        print(f"\n{chain} status counts (of {n_antibodies}):")
        print(counts.to_string())
        assert counts.sum() == n_antibodies, (
            f"{chain} status counts do not reconcile to {n_antibodies}")

    print("\nOK: status counts reconcile to", n_antibodies, "for both chains.")

    n_pooled = sum(1 for r in rows if r['chain'] == 'HC' and r['is_pooled'])
    n_excluded = sum(1 for r in rows if r['chain'] == 'HC' and not r['is_natural_somatic'])
    n_healthy = sum(1 for r in rows if r['chain'] == 'HC' and r['is_healthy_donor_control'])
    print(f"\npooled donors: {n_pooled} antibodies across "
          f"{len(cfg.POOLED_DONOR_IDS)} pooled donor IDs (see 03 for the full list/counts)")
    print(f"non-natural-somatic (flagged, not dropped): {n_excluded} antibodies")
    print(f"healthy-donor internal control (flagged, not excluded): {n_healthy} antibodies")
    print(f"Next: python3 code/03_qc_report.py")


if __name__ == "__main__":
    main()
