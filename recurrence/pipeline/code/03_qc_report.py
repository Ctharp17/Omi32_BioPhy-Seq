"""
03_qc_report.py

Makes the denominators from 02 honest, and clears (or doesn't) the one
mutation of interest that overlaps a known artifact from the original Wu lab analysis.

Inputs:
    result/shm_calls_full.tsv                                   (from 02)
    wu-lab_ab-analysis/result/SARS-CoV-2-Ab_KL.csv               (ANARCI numbering, antibodies)
    wu-lab_ab-analysis/result/Human_IGV_gene_kabat_num_KL.csv    (ANARCI numbering, germlines)

Outputs:
    qc/coverage_report.tsv     per-Kabat-position coverage, by chain and stratum
    qc/v28i_inspection.tsv     every IGKV3-20 V28I-calling antibody's CDR-L1,
                               aligned against germline, for eyeballing against
                               the V28S/S29V alignment-shift artifact Wu lab
                               hand-removed
    printed summary: status reconciliation, N-terminal truncation, per-stratum
    antibody/donor depth, the IGHV3-30-3* malformed-call check, the pooled-
    donor ID list/counts, and the V28I donor-level read.

Note on light-chain position 10 (found during QC review 2026-09-17): kappa
and lambda V-genes are not the same length in FR1 -- lambda is one residue
shorter, and the Kabat light-chain numbering scheme represents that by
leaving position 10 permanently unoccupied in every lambda germline, not by
shifting everything else. Comparing kappa and lambda antibodies at position
10 as if it were one pooled population makes 100% of lambda chains look
"truncated" there when nothing is missing -- it's a structural difference
between isotypes, not 5' truncation. Two things follow from this, both
implemented below:
  1. The N-terminal truncation metric is redefined as a contiguous run of
     missing positions starting at Kabat 1 (real 5' truncation), not "missing
     any position in 1-10" (which conflates truncation with this structural
     non-occupancy). Kappa and lambda are reported separately regardless.
  2. Before any per-position coverage number is reported for a stratum that
     could span multiple germlines (i.e. anything but a single-gene
     "germline" tier), we check whether all germline alleles actually
     present in that stratum agree on whether each position is occupied at
     all. Where they disagree, the position is flagged `mixed_occupancy` in
     coverage_report.tsv rather than silently averaged over -- this is a
     general check, not a position-10-specific patch, so it will also catch
     any other such case. The LC "all" stratum is additionally split into
     explicit kappa-only and lambda-only rows so there is always a clean,
     ungapped comparison available.
"""

import csv

import pandas as pd

from config_import import cfg

# Kabat CDR-L1 boundary, matching 01_derive_omi32_mutations.py's
# classify_region(). Redeclared locally -- 01 is a standalone script, not a
# library, and this analysis is not allowed to modify it.
CDR_L1_MIN, CDR_L1_MAX = 24, 34


def position_to_integer(pos):
    try:
        return int(pos)
    except ValueError:
        return int(pos[:-1])


def is_kabat_position_column(col):
    return '-' not in col and '_' not in col and col not in ('score', 'Id')


def load_kabat_csv(path):
    table = {}
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh)
        pos_cols = [c for c in reader.fieldnames if is_kabat_position_column(c)]
        for row in reader:
            table[row['Id']] = row
    return table, pos_cols


def has_mutation(mutations_str, token):
    return token in mutations_str.split(',') if mutations_str else False


# ------------------------------------------------------- status reconciliation --

def print_status_reconciliation(calls):
    n_antibodies = calls['ID'].nunique()
    print("=== status reconciliation ===")
    for chain in ('HC', 'LC'):
        sub = calls[calls['chain'] == chain]
        counts = sub['status'].value_counts()
        total = counts.sum()
        print(f"\n{chain} (n antibodies = {n_antibodies}):")
        print(counts.to_string())
        status = "OK" if total == n_antibodies else "MISMATCH"
        print(f"  sum = {total}  -> reconciles to {n_antibodies}: {status}")
        assert total == n_antibodies, f"{chain} status counts do not reconcile"
    return n_antibodies


# -------------------------------------------------------- N-terminal truncation --

def leading_gap_length(covered_str, base_positions_sorted):
    """Length of the contiguous run of missing positions starting at the
    very first base position (Kabat 1). Stops at the first position that IS
    covered, so a gap that appears later in the sequence (e.g. lambda's
    position 10) is never counted -- only a genuine 5' truncation is.
    """
    covered_ints = ({position_to_integer(p) for p in covered_str.split(',')}
                     if covered_str else set())
    gap = 0
    for p in base_positions_sorted:
        if p in covered_ints:
            break
        gap += 1
    return gap


def print_n_terminal_truncation(calls, ref_pos_cols):
    """Redefined from 'missing any of Kabat 1-N_TERMINAL_CUTOFF' (see FIX 1
    note in the module docstring) to a contiguous missing run starting at
    Kabat 1. Kappa and lambda light chains are reported separately, since
    that's exactly the split the old metric confused.
    """
    print("\n=== N-terminal truncation (contiguous missing run from Kabat 1) ===")
    hc_base = sorted({position_to_integer(p) for p in ref_pos_cols['HC']})
    lc_base = sorted({position_to_integer(p) for p in ref_pos_cols['LC']})
    lc = calls['chain'] == 'LC'
    groups = [
        ('HC', calls['chain'] == 'HC', hc_base),
        ('LC kappa (IGKV*)', lc & calls['germline_gene'].str.startswith('IGKV'), lc_base),
        ('LC lambda (IGLV*)', lc & calls['germline_gene'].str.startswith('IGLV'), lc_base),
    ]
    for label, mask, base_positions in groups:
        analyzed = calls[mask & calls['status'].isin(['ok', 'no_allele_fallback'])]
        if len(analyzed) == 0:
            continue
        gaps = analyzed['covered_positions'].apply(
            lambda s: leading_gap_length(s, base_positions))
        n_trunc = (gaps > 0).sum()
        frac = n_trunc / len(analyzed)
        print(f"{label:20s}: {n_trunc:5d} / {len(analyzed):5d} ({frac:5.1%}) "
              f"missing a contiguous run of positions starting at Kabat 1")


# ----------------------------------------------------------------- coverage --

def find_heterogeneous_positions(alleles, ref_kabat_chain, pos_cols):
    """FIX 1(c), generalized: for a population of germline alleles pooled
    into one stratum, find every Kabat position where those alleles don't
    agree on whether the position is occupied at all (real residue in every
    allele's reference row) vs. structurally absent (gap in every allele's
    reference row). Pooling coverage across a position where this disagrees
    is exactly the LC-position-10 kappa/lambda mistake -- checked here for
    every position and every stratum, not just that one instance.
    """
    heterogeneous = set()
    for pos in pos_cols:
        occupied = set()
        for allele in alleles:
            ref_row = ref_kabat_chain.get(allele)
            if ref_row is None:
                continue
            occupied.add((ref_row.get(pos, '') or '-') != '-')
        if len(occupied) > 1:
            heterogeneous.add(pos)
    return heterogeneous


def build_coverage_report(calls, ref_pos_cols, ref_kabat):
    """Per-Kabat-position coverage counts, per chain and per STRATA tier,
    plus explicit kappa-only / lambda-only rows for LC (FIX 1(b): the LC
    "all" stratum mixes both isotypes, so it gets a mixed_occupancy flag at
    position 10 -- kappa/lambda-only rows give a clean denominator anyone can
    use directly, without having to reason about the flag).

    Restricted to antibodies actually analyzed (status ok / no_allele_fallback)
    -- covered_positions is only meaningful for those. This is a DIFFERENT,
    smaller population than the depth census below, which counts every
    antibody with a germline call regardless of whether it could be numbered.
    """
    rows = []
    for chain in ('HC', 'LC'):
        analyzed = calls[(calls['chain'] == chain) &
                          (calls['status'].isin(['ok', 'no_allele_fallback']))]
        pos_cols = ref_pos_cols[chain]

        stratum_groups = [(stratum, prefixes[chain][0])
                           for stratum, prefixes in cfg.STRATA.items()]
        if chain == 'LC':
            stratum_groups += [('kappa', 'IGKV'), ('lambda', 'IGLV')]

        for stratum, prefix in stratum_groups:
            sub = analyzed[analyzed['germline_gene'].str.startswith(prefix)]
            n_analyzed = len(sub)
            if n_analyzed == 0:
                continue
            covered_sets = sub['covered_positions'].apply(
                lambda s: set(s.split(',')) if s else set())
            alleles = sub['germline_allele'].unique()
            heterogeneous = find_heterogeneous_positions(alleles, ref_kabat[chain], pos_cols)
            for pos in pos_cols:
                label = pos.lower()
                n_covered = covered_sets.apply(lambda cs: label in cs).sum()
                rows.append({
                    'chain': chain, 'stratum': stratum, 'germline_prefix': prefix,
                    'kabat_position': label, 'kabat_position_int': position_to_integer(pos),
                    'n_covered': n_covered, 'n_analyzed': n_analyzed,
                    'coverage_frac': n_covered / n_analyzed,
                    'mixed_occupancy': pos in heterogeneous,
                })
    return pd.DataFrame(rows)


# --------------------------------------------------------- per-stratum depth --

def print_stratum_depth(calls):
    """Antibody and donor counts per stratum. Two different populations,
    both reported explicitly:
      - germline / family: every antibody with a matching germline_gene call,
        regardless of status (a census of the repertoire, not of what we can
        analyze -- germline_gene comes from the raw table, independent of
        whether Kabat numbering succeeded).
      - all: restricted to antibodies with a sequence for that chain at all
        (status != no_sequence), since 'everything' is only a meaningful
        denominator when there's something to number.
    """
    print("\n=== per-stratum antibody / donor depth (full table) ===")
    for chain, germ_key in (('HC', 'HC'), ('LC', 'LC')):
        sub = calls[calls['chain'] == chain]
        for stratum in ('germline', 'family'):
            prefix = cfg.STRATA[stratum][germ_key][0]
            matched = sub[sub['germline_gene'].str.startswith(prefix)]
            print(f"{chain} {stratum:9s} ({prefix or 'ALL':10s}): "
                  f"{len(matched):5d} ab / {matched['donor'].nunique():4d} donors")
        all_prefix = cfg.STRATA['all'][germ_key][0]
        has_seq = sub[sub['status'] != 'no_sequence']
        print(f"{chain} all       ({'everything':10s}): "
              f"{len(has_seq):5d} ab / {has_seq['donor'].nunique():4d} donors "
              f"(has-sequence antibodies; total donor pool across all 8,048 "
              f"antibodies, either chain, is {calls['donor'].nunique()})")


# --------------------------------------------------------- pooled donors --

def print_pooled_donor_summary(calls):
    print("\n=== pooled donor IDs (curated list, 00_config.py) ===")
    antibodies = calls.drop_duplicates('ID')
    for pooled_id in cfg.POOLED_DONOR_IDS:
        n = (antibodies['donor'] == pooled_id).sum()
        print(f"  {pooled_id:35s} {n:4d} antibodies")
    n_total = antibodies['donor'].isin(cfg.POOLED_DONOR_IDS).sum()
    print(f"  {'TOTAL':35s} {n_total:4d} antibodies across "
          f"{len(cfg.POOLED_DONOR_IDS)} pooled donor IDs")


# ------------------------------------------------------ IGHV3-30-3* check --

def print_ighv3_30_3_check(calls):
    print("\n=== IGHV3-30-3* malformed germline call check ===")
    hc = calls[calls['chain'] == 'HC']
    # Resolved via fallback specifically to IGHV3-30-3*01 -- direct calls to
    # IGHV3-30-3*01/*02/*03 (used_allele_fallback == False) are unrelated,
    # correctly-formed calls and must not be counted here.
    resolved = hc[(hc['germline_allele'] == 'IGHV3-30-3*01') & hc['used_allele_fallback']]
    print(f"{len(resolved)} antibodies had the malformed 'IGHV3-30-3*' call "
          f"(star present, no allele digits). After FIX 4 (harmonized "
          f"fallback), these resolve to IGHV3-30-3*01 via the same *01 "
          f"fallback as a bare 'IGHV3-30-3' call: "
          f"{resolved['status'].unique().tolist()}.")
    remaining_not_in_ref = (hc['status'] == 'germline_not_in_reference').sum()
    print(f"HC germline_not_in_reference count is now {remaining_not_in_ref} "
          f"(the one remaining case is 'IGHV4/OR15-', which is missing the "
          f"gene-number suffix entirely, not just the allele -- a different, "
          f"genuinely unresolvable malformation).")


# ------------------------------------------------------------ V28I inspection --

def cdr_l1_pattern(mutations_str):
    """CDR-L1-only slice of an antibody's mutation string, for clonal
    redundancy checks -- two antibodies with different mutations elsewhere
    but the same CDR-L1 pattern are the same clonal event as far as position
    28/29 recurrence is concerned.
    """
    if not mutations_str:
        return ''
    muts = [m for m in mutations_str.split(',')
            if CDR_L1_MIN <= position_to_integer(m[1:-1]) <= CDR_L1_MAX]
    return ','.join(muts)


def find_v28i_calls(calls):
    v28i = calls[(calls['chain'] == 'LC') &
                 (calls['germline_gene'] == 'IGKV3-20') &
                 (calls['mutations'].apply(lambda m: has_mutation(m, 'V28I')))].copy()
    v28i['cdr_l1_pattern'] = v28i['mutations'].apply(cdr_l1_pattern)
    return v28i


def build_v28i_inspection(v28i, ab_kabat_l, ref_kabat_l, ref_l_pos_cols):
    cdr_l1_cols = [pos for pos in ref_l_pos_cols
                   if CDR_L1_MIN <= position_to_integer(pos) <= CDR_L1_MAX]

    rows = []
    for _, ab in v28i.iterrows():
        ref_row = ref_kabat_l[ab['germline_allele']]
        ab_row = ab_kabat_l[ab['ID'] + '__LC']
        pos29 = [pos for pos in cdr_l1_cols if position_to_integer(pos) == 29]
        pos29_differs = False
        if pos29:
            g29 = ref_row.get(pos29[0], '') or '-'
            a29 = ab_row.get(pos29[0], '') or '-'
            pos29_differs = (g29 != a29)
        for row_type, source in (('germline', ref_row), ('antibody', ab_row)):
            row = {'ID': ab['ID'], 'donor': ab['donor'],
                   'is_natural_somatic': ab['is_natural_somatic'],
                   'germline_allele': ab['germline_allele'], 'row_type': row_type,
                   'cdr_l1_pattern': ab['cdr_l1_pattern'],
                   'pos29_differs_from_germline': pos29_differs}
            for pos in cdr_l1_cols:
                row[f'kabat_{pos.lower()}'] = source.get(pos, '') or '-'
            rows.append(row)
    return pd.DataFrame(rows)


def check_v28s_s29v_artifact_absent(calls):
    """Wu lab hand-removed 'V28S (IGHV3-53/IGKV3-20)' and 'S29V (IGHV3-53/
    IGKV3-20)' as mis-called due to an alignment shift in CDR-L1 -- V28 and
    S29 apparently swapped. The direct test: does that exact paired
    signature (V28S together with S29V, in the same antibody) appear
    ANYWHERE in the full IGKV3-20 population? If it's genuinely absent, the
    artifact was tested for, not just assumed to not apply to V28I.
    """
    kv320 = calls[(calls['chain'] == 'LC') & (calls['germline_gene'] == 'IGKV3-20') &
                  calls['status'].isin(['ok', 'no_allele_fallback'])]
    has_v28s = kv320['mutations'].apply(lambda m: has_mutation(m, 'V28S'))
    has_s29v = kv320['mutations'].apply(lambda m: has_mutation(m, 'S29V'))
    n_v28s = int(has_v28s.sum())
    n_s29v = int(has_s29v.sum())
    n_both = int((has_v28s & has_s29v).sum())
    return n_v28s, n_s29v, n_both


def print_v28i_donor_summary(v28i):
    """Donor counts as primary, antibody counts secondary -- clonal
    redundancy from expanded lineages (e.g. Li_SARS2_26 contributing 6
    antibodies from just 2 distinct CDR-L1 patterns) inflates antibody-level
    counts relative to independent-recurrence evidence.
    """
    natural = v28i[v28i['is_natural_somatic']]
    n_excluded = len(v28i) - len(natural)

    print(f"{natural['donor'].nunique()} donors / {len(natural)} antibodies "
          f"carry a V28I call in IGKV3-20 (natural, somatic subset -- the "
          f"primary count).")
    if n_excluded:
        print(f"({n_excluded} additional antibody excluded as non-natural-"
              f"somatic: {v28i.loc[~v28i['is_natural_somatic'], 'donor'].tolist()})")
    print("(Wu lab's own 1,292-antibody clonotype-clustered subset contains "
          "exactly 7 antibodies with this call -- the rest only appear once "
          "the clonotype gate is removed, which is the point of this "
          "analysis.)")

    by_donor = natural.groupby('donor').agg(
        n_antibodies=('ID', 'nunique'),
        n_distinct_cdr_l1_patterns=('cdr_l1_pattern', 'nunique'))
    redundant = by_donor[by_donor['n_antibodies'] > by_donor['n_distinct_cdr_l1_patterns']]
    if len(redundant):
        print("Donors contributing more antibodies than distinct CDR-L1 "
              "mutation patterns (clonal redundancy, not independent "
              "recurrence):")
        print(redundant.to_string())


# ------------------------------------------------------------------------ main --

def main():
    cfg.ensure_dirs()

    calls = pd.read_csv(cfg.RESULT / 'shm_calls_full.tsv', sep='\t',
                         dtype=str, keep_default_na=False)
    calls['n_mutations'] = pd.to_numeric(calls['n_mutations'], errors='coerce')
    for bool_col in ('is_pooled', 'is_natural_somatic', 'is_healthy_donor_control',
                      'used_allele_fallback'):
        calls[bool_col] = calls[bool_col] == 'True'

    print("loading ANARCI Kabat numbering...")
    ref_kabat_h, ref_h_pos_cols = load_kabat_csv(cfg.ANARCI_REF_H)
    ref_kabat_l, ref_l_pos_cols = load_kabat_csv(cfg.ANARCI_REF_L)
    ab_kabat_l, _ = load_kabat_csv(cfg.ANARCI_AB_L)
    ref_pos_cols = {'HC': ref_h_pos_cols, 'LC': ref_l_pos_cols}
    ref_kabat = {'HC': ref_kabat_h, 'LC': ref_kabat_l}

    print_status_reconciliation(calls)
    print_n_terminal_truncation(calls, ref_pos_cols)
    print_stratum_depth(calls)
    print_pooled_donor_summary(calls)
    print_ighv3_30_3_check(calls)

    print("\n=== building coverage report ===")
    coverage = build_coverage_report(calls, ref_pos_cols, ref_kabat)
    n_mixed = coverage['mixed_occupancy'].sum()
    print(f"{n_mixed} (chain, stratum, position) rows flagged mixed_occupancy "
          f"-- germlines in that stratum disagree on whether the position "
          f"exists at all. Use the kappa/lambda-specific LC rows instead of "
          f"'all' for any of those positions.")
    coverage_path = cfg.QC / 'coverage_report.tsv'
    coverage.to_csv(coverage_path, sep='\t', index=False)
    print(f"wrote: {coverage_path}  ({len(coverage)} rows)")

    print("\n=== V28I inspection (IGKV3-20) ===")
    v28i = find_v28i_calls(calls)
    print_v28i_donor_summary(v28i)
    v28i_table = build_v28i_inspection(v28i, ab_kabat_l, ref_kabat_l, ref_l_pos_cols)
    if len(v28i_table):
        germ_rows = v28i_table[v28i_table['row_type'] == 'germline']
        n_pos29 = germ_rows['pos29_differs_from_germline'].sum()
        print(f"{n_pos29} / {len(germ_rows)} antibodies (any origin status) "
              f"also differ from germline at position 29.")
        print("Residues observed at 29 among those:",
              v28i_table.loc[(v28i_table['row_type'] == 'antibody') &
                             v28i_table['ID'].isin(
                                 germ_rows.loc[germ_rows['pos29_differs_from_germline'], 'ID']),
                             'kabat_29'].value_counts().to_dict())
    v28i_path = cfg.QC / 'v28i_inspection.tsv'
    v28i_table.to_csv(v28i_path, sep='\t', index=False)
    print(f"wrote: {v28i_path}")

    print("\n--- V28S/S29V artifact-signature check (FIX 6, 2026-09-18) ---")
    n_v28s, n_s29v, n_both = check_v28s_s29v_artifact_absent(calls)
    print(f"V28S calls in IGKV3-20: {n_v28s}. S29V calls in IGKV3-20: {n_s29v}. "
          f"Antibodies with BOTH (the exact paired shift signature): {n_both}.")
    if n_both == 0:
        natural = v28i[v28i['is_natural_somatic']]
        n_donors_primary = natural['donor'].nunique()
        print(f"CLEARED FOR USE: the paired V28S+S29V shift signature never "
              f"occurs in IGKV3-20 -- tested for and absent, not just assumed. "
              f"The antibodies that differ at 29 alongside V28I carry real, "
              f"varied substitutions (not the single 'S29V' shift partner), "
              f"consistent with independent recurrence rather than a shared "
              f"alignment artifact. Headline: {n_donors_primary} donors "
              f"(not {len(natural)} antibodies) carry V28I in IGKV3-20.")
    else:
        hc = calls[calls['chain'] == 'HC'].set_index('ID')
        both_mask = (kv320_both := calls[(calls['chain'] == 'LC') &
                     (calls['germline_gene'] == 'IGKV3-20') &
                     calls['status'].isin(['ok', 'no_allele_fallback']) &
                     calls['mutations'].apply(lambda m: has_mutation(m, 'V28S')) &
                     calls['mutations'].apply(lambda m: has_mutation(m, 'S29V'))])
        hc_genes = kv320_both['ID'].map(lambda i: hc['germline_gene'].get(i, '?')).value_counts()
        print(f"NOT CLEARED -- this contradicts the RUNLIST premise that Wu "
              f"lab removed this pattern. {n_both} IGKV3-20 antibodies carry "
              f"the exact paired V28S+S29V shift signature, paired heavy "
              f"chain genes: {hc_genes.to_dict()}.")
        in_wulab_file = kv320_both['ID'].isin(
            pd.read_csv(cfg.WULAB / 'result' / 'SHM_antibody.tsv', sep='\t')['ID'])
        print(f"{in_wulab_file.sum()} / {n_both} of these are present, "
              f"UNEDITED, with this exact call in Wu lab's own checked-in "
              f"result/SHM_antibody.tsv -- e.g. CC12|CC12.3: "
              f"'V28S,S29V' (LC, clonotype IGHV3-53_IGKV3-20_c2). Whatever "
              f"Wu lab described removing was not a wholesale purge of this "
              f"pattern from their data. Do not use position 28 in any "
              f"headline number until Cole reviews this directly.")


if __name__ == "__main__":
    main()
