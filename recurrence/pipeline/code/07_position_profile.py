"""
07_position_profile.py

Per-position landscape for figure F1: along IGHV3-33 (heavy) and IGKV3-20
(light) -- Omi-32's own two germlines, not the family/all strata -- the
fraction of DONORS with any substitution at each Kabat position, with a
position-specific denominator (donors actually covered at that position,
from the same covered_positions logic 03 used for coverage_report.tsv --
never a constant N, since >40% of kappa/lambda... no, specifically LC
position 10 and general N-terminal coverage varies by position, see 03).

Donor-based, not antibody-based, matching the donor-balanced convention used
throughout (04, 06): a donor with several antibodies at the same position
counts once, not once per antibody.

Inputs:
    result/shm_calls_full.tsv                                    (from 02)
    wu-lab_ab-analysis/result/Human_IGV_gene_kabat_num_{H,KL}.csv (position
                                                                   order/labels)

Outputs:
    result/position_profile.tsv   one row per Kabat position per germline
"""

import csv

import pandas as pd

from config_import import cfg

# Kabat CDR boundaries, matching 01_derive_omi32_mutations.py's
# classify_region() (redeclared -- 01 is a standalone script, not a library).
CDR_RANGES = {
    'HC': [(31, 35, 'CDR-H1'), (50, 65, 'CDR-H2'), (95, 102, 'CDR-H3')],
    'LC': [(24, 34, 'CDR-L1'), (50, 56, 'CDR-L2'), (89, 97, 'CDR-L3')],
}


def position_to_integer(pos):
    try:
        return int(pos)
    except ValueError:
        return int(pos[:-1])


def classify_region(kabat_int, chain):
    for lo, hi, name in CDR_RANGES[chain]:
        if lo <= kabat_int <= hi:
            return name
    return 'framework'


def is_kabat_position_column(col):
    return '-' not in col and '_' not in col and col not in ('score', 'Id')


def load_pos_cols(path):
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh)
        return [c for c in reader.fieldnames if is_kabat_position_column(c)]


OMI32_BY_POSITION = {(chain, pos): f"{g}{pos}{m}"
                     for chain, pos, g, m, *_ in cfg.OMI32_MUTATIONS}


def build_profile(calls, chain, germline, pos_cols, cutoff):
    pop = calls[calls['is_natural_somatic'] & (calls['chain'] == chain) &
                calls['status'].isin(['ok', 'no_allele_fallback']) &
                (calls['germline_gene'] == germline)]
    print(f"{chain} {germline}: {len(pop)} analyzed antibodies, "
          f"{pop['donor'].nunique()} donors")

    rows = []
    for pos in pos_cols:
        kabat_int = position_to_integer(pos)
        if kabat_int >= cutoff:
            continue
        label = pos.lower()

        covered_mask = pop['covered_positions'].apply(
            lambda s: label in s.split(',') if s else False)
        covered = pop[covered_mask]
        n_covered_donors = covered['donor'].nunique()

        sub_mask = covered['mutations'].apply(
            lambda m: any(mut[1:-1] == label for mut in m.split(',')) if m else False)
        n_substituted_donors = covered.loc[sub_mask, 'donor'].nunique()

        rows.append({
            'chain': chain, 'germline': germline, 'kabat_pos': label,
            'kabat_pos_int': kabat_int, 'region': classify_region(kabat_int, chain),
            'n_covered_donors': n_covered_donors,
            'n_substituted_donors': n_substituted_donors,
            'donor_fraction': (n_substituted_donors / n_covered_donors
                                if n_covered_donors else None),
            'is_omi32_position': (chain, label) in OMI32_BY_POSITION,
            'omi32_mutation': OMI32_BY_POSITION.get((chain, label), ''),
        })
    return pd.DataFrame(rows)


def main():
    cfg.ensure_dirs()
    calls = pd.read_csv(cfg.RESULT / 'shm_calls_full.tsv', sep='\t',
                         dtype=str, keep_default_na=False)
    calls['is_natural_somatic'] = calls['is_natural_somatic'] == 'True'

    hc_pos_cols = load_pos_cols(cfg.ANARCI_REF_H)
    lc_pos_cols = load_pos_cols(cfg.ANARCI_REF_L)

    hc_profile = build_profile(calls, 'HC', cfg.OMI32_HV, hc_pos_cols, cfg.POS_CUTOFF['HC'])
    lc_profile = build_profile(calls, 'LC', cfg.OMI32_LV, lc_pos_cols, cfg.POS_CUTOFF['LC'])
    profile = pd.concat([hc_profile, lc_profile], ignore_index=True)

    out_path = cfg.RESULT / 'position_profile.tsv'
    profile.to_csv(out_path, sep='\t', index=False)
    print(f"\nwrote: {out_path}  ({len(profile)} rows)")

    print("\nOmi-32 positions in context (donor fraction with any substitution "
          "at that position, vs. the position's own coverage denominator):")
    omi = profile[profile['is_omi32_position']].sort_values(['chain', 'kabat_pos_int'])
    print(omi[['chain', 'kabat_pos', 'omi32_mutation', 'region',
               'n_covered_donors', 'n_substituted_donors', 'donor_fraction']
              ].to_string(index=False))

    print("\nhottest 5 positions per chain (highest donor_fraction, "
          "excluding CDR-H3/CDR-L3 already cut by POS_CUTOFF):")
    for chain in ('HC', 'LC'):
        top = profile[profile['chain'] == chain].sort_values(
            'donor_fraction', ascending=False).head(5)
        print(top[['chain', 'kabat_pos', 'region', 'n_covered_donors',
                    'n_substituted_donors', 'donor_fraction']].to_string(index=False))


if __name__ == "__main__":
    main()
