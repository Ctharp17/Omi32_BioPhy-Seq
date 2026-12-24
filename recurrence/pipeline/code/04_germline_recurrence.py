"""
04_germline_recurrence.py

Primary analysis: for each of the 11 Omi-32 framework mutations, how often
does it (or any substitution at that Kabat position) recur across the
database, at the germline / family / all strata, under three donor-handling
modes and two IGHV3-30 merge settings.

Two metrics per mutation, side by side:
  - exact:  the specific germline->mutant substitution (e.g. I51Y)
  - any:    any substitution at that Kabat position, regardless of residue
The gap between them is the interesting part -- I51Y is the extreme case
(see result/codon_accessibility.tsv: it's the least codon-accessible of the
13 Omi-32 substitutions, so if I51Y itself never recurs but I51F does, that's
consistent, not contradictory).

Donor-balanced frequency = mean, across donors in the stratum, of that
donor's own carrier fraction (so one prolific donor can't dominate). It gets
its OWN bootstrap CI (10,000 resamples over donors, percentile method) --
see donor_bootstrap_ci() below. Donor PREVALENCE (donors with >=1 carrier /
total donors) is a separate, simpler quantity reported alongside it with its
own Wilson score CI; the two coincide whenever carrier donors are
all-or-nothing (the common case for a rare mutation) and diverge only when a
donor contributes a heterogeneous mix of carrier/non-carrier antibodies.

REVISED 2026-09-18: the first version put the
Wilson prevalence CI next to donor_balanced_freq, which is a different
quantity -- e.g. HC_31_S31N germline showed freq 0.133 next to a CI of
[0.235, 0.448], which actually brackets prevalence (24/72) not the reported
freq. Each quantity now has its own, correctly-matched CI. Wilson CI lower
bounds that are numerically-but-not-exactly zero (e.g. 3.47e-18 from
floating point, when the true value is exactly 0) are clamped to 0.0.

Restricted to natural-somatic antibodies (is_natural_somatic == True, see
02/00_config.py FIX 3 from 2026-09-17) -- humanized-mouse, transgenic-mouse,
and phage display "mutations" are not somatic hypermutation and don't
belong in a recurrence-in-natural-repertoires analysis.

Strata with fewer than MIN_DONORS donors are still written (for
reconciliation) but their frequency/CI columns are blank and
skipped_insufficient_donors is set True, rather than silently reporting a
frequency from n=2.

Inputs:
    result/shm_calls_full.tsv   (from 02)

Outputs:
    result/recurrence_primary.tsv    long format, every mutation x stratum x
                                     donor-handling mode x IGHV3-30 merge setting
    result/recurrence_headline.tsv   primary mode only (pooled donors in,
                                     IGHV3-30/IGHV3-30-3 not merged), for reading
"""

import csv
import hashlib

import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

from config_import import cfg


def is_kabat_position_column(col):
    return '-' not in col and '_' not in col and col not in ('score', 'Id')


def load_kabat_ref(path):
    """{allele: {kabat_label: residue}} from an ANARCI germline-numbering
    CSV. Same convention as 02/03/06b/07/08's loaders (redeclared, since
    these are standalone scripts, not a shared library).
    """
    out = {}
    with open(path, newline='') as fh:
        for row in csv.DictReader(fh):
            out[row['Id']] = row
    return out


def stable_seed(*parts):
    """Deterministic seed from arbitrary strings, reproducible across
    separate process runs (unlike Python's built-in hash(), which is
    randomized per-process for strings).
    """
    digest = hashlib.md5('|'.join(str(p) for p in parts).encode()).hexdigest()
    return int(digest[:8], 16)

DONOR_MODES = ['pooled_in', 'pooled_dropped', 'antibody_level']
N_BOOTSTRAP = 10000
BOOTSTRAP_SEED = 20260918
CI_ZERO_TOLERANCE = 1e-9


def clamp_ci(lo, hi):
    if lo is not None and lo < CI_ZERO_TOLERANCE:
        lo = 0.0
    if hi is not None and hi > 1 - CI_ZERO_TOLERANCE:
        hi = 1.0
    return lo, hi


def donor_bootstrap_ci(per_donor_fraction, rng, n_boot=N_BOOTSTRAP):
    """Percentile bootstrap CI for the mean of per-donor carrier fractions,
    resampling DONORS with replacement (not antibodies) -- each resample
    draws a new set of donors from the observed ones and recomputes the
    mean of their fractions.
    """
    values = per_donor_fraction.to_numpy()
    n = len(values)
    if n < 2:
        return None, None
    idx = rng.integers(0, n, size=(n_boot, n))
    boot_means = values[idx].mean(axis=1)
    lo, hi = np.percentile(boot_means, [2.5, 97.5])
    return clamp_ci(float(lo), float(hi))


def apply_merge(germline_gene, merge):
    """IGHV3-30 / IGHV3-30-3 are ~96% identical and routinely confused by
    germline callers. Merging recodes IGHV3-30-3 as IGHV3-30 before stratum
    membership is checked. Expected to be a no-op for every Omi-32 mutation,
    since Omi-32's germline is IGHV3-33 and the 'family' tier (prefix
    'IGHV3-') already contains both genes either way -- verified in main().
    """
    if merge and germline_gene == 'IGHV3-30-3':
        return 'IGHV3-30'
    return germline_gene


def parse_mutation_set(mutations_str):
    return set(mutations_str.split(',')) if mutations_str else set()


def germline_matches_mask(chain_calls, chain, kabat_pos, germline_aa, ref_kabat):
    """JOB 2, 2026-09-18: does THIS antibody's own germline allele actually
    encode germline_aa at this Kabat position? The exact-match numerator
    already implies yes (an antibody can't carry 'Y58F' unless its own
    reference row had Y at 58), but the denominator (n_donors_total) counts
    every donor in the stratum regardless -- including donors whose V genes
    could never produce this substitution in the first place, because their
    germline residue there is something else entirely. This computes the
    per-antibody mask needed to build the corrected, germline-matched
    denominator.
    """
    ref_chain = ref_kabat[chain]

    def matches(allele):
        row = ref_chain.get(allele)
        if row is None:
            return False
        return (row.get(kabat_pos, '') or '-') == germline_aa

    return chain_calls['germline_allele'].apply(matches)


def has_any_at_position(mutations_str, kabat_pos):
    if not mutations_str:
        return False
    for mut in mutations_str.split(','):
        # mut is like 'I51Y' or 'S27aD' -- strip the leading/trailing letters
        # to compare against kabat_pos (a plain digit string for all 11
        # framework Omi-32 positions).
        if mut[1:-1] == kabat_pos:
            return True
    return False


def donor_metrics(population, carrier_mask, seed_key):
    """The five donor metrics for one (metric definition, population) pair.
    Returns a dict; frequency/CI fields are None if population has fewer
    than MIN_DONORS donors. donor_balanced_freq and donor_prevalence each
    get their own, correctly-matched CI (FIX 3, 2026-09-18) -- see module
    docstring.

    `seed_key` deterministically seeds the bootstrap RNG from
    (chain, kabat_pos, exact_token, stratum, mode) -- deliberately NOT
    including the IGHV3-30 merge setting, so that when merge is a true
    no-op (identical population either way, as it is for every Omi-32
    mutation) the bootstrap draws are IDENTICAL too, not just the
    non-random inputs. A shared, sequentially-advancing RNG would make
    merge=True and merge=False rows differ by chance alone and break the
    no-op verification in main() -- caught while re-running after this fix.
    """
    rng = np.random.default_rng([BOOTSTRAP_SEED, stable_seed(*seed_key)])
    donor_totals = population.groupby('donor').size()
    n_donors_total = len(donor_totals)
    n_antibodies = int(carrier_mask.sum())

    if n_antibodies:
        donor_carriers = population.loc[carrier_mask].groupby('donor').size()
        donor_carriers = donor_carriers.reindex(donor_totals.index, fill_value=0)
    else:
        donor_carriers = pd.Series(0, index=donor_totals.index)

    n_donors = int((donor_carriers > 0).sum())
    max_antibodies_from_one_donor = int(donor_carriers.max()) if n_antibodies else 0
    per_donor_fraction = (donor_carriers / donor_totals) if n_donors_total else pd.Series(dtype=float)
    donor_balanced_freq = float(per_donor_fraction.mean()) if n_donors_total else None
    donor_prevalence = (n_donors / n_donors_total) if n_donors_total else None

    skipped = n_donors_total < cfg.MIN_DONORS
    prevalence_ci_low = prevalence_ci_high = None
    balanced_ci_low = balanced_ci_high = None
    if not skipped and n_donors_total:
        prevalence_ci_low, prevalence_ci_high = clamp_ci(
            *proportion_confint(n_donors, n_donors_total, method='wilson'))
        balanced_ci_low, balanced_ci_high = donor_bootstrap_ci(per_donor_fraction, rng)

    return dict(
        n_antibodies=n_antibodies, n_donors=n_donors, n_donors_total=n_donors_total,
        max_antibodies_from_one_donor=max_antibodies_from_one_donor,
        donor_balanced_freq=None if skipped else donor_balanced_freq,
        donor_balanced_ci_low=balanced_ci_low, donor_balanced_ci_high=balanced_ci_high,
        donor_prevalence=None if skipped else donor_prevalence,
        donor_prevalence_ci_low=prevalence_ci_low, donor_prevalence_ci_high=prevalence_ci_high,
        skipped_insufficient_donors=skipped,
    )


def antibody_level_metrics(population, carrier_mask):
    """The antibody_level mode: ignore donor structure, report a naive
    antibody-count-based fraction. Donor-identity metrics are still reported
    (for context) but the frequency/CI are antibody-based, not donor-based.
    donor_balanced_freq == donor_prevalence exactly in this mode (no donor
    averaging happens), so they correctly share one Wilson CI -- no
    bootstrap needed here, unlike the donor-based modes.
    """
    n_antibodies_total = len(population)
    n_carriers = int(carrier_mask.sum())
    donor_totals = population.groupby('donor').size()
    if n_carriers:
        donor_carriers = population.loc[carrier_mask].groupby('donor').size()
    else:
        donor_carriers = pd.Series(dtype=int)

    skipped = n_antibodies_total < cfg.MIN_DONORS
    freq = None if skipped else (n_carriers / n_antibodies_total if n_antibodies_total else None)
    ci_low = ci_high = None
    if not skipped and n_antibodies_total:
        ci_low, ci_high = clamp_ci(*proportion_confint(n_carriers, n_antibodies_total, method='wilson'))

    return dict(
        n_antibodies=n_carriers, n_donors=int((donor_carriers > 0).sum()) if n_carriers else 0,
        n_donors_total=len(donor_totals),
        max_antibodies_from_one_donor=int(donor_carriers.max()) if n_carriers else 0,
        donor_balanced_freq=None if skipped else freq,  # antibody-level fraction, not donor-averaged
        donor_balanced_ci_low=ci_low, donor_balanced_ci_high=ci_high,
        donor_prevalence=None if skipped else freq,
        donor_prevalence_ci_low=ci_low, donor_prevalence_ci_high=ci_high,
        skipped_insufficient_donors=skipped,
    )


# ---------------------------------------------- FIX 4, 2026-09-18: Y58F --

def build_y58f_decomposition(calls):
    """78% of the whole-IGHV3-family Y58F count is IGHV3-53/IGHV3-66 -- the
    public anti-RBD clonotypes Wu lab already reported Y58F in. Quoting the
    whole-family number alone would misrepresent how much of it is Omi-32's
    own germline vs. those two well-known clonotypes. Report three numbers
    every time Y58F appears: IGHV3-33 alone, IGHV3 minus 3-53/3-66, and
    IGHV3 whole.

    Uses the natural-somatic-restricted population, consistent with every
    other table in this analysis. Cole's cited whole-family figures
    (463 antibodies / 79 donors) come from the UNFILTERED population --
    the small gap (451/76 here) is entirely the ~12 non-natural-somatic
    IGHV3-53/IGHV3-66 exclusions from FIX 3; the 78% concentration finding
    is unchanged either way (350/451 = 78% here vs. 362/463 = 78% unfiltered).
    """
    hc = calls[(calls['chain'] == 'HC') & calls['is_natural_somatic'] &
               calls['status'].isin(['ok', 'no_allele_fallback'])]
    fam = hc[hc['germline_gene'].str.startswith('IGHV3-')]
    is_y58f = fam['mutations'].apply(lambda m: 'Y58F' in m.split(',') if m else False)

    rows = []
    for label, mask in [
        ('IGHV3-33 alone', fam['germline_gene'] == 'IGHV3-33'),
        ('IGHV3 excl. 3-53/3-66', ~fam['germline_gene'].isin(['IGHV3-53', 'IGHV3-66'])),
        ('IGHV3 whole family', pd.Series(True, index=fam.index)),
    ]:
        sub = fam[mask & is_y58f]
        rows.append({'stratum': label, 'n_antibodies': len(sub), 'n_donors': sub['donor'].nunique()})
    table = pd.DataFrame(rows)

    concentration = fam[fam['germline_gene'].isin(['IGHV3-53', 'IGHV3-66']) & is_y58f]
    whole = fam[is_y58f]
    frac = len(concentration) / len(whole) if len(whole) else 0
    print(f"{len(concentration)} / {len(whole)} ({frac:.0%}) of whole-family "
          f"Y58F carriers are IGHV3-53 or IGHV3-66.")
    return table


def build_recurrence_table(calls, ref_kabat):
    natural = calls[calls['is_natural_somatic']].copy()

    rows = []
    for chain, kabat_pos, germline_aa, mutant_aa, region, _flags in cfg.OMI32_MUTATIONS:
        exact_token = f"{germline_aa}{kabat_pos}{mutant_aa}"
        chain_calls = natural[(natural['chain'] == chain) &
                               (natural['status'].isin(['ok', 'no_allele_fallback']))]

        # Computed once per mutation, reused across every stratum/mode/merge
        # below -- doesn't depend on any of them.
        germline_matched_all = germline_matches_mask(
            chain_calls, chain, kabat_pos, germline_aa, ref_kabat)

        for merge in cfg.MERGE_3_30_VARIANTS:
            germline_gene_merged = chain_calls['germline_gene'].apply(
                lambda g: apply_merge(g, merge))

            # JOB 2 (2026-09-18): kappa-only added alongside the standard
            # STRATA tiers for LC, since "all" mixes kappa/lambda numbering
            # conventions (see 03's coverage_report.tsv mixed_occupancy flag).
            stratum_groups = [(s, prefixes[chain][0]) for s, prefixes in cfg.STRATA.items()]
            if chain == 'LC':
                stratum_groups.append(('kappa', 'IGKV'))

            for stratum, prefix in stratum_groups:
                stratum_pop_all = chain_calls[germline_gene_merged.str.startswith(prefix)]
                stratum_germline_matched = germline_matched_all.reindex(stratum_pop_all.index)

                for mode in DONOR_MODES:
                    if mode == 'pooled_dropped':
                        keep = ~stratum_pop_all['is_pooled']
                        population = stratum_pop_all[keep]
                        gm_mask_for_pop = stratum_germline_matched[keep]
                    else:
                        population = stratum_pop_all
                        gm_mask_for_pop = stratum_germline_matched

                    exact_mask = population['mutations'].apply(
                        lambda m: exact_token in parse_mutation_set(m))
                    any_mask = population['mutations'].apply(
                        lambda m: has_any_at_position(m, kabat_pos))
                    gm_population = population[gm_mask_for_pop]
                    exact_mask_gm = exact_mask[gm_mask_for_pop]

                    if mode == 'antibody_level':
                        exact_m = antibody_level_metrics(population, exact_mask)
                        any_m = antibody_level_metrics(population, any_mask)
                        exact_m_gm = antibody_level_metrics(gm_population, exact_mask_gm)
                    else:
                        # seed key excludes `merge` deliberately -- see
                        # donor_metrics docstring.
                        seed_key = (chain, kabat_pos, exact_token, stratum, mode)
                        exact_m = donor_metrics(population, exact_mask, seed_key + ('exact',))
                        any_m = donor_metrics(population, any_mask, seed_key + ('any',))
                        exact_m_gm = donor_metrics(gm_population, exact_mask_gm, seed_key + ('exact_gm',))

                    row = {
                        'mutation_id': f"{chain}_{kabat_pos}_{exact_token}",
                        'chain': chain, 'kabat_pos': kabat_pos,
                        'germline_aa': germline_aa, 'mutant_aa': mutant_aa,
                        'region': region, 'stratum': stratum, 'germline_prefix': prefix,
                        'mode': mode, 'merge_3_30': merge,
                    }
                    for k, v in exact_m.items():
                        row[f'exact_{k}'] = v
                    for k, v in any_m.items():
                        row[f'any_{k}'] = v
                    # Only the fields Cole asked for, to keep the table from
                    # doubling in width -- n_donors_total and the recomputed
                    # frequency/CI against it.
                    row['exact_n_donors_total_germline_matched'] = exact_m_gm['n_donors_total']
                    row['exact_donor_balanced_freq_germline_matched'] = exact_m_gm['donor_balanced_freq']
                    row['exact_donor_balanced_ci_low_germline_matched'] = exact_m_gm['donor_balanced_ci_low']
                    row['exact_donor_balanced_ci_high_germline_matched'] = exact_m_gm['donor_balanced_ci_high']
                    row['germline_matched_fraction_of_stratum'] = (
                        exact_m_gm['n_donors_total'] / exact_m['n_donors_total']
                        if exact_m['n_donors_total'] else None)
                    rows.append(row)
    return pd.DataFrame(rows)


def main():
    cfg.ensure_dirs()
    calls = pd.read_csv(cfg.RESULT / 'shm_calls_full.tsv', sep='\t',
                         dtype=str, keep_default_na=False)
    calls['is_pooled'] = calls['is_pooled'] == 'True'
    calls['is_natural_somatic'] = calls['is_natural_somatic'] == 'True'

    print("loading ANARCI germline-numbering references (for JOB 2 "
          "germline-matched denominators)...")
    ref_kabat = {'HC': load_kabat_ref(cfg.ANARCI_REF_H), 'LC': load_kabat_ref(cfg.ANARCI_REF_L)}

    print("\n=== building recurrence table "
          "(11 mutations x strata x 3 modes x 2 merge settings; "
          "LC gets an extra 'kappa' stratum, JOB 2) ===")
    table = build_recurrence_table(calls, ref_kabat)
    n_hc = sum(1 for c, *_ in cfg.OMI32_MUTATIONS if c == 'HC')
    n_lc = len(cfg.OMI32_MUTATIONS) - n_hc
    expected = ((n_hc * len(cfg.STRATA) + n_lc * (len(cfg.STRATA) + 1)) *
                len(DONOR_MODES) * len(cfg.MERGE_3_30_VARIANTS))
    print(f"{len(table)} rows (expected {expected})")

    primary_path = cfg.RESULT / 'recurrence_primary.tsv'
    table.to_csv(primary_path, sep='\t', index=False)
    print(f"wrote: {primary_path}")

    # Verify the IGHV3-30 merge setting is a no-op for every Omi-32 mutation,
    # exactly as RUNLIST predicts (Omi-32's germline is IGHV3-33, and the
    # family-tier prefix already includes both genes regardless of merge).
    merged = table[table['merge_3_30']].drop(columns='merge_3_30').reset_index(drop=True)
    unmerged = table[~table['merge_3_30']].drop(columns='merge_3_30').reset_index(drop=True)
    identical = merged.equals(unmerged)
    print(f"\nIGHV3-30 merge setting produces identical results to unmerged: {identical} "
          f"(expected True -- Omi-32 is IGHV3-33, not IGHV3-30)")
    if not identical:
        diff_mask = ~(merged == unmerged) & ~(merged.isna() & unmerged.isna())
        diff_rows = diff_mask.any(axis=1)
        print("WARNING: merge setting had an effect on these rows:")
        print(table[table['merge_3_30']].loc[diff_rows.values].to_string())

    headline = table[(table['mode'] == 'pooled_in') & (~table['merge_3_30'])].drop(
        columns=['mode', 'merge_3_30'])
    headline_path = cfg.RESULT / 'recurrence_headline.tsv'
    headline.to_csv(headline_path, sep='\t', index=False)
    print(f"wrote: {headline_path}  ({len(headline)} rows)")

    n_skipped = table['exact_skipped_insufficient_donors'].sum() + table['any_skipped_insufficient_donors'].sum()
    print(f"\n{n_skipped} (metric, row) combinations skipped for having fewer "
          f"than MIN_DONORS={cfg.MIN_DONORS} donors.")

    print("\n=== headline (pooled_in, unmerged) exact-match recurrence, "
          "germline stratum ===")
    germ = headline[headline['stratum'] == 'germline']
    print(germ[['mutation_id', 'exact_n_antibodies', 'exact_n_donors',
                'exact_n_donors_total', 'exact_max_antibodies_from_one_donor',
                'exact_donor_balanced_freq', 'exact_donor_balanced_ci_low', 'exact_donor_balanced_ci_high',
                'exact_donor_prevalence', 'exact_donor_prevalence_ci_low', 'exact_donor_prevalence_ci_high']
               ].to_string(index=False))

    print("\n=== headline (pooled_in, unmerged) any-substitution recurrence, "
          "germline stratum ===")
    print(germ[['mutation_id', 'any_n_antibodies', 'any_n_donors',
                'any_n_donors_total', 'any_max_antibodies_from_one_donor',
                'any_donor_balanced_freq', 'any_donor_balanced_ci_low', 'any_donor_balanced_ci_high',
                'any_donor_prevalence', 'any_donor_prevalence_ci_low', 'any_donor_prevalence_ci_high']
               ].to_string(index=False))

    print("\n=== germline-matched denominators, all-tier (JOB 2, 2026-09-18) ===")
    all_tier = headline[headline['stratum'] == 'all']
    print(all_tier[['mutation_id', 'exact_n_donors_total', 'exact_n_donors_total_germline_matched',
                    'germline_matched_fraction_of_stratum', 'exact_donor_balanced_freq',
                    'exact_donor_balanced_freq_germline_matched']].to_string(index=False))
    print("\ngermline tier, for comparison (should be ~100%, unaffected by construction):")
    germ_check = headline[headline['stratum'] == 'germline']
    print(germ_check[['mutation_id', 'germline_matched_fraction_of_stratum']].to_string(index=False))

    print("\n=== Y58F decomposition (FIX 4) ===")
    y58f = build_y58f_decomposition(calls)
    print(y58f.to_string(index=False))
    y58f_path = cfg.RESULT / 'y58f_decomposition.tsv'
    y58f.to_csv(y58f_path, sep='\t', index=False)
    print(f"wrote: {y58f_path}")


if __name__ == "__main__":
    main()
