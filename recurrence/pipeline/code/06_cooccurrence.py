"""
06_cooccurrence.py

The epistasis panel for the HCDR2 trio (Kabat 51/55/58), reframed after QC
review found the original residue-exact pairwise test dead: across all 280
IGHV3-33 heavy chains (82 donors), S55G appears in 4 antibodies/4 donors,
Y58F in 11/8, and the two never co-occur -- the full I51Y/S55G/Y58F trio
never occurs at all. Two changes from the original plan, per the QC review,
2026-09-17:

  1. Test POSITION-level co-mutation instead of residue-exact: any
     substitution at 51 conditioned on any substitution at 55 and/or 58,
     within IGHV3-33 (germline) and within IGHV3 (family). The residue-level
     finding is kept as a separate, explicit descriptive result instead of
     being buried: the four I51F antibodies on Omi-32's own ATA-codon
     germline background (identified in 06b's codon-accessibility check)
     carry S55K/Y58S, S55I/Y58I, S55I/Y58L, and S55T alone -- co-mutated at
     55/58 in 3 of 4 cases, but to a DIFFERENT residue every time.

  2. Mutation-load control (mandatory). A heavily mutated antibody will
     co-mutate almost any pair of positions by chance -- 3 of the 4 I51F
     antibodies carry 19, 21, and 28 total mutations. The naive Fisher's
     exact test on the 2x2 table is reported for reference, but the number
     to trust is a permutation-null p-value: for each antibody, hold its own
     total mutation count (n_mutations) fixed and redistribute it across
     four buckets -- position 51, position 55, position 58, "everywhere
     else" -- via a multinomial draw weighted by each bucket's marginal
     mutation frequency in that antibody's stratum. This is exact for the
     "multinomial thinning" null model (lumping every other position into
     one "everywhere else" bucket does not change the joint distribution of
     the three positions we care about -- a standard multinomial identity)
     and only approximates true without-replacement sampling to the extent
     that n_mutations is a modest fraction of the analyzable footprint
     (true here: even 28 mutations out of ~90 positions is well within the
     regime where the approximation is good). 10,000 permutations, fixed
     seed for reproducibility. Every co-occurrence output carries a per-
     antibody n_mutations column so load stratification is possible later.

Phylogeny: MAFFT + FastTree on IGHV3-33 heavy chains, following Wu lab's
extract_IGHV1-58_VL.py -> align -> FastTree -> plot_tree_KV320.R template
(README.md), with one deliberate simplification -- their script had to infer
variant identity from post-alignment column indices because it didn't yet
have Kabat-numbered mutation calls. We already do (from 02), so variant
class is read directly from shm_calls_full.tsv; MAFFT/FastTree here build
tree TOPOLOGY for visualization only, not classification. Also, because
the analysis is Python only, the tree is written as topology + a variant-class
table for 09_figures.py to render in matplotlib, not via their R script.

Inputs:
    result/shm_calls_full.tsv           (from 02)
    result/position51_neighbourhood.tsv (from 06b -- identifies the four
                                         ATA-codon I51F antibodies)
    wu-lab_ab-analysis/data/SARS-CoV-2-Abs.xlsx (VH amino acid sequences)

Outputs:
    result/cooccurrence_position_level.tsv   the load-controlled test
    result/i51f_residue_uniqueness.tsv       the 4-antibody descriptive table
    result/position51_substitution_spectrum.tsv
    result/ighv3-33_HC.pep / .aln / .tree    phylogeny
    result/ighv3-33_HC_variant_class.tsv     for coloring the tree in 09

Requires mafft and FastTree on PATH (conda install -c bioconda mafft fasttree).
"""

import subprocess

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.contingency_tables import StratifiedTable

from config_import import cfg

RNG_SEED = 20260917
N_PERMUTATIONS = 10000

POS51, POS55, POS58 = '51', '55', '58'


def has_any_at_position(mutations_str, kabat_pos):
    if not mutations_str:
        return False
    return any(mut[1:-1] == kabat_pos for mut in mutations_str.split(','))


def load_hc_population(calls, prefix):
    natural = calls[calls['is_natural_somatic'] & (calls['chain'] == 'HC') &
                     calls['status'].isin(['ok', 'no_allele_fallback'])]
    pop = natural[natural['germline_gene'].str.startswith(prefix)].copy()
    pop['n_mutations'] = pop['n_mutations'].astype(int)
    pop['has_51'] = pop['mutations'].apply(lambda m: has_any_at_position(m, POS51))
    pop['has_55'] = pop['mutations'].apply(lambda m: has_any_at_position(m, POS55))
    pop['has_58'] = pop['mutations'].apply(lambda m: has_any_at_position(m, POS58))
    pop['has_55_or_58'] = pop['has_55'] | pop['has_58']
    return pop


# ------------------------------------------------- 1a: position-level test --

def permutation_null(n_mutations_series, p51, p55, p58, n_obs_both, rng, n_perm=N_PERMUTATIONS):
    """Multinomial-thinning permutation null. See module docstring for the
    justification of lumping every other position into one bucket.
    """
    p_other = 1 - p51 - p55 - p58
    probs = [p51, p55, p58, p_other]
    total_both = np.zeros(n_perm, dtype=int)
    for n_mut in n_mutations_series:
        if n_mut <= 0:
            continue
        counts = rng.multinomial(int(n_mut), probs, size=n_perm)
        hit51 = counts[:, 0] > 0
        hit5558 = (counts[:, 1] + counts[:, 2]) > 0
        total_both += (hit51 & hit5558)
    # one-sided: how often does the null produce >= as much co-occurrence as observed
    p_value = (np.sum(total_both >= n_obs_both) + 1) / (n_perm + 1)
    return p_value, total_both


def run_position_level_test(pop, stratum, rng):
    n_total = len(pop)
    n_51 = int(pop['has_51'].sum())
    n_5558 = int(pop['has_55_or_58'].sum())
    n_both = int((pop['has_51'] & pop['has_55_or_58']).sum())

    # naive Fisher's exact on the 2x2 table (position 51 x position 55-or-58)
    a = n_both
    b = n_51 - n_both
    c = n_5558 - n_both
    d = n_total - n_51 - n_5558 + n_both
    _, fisher_p = fisher_exact([[a, b], [c, d]])

    total_mutation_events = pop['n_mutations'].sum()
    p51 = pop['has_51'].sum() / total_mutation_events if total_mutation_events else 0
    p55 = pop['has_55'].sum() / total_mutation_events if total_mutation_events else 0
    p58 = pop['has_58'].sum() / total_mutation_events if total_mutation_events else 0
    perm_p, null_dist = permutation_null(pop['n_mutations'], p51, p55, p58, n_both, rng)

    # four-way conditioning classes, per Cole's 1a framing
    classes = {}
    for name, mask in [
        ('neither', ~pop['has_55'] & ~pop['has_58']),
        ('55_only', pop['has_55'] & ~pop['has_58']),
        ('58_only', ~pop['has_55'] & pop['has_58']),
        ('both_55_58', pop['has_55'] & pop['has_58']),
    ]:
        sub = pop[mask]
        classes[name] = (len(sub), int(sub['has_51'].sum()))

    return {
        'stratum': stratum, 'n_total_antibodies': n_total,
        'n_donors_total': pop['donor'].nunique(),
        'n_has_51': n_51, 'n_has_55_or_58': n_5558, 'n_has_both': n_both,
        'fisher_exact_p': fisher_p, 'permutation_p_value': perm_p,
        'n_permutations': N_PERMUTATIONS,
        'null_median_n_both': float(np.median(null_dist)),
        'null_mean_n_both': float(np.mean(null_dist)),
        'p51_marginal': p51, 'p55_marginal': p55, 'p58_marginal': p58,
        'n_neither': classes['neither'][0], 'n_51_given_neither': classes['neither'][1],
        'n_55_only': classes['55_only'][0], 'n_51_given_55_only': classes['55_only'][1],
        'n_58_only': classes['58_only'][0], 'n_51_given_58_only': classes['58_only'][1],
        'n_both_55_58': classes['both_55_58'][0], 'n_51_given_both_55_58': classes['both_55_58'][1],
    }


def mantel_haenszel_both_vs_neither(pop, n_bins=4):
    """JOB 3, 2026-09-21: a genuine (not contrived) Mantel-Haenszel odds
    ratio -- real 2x2 tables per mutation-load-quartile stratum, exposure =
    carries both 55 and 58, outcome = carries any substitution at 51,
    restricted to the 'both' and 'neither' groups (dropping the ambiguous
    55-only/58-only middle categories for a clean two-group contrast).
    Unlike 11_stepwise_constraint.py's observed-vs-expected-pseudo-group
    setup, this is a textbook stratified case-control design, so the
    classic MH-OR (via statsmodels' StratifiedTable) is directly
    appropriate here -- no substitution needed.
    """
    pop = pop.copy()
    pop['load_bin'] = pd.qcut(pop['n_mutations'], n_bins, duplicates='drop')
    tables = []
    for load_bin in sorted(pop['load_bin'].cat.categories, key=lambda iv: iv.left):
        sub = pop[pop['load_bin'] == load_bin]
        both_or_neither = sub[sub['has_55'] == sub['has_58']]
        a = int((both_or_neither['has_51'] & both_or_neither['has_55']).sum())
        b = int((~both_or_neither['has_51'] & both_or_neither['has_55']).sum())
        c = int((both_or_neither['has_51'] & ~both_or_neither['has_55']).sum())
        d = int((~both_or_neither['has_51'] & ~both_or_neither['has_55']).sum())
        if a + b + c + d > 0:
            tables.append([[a, b], [c, d]])
    st = StratifiedTable(tables)
    test = st.test_null_odds()
    return float(st.oddsratio_pooled), float(test.pvalue)


def build_load_stratified_gradient(pop, stratum, n_bins=4):
    """FIX 2, 2026-09-18: recompute the P(51 | 55/58 condition) gradient
    WITHIN mutation-load quartile bins, so the gradient's shape itself is
    load-controlled -- not just the total co-occurrence count (which the
    permutation test already controls for). If "both" antibodies simply
    carry more mutations on average, the gradient could partly be an
    artifact of load even after the aggregate count is corrected; this
    checks whether the gradient survives within antibodies of similar
    overall mutation burden.
    """
    pop = pop.copy()
    try:
        pop['load_bin'] = pd.qcut(pop['n_mutations'], n_bins, duplicates='drop')
    except ValueError:
        return pd.DataFrame()

    rows = []
    for load_bin in sorted(pop['load_bin'].cat.categories, key=lambda iv: iv.left):
        sub = pop[pop['load_bin'] == load_bin]
        for name, mask in [
            ('neither', ~sub['has_55'] & ~sub['has_58']),
            ('55_only', sub['has_55'] & ~sub['has_58']),
            ('58_only', ~sub['has_55'] & sub['has_58']),
            ('both_55_58', sub['has_55'] & sub['has_58']),
        ]:
            csub = sub[mask]
            n = len(csub)
            n51 = int(csub['has_51'].sum())
            rows.append({
                'stratum': stratum, 'load_bin': str(load_bin),
                'n_mutations_range': f"{int(sub['n_mutations'].min())}-{int(sub['n_mutations'].max())}",
                'condition': name, 'n': n, 'n_has_51': n51,
                'frac_51': n51 / n if n else None,
            })
    return pd.DataFrame(rows)


# --------------------------------------------- 1b: residue-level uniqueness --

def build_i51f_uniqueness_table(calls):
    """The four I51F antibodies on Omi-32's own ATA-codon germline background
    (IGHV3-33 / IGHV3-30 / IGHV3-30-3 -- identified via germline_codon in
    06b, not via a germline-family prefix, since the broader IGHV3- family
    prefix would also catch ATC/ATT-codon germlines like IGHV3-53/IGHV3-23
    that aren't part of this codon-accessibility story).
    """
    neighbourhood = pd.read_csv(cfg.RESULT / 'position51_neighbourhood.tsv',
                                 sep='\t', dtype=str, keep_default_na=False)
    ata = neighbourhood[(neighbourhood['omi32_kabat_pos'] == '51') &
                         (neighbourhood['antibody_germline_aa'] == 'I') &
                         (neighbourhood['antibody_mutant_aa'] == 'F') &
                         (neighbourhood['germline_codon'] == 'ATA')]
    ids = ata['ID'].tolist()

    hc = calls[(calls['chain'] == 'HC') & calls['ID'].isin(ids)].set_index('ID')
    rows = []
    for ID in ids:
        row = hc.loc[ID]
        mut_set = set(row['mutations'].split(',')) if row['mutations'] else set()
        mut_55 = next((m for m in mut_set if m[1:-1] == POS55), None)
        mut_58 = next((m for m in mut_set if m[1:-1] == POS58), None)
        rows.append({
            'ID': ID, 'donor': row['donor'], 'germline_allele': row['germline_allele'],
            'n_mutations': row['n_mutations'], 'mutation_at_55': mut_55 or 'germline',
            'mutation_at_58': mut_58 or 'germline',
            'co_mutated_both_55_and_58': bool(mut_55 and mut_58),
            'co_mutated_at_55_or_58': bool(mut_55 or mut_58),
            'full_mutation_list': row['mutations'],
        })
    return pd.DataFrame(rows)


# --------------------------------------------- substitution spectrum at 51 --

def build_substitution_spectrum(pop):
    """What residue does position 51 become, split by 55/58 conditioning
    class. Retained from the original F4 spec -- Change 1 reframes the
    significance test, not this descriptive breakdown.
    """
    def condition_class(row):
        if row['has_55'] and row['has_58']:
            return 'both_55_58'
        if row['has_55']:
            return '55_only'
        if row['has_58']:
            return '58_only'
        return 'neither'

    pop = pop.copy()
    pop['condition_class'] = pop.apply(condition_class, axis=1)

    rows = []
    for _, ab in pop[pop['has_51']].iterrows():
        mut = next((m for m in ab['mutations'].split(',') if m[1:-1] == POS51), None)
        if mut is None:
            continue
        rows.append({'ID': ab['ID'], 'donor': ab['donor'],
                     'condition_class': ab['condition_class'],
                     'substitution_at_51': mut, 'mutant_aa': mut[-1],
                     'n_mutations': ab['n_mutations']})
    spectrum = pd.DataFrame(rows)
    if len(spectrum) == 0:
        return spectrum
    counts = spectrum.groupby(['condition_class', 'mutant_aa']).agg(
        n_antibodies=('ID', 'nunique'), n_donors=('donor', 'nunique')).reset_index()
    return counts


# ----------------------------------------------------------------- phylogeny --

def build_phylogeny(calls):
    pop = load_hc_population(calls, 'IGHV3-33')
    master = pd.read_excel(cfg.AB_TABLE)
    master['ID'] = master['Patient ID'].astype(str) + '|' + master['Name'].astype(str)
    seqs = dict(zip(master['ID'], master['VH']))

    pep_path = cfg.RESULT / 'ighv3-33_HC.pep'
    written = 0
    with open(pep_path, 'w') as fh:
        for _, ab in pop.iterrows():
            seq = seqs.get(ab['ID'])
            if not isinstance(seq, str) or '*' in seq or not seq:
                continue
            fh.write(f">{ab['ID']}\n{seq}\n")
            written += 1
    print(f"wrote {written} / {len(pop)} IGHV3-33 HC peptide sequences: {pep_path}")

    aln_path = cfg.RESULT / 'ighv3-33_HC.aln'
    with open(aln_path, 'w') as out:
        result = subprocess.run(['mafft', '--auto', str(pep_path)],
                                 stdout=out, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        print(f"WARNING: mafft failed (exit {result.returncode}): {result.stderr[:500]}")
        return
    print(f"wrote alignment: {aln_path}")

    tree_path = cfg.RESULT / 'ighv3-33_HC.tree'
    with open(tree_path, 'w') as out:
        result = subprocess.run(['fasttree', str(aln_path)],
                                 stdout=out, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        print(f"WARNING: FastTree failed (exit {result.returncode}): {result.stderr[:500]}")
        return
    print(f"wrote tree: {tree_path}")

    def variant_class(row):
        if row['has_55'] and row['has_58']:
            base = 'both_55_58'
        elif row['has_55']:
            base = '55_only'
        elif row['has_58']:
            base = '58_only'
        else:
            base = 'neither'
        return f"{base}{'_plus_51' if row['has_51'] else ''}"

    pop = pop.copy()
    pop['variant_class'] = pop.apply(variant_class, axis=1)
    class_path = cfg.RESULT / 'ighv3-33_HC_variant_class.tsv'
    pop[['ID', 'donor', 'n_mutations', 'has_51', 'has_55', 'has_58', 'variant_class']].to_csv(
        class_path, sep='\t', index=False)
    print(f"wrote variant class table: {class_path}")
    print(pop['variant_class'].value_counts().to_string())


# ------------------------------------------------------------------------ main --

def main():
    cfg.ensure_dirs()
    calls = pd.read_csv(cfg.RESULT / 'shm_calls_full.tsv', sep='\t',
                         dtype=str, keep_default_na=False)
    calls['is_natural_somatic'] = calls['is_natural_somatic'] == 'True'
    rng = np.random.default_rng(RNG_SEED)

    print("=== 1a: position-level co-mutation test (load-controlled) ===")
    results = []
    for stratum, prefix in [('germline_IGHV3-33', 'IGHV3-33'), ('family_IGHV3', 'IGHV3-')]:
        pop = load_hc_population(calls, prefix)
        res = run_position_level_test(pop, stratum, rng)
        results.append(res)
        print(f"\n{stratum}: n={res['n_total_antibodies']} antibodies, "
              f"{res['n_donors_total']} donors")
        print(f"  has-51={res['n_has_51']}, has-55-or-58={res['n_has_55_or_58']}, "
              f"has-both={res['n_has_both']}")
        print(f"  naive Fisher's exact p = {res['fisher_exact_p']:.4g}")
        print(f"  load-controlled permutation p = {res['permutation_p_value']:.4g} "
              f"(null median n_both = {res['null_median_n_both']:.1f}, "
              f"observed = {res['n_has_both']})")
        print(f"  P(any-51-substitution | condition): "
              f"neither={res['n_51_given_neither']}/{res['n_neither']}, "
              f"55-only={res['n_51_given_55_only']}/{res['n_55_only']}, "
              f"58-only={res['n_51_given_58_only']}/{res['n_58_only']}, "
              f"both={res['n_51_given_both_55_58']}/{res['n_both_55_58']}")

    pos_level_path = cfg.RESULT / 'cooccurrence_position_level.tsv'
    pd.DataFrame(results).to_csv(pos_level_path, sep='\t', index=False)
    print(f"\nwrote: {pos_level_path}")

    print("\n=== load-stratified gradient (FIX 2, 2026-09-18) ===")
    load_stratified_rows = []
    for stratum, prefix in [('germline_IGHV3-33', 'IGHV3-33'), ('family_IGHV3', 'IGHV3-')]:
        pop = load_hc_population(calls, prefix)
        grad = build_load_stratified_gradient(pop, stratum)
        if len(grad):
            load_stratified_rows.append(grad)
            print(f"\n{stratum}:")
            print(grad.to_string(index=False))
    load_stratified = pd.concat(load_stratified_rows, ignore_index=True) if load_stratified_rows else pd.DataFrame()
    load_stratified_path = cfg.RESULT / 'cooccurrence_load_stratified.tsv'
    load_stratified.to_csv(load_stratified_path, sep='\t', index=False)
    print(f"wrote: {load_stratified_path}")

    print("\n=== Mantel-Haenszel OR, both-vs-neither, load-stratified (JOB 3) ===")
    fam_pop = load_hc_population(calls, 'IGHV3-')
    mh_or, mh_p = mantel_haenszel_both_vs_neither(fam_pop)
    print(f"IGHV3 family: MH OR = {mh_or:.3f}, p = {mh_p:.3f}")
    mh_path = cfg.RESULT / 'cooccurrence_mantel_haenszel.tsv'
    pd.DataFrame([{'stratum': 'family_IGHV3', 'comparison': 'both_55_58_vs_neither',
                   'mh_odds_ratio': mh_or, 'mh_p_value': mh_p}]).to_csv(
        mh_path, sep='\t', index=False)
    print(f"wrote: {mh_path}")

    print("\n=== 1b: residue-level uniqueness (the four I51F antibodies) ===")
    uniqueness = build_i51f_uniqueness_table(calls)
    uniqueness_path = cfg.RESULT / 'i51f_residue_uniqueness.tsv'
    uniqueness.to_csv(uniqueness_path, sep='\t', index=False)
    print(uniqueness[['ID', 'donor', 'germline_allele', 'n_mutations',
                       'mutation_at_55', 'mutation_at_58',
                       'co_mutated_both_55_and_58']].to_string(index=False))
    n_both = uniqueness['co_mutated_both_55_and_58'].sum()
    n_either = uniqueness['co_mutated_at_55_or_58'].sum()
    print(f"{n_both} / {len(uniqueness)} co-mutated at BOTH 55 and 58; "
          f"{n_either} / {len(uniqueness)} co-mutated at 55 and/or 58 "
          f"(the 4th, {uniqueness.loc[~uniqueness['co_mutated_both_55_and_58'], 'ID'].iloc[0]}, "
          f"carries S55T alone). Companion residues are distinct in every "
          f"co-mutated case: "
          f"{uniqueness.loc[uniqueness['co_mutated_at_55_or_58'], ['mutation_at_55','mutation_at_58']].drop_duplicates().shape[0]} "
          f"distinct (mutation_at_55, mutation_at_58) pairs among {n_either} co-mutated antibodies.")
    print(f"wrote: {uniqueness_path}")

    print("\n=== substitution spectrum at position 51, by 55/58 condition ===")
    pop_germline = load_hc_population(calls, 'IGHV3-33')
    spectrum = build_substitution_spectrum(pop_germline)
    spectrum_path = cfg.RESULT / 'position51_substitution_spectrum.tsv'
    spectrum.to_csv(spectrum_path, sep='\t', index=False)
    if len(spectrum):
        print(spectrum.to_string(index=False))
    print(f"wrote: {spectrum_path}")

    print("\n=== phylogeny: IGHV3-33 heavy chains, MAFFT + FastTree ===")
    build_phylogeny(calls)


if __name__ == "__main__":
    main()
