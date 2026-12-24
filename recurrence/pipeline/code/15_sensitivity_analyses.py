"""
15_sensitivity_analyses.py -- SPEC_11 Part B: robustness of the FOCAL
quantities (single-mutation enrichments S55G/Y58F/V28I/Y32F, both germline
and family tier; focal couplings HC 51-55/51-58/55-58, LC 28-32) under three
perturbations of the OAS-switched population, both chains throughout.

Does NOT reimplement the S5F model, the exact-coupling fit, or the donor-
clustered bootstrap algorithm -- reuses, by dynamic import
(seqproc._load_module), without modification:
  code/06d_coupling.py      -- load_oas_standardized_table, prepare_tier_pop,
                                assign_cluster_id, cluster_bootstrap, pct_ci
  code/08_targeting_null.py -- s5f_lookup_table, s5f_thinned_prob, HC_NODES,
                                LC_NODES
  code/13_family_enrichment.py -- has_exact, poisson_p_value
Also reuses, by plain pd.read_csv:
  result/shm_targeting_null.tsv, qc/s5f_per_substitution_E.tsv (same S5F
  per-position/per-substitution tables 08/13/14 already compute)
  qc/oas_run_btype_map.tsv (OAS Run -> BType/Isotype, for the sorted-memory
  compartment join)

JUDGMENT CALL (why not just call 13's run_germline_tier/run_family_tier or
08's run_part2 directly): run_germline_tier hardcodes an assertion that its
point estimate reproduces 08 Part 3's ORIGINAL population exactly (correct
for the primary run, but would always fail on any of these perturbed
populations). run_family_tier's own CI bootstrap is hardcoded to
assign_cluster_id(pop, 'donor') -- correct for every condition here EXCEPT
the sorted-memory compartment (only 2 real donors), where the spec requires
clonotype-level clustering instead (see below). 08's run_part2 additionally
WRITES result/coupling_vs_targeting.tsv unconditionally as a side effect,
which would silently overwrite that already-finalized primary output.
recompute_enrichment()/recompute_coupling() below therefore reproduce the
SAME restriction/lookup/formula logic as 08 Part 2-3 / 13 (same E lookups,
same log((obs+0.5)/(exp+0.5)) targeting-adjusted-coupling formula per
SPEC_10's metric definition -- NOT the Ising J, NOT load-controlled), just
parameterized over (population, cluster_mode) so one function serves all
four sensitivity conditions without copy-pasting four near-identical
modified scripts.

JUDGMENT CALL (sorted-memory BType join): `standardized_oas.tsv` carries no
`run` column; OAS's per-record `id` is
`f"{study}__{subject}__{filestem}__{row_counter}"` and `filestem` is the raw
OAS download filename stem (e.g. '1279049_1_Heavy_IGHG'), confirmed against
the actual gzipped metadata line (`"Run": 1279049`) in oas_downloads/raw/.
`derive_file_key()` recovers filestem by stripping the known study/subject
prefix from `id`; `run` = the leading underscore-delimited token of
filestem. Joined against qc/oas_run_btype_map.tsv's `run` column (dtype str
throughout -- some run values are ENA integers, others SRA accessions like
'SRR12113364', so never cast to int). 'Memory-B-Cells'/'Plasmablast'/'ASC'
are the antigen-experienced sorted BTypes named in the spec.

JUDGMENT CALL (sorted-memory clustering): the spec's "cluster-bootstrap over
donor x CDR3, NOT donor-clustered, since n_donors=2" is, for the COUPLING
side, already what this project's whole pipeline does by default
(prepare_tier_pop's cluster_mode='donor_clonotype' in every other run too --
no code change needed there, just the "descriptive, not replication"
framing). For the ENRICHMENT side, 13's germline/family-tier CI uses
cluster_mode='donor' specifically -- recompute_enrichment() here takes
cluster_mode as a parameter so this one case can switch to
'donor_clonotype', matching the spec's explicit instruction.

JUDGMENT CALL (confuser-gene axis): held at confuser_excluded=False
(standard convention, matching SUMMARY_09's Panel B population) throughout
Part B -- the confuser-gene sensitivity is already a separate, already-
reported axis in 13; crossing it against all four of THIS script's
perturbations would quadruple the row count for no new question asked by
the spec.

Output: result/sensitivity_summary.tsv -- analysis, chain, pair_or_sub,
condition, estimate, ci_low, ci_high, n_donors, n_seqs, note.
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
d13 = seqproc._load_module("d13", "13_family_enrichment.py")

load_oas_standardized_table = d06.load_oas_standardized_table
prepare_tier_pop = d06.prepare_tier_pop
assign_cluster_id = d06.assign_cluster_id
cluster_bootstrap = d06.cluster_bootstrap
pct_ci = d06.pct_ci
s5f_lookup_table = d08.s5f_lookup_table
s5f_thinned_prob = d08.s5f_thinned_prob
HC_NODES, LC_NODES = d08.HC_NODES, d08.LC_NODES
has_exact = d13.has_exact

RANDOM_SEED = cfg.RANDOM_SEED
N_BOOT = cfg.N_BOOTSTRAP
SORTED_BTYPES = {'Memory-B-Cells', 'Plasmablast', 'ASC'}

FOCAL_SUBS = [('HC', '55', 'S', 'G'), ('HC', '58', 'Y', 'F'),
              ('LC', '28', 'V', 'I'), ('LC', '32', 'Y', 'F')]


def derive_file_key(df):
    """Recovers the raw OAS filename stem from id = study__subject__filestem__row.
    See module docstring judgment call."""
    prefix = df['study'].astype(str) + '__' + df['subject'].astype(str) + '__'
    remainder = [i[len(p):] for i, p in zip(df['id'], prefix)]
    return pd.Series([r.rsplit('__', 1)[0] for r in remainder], index=df.index)


def subsample_per_file(df, k, seed):
    """Downward k-sensitivity: subsample the existing k=100 table to k/file,
    no ANARCI re-run needed."""
    df = df.copy()
    df['_file_key'] = derive_file_key(df)
    rng = np.random.default_rng(seed)
    parts = []
    for fk, grp in df.groupby('_file_key'):
        if len(grp) > k:
            sub_seed = int(rng.integers(0, 2**31 - 1))
            grp = grp.sample(n=k, random_state=sub_seed)
        parts.append(grp)
    out = pd.concat(parts, ignore_index=True).drop(columns=['_file_key'])
    return out


# ============================================================= enrichment ==

def recompute_enrichment(chain, pos, germ_aa, mut_aa, df, full_props, sub_props,
                          cluster_mode, seed_seq, tier):
    """Same restriction/E-lookup logic as 08 Part 3 (germline) / 13's
    run_family_tier (family), confuser_excluded=False, parameterized over
    `df` and the CI's `cluster_mode`. Returns None if this tier/sub has no
    S5F-accessible single-step path (same KNOWN_MULTISTEP concept as 08/13;
    all 4 FOCAL_SUBS here ARE single-step, so this only guards missing-allele
    edge cases under a perturbed population)."""
    if tier == 'germline':
        germline_gene = cfg.OMI32_HV if chain == 'HC' else cfg.OMI32_LV
        ref_allele = 'IGHV3-33*01' if chain == 'HC' else 'IGKV3-20*01'
        pop = df[(df.chain == chain) & (df.germline_gene == germline_gene)].copy()
        e_row = sub_props[(sub_props.germline_allele == ref_allele) & (sub_props.chain == chain) &
                           (sub_props.kabat_pos == pos) & (sub_props.dest_aa == mut_aa)]
        if len(e_row) == 0:
            return None
        pop['E_ab'] = float(e_row['E_replacement'].iloc[0])
    else:
        prefix = 'IGHV3-' if chain == 'HC' else 'IGKV3-'
        base_pop = df[(df.chain == chain) & (df.germline_gene.str.startswith(prefix))].copy()
        allele_germ = full_props[(full_props.chain == chain) & (full_props.kabat_pos == pos)] \
            .set_index('germline_allele')['germline_aa']
        e_lookup = sub_props[(sub_props.chain == chain) & (sub_props.kabat_pos == pos) &
                              (sub_props.dest_aa == mut_aa)].set_index('germline_allele')['E_replacement']
        base_pop['own_germline_aa'] = base_pop['germline_allele'].map(allele_germ)
        base_pop['E_ab'] = base_pop['germline_allele'].map(e_lookup).fillna(0.0)
        pop = base_pop[base_pop['own_germline_aa'] == germ_aa].copy()

    if len(pop) == 0:
        return {'n_antibodies': 0, 'n_donors': 0, 'observed': 0, 'expected': 0.0,
                'enrichment': np.nan, 'ci_low': np.nan, 'ci_high': np.nan}

    pop['n_mutations'] = pop['n_mutations'].astype(float)
    pop['has_exact'] = pop['mutations'].apply(lambda m: has_exact(m, pos, mut_aa))
    n_antibodies = len(pop)
    n_donors = pop['donor'].nunique()
    observed = int(pop['has_exact'].sum())
    expected = float((pop['n_mutations'] * pop['E_ab']).sum())
    enrichment = observed / expected if expected > 0 else np.nan
    ci_low = ci_high = np.nan
    if expected > 0:
        cluster_id = assign_cluster_id(pop, cluster_mode)
        boot_df = pd.DataFrame({
            'cluster_id': cluster_id.to_numpy(),
            'n_mutations': pop['n_mutations'].to_numpy(dtype=float),
            'E_ab': pop['E_ab'].to_numpy(dtype=float),
            'has_exact': pop['has_exact'].to_numpy(dtype=float),
        })

        def boot_fn(sub):
            exp = float((sub['n_mutations'] * sub['E_ab']).sum())
            if exp <= 0:
                return {'enrichment': np.nan}
            return {'enrichment': float(sub['has_exact'].sum()) / exp}

        seed = int(seed_seq.spawn(1)[0].generate_state(1)[0])
        rng = np.random.default_rng(seed)
        boot, _ = cluster_bootstrap(boot_df, 'cluster_id', rng, N_BOOT, boot_fn)
        vals = boot.get('enrichment', np.array([]))
        vals = vals[~np.isnan(vals)]
        if len(vals):
            ci_low, ci_high = pct_ci(vals)
    return {'n_antibodies': n_antibodies, 'n_donors': n_donors, 'observed': observed,
            'expected': expected, 'enrichment': enrichment, 'ci_low': ci_low, 'ci_high': ci_high}


# =============================================================== coupling ==

def _boot_pair(pop, a, b, seed_seq):
    def boot_fn(sub, a=a, b=b):
        ws = sub['weight'].to_numpy()
        ha = sub[f'has_{a}'].to_numpy().astype(float)
        hb = sub[f'has_{b}'].to_numpy().astype(float)
        La = sub['_p_' + a].to_numpy()
        Lb = sub['_p_' + b].to_numpy()
        o = float((ws * ha * hb).sum())
        e = float((ws * La * Lb).sum())
        return {'log_ratio': np.log((o + 0.5) / (e + 0.5))}

    seed = int(seed_seq.spawn(1)[0].generate_state(1)[0])
    rng = np.random.default_rng(seed)
    boot, _ = cluster_bootstrap(pop, 'cluster_id', rng, N_BOOT, boot_fn)
    vals = boot.get('log_ratio', np.array([]))
    return pct_ci(vals) if len(vals) else (np.nan, np.nan)


def recompute_coupling(chain, df, full_props, cluster_mode, seed_seq):
    """Identical formula to 08 Part 2 (targeting_adjusted_coupling =
    log((obs+0.5)/(exp+0.5)), NOT the Ising J), parameterized over `df` and
    the bootstrap's `cluster_mode`."""
    if len(df[df.chain == chain]) == 0:
        return {}
    lookup = s5f_lookup_table(full_props)
    results = {}
    if chain == 'HC':
        pop = prepare_tier_pop(df, 'HC', 'IGHV3-', cluster_mode, 'inverse_clone')
        pop = pop.dropna(subset=['germline_allele']).reset_index(drop=True)
        if len(pop) == 0:
            return {}
        p, _L = s5f_thinned_prob(pop, 'HC', HC_NODES, lookup)
        valid = ~np.isnan(p['51']) & ~np.isnan(p['55']) & ~np.isnan(p['58'])
        pop = pop[valid].reset_index(drop=True)
        for k in p:
            p[k] = p[k][valid]
        if len(pop) == 0:
            return {}
        w = pop['weight'].to_numpy()
        has = {pos: pop[f'has_{pos}'].to_numpy().astype(float) for pos in HC_NODES}
        n_donors = pop['donor'].nunique()
        for a, b in [('51', '55'), ('51', '58'), ('55', '58')]:
            obs = float((w * has[a] * has[b]).sum())
            exp = float((w * p[a] * p[b]).sum())
            log_ratio = np.log((obs + 0.5) / (exp + 0.5))
            boot_df = pop.copy()
            boot_df['_p_' + a] = p[a]
            boot_df['_p_' + b] = p[b]
            ci = _boot_pair(boot_df, a, b, seed_seq)
            results[f'{a}-{b}'] = {'observed': obs, 'expected': exp, 'estimate': log_ratio,
                                    'ci_low': ci[0], 'ci_high': ci[1], 'n_donors': n_donors,
                                    'n_seqs': len(pop)}
    else:
        pop = prepare_tier_pop(df, 'LC', 'IGKV3-', cluster_mode, 'inverse_clone', exclude_v28=True)
        pop = pop.dropna(subset=['germline_allele']).reset_index(drop=True)
        if len(pop) == 0:
            return {}
        p, _L = s5f_thinned_prob(pop, 'LC', LC_NODES, lookup)
        valid = ~np.isnan(p['28']) & ~np.isnan(p['32'])
        pop = pop[valid].reset_index(drop=True)
        for k in p:
            p[k] = p[k][valid]
        if len(pop) == 0:
            return {}
        w = pop['weight'].to_numpy()
        has28, has32 = pop['has_28'].to_numpy().astype(float), pop['has_32'].to_numpy().astype(float)
        n_donors = pop['donor'].nunique()
        obs = float((w * has28 * has32).sum())
        exp = float((w * p['28'] * p['32']).sum())
        log_ratio = np.log((obs + 0.5) / (exp + 0.5))
        boot_df = pop.copy()
        boot_df['_p_28'], boot_df['_p_32'] = p['28'], p['32']
        ci = _boot_pair(boot_df, '28', '32', seed_seq)
        results['28-32'] = {'observed': obs, 'expected': exp, 'estimate': log_ratio,
                             'ci_low': ci[0], 'ci_high': ci[1], 'n_donors': n_donors, 'n_seqs': len(pop)}
    return results


def run_condition(rows, analysis, condition, pop_df, full_props, sub_props, cluster_mode, seed_seq,
                   note_suffix='', coupling_cluster_mode='donor_clonotype'):
    """BUGFIX (flagged by Cole, 2026-10-28): `cluster_mode` was previously
    reused, unchanged, for BOTH recompute_enrichment (where 'donor' matches
    13_family_enrichment.py's own hardcoded CI convention) AND
    recompute_coupling (where 08_targeting_null.py's run_part2 ALWAYS uses
    'donor_clonotype', never 'donor' -- confirmed by reproducing
    result/coupling_vs_targeting.tsv bit-for-bit with 'donor_clonotype' and
    NOT with 'donor'). Every caller here passes cluster_mode='donor' for the
    enrichment convention, which was silently also feeding the WRONG cluster
    mode into the coupling computation -- point estimates off by ~0.03-0.06
    log-units for the three HC pairs, ~0.69 log-units (~2x in fold space)
    for LC 28-32 (LC's clonotype structure is evidently far more sensitive
    to whole-donor vs donor x clonotype clustering). The one caller that
    already passed cluster_mode='donor_clonotype' (sorted_memory, per the
    spec's own explicit 2-donor instruction) is unaffected by this fix --
    its coupling cluster mode was already correct and stays identical.
    `coupling_cluster_mode` is a new, independent parameter defaulting to
    08's canonical 'donor_clonotype' for every condition; `cluster_mode`
    continues to govern ONLY the enrichment side.
    """
    for chain, pos, germ_aa, mut_aa in FOCAL_SUBS:
        for tier in ('germline', 'family'):
            r = recompute_enrichment(chain, pos, germ_aa, mut_aa, pop_df, full_props, sub_props,
                                      cluster_mode, seed_seq, tier)
            if r is None:
                continue
            rows.append({'analysis': analysis, 'chain': chain,
                         'pair_or_sub': f'{germ_aa}{pos}{mut_aa}', 'condition': condition,
                         'estimate': r['enrichment'], 'ci_low': r['ci_low'], 'ci_high': r['ci_high'],
                         'n_donors': r['n_donors'], 'n_seqs': r['n_antibodies'],
                         'note': f'{tier}-tier enrichment' + note_suffix})
    for chain in ('HC', 'LC'):
        cp = recompute_coupling(chain, pop_df, full_props, coupling_cluster_mode, seed_seq)
        for pair, r in cp.items():
            rows.append({'analysis': analysis, 'chain': chain, 'pair_or_sub': pair,
                         'condition': condition, 'estimate': r['estimate'], 'ci_low': r['ci_low'],
                         'ci_high': r['ci_high'], 'n_donors': r['n_donors'], 'n_seqs': r['n_seqs'],
                         'note': 'targeting_adjusted_coupling log(obs/exp)' + note_suffix})


def main():
    cfg.ensure_dirs()
    df = load_oas_standardized_table('switched')
    full_props = pd.read_csv(cfg.RESULT / 'shm_targeting_null.tsv', sep='\t', dtype={'kabat_pos': str})
    sub_props = pd.read_csv(cfg.QC / 's5f_per_substitution_E.tsv', sep='\t', dtype={'kabat_pos': str})
    btype_map = pd.read_csv(cfg.QC / 'oas_run_btype_map.tsv', sep='\t', dtype=str)

    seed_seq = np.random.SeedSequence(RANDOM_SEED)
    rows = []

    # ===================================================== 1. drop-naive ===
    print("=" * 70)
    print("CHECK 1 -- drop-naive (n_mutations >= 1)")
    df['n_mutations'] = df['n_mutations'].astype(int)
    df_dropnaive = df[df['n_mutations'] >= 1].copy()
    for chain in ('HC', 'LC'):
        n_before = len(df[df.chain == chain])
        n_after = len(df_dropnaive[df_dropnaive.chain == chain])
        print(f"  {chain}: {n_before} -> {n_after} ({n_before - n_after} naive dropped, "
              f"{100 * (n_before - n_after) / n_before:.1f}%)")
    run_condition(rows, 'drop_naive', 'primary_all_sequences', df, full_props, sub_props, 'donor', seed_seq)
    run_condition(rows, 'drop_naive', 'drop_naive_n_mut_ge_1', df_dropnaive, full_props, sub_props, 'donor', seed_seq)

    # ============================================== 2. sorted-memory/ASC/PB =
    print("\n" + "=" * 70)
    print("CHECK 2 -- sorted-memory (+ASC+PB) compartment")
    file_key = derive_file_key(df)
    run_id = file_key.str.split('_').str[0]
    btype_lookup = btype_map.set_index('run')['BType']
    btype = run_id.map(btype_lookup)
    df_sorted = df[btype.isin(SORTED_BTYPES)].copy()
    print(f"  sorted-memory population: {len(df_sorted)} antibodies total, "
          f"{df_sorted['donor'].nunique()} donors, studies={sorted(df_sorted['study'].unique())}")
    for chain in ('HC', 'LC'):
        sub = df_sorted[df_sorted.chain == chain]
        print(f"  {chain}: n={len(sub)}, n_donors={sub['donor'].nunique()}, "
              f"donors={sorted(sub['donor'].unique())}")
    run_condition(rows, 'sorted_memory', 'sorted_memory_asc_pb', df_sorted, full_props, sub_props,
                  'donor_clonotype', seed_seq,
                  note_suffix=' [2 donors, <=2 studies, DESCRIPTIVE ONLY, clonotype-clustered, NOT replication]')

    # ===================================================== 3. k-sensitivity
    print("\n" + "=" * 70)
    print("CHECK 3 -- k-sensitivity (downward, free)")
    df_k50 = subsample_per_file(df, 50, seed=RANDOM_SEED + 1)
    for chain in ('HC', 'LC'):
        n100 = len(df[df.chain == chain])
        n50 = len(df_k50[df_k50.chain == chain])
        print(f"  {chain}: k=100 n={n100} -> k=50 n={n50}")
    run_condition(rows, 'k_sensitivity', 'k100_primary', df, full_props, sub_props, 'donor', seed_seq)
    run_condition(rows, 'k_sensitivity', 'k50_downward', df_k50, full_props, sub_props, 'donor', seed_seq)

    out = pd.DataFrame(rows)
    out_path = cfg.RESULT / 'sensitivity_summary.tsv'
    out.to_csv(out_path, sep='\t', index=False)
    print(f"\nwrote: {out_path} ({len(out)} rows)")

    print("\n" + "=" * 70)
    print("Drop-naive side-by-side (primary vs drop_naive):")
    dn = out[out.analysis == 'drop_naive'].pivot_table(
        index=['chain', 'pair_or_sub'], columns='condition', values='estimate')
    print(dn.to_string())

    print("\nk-sensitivity side-by-side (k100 vs k50):")
    ks = out[out.analysis == 'k_sensitivity'].pivot_table(
        index=['chain', 'pair_or_sub'], columns='condition', values='estimate')
    print(ks.to_string())

    print("\nSorted-memory (descriptive only):")
    sm = out[out.analysis == 'sorted_memory']
    print(sm[['chain', 'pair_or_sub', 'estimate', 'ci_low', 'ci_high', 'n_donors', 'n_seqs']].to_string(index=False))

    print("\nDone with checks 1-3. k=300 upward (scoped IGHV3-/IGKV3- switched-file rerun) "
          "requires a real oas_adapter.py re-scan -- see separate timing estimate / report.")


if __name__ == "__main__":
    main()
