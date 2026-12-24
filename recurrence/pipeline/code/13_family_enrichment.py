"""
13_family_enrichment.py -- SHM-corrected single-mutation enrichment at BOTH
the germline tier (08_targeting_null.py Part 3, reused verbatim) and a new
FAMILY tier (HC IGHV3-*, LC IGKV3-*), restricted to antibodies whose own
germline residue at the Kabat position matches the substitution's germline
residue.

Why the restriction matters (Part 4c precedent in 08_targeting_null.py): pooling
the whole IGHV3-/IGKV3- family without it silently mixes antibodies whose
germline residue at that position is NOT the one Omi-32 started from (e.g.
germline G or N at Kabat 55 instead of S) -- exactly the position-51
germline-G confound already found and corrected in 08 Part 4c. The
restriction makes "S55G" the same event across genes.

Does NOT recompute the S5F model -- reuses, by dynamic import
(seqproc._load_module), without modification:
  code/06d_coupling.py      -- load_oas_standardized_table, assign_cluster_id,
                                cluster_bootstrap, pct_ci
  code/08_targeting_null.py -- KNOWN_MULTISTEP (for the germline-tier flag)
Also reuses, by plain pd.read_csv (no modification to the files or the code
that produced them):
  result/shm_targeting_null.tsv  -- per-(allele, chain, kabat_pos) germline_aa
                                     (108 alleles: 104 HC + 4 LC)
  qc/s5f_per_substitution_E.tsv  -- per-(allele, chain, kabat_pos, dest_aa)
                                     E_replacement = E[X->Y] (Part 1's S5F
                                     per-event probability, already computed
                                     on EACH antibody's own allele's own
                                     codon -- exactly what the family tier's
                                     E_ab needs, no reimplementation)
  result/enrichment_vs_targeting.tsv -- 08 Part 3's germline-tier numbers,
                                     reused verbatim (not recomputed) for the
                                     point estimate; see run_germline_tier().

JUDGMENT CALL (population): the spec's "Inputs" line names
`result/shm_calls_full.tsv` with a `covers_nodes` column. That file exists
but has NO `covers_nodes` column (it has `covered_positions`, a Wu/Cao-adapter
concept) -- `covers_nodes` is specifically an OAS-standardized-table column
(oas_adapter.py). Resolved by hard evidence, not a coin flip: (a) the
qc/s5f_per_substitution_E.tsv table this script is required to reuse covers
exactly 108 alleles (104 HC + 4 LC) -- the OAS-switched population's own
allele set (08 Part 1's `alleles_in_population` over `load_oas_standardized_
table('switched')`), not the Wu/Cao shm_calls_full.tsv population; (b) the
spec requires the germline tier to "reproduce 08 exactly", and 08's own
Part 3 ran on `df = load_oas_standardized_table('switched')`, not
shm_calls_full.tsv. The spec's Inputs line is read as a loose paraphrase of
"per-antibody calls with these conceptual fields", not a literal file path.
This script therefore uses `load_oas_standardized_table('switched')`
throughout, identically to 08/09. Flagged here per the spec's own "stop and
ask if ambiguous" instruction, but resolved rather than blocked given the
check-1 requirement pins down the population unambiguously.

JUDGMENT CALL (family-pool "heterogeneous" flag): germline-residue pools at
all 5 focal positions ARE heterogeneous across the family BEFORE restriction
(that's the entire reason for the restriction) -- flagging every focal
substitution "heterogeneous" on that basis would make the flag meaningless.
Interpreted instead as: even AFTER restricting to antibodies with the
matching germline AMINO ACID, different alleles can encode that same amino
acid via a different codon not reachable to the target residue in a single
nt change (E_ab=0, no row in s5f_per_substitution_E.tsv for that specific
allele/pos/dest_aa) -- a real, auditable within-restriction heterogeneity.
Flagged 'heterogeneous_codon_low_confidence' when >5% of the restricted
population has E_ab==0.

JUDGMENT CALL (germline-tier CI): 08 Part 3 only computed a Poisson CI on
the EXPECTED COUNT (a different quantity from the enrichment RATIO). Since
R2-A plots two bars-with-CI per substitution (germline, family), a donor-
clustered bootstrap CI on the enrichment ratio is added here for the
germline tier too, using the SAME bootstrap machinery as the family tier.
The germline-tier POINT ESTIMATE (observed/expected/enrichment) is reused
verbatim and asserted to reproduce 08's own numbers to 1e-6 -- only the CI
is new.

Output: result/enrichment_germline_vs_family.tsv -- one row per
(substitution x tier x confuser-setting), columns: chain, kabat_pos,
substitution, germline_aa, tier, confuser_excluded, n_antibodies, n_donors,
observed, expected, enrichment, enrich_ci_low, enrich_ci_high, poisson_p,
single_step_accessible, flag.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

d06 = seqproc._load_module("d06", "06d_coupling.py")
d08 = seqproc._load_module("d08", "08_targeting_null.py")

load_oas_standardized_table = d06.load_oas_standardized_table
assign_cluster_id = d06.assign_cluster_id
cluster_bootstrap = d06.cluster_bootstrap
pct_ci = d06.pct_ci
KNOWN_MULTISTEP = d08.KNOWN_MULTISTEP

RANDOM_SEED = cfg.RANDOM_SEED
N_BOOT = cfg.N_BOOTSTRAP
CONFUSER_GENES = ['IGHV3-72', 'IGHV3-73', 'IGHV3-43', 'IGHV3-9']

# (chain, kabat_pos, germline_aa, mutant_aa) -- the four single-step
# framework pairs + A84V for completeness (per spec).
FOCAL_SUBS = [('HC', '55', 'S', 'G'), ('HC', '58', 'Y', 'F'),
              ('LC', '28', 'V', 'I'), ('LC', '32', 'Y', 'F'),
              ('HC', '84', 'A', 'V')]

# (chain, kabat_pos, germline_aa, mutant_aa, flag) -- reported at germline
# tier only, never as family-tier enrichment bars (spec).
FLAGGED_SUBS = [('HC', '51', 'I', 'Y', 'inaccessible'),
                ('LC', '3', 'V', 'R', 'inaccessible'),
                ('HC', '1', 'Q', 'E', 'unreliable_n_terminal'),
                ('LC', '1', 'E', 'A', 'unreliable_n_terminal')]


def has_exact(mutations_str, kabat_pos, dest_aa):
    """Verbatim logic from 08_targeting_null.py's run_part3()-nested
    has_exact (that function is pure/closure-free but defined inside
    run_part3(), not at module level, so not importable -- reimplemented
    identically here rather than modifying the read-only file)."""
    if not mutations_str:
        return False
    for m in mutations_str.split(','):
        if m[1:-1].lower() == kabat_pos.lower() and m[-1] == dest_aa:
            return True
    return False


def poisson_p_value(observed, expected):
    """Identical formula to 08 Part 3's Poisson test."""
    if not (expected > 0):
        return np.nan
    if hasattr(stats, 'poisson_test'):
        return stats.poisson_test(observed, expected).pvalue
    return 2 * min(stats.poisson.cdf(observed, expected),
                    1 - stats.poisson.cdf(observed - 1, expected))


def bootstrap_enrichment_ci(pop, seed):
    """Donor-clustered bootstrap (d06.cluster_bootstrap, whole donors
    resampled with replacement) on the enrichment RATIO obs/expected.
    `pop` must have columns donor, n_mutations, E_ab, has_exact."""
    cluster_id = assign_cluster_id(pop, 'donor')
    boot_df = pd.DataFrame({
        'cluster_id': cluster_id.to_numpy(),
        'n_mutations': pop['n_mutations'].to_numpy(dtype=float),
        'E_ab': pop['E_ab'].to_numpy(dtype=float),
        'has_exact': pop['has_exact'].to_numpy(dtype=float),
    })

    def boot_fn(sub):
        exp = float((sub['n_mutations'] * sub['E_ab']).sum())
        obs = float(sub['has_exact'].sum())
        if exp <= 0:
            return {'enrichment': np.nan}
        return {'enrichment': obs / exp}

    rng = np.random.default_rng(seed)
    boot, _n_failed = cluster_bootstrap(boot_df, 'cluster_id', rng, N_BOOT, boot_fn)
    vals = boot.get('enrichment', np.array([]))
    vals = vals[~np.isnan(vals)]
    return pct_ci(vals) if len(vals) else (np.nan, np.nan)


# ========================================================= germline tier ==

def run_germline_tier(df, enrich_vs_targeting, seed_seq):
    rows = []
    all_subs = [(c, p, g, m, '') for c, p, g, m in FOCAL_SUBS] + list(FLAGGED_SUBS)
    for chain, pos, germ_aa, mut_aa, flag in all_subs:
        sub_label = f'{germ_aa}{pos}{mut_aa}'
        ref = enrich_vs_targeting[(enrich_vs_targeting.chain == chain) &
                                   (enrich_vs_targeting.kabat_pos == pos) &
                                   (enrich_vs_targeting.substitution == sub_label)]
        assert len(ref) == 1, (f"{sub_label}: expected exactly 1 row in "
                                f"enrichment_vs_targeting.tsv, got {len(ref)}")
        r = ref.iloc[0]

        germline_gene = cfg.OMI32_HV if chain == 'HC' else cfg.OMI32_LV
        pop = df[(df.chain == chain) & (df.germline_gene == germline_gene)].copy()
        n_antibodies = len(pop)
        n_donors = pop['donor'].nunique()

        single_step = bool(r['single_step_accessible'])
        ci_low = ci_high = np.nan
        if single_step:
            E = float(r['E_per_event'])
            pop['n_mutations'] = pop['n_mutations'].astype(float)
            pop['E_ab'] = E
            pop['has_exact'] = pop['mutations'].apply(lambda m: has_exact(m, pos, mut_aa))
            exp_check = float((pop['n_mutations'] * pop['E_ab']).sum())
            obs_check = int(pop['has_exact'].sum())
            assert abs(exp_check - float(r['expected_count'])) < 1e-6, (
                f"{sub_label}: germline-tier expected_count drifted from 08 "
                f"({exp_check} vs {r['expected_count']}) -- the shared E "
                f"machinery was altered")
            assert obs_check == int(r['observed']), (
                f"{sub_label}: germline-tier observed count drifted from 08 "
                f"({obs_check} vs {r['observed']})")
            seed = int(seed_seq.spawn(1)[0].generate_state(1)[0])
            ci_low, ci_high = bootstrap_enrichment_ci(pop, seed)

        rows.append({
            'chain': chain, 'kabat_pos': pos, 'substitution': sub_label, 'germline_aa': germ_aa,
            'tier': 'germline', 'confuser_excluded': False, 'n_antibodies': n_antibodies,
            'n_donors': n_donors, 'observed': int(r['observed']),
            'expected': float(r['expected_count']) if r['expected_count'] == r['expected_count'] else np.nan,
            'enrichment': float(r['enrichment']) if r['enrichment'] == r['enrichment'] else np.nan,
            'enrich_ci_low': ci_low, 'enrich_ci_high': ci_high,
            'poisson_p': float(r['poisson_p']) if r['poisson_p'] == r['poisson_p'] else np.nan,
            'single_step_accessible': single_step, 'flag': flag,
        })
    return pd.DataFrame(rows)


# =========================================================== family tier ==

def run_family_tier(df, full_props, sub_props, seed_seq):
    rows = []
    for chain, pos, germ_aa, mut_aa in FOCAL_SUBS:
        sub_label = f'{germ_aa}{pos}{mut_aa}'
        prefix = 'IGHV3-' if chain == 'HC' else 'IGKV3-'
        base_pop = df[(df.chain == chain) & (df.germline_gene.str.startswith(prefix))].copy()

        allele_germ = full_props[(full_props.chain == chain) & (full_props.kabat_pos == pos)] \
            .set_index('germline_allele')['germline_aa']
        e_lookup = sub_props[(sub_props.chain == chain) & (sub_props.kabat_pos == pos) &
                              (sub_props.dest_aa == mut_aa)].set_index('germline_allele')['E_replacement']
        base_pop['own_germline_aa'] = base_pop['germline_allele'].map(allele_germ)
        base_pop['E_ab'] = base_pop['germline_allele'].map(e_lookup).fillna(0.0)

        print(f"\n{sub_label} (family tier, HC/LC germline residue pool across the family: "
              f"{sorted(allele_germ.unique())})")

        for exclude_confusers in (True, False):
            pop = base_pop if not exclude_confusers else base_pop[~base_pop.germline_gene.isin(CONFUSER_GENES)]
            n_before = len(pop)
            pop_restricted = pop[pop['own_germline_aa'] == germ_aa].copy()
            n_after = len(pop_restricted)
            n_donors = pop_restricted['donor'].nunique()
            pop_restricted['n_mutations'] = pop_restricted['n_mutations'].astype(float)
            pop_restricted['has_exact'] = pop_restricted['mutations'].apply(
                lambda m: has_exact(m, pos, mut_aa))

            observed = int(pop_restricted['has_exact'].sum())
            expected = float((pop_restricted['n_mutations'] * pop_restricted['E_ab']).sum())
            enrichment = observed / expected if expected > 0 else np.nan
            p_val = poisson_p_value(observed, expected)

            n_zero_e = int((pop_restricted['E_ab'] == 0).sum())
            flag = ''
            if pos in ('1', '3', '4'):
                flag = 'low_confidence_n_terminal'
            elif n_after > 0 and n_zero_e / n_after > 0.05:
                flag = 'heterogeneous_codon_low_confidence'

            ci_low = ci_high = np.nan
            if expected > 0:
                seed = int(seed_seq.spawn(1)[0].generate_state(1)[0])
                ci_low, ci_high = bootstrap_enrichment_ci(pop_restricted, seed)

            print(f"  confuser_excluded={exclude_confusers!s:5}: n_antibodies before "
                  f"confuser/germline-residue restriction={n_before}, after restriction to "
                  f"germline {germ_aa} at {pos}={n_after} ({n_zero_e} with E_ab=0 within "
                  f"restriction), n_donors={n_donors}, observed={observed}, "
                  f"expected={expected:.3f}, enrichment={enrichment:.3f} "
                  f"[{ci_low:.3f},{ci_high:.3f}]" + (f"  FLAG: {flag}" if flag else ""))

            rows.append({
                'chain': chain, 'kabat_pos': pos, 'substitution': sub_label, 'germline_aa': germ_aa,
                'tier': 'family', 'confuser_excluded': exclude_confusers, 'n_antibodies': n_after,
                'n_donors': n_donors, 'observed': observed, 'expected': expected,
                'enrichment': enrichment, 'enrich_ci_low': ci_low, 'enrich_ci_high': ci_high,
                'poisson_p': p_val, 'single_step_accessible': True, 'flag': flag,
            })
    return pd.DataFrame(rows)


def main():
    cfg.ensure_dirs()
    df = load_oas_standardized_table('switched')
    full_props = pd.read_csv(cfg.RESULT / 'shm_targeting_null.tsv', sep='\t', dtype={'kabat_pos': str})
    sub_props = pd.read_csv(cfg.QC / 's5f_per_substitution_E.tsv', sep='\t', dtype={'kabat_pos': str})
    enrich_vs_targeting = pd.read_csv(cfg.RESULT / 'enrichment_vs_targeting.tsv', sep='\t',
                                       dtype={'kabat_pos': str})

    seed_seq = np.random.SeedSequence(RANDOM_SEED)

    print("=" * 70)
    print("GERMLINE TIER (reused verbatim from 08 Part 3 / enrichment_vs_targeting.tsv; "
          "bootstrap CI on the enrichment ratio is new)")
    germ_df = run_germline_tier(df, enrich_vs_targeting, seed_seq)
    print(germ_df[['substitution', 'n_antibodies', 'n_donors', 'observed', 'expected',
                    'enrichment', 'enrich_ci_low', 'enrich_ci_high', 'flag']].to_string(index=False))

    print("\n" + "=" * 70)
    print("FAMILY TIER")
    fam_df = run_family_tier(df, full_props, sub_props, seed_seq)

    out = pd.concat([germ_df, fam_df], ignore_index=True)
    out_path = cfg.RESULT / 'enrichment_germline_vs_family.tsv'
    out.to_csv(out_path, sep='\t', index=False)
    print(f"\nwrote: {out_path} ({len(out)} rows)")

    print("\nCHECK 1 -- germline-tier enrichment reproduces 08 Part 3 exactly:")
    for sub_label, cited in [('S55G', 4.21), ('Y58F', 4.11), ('V28I', 4.90), ('Y32F', 2.72)]:
        row = germ_df[germ_df.substitution == sub_label].iloc[0]
        ok = abs(row['enrichment'] - cited) < 0.01
        print(f"  {sub_label}: computed={row['enrichment']:.4f}  (08 cites {cited})  "
              f"{'OK' if ok else 'MISMATCH'}")

    print("\nDone.")


if __name__ == "__main__":
    main()
