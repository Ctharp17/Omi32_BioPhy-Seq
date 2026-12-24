"""
22a_cross_dataset_coupling.py -- SPEC_22: targeting-adjusted coupling
(positional AND specific), all 25 intra-chain Omi-32 pairs, germline AND
family tier, Wu/OAS/Cao. Metric throughout: log((obs+0.5)/(exp+0.5)) with
the S5F expectation -- NOT the Ising-J (that stays in FS_coupling_robustness).

  positional: hasi = any substitution at the position; pi = S5F "any
              substitution" thinned probability (d08.s5f_thinned_prob).
  specific:   hasi = substitution TO the Omi-32 residue at the position
              (terminal convergence, ANY germline start -- no germline-
              residue restriction, unlike SPEC_19's family-tier enrichment);
              pi = S5F per-substitution thinned probability (this script's
              own specific_thinned_prob, same 1-(1-E)^L form, E from the
              per-substitution table instead of the position table).

Does NOT reimplement the S5F model, the matrix-coupling formula, or the
cluster-bootstrap algorithm -- reuses, by dynamic import
(seqproc._load_module), without modification:
  code/06d_coupling.py      -- assign_cluster_id, with_weights, pct_ci
  code/08_targeting_null.py -- s5f_thinned_prob (position-level thinning)
  code/09_landscape.py      -- has_exact_mutant, compute_landscape_matrices,
                                OMI32_GERM_AA, OMI32_TARGET_AA, HC_OMI32_POS,
                                LC_OMI32_POS, CONFUSER_GENES
  code/19_donor_aware_enrichment.py -- load_lookups (union canonical+
                                cao_ext S5F tables), load_datasets, base_pop,
                                attach_clustering

Population (per dataset x chain x tier): base_pop (germline = exact gene;
family = gene prefix, CONFUSER_GENES excluded, matching 09_landscape's own
positional-landscape convention -- required for the OAS regression check),
LC also excludes v28_uncleared at BOTH tiers (06d's prepare_tier_pop
convention, exclude_v28=True everywhere LC appears). Weighting: inverse-clone
on donor::clonotype (Wu/OAS) or clonotype alone (Cao, no donor) --
attach_clustering, reused unmodified from SPEC_19.

Bootstrap resampling unit: cluster_id (donor::clonotype, or clonotype alone
for Cao) -- matches 09_landscape.py's own coupling-bootstrap convention
(cluster_bootstrap's resampling unit there), not SPEC_19's donor-only
convention (that was specific to making the four enrichment ESTIMATORS
comparable; coupling here has only one estimator/metric, so the established
coupling-bootstrap precedent applies).

Output: result/coupling_targeting_adjusted_cross_dataset.tsv --
dataset, chain, pos_a, pos_b, coupling_type{positional|specific}, tier,
observed, expected, log_ratio, ci_low, ci_high, n_antibodies, n_donors,
n_clonotypes, flag.
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

d06 = seqproc._load_module("d06", "06d_coupling.py")
d08 = seqproc._load_module("d08", "08_targeting_null.py")
d09 = seqproc._load_module("d09", "09_landscape.py")
d19 = seqproc._load_module("d19", "19_donor_aware_enrichment.py")

assign_cluster_id = d06.assign_cluster_id
with_weights = d06.with_weights
pct_ci = d06.pct_ci
s5f_thinned_prob = d08.s5f_thinned_prob
has_exact_mutant = d09.has_exact_mutant
compute_landscape_matrices = d09.compute_landscape_matrices
OMI32_TARGET_AA = d09.OMI32_TARGET_AA
HC_OMI32_POS = d09.HC_OMI32_POS
LC_OMI32_POS = d09.LC_OMI32_POS
CONFUSER_GENES = d09.CONFUSER_GENES

RANDOM_SEED = cfg.RANDOM_SEED
N_BOOT = cfg.N_BOOTSTRAP
MIN_CELL = cfg.MIN_CELL
GERMLINE_GENE = {'HC': cfg.OMI32_HV, 'LC': cfg.OMI32_LV}
TIERS = ['germline', 'family']


def chain_population(df, chain, tier, germline_gene, has_v28_col):
    """base_pop (SPEC_19, reused) + the two coupling-specific conventions
    this script layers on top: CONFUSER_GENES excluded at family tier
    (09_landscape's positional-coupling convention, required to reproduce
    coupling_landscape.tsv), v28_uncleared excluded at BOTH tiers for LC
    (06d's prepare_tier_pop convention -- LC coupling has always applied
    this, not just the family tier)."""
    pop = d19.base_pop(df, chain, None, tier, confuser_excluded=True, germline_gene=germline_gene)
    if chain == 'LC' and has_v28_col and 'v28_uncleared' in pop.columns:
        pop = pop[~pop['v28_uncleared']]
    return pop


def specific_thinned_prob(pop, chain, positions, sub_lookup):
    """Same 1-(1-E)^L thinning as d08.s5f_thinned_prob, substituting the
    per-SUBSTITUTION E (terminal convergence to the Omi-32 residue, any
    germline start) for the position-level E. Returns {pos: array}."""
    L = pop['n_mutations'].astype(float).to_numpy()
    out = {}
    for pos in positions:
        target_aa = OMI32_TARGET_AA[(chain, pos)]
        p = np.array([sub_lookup.get((a, chain, pos, target_aa), 0.0) for a in pop['germline_allele']])
        out[pos] = 1 - (1 - p) ** L
    return out


def build_HP(pop, chain, positions, coupling_type, pos_lookup, sub_lookup):
    n = len(pop)
    H = np.zeros((n, len(positions)))
    P = np.zeros((n, len(positions)))
    if coupling_type == 'positional':
        mut_sets = pop['mutations'].apply(lambda m: set(tok[1:-1] for tok in m.split(',')) if m else set())
        for j, pos in enumerate(positions):
            H[:, j] = mut_sets.apply(lambda s, p=pos: p in s).astype(float).to_numpy()
        thinned, _L = s5f_thinned_prob(pop, chain, positions, pos_lookup)
        for j, pos in enumerate(positions):
            P[:, j] = np.nan_to_num(thinned[pos], nan=0.0)
    else:
        for j, pos in enumerate(positions):
            target_aa = OMI32_TARGET_AA[(chain, pos)]
            H[:, j] = pop['mutations'].apply(lambda m, p=pos, t=target_aa: has_exact_mutant(m, p, t)).to_numpy(dtype=float)
        thinned = specific_thinned_prob(pop, chain, positions, sub_lookup)
        for j, pos in enumerate(positions):
            P[:, j] = thinned[pos]
    return H, P


def batched_bootstrap(H, P, w, cluster_id, pairs, rng, n_boot):
    clusters = np.unique(cluster_id)
    idx_by_cluster = {c: np.flatnonzero(cluster_id == c) for c in clusters}
    out = {p: [] for p in pairs}
    for _ in range(n_boot):
        sampled = rng.choice(clusters, size=len(clusters), replace=True)
        idx = np.concatenate([idx_by_cluster[c] for c in sampled])
        Hs, Ps, ws = H[idx], P[idx], w[idx]
        Obs = (Hs * ws[:, None]).T @ Hs
        Exp = (Ps * ws[:, None]).T @ Ps
        with np.errstate(divide='ignore', invalid='ignore'):
            coupling = np.log((Obs + 0.5) / (Exp + 0.5))
        for (i, j) in pairs:
            out[(i, j)].append(coupling[i, j])
    return {k: np.array(v) for k, v in out.items()}


def main():
    cfg.ensure_dirs()
    pos_lookup, aa_lookup, sub_lookup = d19.load_lookups()
    datasets = d19.load_datasets()
    rng_seed_seq = np.random.SeedSequence(RANDOM_SEED + 200)

    rows = []
    for dataset_key, dcfg in datasets.items():
        has_donor, df = dcfg['has_donor'], dcfg['df']
        print(f"\n{'=' * 70}\nDATASET: {dataset_key}")
        for chain, positions in [('HC', HC_OMI32_POS), ('LC', LC_OMI32_POS)]:
            germline_gene = GERMLINE_GENE[chain]
            pairs_labels = list(itertools.combinations(positions, 2))
            pairs_idx = list(itertools.combinations(range(len(positions)), 2))
            for tier in TIERS:
                pop = chain_population(df, chain, tier, germline_gene, has_donor)
                if len(pop) == 0:
                    print(f"  {chain} {tier}: EMPTY population, skipping")
                    continue
                pop = d19.attach_clustering(pop, has_donor)
                w = pop['weight'].to_numpy()
                cluster_id = pop['cluster_id'].to_numpy()
                n_antibodies = len(pop)
                n_donors = pop['donor'].nunique() if has_donor else np.nan
                n_clonotypes = pop['cluster_id'].nunique()
                print(f"  {chain} {tier}: n={n_antibodies}, n_donors={n_donors}, n_clonotypes={n_clonotypes}")

                for coupling_type in ('positional', 'specific'):
                    H, P = build_HP(pop, chain, positions, coupling_type, pos_lookup, sub_lookup)
                    Obs, Exp, coupling = compute_landscape_matrices(H, P, w)
                    seed = int(rng_seed_seq.spawn(1)[0].generate_state(1)[0])
                    rng = np.random.default_rng(seed)
                    boot = batched_bootstrap(H, P, w, cluster_id, pairs_idx, rng, N_BOOT)

                    for (i, j), (a, b) in zip(pairs_idx, pairs_labels):
                        obs_ij, exp_ij = float(Obs[i, j]), float(Exp[i, j])
                        inaccessible = (coupling_type == 'specific') and (exp_ij == 0)
                        ci = pct_ci(boot[(i, j)]) if len(boot[(i, j)]) else (np.nan, np.nan)
                        flag_parts = []
                        if inaccessible:
                            flag_parts.append('inaccessible')
                        if obs_ij < MIN_CELL:
                            flag_parts.append('sparse_cell')
                        if not has_donor:
                            flag_parts.append('no_donor')
                        rows.append({
                            'dataset': dataset_key, 'chain': chain, 'pos_a': a, 'pos_b': b,
                            'coupling_type': coupling_type, 'tier': tier,
                            'observed': obs_ij, 'expected': exp_ij,
                            'log_ratio': float(coupling[i, j]) if not inaccessible else np.nan,
                            'ci_low': ci[0] if not inaccessible else np.nan,
                            'ci_high': ci[1] if not inaccessible else np.nan,
                            'n_antibodies': n_antibodies, 'n_donors': n_donors, 'n_clonotypes': n_clonotypes,
                            'flag': ';'.join(flag_parts),
                        })
                print(f"    positional+specific: {len(pairs_labels)} pairs x 2 types done")

    out = pd.DataFrame(rows)
    out_path = cfg.RESULT / 'coupling_targeting_adjusted_cross_dataset.tsv'
    out.to_csv(out_path, sep='\t', index=False)
    print(f"\nwrote: {out_path} ({len(out)} rows)")

    # -------------------------------------------------------------- verify --
    print("\n" + "=" * 70)
    print("VERIFY 1 -- OAS positional reproduces coupling_landscape.tsv for the focal pairs to 1e-6:")
    landscape = pd.read_csv(cfg.RESULT / 'coupling_landscape.tsv', sep='\t', dtype={'pos_a': str, 'pos_b': str})
    for chain, a, b in [('HC', '51', '55'), ('HC', '51', '58'), ('HC', '55', '58'), ('LC', '28', '32')]:
        ref = landscape[(landscape.chain == chain) &
                         (((landscape.pos_a == a) & (landscape.pos_b == b)) |
                          ((landscape.pos_a == b) & (landscape.pos_b == a)))]
        mine = out[(out.dataset == 'oas_switched') & (out.chain == chain) & (out.coupling_type == 'positional') &
                   (out.tier == 'family') & (((out.pos_a == a) & (out.pos_b == b)) |
                                              ((out.pos_a == b) & (out.pos_b == a)))]
        if len(ref) and len(mine):
            rv, mv = ref['targeting_adjusted_coupling'].iloc[0], mine['log_ratio'].iloc[0]
            ok = abs(rv - mv) < 1e-6
            print(f"  {chain} {a}-{b}: reference={rv:.6f}, computed={mv:.6f}  {'OK' if ok else '** MISMATCH **'}")
        else:
            print(f"  {chain} {a}-{b}: reference or computed row missing")

    print("\nVERIFY 1b -- OAS specific S55G x Y58F family (triage prototype ~2.62):")
    row = out[(out.dataset == 'oas_switched') & (out.chain == 'HC') & (out.coupling_type == 'specific') &
              (out.tier == 'family') & (((out.pos_a == '55') & (out.pos_b == '58')) |
                                         ((out.pos_a == '58') & (out.pos_b == '55')))]
    if len(row):
        print(f"  computed log_ratio = {row['log_ratio'].iloc[0]:.4f} (prototype reference ~2.62)")

    print("\nDone.")


if __name__ == "__main__":
    main()
