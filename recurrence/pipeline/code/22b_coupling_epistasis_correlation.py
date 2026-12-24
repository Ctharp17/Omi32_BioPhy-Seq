"""
22b_coupling_epistasis_correlation.py -- SPEC_22: the coupling<->epistasis
analysis (specific targeting-adjusted coupling, OAS primary, vs the fitted
pairwise epistasis coefficients) plus its LOAD-MATCHED verification -- the
gate on whether R2-D is a main-text panel or a load-confounded supplement
negative.

Three required layers (all reported):
  1. Correlation (CI-agnostic): Spearman + Pearson, specific AND positional
     coupling vs each of 5 phenotypes, all 25 intra-chain pairs pooled
     (chain is not a stratum here -- 25 pairs, one correlation per metric x
     phenotype).
  2. Position-aware permutation p: the 25 pairs are NOT independent (they
     share positions) -- permute each CHAIN's own epistasis values among
     that chain's own pairs (HC's 15 among themselves, LC's 10 among
     themselves), recombine, recompute |r| against the FIXED coupling
     vector, cfg.N_PERMUTATIONS times. Also reports the I51Y-pair-excluded
     sensitivity (drop the 5 HC pairs touching position 51).
  3. LOAD-MATCHED null (THE gate): curveball/Strona-2014 bipartite-swap
     permutation of the antibody x Omi-32-position incidence matrix,
     stratified into n_mutations load deciles (preserves per-position
     prevalence AND per-antibody hit-count exactly, swap-by-swap, within
     each load stratum -- implemented fresh here, no existing null-model
     code in this repo to reuse, verified below). Recomputes each pair's
     specific coupling under B permutations (S5F-expected held fixed --
     only the antibody-to-position ASSIGNMENT is permuted, not the
     mutation-process expectation); load_robust_coupling = observed -
     null_mean. Reruns layers 1-2 on load_robust_coupling. Companion:
     partial Spearman controlling for a per-pair load covariate (mean
     n_mutations among antibodies carrying BOTH of the pair's substitutions).

JUDGMENT CALL (compute budget, documented not silent): B=200 load-matched
permutations (not an arbitrarily larger number -- cfg defines no B for this
null, it is specific to this script) x a FIXED swap budget per permutation
(SWAPS_PER_PERM=20000, distributed across load-deciles proportional to bin
size) rather than a bin-size-scaled budget -- decouples cost from population
size (OAS family tier is tens of thousands of antibodies) so this runs in
under a minute per chain while still giving ample within-bin mixing (each
antibody touches <=6 columns, so full randomization of a bin converges fast
relative to Strona's conservative general-case recommendation for larger,
denser networks). Population: OAS family tier (coupling's OAS-primary
population, built via 22a's own population/weighting conventions).

Reuses, by dynamic import (seqproc._load_module), without modification:
  code/19_donor_aware_enrichment.py -- load_lookups, load_datasets
  code/22a_cross_dataset_coupling.py -- chain_population, build_HP,
                                        GERMLINE_GENE
  code/09_landscape.py -- HC_OMI32_POS, LC_OMI32_POS, POS_TO_MUT_INDEX

Outputs:
  result/coupling_epistasis_correlation.tsv
  result/r2d_load_check.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

d09 = seqproc._load_module("d09", "09_landscape.py")
d19 = seqproc._load_module("d19", "19_donor_aware_enrichment.py")
d22a = seqproc._load_module("d22a", "22a_cross_dataset_coupling.py")

HC_OMI32_POS, LC_OMI32_POS = d09.HC_OMI32_POS, d09.LC_OMI32_POS
POS_TO_MUT_INDEX = d09.POS_TO_MUT_INDEX
GERMLINE_GENE = d22a.GERMLINE_GENE

RANDOM_SEED = cfg.RANDOM_SEED
N_PERM = cfg.N_PERMUTATIONS
N_LOAD_PERM = 200
SWAPS_PER_PERM = 20000
N_LOAD_BINS = 10
EPISTASIS_PANELS = ['wuhan', 'expression', 'psr_halflog', 'ba1', 'ba4']
EXPECTED_SIGNIFICANT = ['wuhan', 'expression']  # named in SPEC_22's own gate text


# ================================================================ data join =

def load_pair_table():
    """Joins 22a's cross-dataset coupling (OAS-switched, family tier,
    specific + positional) to the fitted epistasis coefficients, all 25
    intra-chain pairs."""
    cpl_path = cfg.RESULT / 'coupling_targeting_adjusted_cross_dataset.tsv'
    if not cpl_path.exists():
        sys.exit(f"STOP: {cpl_path} missing -- run 22a_cross_dataset_coupling.py first.")
    cpl = pd.read_csv(cpl_path, sep='\t', dtype={'pos_a': str, 'pos_b': str})
    cpl = cpl[(cpl.dataset == 'oas_switched') & (cpl.tier == 'family')]

    juxt = pd.read_csv(cfg.RESULT / 'omi32_pair_juxtaposition.tsv', sep='\t', dtype={'pos_a': str, 'pos_b': str})

    rows = []
    for _, j in juxt.iterrows():
        chain, pa, pb = j['chain'], j['pos_a'], j['pos_b']
        c_spec = cpl[(cpl.chain == chain) & (cpl.coupling_type == 'specific') &
                     (((cpl.pos_a == pa) & (cpl.pos_b == pb)) | ((cpl.pos_a == pb) & (cpl.pos_b == pa)))]
        c_pos = cpl[(cpl.chain == chain) & (cpl.coupling_type == 'positional') &
                    (((cpl.pos_a == pa) & (cpl.pos_b == pb)) | ((cpl.pos_a == pb) & (cpl.pos_b == pa)))]
        row = {'chain': chain, 'pos_a': pa, 'pos_b': pb,
               'specific_coupling': c_spec['log_ratio'].iloc[0] if len(c_spec) else np.nan,
               'specific_flag': c_spec['flag'].iloc[0] if len(c_spec) else '',
               'positional_coupling': c_pos['log_ratio'].iloc[0] if len(c_pos) else np.nan,
               'touches_51': chain == 'HC' and ('51' in (pa, pb))}
        for panel in EPISTASIS_PANELS:
            row[f'eps_{panel}'] = j[f'eps_{panel}']
        rows.append(row)
    return pd.DataFrame(rows)


# ========================================================= layers 1-2 =====

def permutation_test(coupling, eps, chain_arr, n_perm, rng):
    """Permutes eps WITHIN each chain (preserving chain membership), fixed
    coupling vector, recomputes |spearman r|. Returns (r_obs, perm_p)."""
    valid = ~(np.isnan(coupling) | np.isnan(eps))
    coupling, eps, chain_arr = coupling[valid], eps[valid], chain_arr[valid]
    r_obs, _ = stats.spearmanr(coupling, eps)
    abs_r_obs = abs(r_obs)

    hc_idx = np.flatnonzero(chain_arr == 'HC')
    lc_idx = np.flatnonzero(chain_arr == 'LC')
    count_ge = 0
    for _ in range(n_perm):
        eps_perm = eps.copy()
        eps_perm[hc_idx] = rng.permutation(eps[hc_idx])
        eps_perm[lc_idx] = rng.permutation(eps[lc_idx])
        r_perm, _ = stats.spearmanr(coupling, eps_perm)
        if abs(r_perm) >= abs_r_obs:
            count_ge += 1
    perm_p = (count_ge + 1) / (n_perm + 1)
    return r_obs, perm_p, int(valid.sum())


def run_correlation_layer(df, coupling_col, exclude_i51y=False, seed=0):
    rng = np.random.default_rng(seed)
    work = df[~df['touches_51']] if exclude_i51y else df
    rows = []
    for panel in EPISTASIS_PANELS:
        coupling = work[coupling_col].to_numpy(dtype=float)
        eps = work[f'eps_{panel}'].to_numpy(dtype=float)
        chain_arr = work['chain'].to_numpy()
        valid = ~(np.isnan(coupling) | np.isnan(eps))
        if valid.sum() < 4:
            continue
        r_s, p_s = stats.spearmanr(coupling[valid], eps[valid])
        r_p, p_p = stats.pearsonr(coupling[valid], eps[valid])
        r_s2, perm_p, n = permutation_test(coupling, eps, chain_arr, N_PERM, rng)
        rows.append({'phenotype': panel, 'coupling_type': coupling_col, 'r_spearman': r_s,
                     'r_pearson': r_p, 'naive_p_spearman': p_s, 'naive_p_pearson': p_p,
                     'perm_p': perm_p, 'n': n, 'i51y_excluded': exclude_i51y})
    return pd.DataFrame(rows)


# =========================================================== curveball ====

def bitmask_rows(H):
    n, k = H.shape
    masks = np.zeros(n, dtype=np.int64)
    for j in range(k):
        masks |= (H[:, j].astype(np.int64) << j)
    return masks


def unbitmask(masks, k):
    n = len(masks)
    H = np.zeros((n, k), dtype=np.float64)
    for j in range(k):
        H[:, j] = (masks >> j) & 1
    return H


def curveball_swap_bin(masks, idx, n_swaps, rng, k):
    """In-place curveball (Strona et al. 2014) bipartite swaps, restricted
    to row indices `idx` (one load-decile bin) -- preserves each row's own
    1-count AND every column's total 1-count exactly, swap by swap."""
    full = (1 << k) - 1
    idx = np.asarray(idx)
    m = len(idx)
    if m < 2:
        return
    for _ in range(n_swaps):
        i1 = idx[rng.integers(0, m)]
        i2 = idx[rng.integers(0, m)]
        if i1 == i2:
            continue
        a, b = int(masks[i1]), int(masks[i2])
        shared = a & b
        only_a = a & (~b) & full
        only_b = b & (~a) & full
        pool = [bit for bit in range(k) if (only_a | only_b) & (1 << bit)]
        if len(pool) < 2:
            continue
        na = bin(only_a).count('1')
        pool_arr = np.array(pool)
        rng.shuffle(pool_arr)
        new_a = shared
        for bit in pool_arr[:na]:
            new_a |= (1 << int(bit))
        new_b = shared
        for bit in pool_arr[na:]:
            new_b |= (1 << int(bit))
        masks[i1], masks[i2] = new_a, new_b


def curveball_permute(H, load_bins, n_swaps_total, rng):
    k = H.shape[1]
    masks = bitmask_rows(H.astype(int))
    bin_sizes = {b: (load_bins == b).sum() for b in np.unique(load_bins)}
    total = sum(bin_sizes.values())
    for b, size in bin_sizes.items():
        idx = np.flatnonzero(load_bins == b)
        n_swaps = max(10, int(n_swaps_total * size / total))
        curveball_swap_bin(masks, idx, n_swaps, rng, k)
    return unbitmask(masks, k)


def verify_curveball_preserves_margins():
    """Self-test: row/col sums identical before and after many swaps on a
    small synthetic matrix, across multiple load bins."""
    rng = np.random.default_rng(1)
    n, k = 200, 5
    H = (rng.random((n, k)) < 0.3).astype(float)
    load_bins = rng.integers(0, 4, size=n)
    row_sums_before = H.sum(axis=1)
    col_sums_before = H.sum(axis=0)
    H2 = curveball_permute(H, load_bins, 5000, rng)
    row_ok = np.allclose(row_sums_before, H2.sum(axis=1))
    col_ok = np.allclose(col_sums_before, H2.sum(axis=0))
    print(f"  curveball self-test: row sums preserved={row_ok}, column sums preserved={col_ok}")
    return row_ok and col_ok


# ======================================================= load-matched null =

def compute_load_matched_null(pos_lookup, sub_lookup, datasets, seed_seq):
    """Returns dict (chain, pos_a, pos_b) -> (null_mean, null_sd, z, load_robust),
    plus the per-pair load covariate (mean n_mutations among 'both' carriers)."""
    df = datasets['oas_switched']['df']
    results = {}
    load_covariate = {}

    for chain, positions in [('HC', HC_OMI32_POS), ('LC', LC_OMI32_POS)]:
        germline_gene = GERMLINE_GENE[chain]
        pop = d22a.chain_population(df, chain, 'family', germline_gene, has_v28_col=True)
        pop = d19.attach_clustering(pop, True)
        w = pop['weight'].to_numpy()
        H, P = d22a.build_HP(pop, chain, positions, 'specific', pos_lookup, sub_lookup)
        n_mut = pop['n_mutations'].to_numpy(dtype=float)
        load_bins = pd.qcut(n_mut, N_LOAD_BINS, labels=False, duplicates='drop')

        Obs, Exp, coupling_obs = d09.compute_landscape_matrices(H, P, w)

        n_pairs = len(positions) * (len(positions) - 1) // 2
        pair_idx = [(i, j) for i in range(len(positions)) for j in range(i + 1, len(positions))]
        null_vals = {ij: [] for ij in pair_idx}

        rng = np.random.default_rng(int(seed_seq.spawn(1)[0].generate_state(1)[0]))
        for _ in range(N_LOAD_PERM):
            H_perm = curveball_permute(H, load_bins, SWAPS_PER_PERM, rng)
            Obs_perm = (H_perm * w[:, None]).T @ H_perm
            with np.errstate(divide='ignore', invalid='ignore'):
                coupling_perm = np.log((Obs_perm + 0.5) / (Exp + 0.5))
            for (i, j) in pair_idx:
                null_vals[(i, j)].append(coupling_perm[i, j])

        for (i, j) in pair_idx:
            pa, pb = positions[i], positions[j]
            vals = np.array(null_vals[(i, j)])
            null_mean, null_sd = float(np.mean(vals)), float(np.std(vals))
            observed = float(coupling_obs[i, j])
            z = (observed - null_mean) / null_sd if null_sd > 0 else np.nan
            results[(chain, pa, pb)] = {'null_mean': null_mean, 'null_sd': null_sd,
                                         'observed': observed, 'z': z,
                                         'load_robust': observed - null_mean}
            both = (H[:, i] == 1) & (H[:, j] == 1)
            load_covariate[(chain, pa, pb)] = float(n_mut[both].mean()) if both.sum() else np.nan
        print(f"  {chain}: load-matched null done ({N_LOAD_PERM} perms x {n_pairs} pairs)")

    return results, load_covariate


# =============================================================== partial ===

def partial_spearman(x, y, z):
    valid = ~(np.isnan(x) | np.isnan(y) | np.isnan(z))
    x, y, z = x[valid], y[valid], z[valid]
    if valid.sum() < 5:
        return np.nan, np.nan, int(valid.sum())
    rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)

    def resid(a, b):
        slope, intercept = np.polyfit(b, a, 1)
        return a - (slope * b + intercept)
    ex, ey = resid(rx, rz), resid(ry, rz)
    r, p = stats.pearsonr(ex, ey)
    return r, p, int(valid.sum())


# ===================================================================== main =

def main():
    cfg.ensure_dirs()
    print("=" * 70)
    print("Curveball self-test (margin preservation):")
    ok = verify_curveball_preserves_margins()
    if not ok:
        sys.exit("STOP: curveball implementation does not preserve row/column margins -- bug, not a result.")

    pair_df = load_pair_table()
    print(f"\nLoaded {len(pair_df)} intra-chain pairs (expect 25).")

    all_rows = []

    print("\n" + "=" * 70)
    print("LAYER 1-2 -- raw correlation + position-aware permutation p")
    for coupling_col in ['specific_coupling', 'positional_coupling']:
        for exclude in (False, True):
            res = run_correlation_layer(pair_df, coupling_col, exclude_i51y=exclude, seed=RANDOM_SEED)
            res['load_variant'] = 'raw'
            all_rows.append(res)
            print(f"\n  {coupling_col}, i51y_excluded={exclude}:")
            print(res[['phenotype', 'r_spearman', 'naive_p_spearman', 'perm_p', 'n']].to_string(index=False))

    print("\n" + "=" * 70)
    print("LAYER 3 -- LOAD-MATCHED null (the R2-D gate)")
    pos_lookup, aa_lookup, sub_lookup = d19.load_lookups()
    datasets = d19.load_datasets()
    seed_seq = np.random.SeedSequence(RANDOM_SEED + 300)
    null_results, load_covariate = compute_load_matched_null(pos_lookup, sub_lookup, datasets, seed_seq)

    pair_df['load_robust_coupling'] = pair_df.apply(
        lambda r: null_results.get((r['chain'], r['pos_a'], r['pos_b']), {}).get('load_robust', np.nan), axis=1)
    pair_df['load_z'] = pair_df.apply(
        lambda r: null_results.get((r['chain'], r['pos_a'], r['pos_b']), {}).get('z', np.nan), axis=1)
    pair_df['load_covariate'] = pair_df.apply(
        lambda r: load_covariate.get((r['chain'], r['pos_a'], r['pos_b']), np.nan), axis=1)

    for exclude in (False, True):
        res = run_correlation_layer(pair_df, 'load_robust_coupling', exclude_i51y=exclude, seed=RANDOM_SEED + 1)
        res['load_variant'] = 'load_robust'
        all_rows.append(res)
        print(f"\n  load_robust_coupling, i51y_excluded={exclude}:")
        print(res[['phenotype', 'r_spearman', 'naive_p_spearman', 'perm_p', 'n']].to_string(index=False))

    print("\n  partial Spearman (specific coupling, epistasis | per-pair load covariate):")
    partial_rows = []
    for panel in EPISTASIS_PANELS:
        r, p, n = partial_spearman(pair_df['specific_coupling'].to_numpy(dtype=float),
                                     pair_df[f'eps_{panel}'].to_numpy(dtype=float),
                                     pair_df['load_covariate'].to_numpy(dtype=float))
        partial_rows.append({'phenotype': panel, 'coupling_type': 'specific_coupling',
                              'r_spearman': r, 'naive_p_spearman': p, 'perm_p': np.nan, 'n': n,
                              'i51y_excluded': False, 'load_variant': 'partial_load_covariate'})
        print(f"    {panel}: partial_r={r:.3f}, p={p:.4g}, n={n}")
    all_rows.append(pd.DataFrame(partial_rows))

    out = pd.concat(all_rows, ignore_index=True)
    out_path = cfg.RESULT / 'coupling_epistasis_correlation.tsv'
    out.to_csv(out_path, sep='\t', index=False)
    print(f"\nwrote: {out_path} ({len(out)} rows)")

    # ----------------------------------------------------------- the gate --
    raw_specific = out[(out.load_variant == 'raw') & (out.coupling_type == 'specific_coupling') &
                        (~out.i51y_excluded)].set_index('phenotype')
    robust_specific = out[(out.load_variant == 'load_robust') & (~out.i51y_excluded)].set_index('phenotype')
    partial = out[out.load_variant == 'partial_load_covariate'].set_index('phenotype')

    verdict_lines = ["# R2-D load-matched verification verdict", ""]
    all_pass = True
    for panel in EXPECTED_SIGNIFICANT:
        raw_sig = panel in raw_specific.index and raw_specific.loc[panel, 'perm_p'] < 0.05
        if not raw_sig:
            raw_p_str = f"{raw_specific.loc[panel, 'perm_p']:.4g}" if panel in raw_specific.index else 'NA'
            verdict_lines.append(f"- {panel}: NOT significant in the raw layer-1/2 correlation "
                                  f"(perm_p={raw_p_str}) -- expected-significant phenotype did not replicate here.")
            all_pass = False
            continue
        same_sign = np.sign(raw_specific.loc[panel, 'r_spearman']) == np.sign(robust_specific.loc[panel, 'r_spearman'])
        robust_sig = robust_specific.loc[panel, 'perm_p'] < 0.05
        partial_sig = panel in partial.index and partial.loc[panel, 'naive_p_spearman'] < 0.05
        passed = same_sign and robust_sig and partial_sig
        all_pass = all_pass and passed
        verdict_lines.append(
            f"- {panel}: raw r={raw_specific.loc[panel,'r_spearman']:.3f} (perm_p={raw_specific.loc[panel,'perm_p']:.4g}); "
            f"load_robust r={robust_specific.loc[panel,'r_spearman']:.3f} (perm_p={robust_specific.loc[panel,'perm_p']:.4g}, "
            f"same_sign={same_sign}); partial r={partial.loc[panel,'r_spearman'] if panel in partial.index else np.nan:.3f} "
            f"(p={partial.loc[panel,'naive_p_spearman'] if panel in partial.index else np.nan:.4g}) -> "
            f"{'PASS' if passed else 'FAIL'}")

    verdict_lines.append("")
    verdict_lines.append(f"R2D_LOAD_CHECK_PASSED={all_pass}")
    verdict_lines.append("")
    verdict_lines.append("## Per-pair load-matched z-scores (specific coupling)")
    for (chain, pa, pb), r in sorted(null_results.items()):
        verdict_lines.append(f"{chain} {pa}-{pb}: observed={r['observed']:.3f}, null_mean={r['null_mean']:.3f}, "
                              f"null_sd={r['null_sd']:.3f}, z={r['z']:.3f}")

    verdict_path = cfg.RESULT / 'r2d_load_check.txt'
    verdict_path.write_text("\n".join(verdict_lines))
    print(f"\nwrote: {verdict_path}")
    print(f"\n{'=' * 70}\nR2D_LOAD_CHECK_PASSED={all_pass}")
    print("\nDone.")


if __name__ == "__main__":
    main()
