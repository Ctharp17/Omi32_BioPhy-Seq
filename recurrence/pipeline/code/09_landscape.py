"""
09_landscape.py -- analysis #2: coupling landscape (Panel A) + Omi-32
juxtaposition (Panel B) + consolidated figure regen.

Builds on 08_targeting_null.py Part 2 (the deciding test): OAS
HCDR2/LCDR1 any-substitution positional coupling EXCEEDS the S5F/AID
targeting null at all four established pairs (51-55, 51-58, 55-58, 28-32) --
selection, not shared mutational hotspot targeting. This script asks two
follow-on questions without re-deriving that verdict:

  Panel A -- is HCDR2 EXCEPTIONAL among ALL co-evolving V-region position
  pairs (OAS switched, intra-chain), or just typical? Computes the same
  S5F-targeting-adjusted coupling metric (log((obs+0.5)/(exp+0.5))) for
  every estimable intra-chain position pair, reusing Part 1's precomputed
  per-position S5F replacement-propensity table (result/shm_targeting_null.tsv)
  and Part 2's exact log-ratio formula, generalized from 3/2 positions to the
  full ~90-position V-window via two matrix multiplies (not a per-pair loop).

  Panel B -- juxtaposes, for each of Omi-32's own 25 intra-chain framework
  position pairs (HC {1,31,51,55,58,84}, LC {1,3,4,28,32}): the positional
  (any-substitution) coupling from Panel A, the EXACT-residue coupling (the
  specific Omi-32 substitution at each position, e.g. J(S55G,Y58F)), and the
  measured BioPhy-Seq epistasis -- JOINED from the fitted reference-based/biochem linear-interaction-
  model pairwise (second-order i,j) coefficients, five separate phenotype
  panels (Wuhan/expression/psr_half-log 2-order, BA.1/BA.4 3-order, all raw)
  -- see load_fitted_epistasis()/fitted_pair_epistasis() docstrings. Point:
  positions are selectively coupled, but Omi-32's specific residue solution
  -- especially anything touching I51Y (9/65,935 reads) -- is repertoire-
  absent even where measured epistasis is large.

  Plus a figure-regen pass fixing two known bugs in 06d_coupling.py's
  make_figures (F_coupling_matrix's LCDR1 panel was contaminated with h_*
  field rows; F_coupling_forest's labels overlapped at fixed fontsize/height)
  and adding OAS + Cao heatmap panels to F_coupling_matrix.

Reuses, by dynamic import (seqproc._load_module -- these aren't normal
importable module names), without modification:
  code/06d_coupling.py      -- load_oas_standardized_table, prepare_tier_pop,
                                assign_cluster_id, with_weights,
                                has_any_at_position, cluster_bootstrap,
                                pct_ci, IDX_LCDR1_J
  code/08_targeting_null.py -- s5f_lookup_table, s5f_thinned_prob (both
                                already generic over an arbitrary `nodes`
                                list, not hardcoded to the 5 HCDR2/LCDR1
                                positions)
  code/oas_validation_bc.py -- generic_2node_fit (position-agnostic 2-node
                                weighted Ising coupling fit + cluster
                                bootstrap)

`has_exact_mutant` (oas_validation_bc.py lines 277-284) is a trivial,
closure-free, pure helper but is defined INSIDE that file's main(), not at
module level, so `oasbc.has_exact_mutant` is not importable. Not modifying
the read-only file for this; reimplemented VERBATIM here instead (see
has_exact_mutant() below) -- spot-checked byte-identical logic.

Does NOT modify 06d_coupling.py, 08_targeting_null.py, oas_validation_bc.py,
seqproc.py, oas_adapter.py, 12_motif_context.py, or anything under
wu-lab_ab-analysis/, CT16395/, Omi32_BioPhy-Seq/.

Judgment calls (restated in the result/SUMMARY_09.md this script writes):
  1. Panel A x-axis definition (naive/unadjusted enrichment vs the
     S5F-targeting-adjusted coupling that is the y-axis AND the table
     metric) -- see make_landscape_figure() docstring.
  2. Panel B's "measured BioPhy-Seq epistasis" is JOINED from the
     fitted reference-based/biochem pairwise (second-order i,j) coefficients,
     five phenotype panels, not the earlier background-split derivation --
     see load_fitted_epistasis()/fitted_pair_epistasis() docstrings.
  3. Missing per-position S5F propensity for a specific (allele, position)
     combo, generalized from Part 2's few-node NaN-row-drop to the full
     ~90-position window -- see build_chain_matrices() docstring.

Effect sizes over p throughout -- this is a ranking/juxtaposition task, not
a significance sweep.

Outputs:
    result/coupling_landscape.tsv
    result/omi32_pair_juxtaposition.tsv
    figures/F_coupling_landscape.(pdf|png)
    figures/F_omi32_juxtaposition.(pdf|png)
    figures/F_coupling_matrix.(pdf|png)     (regenerated)
    figures/F_coupling_forest.(pdf|png)     (regenerated)
    result/SUMMARY_09.md
"""
import argparse
import itertools
import multiprocessing as mp
import os
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

d06 = seqproc._load_module("d06", "06d_coupling.py")
d08 = seqproc._load_module("d08", "08_targeting_null.py")
oasbc = seqproc._load_module("oasbc", "oas_validation_bc.py")

load_oas_standardized_table = d06.load_oas_standardized_table
prepare_tier_pop = d06.prepare_tier_pop
assign_cluster_id = d06.assign_cluster_id
with_weights = d06.with_weights
cluster_bootstrap = d06.cluster_bootstrap
pct_ci = d06.pct_ci
generic_2node_fit = oasbc.generic_2node_fit
s5f_lookup_table = d08.s5f_lookup_table
s5f_thinned_prob = d08.s5f_thinned_prob
position_to_integer = seqproc.position_to_integer

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['pdf.fonttype'] = 42
PNG_DPI = 600
PDF_DPI = 2000

RANDOM_SEED = cfg.RANDOM_SEED
# Panel A's own bootstrap count (run_bootstrap_batch) -- env-overridable ONLY
# for fast dev smoke-testing of the multiprocessing path (os.environ is
# inherited by spawned child processes, unlike a plain reassigned Python
# global, which 'spawn' children would not see since they re-import this
# module fresh). Default is the real spec value; never overridden in the
# actual analysis run. Panel B's exact-residue fit (oas_validation_bc.py's
# generic_2node_fit) is NOT overridable this way -- its N_BOOT is a hardcoded
# module constant in that read-only file.
N_BOOT = int(os.environ.get('N_BOOT_OVERRIDE_09', cfg.N_BOOTSTRAP))
MIN_CELL = cfg.MIN_CELL

# 58 is allele-fragile within these genes specifically (Arm A finding,
# already applied in 08_targeting_null.py's run_part4a) -- full-gene
# exclusion for Panel A so 58-containing pairs aren't inflated.
CONFUSER_GENES = ['IGHV3-72', 'IGHV3-73', 'IGHV3-43', 'IGHV3-9']

HC_OMI32_POS = ['1', '31', '51', '55', '58', '84']
LC_OMI32_POS = ['1', '3', '4', '28', '32']
HCDR2_PAIRS = {frozenset(('51', '55')), frozenset(('51', '58')), frozenset(('55', '58'))}

# Omi-32's own mutant AA at each framework position (cfg.OMI32_MUTATIONS:
# chain, kabat, germ_aa, mut_aa, region, flags) -- for Panel B's
# exact-residue indicator columns.
OMI32_GERM_AA = {(c, k): g for c, k, g, m, *_ in cfg.OMI32_MUTATIONS}
OMI32_TARGET_AA = {(c, k): m for c, k, g, m, *_ in cfg.OMI32_MUTATIONS}

# BioPhy-Seq mutation_index -> (chain, kabat_pos) and -> its own
# substitution label. Verified against cfg.OMI32_MUTATIONS order (see
# the BioPhy-Seq mutation list): BioPhy-Seq's sequential numbering gives a
# textually different label from Kabat for 5 of 11 framework subs (S56G/
# Y59F/A88V/V29I/Y33F vs Kabat S55G/Y58F/A84V/V28I/Y32F) -- same physical
# sites, different numbering convention. Indices 12/13 (S94T/E107D) are
# off-framework, not used here.
MUT_INDEX_TO_POS = {
    1: ('HC', '1'), 2: ('HC', '31'), 3: ('HC', '51'), 4: ('HC', '55'),
    5: ('HC', '58'), 6: ('HC', '84'), 7: ('LC', '1'), 8: ('LC', '3'),
    9: ('LC', '4'), 10: ('LC', '28'), 11: ('LC', '32'),
}
MUT_INDEX_TO_LABEL = {
    1: 'Q1E', 2: 'S31N', 3: 'I51Y', 4: 'S56G', 5: 'Y59F', 6: 'A88V',
    7: 'E1A', 8: 'V3R', 9: 'L4M', 10: 'V29I', 11: 'Y33F',
}
POS_TO_MUT_INDEX = {v: k for k, v in MUT_INDEX_TO_POS.items()}

EPI_ROOT = cfg.ROOT.parent / 'epistasis_inference' / 'linear_interaction_models'   # cfg.ROOT = recurrence/ ; epistasis_inference/ is its sibling in this repository
# panel key -> (antigen dir, phenotype, order). reference-based/biochem, raw.
EPISTASIS_MODELS = {
    'wuhan':      ('wuhan',        'raw', '2order'),
    'expression': ('expression',   'raw', '2order'),
    'psr_halflog':('psr_half-log', 'raw', '2order'),
    'ba1':        ('ba1',          'raw', '3order'),
    'ba4':        ('ba4',          'raw', '3order'),
}
EPISTASIS_PANEL_ORDER = ['wuhan', 'expression', 'psr_halflog', 'ba1', 'ba4']


# ========================================================= shared helpers =

def parse_mut_positions(mutations_str):
    """mutations_str -> set of Kabat position labels mutated in this row.
    Parsed ONCE per row (not via repeated has_any_at_position calls per
    position x pair -- that would be the slow per-pair-loop the spec warns
    against)."""
    return {m[1:-1] for m in mutations_str.split(',')} if mutations_str else set()


def has_exact_mutant(mutations_str, pos_label, target_aa):
    """Verbatim reimplementation of oas_validation_bc.py's main()-nested
    has_exact_mutant (lines 277-284). That function is pure/closure-free but
    is defined INSIDE main(), not at module level, so oasbc.has_exact_mutant
    does not exist as an importable attribute. Not modifying the read-only
    file; copied here identically instead."""
    if not mutations_str:
        return 0
    for m in mutations_str.split(','):
        label = m[1:-1]
        if label.lower() == pos_label.lower() and m[-1] == target_aa:
            return 1
    return 0


# ============================================================== Panel A ===

def build_chain_population(df, chain, full_props):
    """Panel A population: OAS switched, intra-chain, with the chain-specific
    exclusions (HC: confuser-gene exclusion; LC: v28_uncleared exclusion),
    weighted once per chain (inverse_clone, donor x clonotype) -- per the
    task's note that with_weights' node_cols/load_col are unused for
    weight_mode='inverse_clone', so this doesn't need prepare_tier_pop's
    hardcoded HCDR2/LCDR1 node_cols.
    """
    if chain == 'HC':
        pop = df[(df['chain'] == 'HC') & (df['germline_gene'].str.startswith('IGHV3-')) &
                 (~df['germline_gene'].isin(CONFUSER_GENES))].copy()
    else:
        pop = df[(df['chain'] == 'LC') & (df['germline_gene'].str.startswith('IGKV3-')) &
                 (~df['v28_uncleared'])].copy()

    sub_props = full_props[full_props['chain'] == chain]
    known_alleles = set(sub_props['germline_allele'].unique())
    n_before = len(pop)
    pop = pop[pop['germline_allele'].isin(known_alleles)].copy()
    n_dropped = n_before - len(pop)

    cluster_id = assign_cluster_id(pop, 'donor_clonotype')
    work, weight = with_weights(pop, cluster_id, 'inverse_clone', [], None)
    work['weight'] = weight
    work = work.reset_index(drop=True)
    return work, n_dropped


def build_chain_matrices(work, chain, full_props):
    """Returns (H, P, position_list, pos_index). H/P: (n_rows, n_positions)
    0/1 and S5F-thinned-propensity matrices over this chain's full
    analyzable-window position universe (every distinct kabat_pos already
    present in result/shm_targeting_null.tsv for this chain -- reused, not
    recomputed, exactly the analyzable V-window Part 1 already computed).

    NaN handling (judgment call #3, generalizing Part 2's few-node row-drop
    to ~90 positions): a (germline_allele, kabat_pos) combo can be missing
    from the S5F lookup for two distinct reasons --
      (a) the allele has NO entries at all for this chain (compute_
          propensities failed entirely upstream in Part 1, e.g. missing nt
          reference) -- this is Part 2's case, and the row-level version of
          it is handled in build_chain_population (drop rows whose
          germline_allele is entirely absent from the chain's lookup;
          verified empirically to drop 0/0 rows in practice here -- every
          allele actually used in this chain's Panel-A population already
          has >=1 entry in shm_targeting_null.tsv).
      (b) the allele's own Kabat numbering genuinely lacks that specific
          label -- insertion-code positions (e.g. '35A') differ in presence
          across IGHV3-*/IGKV3-* alleles (real germline-length variation:
          94-97 of the 98-label HC union, 86-87 of the 87-label LC union,
          depending on allele). This is NOT a missing-reference problem --
          the position doesn't exist in that antibody's own germline, so
          neither a mutation call nor a replacement-propensity estimate can
          exist there; both H and P are correctly 0 there (fillna(0)), not
          a dropped row (dropping the row over ~90 columns would arbitrarily
          exclude most of the population for no biological reason).
    """
    sub_props = full_props[full_props['chain'] == chain]
    position_list = sorted(sub_props['kabat_pos'].unique(),
                            key=lambda p: (position_to_integer(p), p))
    pos_index = {p: i for i, p in enumerate(position_list)}

    mut_sets = work['mutations'].apply(parse_mut_positions)
    n_rows, n_pos = len(work), len(position_list)
    H = np.zeros((n_rows, n_pos), dtype=np.float64)
    for i, s in enumerate(mut_sets):
        idxs = [pos_index[p] for p in s if p in pos_index]
        if idxs:
            H[i, idxs] = 1.0

    lookup = s5f_lookup_table(full_props)
    out, _L = s5f_thinned_prob(work, chain, position_list, lookup)
    P = np.zeros((n_rows, n_pos), dtype=np.float64)
    for j, pos in enumerate(position_list):
        arr = out[pos]
        P[:, j] = np.where(np.isnan(arr), 0.0, arr)

    return H, P, position_list, pos_index


def compute_landscape_matrices(H, P, w):
    Obs = (H * w[:, None]).T @ H
    Exp = (P * w[:, None]).T @ P
    coupling = np.log((Obs + 0.5) / (Exp + 0.5))
    return Obs, Exp, coupling


def estimable_pairs_df(chain, position_list, Obs, Exp, coupling, H, w):
    n_pos = len(position_list)
    n_weighted = float(w.sum())
    marginal = (H * w[:, None]).sum(axis=0) / n_weighted

    omi32_set = set(HC_OMI32_POS) if chain == 'HC' else set(LC_OMI32_POS)
    rows = []
    for i in range(n_pos):
        for j in range(i + 1, n_pos):
            if Obs[i, j] < MIN_CELL:
                continue
            pa, pb = position_list[i], position_list[j]
            exp_indep = marginal[i] * marginal[j] * n_weighted
            naive_log2 = float(np.log2(Obs[i, j] / exp_indep)) if exp_indep > 0 else np.nan
            is_omi32 = (pa in omi32_set) and (pb in omi32_set)
            is_hcdr2 = chain == 'HC' and frozenset((pa, pb)) in HCDR2_PAIRS
            rows.append({
                'chain': chain, 'pos_a': pa, 'pos_b': pb, 'i': i, 'j': j,
                'observed_co_occurrence': float(Obs[i, j]),
                'expected_co_occurrence_s5f': float(Exp[i, j]),
                'targeting_adjusted_coupling': float(coupling[i, j]),
                'naive_enrichment_log2': naive_log2,
                'n_weighted': n_weighted, 'is_omi32': is_omi32, 'is_hcdr2': is_hcdr2,
            })
    return pd.DataFrame(rows)


def select_bootstrap_pairs(chain, pairs_df):
    """Must-bootstrap set: the 3 HCDR2 pairs / LC 28-32 (headline), every
    other intra-chain Omi-32 pair (21 more), and the top-30-by-|coupling|
    pairs per chain not already in that set."""
    omi32_pos = HC_OMI32_POS if chain == 'HC' else LC_OMI32_POS
    pair_lookup = {frozenset((r.pos_a, r.pos_b)): (int(r.i), int(r.j)) for r in pairs_df.itertuples()}

    must = set()
    missing_omi32 = []
    for a, b in itertools.combinations(omi32_pos, 2):
        key = frozenset((a, b))
        if key in pair_lookup:
            must.add(pair_lookup[key])
        else:
            missing_omi32.append((a, b))

    ranked = pairs_df.assign(_abs=pairs_df['targeting_adjusted_coupling'].abs()) \
        .sort_values('_abs', ascending=False)
    top = []
    for r in ranked.itertuples():
        ij = (int(r.i), int(r.j))
        if ij in must or ij in top:
            continue
        top.append(ij)
        if len(top) >= 30:
            break
    return must, set(top), missing_omi32


# ---- bootstrap worker (module-level for multiprocessing 'spawn' pickling) -

_BOOT_PAYLOAD = None


def _boot_pool_init(payload):
    global _BOOT_PAYLOAD
    _BOOT_PAYLOAD = payload


def _boot_pool_task(task):
    i, j, seed = task
    H, P, w, cluster_id = _BOOT_PAYLOAD
    boot_df = pd.DataFrame({'weight': w, 'cluster_id': cluster_id,
                             'has_a': H[:, i], 'has_b': H[:, j],
                             'p_a': P[:, i], 'p_b': P[:, j]})

    def boot_fn(sub):
        ws = sub['weight'].to_numpy()
        ha, hb = sub['has_a'].to_numpy(), sub['has_b'].to_numpy()
        pa, pb = sub['p_a'].to_numpy(), sub['p_b'].to_numpy()
        o = float((ws * ha * hb).sum())
        e = float((ws * pa * pb).sum())
        return {'log_ratio': np.log((o + 0.5) / (e + 0.5))}

    rng = np.random.default_rng(seed)
    boot, _n_failed = cluster_bootstrap(boot_df, 'cluster_id', rng, N_BOOT, boot_fn)
    if len(boot.get('log_ratio', [])):
        lo, hi = pct_ci(boot['log_ratio'])
    else:
        lo, hi = float('nan'), float('nan')
    return i, j, lo, hi


def run_bootstrap_batch(H, P, w, cluster_id, pairs):
    """Parallelized cluster_bootstrap over (i, j) position-index pairs --
    each replicate is a plain weighted-sum log-ratio (no optimizer), far
    cheaper than the Ising MLE fits used elsewhere in this project, but
    still ~25-50s/pair at N_BOOTSTRAP=2000 on the ~35k-row/25k-cluster HC
    population -- farmed out across worker processes (as oas_validation_bc.py
    already does for its own 33-pair Arm B sweep) rather than cut N_BOOTSTRAP.
    """
    if not pairs:
        return {}
    ss = np.random.SeedSequence(RANDOM_SEED)
    seeds = [int(s.generate_state(1)[0]) for s in ss.spawn(len(pairs))]
    tasks = [(i, j, seed) for (i, j), seed in zip(pairs, seeds)]
    n_workers = min(len(tasks), mp.cpu_count())
    results = {}
    with mp.Pool(processes=n_workers, initializer=_boot_pool_init,
                 initargs=((H, P, w, cluster_id),)) as pool:
        for k, (i, j, lo, hi) in enumerate(pool.imap_unordered(_boot_pool_task, tasks), 1):
            results[(i, j)] = (lo, hi)
            print(f"    [{k}/{len(tasks)}] bootstrap done: idx({i},{j})", flush=True)
    return results


def run_panel_a(df, full_props):
    all_pairs = []
    for chain in ['HC', 'LC']:
        print(f"\n{'=' * 70}\nPanel A: {chain}")
        work, n_dropped = build_chain_population(df, chain, full_props)
        print(f"  population n={len(work)} (dropped {n_dropped} rows whose germline_allele is "
              f"entirely absent from the S5F lookup for this chain)")
        H, P, position_list, pos_index = build_chain_matrices(work, chain, full_props)
        w = work['weight'].to_numpy()
        cluster_id = work['cluster_id'].to_numpy()
        Obs, Exp, coupling = compute_landscape_matrices(H, P, w)
        pairs_df = estimable_pairs_df(chain, position_list, Obs, Exp, coupling, H, w)
        print(f"  {len(position_list)} positions in universe, {len(pairs_df)} estimable pairs "
              f"(Obs weighted co-occurrence >= MIN_CELL={MIN_CELL})")

        must, top, missing_omi32 = select_bootstrap_pairs(chain, pairs_df)
        if missing_omi32:
            print(f"  WARNING: {len(missing_omi32)} intra-chain Omi-32 pairs are NOT estimable "
                  f"in the landscape (Obs<{MIN_CELL}): {missing_omi32}")
        boot_pairs = sorted(must | top)
        print(f"  bootstrapping {len(boot_pairs)} pairs ({len(must)} Omi-32/headline + "
              f"{len(top)} top-ranked not already in that set) at N_BOOTSTRAP={N_BOOT}...")
        t0 = time.time()
        ci_map = run_bootstrap_batch(H, P, w, cluster_id, boot_pairs)
        print(f"  bootstrap batch took {time.time() - t0:.1f}s")

        pairs_df['boot_ci_low'] = [ci_map.get((int(r.i), int(r.j)), (np.nan, np.nan))[0]
                                    for r in pairs_df.itertuples()]
        pairs_df['boot_ci_high'] = [ci_map.get((int(r.i), int(r.j)), (np.nan, np.nan))[1]
                                     for r in pairs_df.itertuples()]
        all_pairs.append(pairs_df)

        # ---- sanity print: HC 51-55/51-58/55-58, LC 28-32 vs SUMMARY_08 ----
        # (NOT expected to match exactly -- Panel A's HC population excludes
        # the 4 confuser genes that Part 2's population did not; LC population
        # is identical to Part 2's, so LC 28-32 SHOULD closely reproduce it)
        headline = HCDR2_PAIRS if chain == 'HC' else {frozenset(('28', '32'))}
        for key in headline:
            a, b = tuple(sorted(key, key=lambda p: (position_to_integer(p), p)))
            row = pairs_df[(pairs_df.pos_a == a) & (pairs_df.pos_b == b)]
            if len(row):
                r = row.iloc[0]
                print(f"    sanity: {chain} {a}-{b}: obs={r.observed_co_occurrence:.1f}, "
                      f"exp={r.expected_co_occurrence_s5f:.1f}, "
                      f"log(obs/exp)={r.targeting_adjusted_coupling:.3f} "
                      f"[{r.boot_ci_low:.3f},{r.boot_ci_high:.3f}]  "
                      f"(SUMMARY_08 Part2, different population for HC): see result/SUMMARY_08.md")

    landscape_df = pd.concat(all_pairs, ignore_index=True)
    out_cols = ['chain', 'pos_a', 'pos_b', 'observed_co_occurrence', 'expected_co_occurrence_s5f',
                'targeting_adjusted_coupling', 'n_weighted', 'boot_ci_low', 'boot_ci_high',
                'is_omi32', 'is_hcdr2']
    # naive_enrichment_log2, i, j kept internally for the figure / debugging
    # but not part of the spec'd TSV schema -- write the spec'd columns only.
    landscape_full = landscape_df.copy()
    landscape_full[out_cols].to_csv(cfg.RESULT / 'coupling_landscape.tsv', sep='\t', index=False)
    print(f"\nwrote: {cfg.RESULT / 'coupling_landscape.tsv'} ({len(landscape_full)} rows)")

    print_percentiles(landscape_full)
    make_landscape_figure(landscape_full)
    return landscape_full


def print_percentiles(landscape_df):
    for chain, label_pairs in [('HC', [('51', '55'), ('51', '58'), ('55', '58')]),
                               ('LC', [('28', '32')])]:
        sub = landscape_df[landscape_df.chain == chain]
        for a, b in label_pairs:
            row = sub[((sub.pos_a == a) & (sub.pos_b == b)) | ((sub.pos_a == b) & (sub.pos_b == a))]
            if len(row):
                val = row.iloc[0]['targeting_adjusted_coupling']
                pct = float(stats.percentileofscore(sub['targeting_adjusted_coupling'], val, kind='mean'))
                print(f"  PERCENTILE: {chain} {a}-{b}: targeting_adjusted_coupling={val:.3f}, "
                      f"percentile={pct:.1f}% within {len(sub)} {chain} estimable pairs")
            else:
                print(f"  PERCENTILE: {chain} {a}-{b}: NOT ESTIMABLE in the landscape")


def compute_headline_percentiles(landscape_df):
    out = {}
    for chain, label_pairs in [('HC', [('51', '55'), ('51', '58'), ('55', '58')]),
                               ('LC', [('28', '32')])]:
        sub = landscape_df[landscape_df.chain == chain]
        for a, b in label_pairs:
            row = sub[((sub.pos_a == a) & (sub.pos_b == b)) | ((sub.pos_a == b) & (sub.pos_b == a))]
            if len(row):
                val = float(row.iloc[0]['targeting_adjusted_coupling'])
                pct = float(stats.percentileofscore(sub['targeting_adjusted_coupling'], val, kind='mean'))
                out[(chain, a, b)] = (val, pct, len(sub))
            else:
                out[(chain, a, b)] = (np.nan, np.nan, len(sub))
    return out


def make_landscape_figure(landscape_df):
    """x = naive/unadjusted enrichment log2(obs / independent-marginal
    expectation, ignoring S5F) -- i.e. each position's own weighted marginal
    mutation rate, multiplied, times n_weighted. y = the S5F-targeting-
    adjusted coupling (same metric as the table). JUDGMENT CALL (spec's x
    axis -- "marginal co-occurrence / enrichment" -- was underspecified,
    since a literal co-occurrence count isn't a distinct axis from the
    coupling metric): this contrasts "hot by raw co-occurrence alone"
    (x) against "hot after accounting for shared AID/S5F targeting" (y) --
    exactly Panel A's question. See the result/SUMMARY_09.md this script writes.
    """
    fig_w, fig_h = 9.0, 5.0
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = GridSpec(1, 2, figure=fig, left=0.68 / fig_w, right=1 - 0.3 / fig_w,
                  top=1 - 0.5 / fig_h, bottom=0.68 / fig_h, wspace=0.32)
    for ci, chain in enumerate(['HC', 'LC']):
        ax = fig.add_subplot(gs[0, ci])
        sub = landscape_df[landscape_df.chain == chain]
        headline = sub[sub.is_hcdr2] if chain == 'HC' else \
            sub[(sub.pos_a.isin(['28', '32'])) & (sub.pos_b.isin(['28', '32']))]
        omi32_other = sub[sub.is_omi32 & ~sub.index.isin(headline.index)]
        bulk = sub[~sub.index.isin(headline.index) & ~sub.index.isin(omi32_other.index)]

        ax.scatter(bulk['naive_enrichment_log2'], bulk['targeting_adjusted_coupling'],
                   s=6, c='#BBBBBB', alpha=0.5, linewidths=0, label='other pairs', zorder=1)
        if len(omi32_other):
            ax.scatter(omi32_other['naive_enrichment_log2'], omi32_other['targeting_adjusted_coupling'],
                       s=22, c='#4477AA', edgecolors='black', linewidths=0.3,
                       label='other Omi-32 pair', zorder=2)
        if len(headline):
            hc_label = 'HCDR2 pair' if chain == 'HC' else 'LC 28-32'
            ax.scatter(headline['naive_enrichment_log2'], headline['targeting_adjusted_coupling'],
                       s=44, c='#CC3311', marker='D', edgecolors='black', linewidths=0.5,
                       label=hc_label, zorder=3)

        ax.axhline(0, color='black', linewidth=0.5, linestyle='--')
        ax.axvline(0, color='black', linewidth=0.5, linestyle='--')
        ax.set_xlabel('naive enrichment\nlog2(obs / independent-marginal expectation)', fontsize=7)
        ax.set_ylabel('S5F targeting-adjusted coupling\nlog((obs+0.5)/(exp$_{S5F}$+0.5))', fontsize=7)
        ax.set_title(f'{chain} intra-chain pairs (n={len(sub)} estimable)', fontsize=9)
        ax.tick_params(labelsize=6)
        ax.legend(fontsize=6, loc='best', framealpha=0.9)
    fig.suptitle('F_coupling_landscape -- all estimable intra-chain position pairs, OAS switched',
                 fontsize=10)
    for ext, dpi in [('pdf', PDF_DPI), ('png', PNG_DPI)]:
        path = cfg.FIGURES / f'F_coupling_landscape.{ext}'
        fig.savefig(path, dpi=dpi)
        print(f"wrote: {path}")
    plt.close(fig)


# ============================================================== Panel B ===

def verify_index_mapping():
    """Required check (SPEC_09b): each of the 11 in-framework BioPhy-Seq
    mutation_index entries must encode the SAME germline->mutant residue pair
    as the repertoire side's OMI32_GERM_AA/OMI32_TARGET_AA for the same
    (chain, kabat_pos) -- even though 5 of the 11 differ in POSITION NUMBER
    by convention (Kabat vs BioPhy-Seq sequential numbering: S56G/Y59F/A88V/
    V29I/Y33F are the same physical sites as Kabat S55G/Y58F/A84V/V28I/Y32F).
    Exits non-zero on any mismatch, per spec."""
    for idx in range(1, 12):
        chain, pos = MUT_INDEX_TO_POS[idx]
        label = MUT_INDEX_TO_LABEL[idx]
        m = re.match(r'^([A-Z])\d+([A-Z])$', label)
        if not m:
            raise AssertionError(f"mutation_index {idx} label {label!r} does not parse as AA+pos+AA")
        germ, mut = m.group(1), m.group(2)
        exp_germ, exp_mut = OMI32_GERM_AA[(chain, pos)], OMI32_TARGET_AA[(chain, pos)]
        if germ != exp_germ or mut != exp_mut:
            raise AssertionError(
                f"index-mapping MISMATCH: BioPhy idx={idx} label={label} ({germ}->{mut}) vs "
                f"repertoire {chain} Kabat {pos} ({exp_germ}->{exp_mut})")
    print(f"  index-mapping assert PASSED: all 11 in-framework BioPhy-Seq mutation_index entries "
          f"match the repertoire side's germline/mutant residues (position-number convention "
          f"differs for 5/11; residues agree for all 11)")


def parse_coeff_file(path):
    """Parses one linear_interaction_models model_coeffs .txt (format verified
    against SPEC_09b: 4 header lines, then a Term/Coefficient/StdErr/p_value/
    CI_lower/CI_upper table). Returns {'pairs': {(i,j) sorted tuple: {...}},
    'r2': float, 'bonf_alpha': float}. Classifies Term by comma count: 0 =
    first-order (skip), 1 = second-order (keep), 2 = third-order (skip),
    'Intercept' = skip."""
    r2 = bonf_alpha = None
    pairs = {}
    with open(path) as fh:
        lines = fh.readlines()
    for line in lines:
        if line.startswith('Performance_R2:'):
            r2 = float(line.strip().split('\t')[1])
        elif line.startswith('Alpha_Bonf:'):
            bonf_alpha = float(line.strip().split('\t')[1])
    header_idx = next(i for i, line in enumerate(lines) if line.startswith('Term\t'))
    for line in lines[header_idx + 1:]:
        parts = line.rstrip('\n').split('\t')
        if len(parts) < 6 or parts[0] == 'Intercept':
            continue
        term = parts[0]
        if term.count(',') != 1:
            continue
        i, j = tuple(sorted(int(x) for x in term.split(',')))
        coef, stderr, p, ci_lo, ci_hi = (float(x) for x in parts[1:6])
        pairs[(i, j)] = {'coef': coef, 'stderr': stderr, 'p': p, 'ci_low': ci_lo,
                          'ci_high': ci_hi, 'bonf_sig': bool(p < bonf_alpha)}
    if r2 is None or bonf_alpha is None:
        raise ValueError(f"{path}: missing Performance_R2 or Alpha_Bonf header line")
    return {'pairs': pairs, 'r2': r2, 'bonf_alpha': bonf_alpha}


def load_fitted_epistasis():
    """Loads all 5 EPISTASIS_MODELS panels. This is a JOIN from the fitted
    reference-based/biochem pairwise (second-order i,j) coefficients, NOT a
    derivation from single-mutation deltas."""
    out = {}
    for panel_key, (antigen_dir, phenotype, order) in EPISTASIS_MODELS.items():
        fname = f"{antigen_dir}_{phenotype}_{order}_full_biochem.txt"
        path = EPI_ROOT / antigen_dir / 'reference-based' / 'model_coeffs' / fname
        out[panel_key] = parse_coeff_file(path)
        print(f"  loaded {panel_key}: {path.name} (R2={out[panel_key]['r2']:.4f}, "
              f"{len(out[panel_key]['pairs'])} pairwise terms)")
    return out


def fitted_pair_epistasis(models, panel_key, idx_a, idx_b):
    """Looks up the stored second-order coefficient dict for Omi-32 pair
    (idx_a, idx_b) in the given panel's fitted model. Every antigen model has
    all C(13,2)=78 pairwise terms, so a missing key is a bug -- raise rather
    than silently NaN (per spec)."""
    key = tuple(sorted((idx_a, idx_b)))
    pairs = models[panel_key]['pairs']
    if key not in pairs:
        raise KeyError(f"panel {panel_key!r}: no second-order coefficient for pair {key} "
                        f"(mutation indices {idx_a},{idx_b}) -- expected all C(13,2)=78 pairs present")
    return pairs[key]


# ---- exact-residue fit worker (module-level for multiprocessing pickling) -

_EXACT_POP = {}


def _exact_pool_init(payload):
    global _EXACT_POP
    _EXACT_POP = payload


def _exact_pool_task(args):
    chain, a, b = args
    pop = _EXACT_POP[chain]
    target_a, target_b = OMI32_TARGET_AA[(chain, a)], OMI32_TARGET_AA[(chain, b)]
    work = pop.copy()
    work['_exact_a'] = work['mutations'].apply(lambda m: has_exact_mutant(m, a, target_a))
    work['_exact_b'] = work['mutations'].apply(lambda m: has_exact_mutant(m, b, target_b))
    try:
        r = generic_2node_fit(work, '_exact_a', '_exact_b',
                               f'{a}{target_a}', f'{b}{target_b}')
        r['error'] = ''
    except Exception as exc:
        r = {'J': np.nan, 'ci_low': np.nan, 'ci_high': np.nan, 'n_weighted': np.nan,
             'cell_both_weighted': np.nan, 'firth_applied': None, 'error': str(exc)}
    return chain, a, b, r


def run_exact_residue_batch(hc_pop, lc_pop, pairs):
    slim_cols = ['cluster_id', 'weight', 'L', 'mutations']
    payload = {'HC': hc_pop[slim_cols].copy(), 'LC': lc_pop[slim_cols].copy()}
    n_workers = min(len(pairs), mp.cpu_count())
    results = {}
    t0 = time.time()
    with mp.Pool(processes=n_workers, initializer=_exact_pool_init, initargs=(payload,)) as pool:
        for k, (chain, a, b, r) in enumerate(pool.imap_unordered(_exact_pool_task, pairs), 1):
            results[(chain, a, b)] = r
            status = 'OK' if not r['error'] else f"FAILED: {r['error']}"
            j_str = f"{r['J']:.4f}" if r['J'] == r['J'] else 'nan'
            print(f"  [{k}/{len(pairs)}] {chain} {a}-{b}: J={j_str}  {status}", flush=True)
    print(f"  exact-residue batch ({len(pairs)} pairs) took {time.time() - t0:.1f}s")
    return results


def run_panel_b(df, landscape_df):
    verify_index_mapping()
    models = load_fitted_epistasis()
    hc_pop = prepare_tier_pop(df, 'HC', 'IGHV3-', 'donor_clonotype', 'inverse_clone')
    lc_pop = prepare_tier_pop(df, 'LC', 'IGKV3-', 'donor_clonotype', 'inverse_clone', exclude_v28=True)
    print(f"Panel B populations (standard convention, NOT confuser-excluded): "
          f"HC n={len(hc_pop)}, LC n={len(lc_pop)}")

    pairs = ([('HC', a, b) for a, b in itertools.combinations(HC_OMI32_POS, 2)] +
             [('LC', a, b) for a, b in itertools.combinations(LC_OMI32_POS, 2)])
    print(f"Panel B: {len(pairs)} Omi-32 intra-chain pairs "
          f"({len(HC_OMI32_POS) * (len(HC_OMI32_POS) - 1) // 2} HC + "
          f"{len(LC_OMI32_POS) * (len(LC_OMI32_POS) - 1) // 2} LC), "
          f"fitting exact-residue coupling across {min(len(pairs), mp.cpu_count())} workers...")
    results = run_exact_residue_batch(hc_pop, lc_pop, pairs)

    rows = []
    for chain, a, b in pairs:
        g_a, sub_a_aa = OMI32_GERM_AA[(chain, a)], OMI32_TARGET_AA[(chain, a)]
        g_b, sub_b_aa = OMI32_GERM_AA[(chain, b)], OMI32_TARGET_AA[(chain, b)]
        label_a, label_b = f"{g_a}{a}{sub_a_aa}", f"{g_b}{b}{sub_b_aa}"

        idx_a, idx_b = POS_TO_MUT_INDEX[(chain, a)], POS_TO_MUT_INDEX[(chain, b)]
        eps_cols = {'biophy_idx_a': idx_a, 'biophy_idx_b': idx_b}
        for panel_key in EPISTASIS_PANEL_ORDER:
            e = fitted_pair_epistasis(models, panel_key, idx_a, idx_b)
            eps_cols[f'eps_{panel_key}'] = e['coef']
            eps_cols[f'eps_{panel_key}_stderr'] = e['stderr']
            eps_cols[f'eps_{panel_key}_ci_low'] = e['ci_low']
            eps_cols[f'eps_{panel_key}_ci_high'] = e['ci_high']
            eps_cols[f'eps_{panel_key}_p'] = e['p']
            eps_cols[f'eps_{panel_key}_bonf_sig'] = e['bonf_sig']

        land_row = landscape_df[(landscape_df.chain == chain) &
                                 (((landscape_df.pos_a == a) & (landscape_df.pos_b == b)) |
                                  ((landscape_df.pos_a == b) & (landscape_df.pos_b == a)))]
        if len(land_row):
            lr = land_row.iloc[0]
            positional, pos_lo, pos_hi = (lr['targeting_adjusted_coupling'],
                                           lr['boot_ci_low'], lr['boot_ci_high'])
        else:
            positional = pos_lo = pos_hi = np.nan

        exact = results[(chain, a, b)]
        repertoire_absent = chain == 'HC' and ('51' in (a, b))

        row = {'chain': chain, 'pos_a': a, 'pos_b': b, 'sub_a': label_a, 'sub_b': label_b}
        row.update(eps_cols)
        row.update({
            'positional_coupling': positional, 'positional_ci_low': pos_lo, 'positional_ci_high': pos_hi,
            'exact_coupling': exact['J'], 'exact_ci_low': exact['ci_low'], 'exact_ci_high': exact['ci_high'],
            'exact_cell_both_weighted': exact['cell_both_weighted'],
            'repertoire_absent': repertoire_absent,
        })
        rows.append(row)

    out_cols = ['chain', 'pos_a', 'pos_b', 'sub_a', 'sub_b', 'biophy_idx_a', 'biophy_idx_b']
    for panel_key in EPISTASIS_PANEL_ORDER:
        out_cols += [f'eps_{panel_key}', f'eps_{panel_key}_stderr', f'eps_{panel_key}_ci_low',
                     f'eps_{panel_key}_ci_high', f'eps_{panel_key}_p', f'eps_{panel_key}_bonf_sig']
    out_cols += ['positional_coupling', 'positional_ci_low', 'positional_ci_high',
                 'exact_coupling', 'exact_ci_low', 'exact_ci_high', 'exact_cell_both_weighted',
                 'repertoire_absent']

    out_df = pd.DataFrame(rows).sort_values('positional_coupling', ascending=False).reset_index(drop=True)
    out_df = out_df[out_cols]
    out_df.to_csv(cfg.RESULT / 'omi32_pair_juxtaposition.tsv', sep='\t', index=False)
    print(f"wrote: {cfg.RESULT / 'omi32_pair_juxtaposition.tsv'} ({len(out_df)} rows)")

    # sanity-check reproduction of Arm C's established exact-residue numbers
    hc_check = out_df[(out_df.pos_a == '55') & (out_df.pos_b == '58')]
    lc_check = out_df[(out_df.pos_a == '28') & (out_df.pos_b == '32')]
    if len(hc_check):
        print(f"  sanity: J(exact S55G,Y58F)={hc_check.iloc[0]['exact_coupling']:.4f} "
              f"(established Arm C value: 0.162)")
    if len(lc_check):
        print(f"  sanity: J(exact V28I,Y32F)={lc_check.iloc[0]['exact_coupling']:.4f} "
              f"(established Arm C value: 0.494)")

    eps_value_cols = [f'eps_{k}' for k in EPISTASIS_PANEL_ORDER]
    n_nan = int(out_df[eps_value_cols].isna().sum().sum())
    print(f"  check: {len(out_df)} pairs x {len(eps_value_cols)} antigen panels, "
          f"{n_nan} NaN fitted-epistasis values (expect 0)")

    make_juxtaposition_figure(out_df)
    return out_df


EPISTASIS_PANEL_TITLES = {
    'wuhan': 'Wuhan Kd\n(2-order, raw)',
    'expression': 'Expression\n(2-order, raw)',
    'psr_halflog': 'Polyreactivity\n(2-order, raw)',
    'ba1': 'BA.1 Kd\n(3-order, raw)',
    'ba4': 'BA.4 Kd\n(3-order, raw)',
}


def make_juxtaposition_figure(out_df):
    """8-column small-multiple forest: label | 5 measured-epistasis panels
    (fitted pairwise coefficients, own auto x-scale each -- units/sign differ
    by phenotype, do not share x-limits) | positional | exact-residue. Grey/
    hatched = repertoire_absent, applied ONLY to the exact-residue panel --
    I51Y-touching pairs ARE measured biophysically (that's the headline
    contrast); they are repertoire-absent, not measurement-absent."""
    n = len(out_df)
    fig_h = max(4.5, 0.42 * n + 1.0)
    fig_w = 19.0
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = GridSpec(1, 8, figure=fig, width_ratios=[1.8, .9, .9, .9, .9, .9, .9, .9],
                  left=0.35 / fig_w, right=1 - 0.25 / fig_w,
                  top=1 - 1.3 / fig_h, bottom=0.5 / fig_h, wspace=0.15)
    y = np.arange(n)[::-1]

    ax_txt = fig.add_subplot(gs[0, 0])
    ax_txt.axis('off')
    for yi, r in zip(y, out_df.itertuples()):
        label = f"{r.chain} {r.sub_a} x {r.sub_b}" + ("  [repertoire-absent]" if r.repertoire_absent else "")
        ax_txt.text(0.0, yi, label, fontsize=7.2, va='center', ha='left',
                    fontweight='bold', color='#555555' if r.repertoire_absent else 'black')
    ax_txt.set_ylim(-1, n)
    ax_txt.set_xlim(0, 1)

    def forest_panel(ax, est_col, lo_col, hi_col, title, grey_mask):
        est = out_df[est_col].to_numpy(dtype=float)
        lo = out_df[lo_col].to_numpy(dtype=float)
        hi = out_df[hi_col].to_numpy(dtype=float)
        colors = np.where(grey_mask, '#AAAAAA', '#CC3311')
        for yi, e, l, h, c in zip(y, est, lo, hi, colors):
            if not (np.isnan(e) or np.isnan(l) or np.isnan(h)):
                ax.errorbar([e], [yi], xerr=[[e - l], [h - e]], fmt='none', ecolor=c,
                            elinewidth=1.0, capsize=2, zorder=2)
        has_est = ~np.isnan(est)
        normal = has_est & ~grey_mask
        greyed = has_est & grey_mask
        ax.scatter(est[normal], y[normal], s=28, c='#CC3311', zorder=3)
        ax.scatter(est[greyed], y[greyed], s=28, facecolors='none', edgecolors='#888888',
                   hatch='////', linewidths=1.0, zorder=3)
        ax.axvline(0, color='black', linewidth=0.5, linestyle='--')
        ax.set_ylim(-1, n)
        ax.set_yticks([])
        ax.set_title(title, fontsize=8)
        ax.set_xlabel('epistasis coeff' if est_col.startswith('eps_') else 'log-odds', fontsize=7)
        ax.tick_params(labelsize=6)

    no_grey = np.zeros(n, dtype=bool)
    for col_i, panel_key in enumerate(EPISTASIS_PANEL_ORDER, start=1):
        ax = fig.add_subplot(gs[0, col_i])
        forest_panel(ax, f'eps_{panel_key}', f'eps_{panel_key}_ci_low', f'eps_{panel_key}_ci_high',
                     EPISTASIS_PANEL_TITLES[panel_key], no_grey)

    ax_pos = fig.add_subplot(gs[0, 6])
    forest_panel(ax_pos, 'positional_coupling', 'positional_ci_low', 'positional_ci_high',
                 'positional\n(any-sub) coupling', no_grey)
    ax_exact = fig.add_subplot(gs[0, 7])
    forest_panel(ax_exact, 'exact_coupling', 'exact_ci_low', 'exact_ci_high',
                 'exact-residue\ncoupling', out_df['repertoire_absent'].to_numpy())

    fig.suptitle('F_omi32_juxtaposition -- positions are coupled; Omi-32\'s specific residue\n'
                 'solution (esp. anything touching I51Y) is repertoire-absent even where measured '
                 'biophysical epistasis is large (grey/hatched = repertoire-absent)',
                 fontsize=9, y=0.995)
    for ext, dpi in [('pdf', PDF_DPI), ('png', PNG_DPI)]:
        path = cfg.FIGURES / f'F_omi32_juxtaposition.{ext}'
        fig.savefig(path, dpi=dpi)
        print(f"wrote: {path}")
    plt.close(fig)


# ===================================================== figure regen pass ==

HEATMAP_GROUPS = [
    ('Wu', [('wu', 'family', 'Wu-donor'), ('wu', 'family', 'Wu-clono_x_donor'),
            ('wu', 'germline', 'Wu-donor')]),
    ('Cao', [('cao_main', 'family', 'Cao-none'), ('cao_main', 'family', 'Cao-clono'),
             ('cao_main', 'germline', 'Cao-none')]),
    ('OAS', [('oas_switched', 'family', 'OAS-donor_clono'), ('oas_switched', 'germline', 'OAS-donor_clono'),
             ('oas_unswitched', 'family', 'OAS-donor_clono')]),
]


def make_coupling_matrix_figure(e_all):
    """FIX #1 (this function): the LCDR1 bar panel now filters to
    term=='J_28_32' only (was: every chain=='LC' row with no term filter,
    pulling in h_28/h_28_load/h_32/h_32_load alongside J_28_32).
    ADD: OAS (oas_switched/oas_unswitched) and Cao (cao_main) heatmap panel
    rows alongside the existing Wu ones.
    """
    e = e_all[e_all['estimator'] == 'E'].copy()
    nodes = ['51', '55', '58']
    term_to_ij = {'J_51_55': (0, 1), 'J_51_58': (0, 2), 'J_55_58': (1, 2)}

    fig_w, fig_h = 10.2, 9.6
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = GridSpec(4, 3, figure=fig, left=0.55 / fig_w, right=1 - 0.75 / fig_w,
                  top=1 - 0.95 / fig_h, bottom=0.45 / fig_h, hspace=0.8, wspace=0.6,
                  height_ratios=[1, 1, 1, 0.75])

    for row, (group_label, panels) in enumerate(HEATMAP_GROUPS):
        for col, (dataset, tier, config) in enumerate(panels):
            ax = fig.add_subplot(gs[row, col])
            sub = e[(e['dataset'] == dataset) & (e['tier'] == tier) &
                    (e['config'] == config) & (e['chain'] == 'HC')]
            mat = np.full((3, 3), np.nan)
            for term, (i, j) in term_to_ij.items():
                val = sub.loc[sub['term'] == term, 'estimate']
                if len(val):
                    mat[i, j] = mat[j, i] = val.iloc[0]
            k_val = sub.loc[sub['term'] == 'K', 'estimate']
            k_val = k_val.iloc[0] if len(k_val) else np.nan
            desc = bool(sub['descriptive_only'].iloc[0]) if len(sub) else False
            finite = np.isfinite(mat)
            vmax = np.nanmax(np.abs(mat[finite])) if finite.any() else 1.0
            vmax = vmax or 1.0
            im = ax.imshow(mat, cmap='RdBu_r', vmin=-vmax, vmax=vmax)
            ax.set_xticks(range(3)); ax.set_yticks(range(3))
            ax.set_xticklabels(nodes, fontsize=6); ax.set_yticklabels(nodes, fontsize=6)
            for i in range(3):
                for j in range(3):
                    if np.isfinite(mat[i, j]):
                        ax.text(j, i, f"{mat[i, j]:.2f}", ha='center', va='center', fontsize=6.5)
            if len(sub) == 0:
                title = f"{group_label}: {tier}/{config}\n(no data)"
            else:
                title = f"{group_label}: {tier}/{config}\nK={k_val:.2f}" + (" (descriptive)" if desc else "")
            ax.set_title(title, fontsize=6)
            cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            cbar.ax.tick_params(labelsize=5)
            cbar.set_label(f'J$_{{ij}}$ (scale +/-{vmax:.2f})', fontsize=5)

    ax4 = fig.add_subplot(gs[3, :])
    lc = e[(e['chain'] == 'LC') & (e['term'] == 'J_28_32')].copy()
    lc['panel_label'] = lc['dataset'] + '\n' + lc['tier'] + '\n' + lc['config']
    lc = lc.sort_values(['dataset', 'tier', 'config']).reset_index(drop=True)
    colors = np.where(lc['descriptive_only'], '#AAAAAA', '#4477AA')
    ax4.bar(range(len(lc)), lc['estimate'], color=colors)
    ax4.set_xticks(range(len(lc)))
    ax4.set_xticklabels(lc['panel_label'], fontsize=5, rotation=45, ha='right')
    ax4.set_ylabel('J_28_32 (log-odds)', fontsize=7)
    ax4.axhline(0, color='black', linewidth=0.5)
    ax4.set_title('LCDR1 coupling -- J_28_32 ONLY, all datasets x configs x tiers '
                  '(FIXED: previously contaminated by h_28/h_28_load/h_32/h_32_load field rows)',
                  fontsize=7)

    fig.suptitle('F_coupling_matrix -- HCDR2 pairwise J$_{ij}$ heatmaps (Wu / Cao / OAS) + LCDR1',
                 fontsize=10, y=0.995)
    for ext, dpi in [('pdf', PDF_DPI), ('png', PNG_DPI)]:
        path = cfg.FIGURES / f'F_coupling_matrix.{ext}'
        fig.savefig(path, dpi=dpi)
        print(f"wrote: {path}")
    plt.close(fig)


CI_CLIP = 4.0


def make_coupling_forest_figure(e_all):
    """FIX #2: figure height now scales with row count (was: fixed 6.5in
    regardless of row count, with fontsize=6 fixed -- illegible once this
    figure covers Wu+Cao+OAS instead of Wu alone)."""
    e = e_all[e_all['estimator'] == 'E'].copy()
    e['label'] = np.where(e['chain'] == 'LC', 'J_28_32', e['term'])
    e['label'] = e['label'] + ' | ' + e['dataset'] + ' | ' + e['tier'] + ' | ' + e['config']
    forest = e[(e['term'] != 'K') & (~e['term'].str.startswith('h_'))].reset_index(drop=True)
    forest = forest.sort_values(['chain', 'dataset', 'tier', 'config', 'term'],
                                 ascending=[False, True, True, True, True]).reset_index(drop=True)

    n_rows = len(forest)
    fig_w2 = 9.0
    fig_h2 = max(6.5, 0.16 * n_rows)
    left_in = 3.1
    fig2 = plt.figure(figsize=(fig_w2, fig_h2))
    gs2 = GridSpec(1, 1, figure=fig2, left=left_in / fig_w2, right=1 - 0.3 / fig_w2,
                   top=1 - 0.3 / fig_h2, bottom=0.5 / fig_h2)
    ax = fig2.add_subplot(gs2[0])
    y = np.arange(n_rows)
    est = forest['estimate'].to_numpy()
    lo = forest['boot_ci_low'].clip(lower=-CI_CLIP).to_numpy()
    hi = forest['boot_ci_high'].clip(upper=CI_CLIP).to_numpy()
    xerr_lo = np.clip(est - lo, 0, None)
    xerr_hi = np.clip(hi - est, 0, None)
    colors = np.where(forest['descriptive_only'], '#AAAAAA', '#CC3311')
    for yi, ei, lo_i, hi_i, ci in zip(y, est, xerr_lo, xerr_hi, colors):
        ax.errorbar([ei], [yi], xerr=[[lo_i], [hi_i]], fmt='none', ecolor=ci,
                    elinewidth=0.8, capsize=1.5, zorder=2)
    ax.scatter(est, y, s=10, c=colors, zorder=3)
    truncated_lo = forest['boot_ci_low'] < -CI_CLIP
    truncated_hi = forest['boot_ci_high'] > CI_CLIP
    for yi, is_lo, is_hi in zip(y, truncated_lo, truncated_hi):
        if is_lo:
            ax.annotate('', xy=(-CI_CLIP, yi), xytext=(-CI_CLIP + 0.3, yi),
                        arrowprops=dict(arrowstyle='-|>', color='#888888', lw=0.8))
        if is_hi:
            ax.annotate('', xy=(CI_CLIP, yi), xytext=(CI_CLIP - 0.3, yi),
                        arrowprops=dict(arrowstyle='-|>', color='#888888', lw=0.8))
    ax.axvline(0, color='black', linewidth=0.5, linestyle='--')
    ax.set_xlim(-CI_CLIP, CI_CLIP)
    ax.set_yticks(y)
    fontsize = 6 if n_rows <= 80 else max(3.0, 480.0 / n_rows)
    ax.set_yticklabels(forest['label'], fontsize=fontsize)
    ax.invert_yaxis()
    ax.set_xlabel('coupling estimate (log-odds), bootstrap 95% CI')
    ax.set_title(f"F_coupling_forest -- all J_ij, Wu/Cao/OAS x configs x tiers "
                 f"(n={n_rows} rows)\n(CI arrows = truncated at +-{CI_CLIP:g}; grey = "
                 f"descriptive-only / Firth; FIXED: height now scales with row count)", fontsize=8.5)
    for ext, dpi in [('pdf', PDF_DPI), ('png', PNG_DPI)]:
        path = cfg.FIGURES / f'F_coupling_forest.{ext}'
        fig2.savefig(path, dpi=dpi)
        print(f"wrote: {path}")
    plt.close(fig2)


def regen_figures():
    e_all = pd.read_csv(cfg.RESULT / 'coupling_estimates.tsv', sep='\t')
    make_coupling_matrix_figure(e_all)
    make_coupling_forest_figure(e_all)


# ========================================================== SUMMARY_09.md =

def write_summary_09(landscape_df, juxt_df):
    percentiles = compute_headline_percentiles(landscape_df)
    lines = ["# SUMMARY_09 -- coupling landscape (Panel A) + Omi-32 juxtaposition (Panel B)", "",
             "See SPEC_09_landscape.md. Builds on code/08_targeting_null.py Part 2 "
             "(`result/SUMMARY_08.md`, \"THE DECIDING TEST\"): HCDR2/LCDR1 any-substitution "
             "coupling EXCEEDS the S5F targeting null at all 4 established pairs -- selection, "
             "not shared hotspot targeting. **Note:** SPEC_09's own reference, "
             "`recurrence-analysis/coupling-targeting-verdict.md`, does not exist anywhere in "
             "this repo (searched the whole tree); `result/SUMMARY_08.md` is used in its place "
             "(same content, per the task's own resolution).", "",
             "## Panel A -- is HCDR2 exceptional among all co-evolving position pairs?", ""]

    for chain, label_pairs in [('HC', [('51', '55'), ('51', '58'), ('55', '58')]),
                               ('LC', [('28', '32')])]:
        for a, b in label_pairs:
            val, pct, n_est = percentiles[(chain, a, b)]
            if val == val:  # not nan
                tail = "TAIL" if pct >= 90 or pct <= 10 else ("upper-middle" if pct >= 75 else "bulk")
                lines.append(f"- **{chain} {a}-{b}**: targeting_adjusted_coupling={val:.3f}, "
                              f"percentile rank={pct:.1f}% within {n_est} {chain} estimable pairs "
                              f"-> sits in the **{tail}** of the distribution")
            else:
                lines.append(f"- **{chain} {a}-{b}**: NOT ESTIMABLE in the landscape (Obs<"
                              f"{cfg.MIN_CELL})")
    lines.append("")

    for chain in ['HC', 'LC']:
        sub = landscape_df[landscape_df.chain == chain]
        n_omi32 = int(sub['is_omi32'].sum())
        lines.append(f"- {chain}: {len(sub)} estimable pairs total, {n_omi32} are intra-chain "
                      f"Omi-32 pairs. targeting_adjusted_coupling range=[{sub['targeting_adjusted_coupling'].min():.3f}, "
                      f"{sub['targeting_adjusted_coupling'].max():.3f}], median={sub['targeting_adjusted_coupling'].median():.3f}")
    lines += ["", "Full table: `result/coupling_landscape.tsv`. Figure: `figures/F_coupling_landscape.(pdf|png)`.",
              "", "**Judgment call (x-axis)**: the spec's \"x = marginal co-occurrence / enrichment\" "
              "was underspecified -- a literal co-occurrence count isn't a distinct axis from the "
              "coupling metric itself. Resolution used here: x = naive/unadjusted enrichment, "
              "log2(observed co-occurrence / independent-marginal expectation under no shared "
              "targeting at all), vs y = the S5F-targeting-adjusted coupling (the table metric). "
              "This contrasts \"hot by raw co-occurrence alone\" against \"hot after accounting "
              "for shared AID/S5F targeting\" -- exactly Panel A's question.", ""]

    lines += ["## Panel B -- Omi-32's specific residue solution vs the generic positional coupling", ""]
    if juxt_df is not None:
        # cheap re-parse (plain text, 5 small files) just for the R2 header lines -- avoids
        # threading the full in-memory `models` dict through from run_panel_b() into this
        # independently-callable (`--stage summary`) function.
        models_r2 = {k: v['r2'] for k, v in load_fitted_epistasis().items()}
        n_absent = int(juxt_df['repertoire_absent'].sum())
        n_pos_pos = int((juxt_df['positional_coupling'] > 0).sum())
        lines.append(f"25 intra-chain Omi-32 pairs (15 HC + 10 LC). {n_pos_pos}/25 have positive "
                     f"positional (any-substitution) coupling. {n_absent}/25 involve HC position 51 "
                     f"(I51Y) and are flagged repertoire-absent regardless of the numeric exact-"
                     f"residue fit (I51Y: 9/65,935 reads; Firth-flagged/unstable).")
        lines.append("\nMeasured epistasis is now a **JOIN from the fitted reference-based/biochem "
                     "pairwise (second-order i,j) coefficients** in "
                     "`epistasis_inference/linear_interaction_models` "
                     "(SPEC_09b correction), not the earlier background-split derivation. Five "
                     "separate phenotype panels, all raw: Wuhan affinity / expression / "
                     "psr_half-log from the 2nd-order model; BA.1 / BA.4 from the 3rd-order "
                     "`_full_biochem` model (the pairwise term there is estimated *in the presence "
                     "of* the retained 3-way terms -- 3rd order is what CV best-order selection "
                     "chose for those two antigens). Per-model R2 (full 13-mutation fit): "
                     + ", ".join(f"{k}={models_r2.get(k, float('nan')):.3f}"
                                 for k in EPISTASIS_PANEL_ORDER) + ".")
        top5 = juxt_df.head(5)
        lines.append("\nTop 5 by positional coupling:\n")
        lines.append("| chain | pair | positional J [CI] | exact J [CI] | repertoire_absent | "
                      "eps_wuhan [CI] |")
        lines.append("|---|---|---|---|---|---|")
        for r in top5.itertuples():
            lines.append(f"| {r.chain} | {r.sub_a} x {r.sub_b} | {r.positional_coupling:.3f} "
                         f"[{r.positional_ci_low:.3f},{r.positional_ci_high:.3f}] | "
                         f"{r.exact_coupling:.3f} [{r.exact_ci_low:.3f},{r.exact_ci_high:.3f}] | "
                         f"{r.repertoire_absent} | {r.eps_wuhan:+.3f} "
                         f"[{r.eps_wuhan_ci_low:+.3f},{r.eps_wuhan_ci_high:+.3f}] |")
        lines += ["", "**Takeaway**: positions are selectively coupled (positional column mostly "
                  "positive), but Omi-32's own specific residue solution -- especially anything "
                  "touching I51Y -- is repertoire-absent (exact column unestimable/Firth-flagged), "
                  "even though the measured biophysical epistasis at those same pairs (five fitted "
                  "phenotype panels) is real and in several cases large. \"Positions coupled, "
                  "specific residue absent, biophysics large.\"", ""]
    lines += ["Full table: `result/omi32_pair_juxtaposition.tsv`. "
              "Figure: `figures/F_omi32_juxtaposition.(pdf|png)` (juxtaposition forest, not a scatter; "
              "7 forest sub-panels -- 5 measured phenotypes + positional + exact-residue).",
              "", "**Judgment call (measured epistasis) -- UPDATED (SPEC_09b)**: this is now a JOIN "
              "from the fitted reference-based/biochem linear-interaction-model pairwise coefficients "
              "(second-order `i,j` term, keyed on BioPhy-Seq's own 1-13 mutation_index, verified "
              "against the repertoire side's germline/mutant residues for all 11 in-framework "
              "indices), not the earlier background-split derivation from single-mutation delta "
              "tables -- a fitted pairwise term does exist (prior assumption that it didn't was "
              "wrong; corrected per Cole's direction). Coefficient units/sign differ by phenotype "
              "(Wuhan/BA.1/BA.4 = log10 Kd; expression = log10 expression; psr_half-log = "
              "polyreactivity axis) -- not compared in magnitude across panels.", ""]

    lines += ["## Figure regen", "",
              "- `F_coupling_matrix`: LCDR1 bar panel now filters to `term=='J_28_32'` only (was "
              "contaminated with h_28/h_28_load/h_32/h_32_load field rows). Added OAS (oas_switched/"
              "oas_unswitched) and Cao (cao_main) HCDR2 heatmap panel rows alongside Wu. Per-panel "
              "colorbars retained, each labeled with its own +/- scale.",
              "- `F_coupling_forest`: figure height now scales with row count (`max(6.5, 0.16*n_rows)`) "
              "instead of a fixed 6.5in regardless of how many rows are drawn; now covers Wu+Cao+OAS "
              "(72 rows) instead of Wu alone (24 rows).", ""]

    lines += ["## Judgment calls (restated)", "",
              "1. Panel A x-axis definition (see above).",
              "2. [SPEC_09b] Panel B measured-epistasis JOIN from fitted pairwise coefficients, "
              "five phenotype panels (see above).",
              "3. Missing per-position S5F propensity, generalized from Part 2's few-node "
              "NaN-row-drop to the full ~90-position window: true missing-allele-reference rows "
              "(allele entirely absent from the chain's S5F lookup) are dropped, as Part 2 does "
              "(0 rows dropped in practice for this population); positions genuinely absent from "
              "a specific allele's own Kabat numbering (insertion-code labels like '35A', present "
              "in 94-97 of the 98-label HC union depending on allele) are filled as 0 (no mutation "
              "can be called, no propensity exists there) rather than dropping the whole row.", ""]

    path = cfg.RESULT / 'SUMMARY_09.md'
    path.write_text("\n".join(lines))
    print(f"\nwrote: {path}")


# ===================================================================== main =

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=['panel_a', 'panel_b', 'figures', 'summary', 'all'],
                         default='all')
    args = parser.parse_args()
    cfg.ensure_dirs()

    landscape_path = cfg.RESULT / 'coupling_landscape.tsv'
    juxt_path = cfg.RESULT / 'omi32_pair_juxtaposition.tsv'
    # pos_a/pos_b must stay string dtype on reload -- once the only estimable
    # pairs remaining are pure-digit Kabat labels (the rare insertion-code
    # labels like '52A' all fail the MIN_CELL threshold in practice, verified
    # empirically), pandas silently infers int64 on a bare read_csv, which
    # breaks every downstream string-label join against '51'/'55'/etc.
    LANDSCAPE_DTYPE = {'pos_a': str, 'pos_b': str}
    JUXT_DTYPE = {'pos_a': str, 'pos_b': str}

    full_props = pd.read_csv(cfg.RESULT / 'shm_targeting_null.tsv', sep='\t')

    landscape_df = None
    if args.stage in ('panel_a', 'all'):
        df = load_oas_standardized_table('switched')
        landscape_df = run_panel_a(df, full_props)
    elif landscape_path.exists():
        landscape_df = pd.read_csv(landscape_path, sep='\t', dtype=LANDSCAPE_DTYPE)

    juxt_df = None
    if args.stage in ('panel_b', 'all'):
        if landscape_df is None:
            landscape_df = pd.read_csv(landscape_path, sep='\t', dtype=LANDSCAPE_DTYPE)
        df = load_oas_standardized_table('switched')
        juxt_df = run_panel_b(df, landscape_df)
    elif juxt_path.exists():
        juxt_df = pd.read_csv(juxt_path, sep='\t', dtype=JUXT_DTYPE)

    if args.stage in ('figures', 'all'):
        regen_figures()

    if args.stage in ('summary', 'all'):
        if landscape_df is None and landscape_path.exists():
            landscape_df = pd.read_csv(landscape_path, sep='\t', dtype=LANDSCAPE_DTYPE)
        if juxt_df is None and juxt_path.exists():
            juxt_df = pd.read_csv(juxt_path, sep='\t', dtype=JUXT_DTYPE)
        write_summary_09(landscape_df, juxt_df)

    print("\nDone.")


if __name__ == "__main__":
    main()
