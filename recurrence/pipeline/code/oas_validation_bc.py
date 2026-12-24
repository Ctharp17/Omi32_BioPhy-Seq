"""
oas_validation_bc.py -- Validation Arms B (negative-control positions) and C
(specific-residue couplings) on the OAS switched-population HCDR2 result.

Both arms are computed ENTIRELY from the already-built result/standardized_oas.tsv
(no new IgBLAST/ANARCI runs) by parsing the `mutations` column for arbitrary
Kabat positions, reusing 06d_coupling.py's model core (fit_hcdr2_exact,
fit_lcdr1_exact, cluster_bootstrap, prepare_tier_pop, load_oas_standardized_table)
unmodified via import. Arm A (allele robustness) is a separate script
(oas_arm_a_allele_robustness.py) since it needs fresh IgBLAST work.

Does not modify 06d_coupling.py / seqproc.py / oas_adapter.py.

Outputs:
    qc/oas_arm_b_control_positions.tsv
    qc/oas_arm_c_exact_residue.tsv
    qc/oas_arm_c_position51_spectrum.tsv
    qc/oas_arm_c_i51y_bound.tsv
    result/SUMMARY_oas_validation_arms.md (this script writes the B/C sections;
        oas_arm_a appends its own section)
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

d06 = seqproc._load_module("d06", "06d_coupling.py")

has_any_at_position = d06.has_any_at_position
load_oas_standardized_table = d06.load_oas_standardized_table
prepare_tier_pop = d06.prepare_tier_pop
background_load = d06.background_load
assign_cluster_id = d06.assign_cluster_id
with_weights = d06.with_weights
fit_lcdr1_exact = d06.fit_lcdr1_exact
fit_hcdr2_exact = d06.fit_hcdr2_exact
cluster_bootstrap = d06.cluster_bootstrap
pct_ci = d06.pct_ci
IDX_LCDR1_J = d06.IDX_LCDR1_J
IDX_J12, IDX_J13, IDX_J23, IDX_K = d06.IDX_J12, d06.IDX_J13, d06.IDX_J23, d06.IDX_K
position_to_integer = seqproc.position_to_integer

RNG = np.random.default_rng(cfg.RANDOM_SEED)
N_BOOT = cfg.N_BOOTSTRAP

# Module-level (NOT nested in main()) so multiprocessing's 'spawn' start
# method (macOS default) can pickle these by reference -- a Pool target
# defined as a closure inside main() raises PicklingError at Pool creation,
# not at call time, so this would otherwise fail immediately.
_WORKER_POP = None


def _pool_init(pop_payload):
    global _WORKER_POP
    _WORKER_POP = pop_payload


def _pool_task(args):
    col_a, col_b, label_a, label_b, pair_type = args
    try:
        r = generic_2node_fit(_WORKER_POP, col_a, col_b, label_a, label_b)
        r['pair_type'] = pair_type
        r['error'] = ''
    except Exception as exc:
        r = {'pos_a': label_a, 'pos_b': label_b, 'J': np.nan, 'ci_low': np.nan, 'ci_high': np.nan,
             'n_weighted': np.nan, 'cell_both_weighted': np.nan, 'firth_applied': None,
             'n_clusters': np.nan, 'pair_type': pair_type, 'error': str(exc)}
    return r

# Standard Kabat CDR-H2 = 50-65 (not encoded anywhere in this repo's config --
# 00_config.py only labels individual Omi-32 positions by region, no numeric
# CDR-H2 boundary constant exists; 03_qc_report.py only has CDR_L1_MIN/MAX for
# light). Framework control positions below are chosen genuinely outside ANY
# CDR (not just CDR-H2) for the cleanest negative control: FR1 1-30, FR2
# 36-49, FR3 66-94 (POS_CUTOFF['HC']=92 excludes CDR3/FR4 already).
CDR_H2 = (50, 65)
FR_RANGES = [(11, 30), (36, 49), (66, 91)]  # >10 excludes N_TERMINAL_CUTOFF


def in_fr(pos_label):
    try:
        p = position_to_integer(pos_label)
    except (ValueError, IndexError):
        return False
    return any(lo <= p <= hi for lo, hi in FR_RANGES)


def add_has_col(df, pos_label, colname):
    df[colname] = df['mutations'].apply(lambda m: int(has_any_at_position(m, pos_label)))


def generic_2node_fit(pop, col_a, col_b, label_a, label_b):
    """Reuses fit_lcdr1_exact/cluster_bootstrap exactly as run_lcdr1_config
    does, but relabels arbitrary has_<X>/has_<Y> columns into the has_28/
    has_32 slots those functions hardcode (they are a position-agnostic
    2-node weighted Ising fit with load; the 28/32 labels are cosmetic).
    `pop` must already carry L/weight/cluster_id (from prepare_tier_pop or
    an equivalent manual setup).
    """
    # pop may already carry an (all-NaN, for HC rows) 'has_28'/'has_32' column
    # from load_oas_standardized_table's whole-table has_* construction (LC-
    # only columns computed across the full df before chain filtering) --
    # drop those first so the rename below can't collide and silently
    # produce a duplicate-named column (which turns `work['has_28']` into a
    # 2-column DataFrame instead of a Series).
    work = pop.drop(columns=[c for c in ('has_28', 'has_32') if c in pop.columns and c not in (col_a, col_b)])
    work = work.rename(columns={col_a: 'has_28', col_b: 'has_32'})
    x28, x32 = work['has_28'].to_numpy(), work['has_32'].to_numpy()
    L = work['L'].to_numpy()
    weights = work['weight'].to_numpy()
    n_weighted = float(weights.sum())
    cell_both = float(weights[(x28 == 1) & (x32 == 1)].sum())
    firth = cell_both < cfg.MIN_CELL
    exact = fit_lcdr1_exact(x28, x32, L, weights, firth)
    beta = exact['theta'][IDX_LCDR1_J]

    def boot_fit(sub):
        xa, xb = sub['has_28'].to_numpy(), sub['has_32'].to_numpy()
        Lb = sub['L'].to_numpy()
        wb = sub['weight'].to_numpy()
        cb = float(wb[(xa == 1) & (xb == 1)].sum())
        r = fit_lcdr1_exact(xa, xb, Lb, wb, firth=(cb < cfg.MIN_CELL))
        return {'J': r['theta'][IDX_LCDR1_J]}

    boot, n_failed = cluster_bootstrap(work, 'cluster_id', RNG, N_BOOT, boot_fit)
    ci = pct_ci(boot.get('J', np.array([]))) if len(boot.get('J', [])) else (np.nan, np.nan)
    return {
        'pos_a': label_a, 'pos_b': label_b, 'J': beta, 'ci_low': ci[0], 'ci_high': ci[1],
        'n_weighted': n_weighted, 'cell_both_weighted': cell_both, 'firth_applied': firth,
        'n_clusters': work['cluster_id'].nunique(),
    }


def main():
    cfg.ensure_dirs()
    print("=== loading OAS switched standardized table (same as the established fit) ===")
    df = load_oas_standardized_table('switched')

    # family-tier HC population, IDENTICAL to the one behind J_51_55=0.366,
    # J_51_58=0.577, J_55_58=0.473, K=-0.854 (re-verify, don't just assume).
    hc_pop = prepare_tier_pop(df, 'HC', 'IGHV3-', 'donor_clonotype', 'inverse_clone')
    print(f"HC family tier: n={len(hc_pop)}, n_clusters={hc_pop['cluster_id'].nunique()}")

    # sanity check: reproduce the established benchmark on this exact population
    from importlib import import_module  # noqa (keep flat imports style consistent)
    x51, x55, x58 = hc_pop['has_51'].to_numpy(), hc_pop['has_55'].to_numpy(), hc_pop['has_58'].to_numpy()
    L = hc_pop['L'].to_numpy()
    w = hc_pop['weight'].to_numpy()
    cell_both = float(w[(x51 == 1) & (x55 == 1) & (x58 == 1)].sum())
    bench = fit_hcdr2_exact(x51, x55, x58, L, w, firth=(cell_both < cfg.MIN_CELL))
    theta = bench['theta_sat']
    print(f"BENCHMARK REPRODUCTION CHECK: J_51_55={theta[IDX_J12]:.4f}, J_51_58={theta[IDX_J13]:.4f}, "
          f"J_55_58={theta[IDX_J23]:.4f}, K={theta[IDX_K]:.4f}  "
          f"(expect ~0.366 / 0.577 / 0.473 / -0.854)")

    # =========================================================== Arm B ====
    print("\n" + "=" * 70)
    print("ARM B: negative-control framework positions")

    # candidate FR positions actually present in the reference pos_cols
    ref_kabat = seqproc.load_germline_refs()
    all_pos_cols = ref_kabat['HC_pos_cols']
    candidates = [p for p in all_pos_cols if in_fr(p)]

    # count weighted mutation events per candidate position in hc_pop
    counts = []
    for pos in candidates:
        add_has_col(hc_pop, pos, '_tmp')
        n_events = int(hc_pop['_tmp'].sum())
        w_events = float(hc_pop.loc[hc_pop['_tmp'] == 1, 'weight'].sum())
        counts.append((pos, n_events, w_events))
    hc_pop.drop(columns=['_tmp'], inplace=True)
    counts_df = pd.DataFrame(counts, columns=['position', 'n_events', 'weighted_events'])
    counts_df = counts_df.sort_values('weighted_events', ascending=False)
    print("Top FR candidate positions by weighted mutation count:")
    print(counts_df.head(15).to_string(index=False))

    # pick 6 control positions spanning FR1/FR2/FR3, well-mutated (comparable
    # order of magnitude to the 51/55/58 all-three cell, which was ~1086
    # weighted) -- take top-weighted positions, at least one per FR region if
    # possible, for spread.
    chosen = []
    for lo, hi in FR_RANGES:
        region_df = counts_df[counts_df['position'].apply(
            lambda p: lo <= position_to_integer(p) <= hi)]
        if len(region_df):
            chosen.append(region_df.iloc[0]['position'])
    # fill up to 6 with the next best overall, avoiding duplicates
    for _, row in counts_df.iterrows():
        if len(chosen) >= 6:
            break
        if row['position'] not in chosen:
            chosen.append(row['position'])
    chosen = chosen[:6]
    print(f"\nChosen control positions: {chosen}")
    chosen_counts = counts_df[counts_df['position'].isin(chosen)]
    print(chosen_counts.to_string(index=False))

    for pos in chosen:
        add_has_col(hc_pop, pos, f'has_ctrl_{pos}')

    hcdr2_nodes = {'51': '51', '55': '55', '58': '58'}
    arm_b_rows = []
    out_b = cfg.QC / 'oas_arm_b_control_positions.tsv'
    import itertools
    pairs_to_run = [(f'has_ctrl_{a}', f'has_ctrl_{b}', f'ctrl{a}', f'ctrl{b}', 'control-control')
                     for a, b in itertools.combinations(chosen, 2)]
    pairs_to_run += [(f'has_ctrl_{ctrl}', f'has_{node}', f'ctrl{ctrl}', node, 'control-HCDR2')
                     for ctrl in chosen for node in ['51', '55', '58']]

    # PARALLELIZED: profiled a single real (non-buggy) 2-node bootstrap fit
    # on this exact population at ~0.42s/rep -> ~14 min/pair at N_BOOTSTRAP=
    # 2000 -> ~460 min serial for all 33 pairs (confirmed empirically this
    # session -- not a hang, just genuinely that much total compute: 33
    # pairs x 2000 reps is far more total bootstrap volume than any single
    # established Wu/Cao/OAS run needed). Each pair's fit is fully
    # independent, so farm them out across processes (18 cores available)
    # rather than cut N_BOOTSTRAP or the pair count, which would weaken the
    # comparison. Slim hc_pop to just the columns workers need before
    # pickling it once per worker (pool initializer), not once per task.
    import multiprocessing as mp

    slim_cols = ['cluster_id', 'weight', 'L', 'has_51', 'has_55', 'has_58'] + \
                [f'has_ctrl_{p}' for p in chosen]
    hc_pop_slim = hc_pop[slim_cols].copy()
    # _pool_init / _pool_task are module-level (defined near the top of this
    # file), not redefined here -- see the comment there for why.

    n_workers = min(len(pairs_to_run), mp.cpu_count())
    print(f"\nrunning {len(pairs_to_run)} pairs across {n_workers} worker processes "
          f"(N_BOOTSTRAP={N_BOOT} each, unreduced)...", flush=True)
    with mp.Pool(processes=n_workers, initializer=_pool_init, initargs=(hc_pop_slim,)) as pool:
        for i, r in enumerate(pool.imap_unordered(_pool_task, pairs_to_run), 1):
            arm_b_rows.append(r)
            print(f"  [{i}/{len(pairs_to_run)}] done: {r['pos_a']} x {r['pos_b']} "
                  f"J={r['J']:.4f}" if not np.isnan(r['J']) else
                  f"  [{i}/{len(pairs_to_run)}] FAILED: {r['pos_a']} x {r['pos_b']}: {r['error']}",
                  flush=True)
            # incremental write after every pair, so a kill/crash never loses
            # already-computed fits.
            pd.DataFrame(arm_b_rows).to_csv(out_b, sep='\t', index=False)

    arm_b_df = pd.DataFrame(arm_b_rows)
    arm_b_df.to_csv(out_b, sep='\t', index=False)
    print(f"\nwrote: {out_b} ({len(arm_b_df)} rows)")

    cc = arm_b_df[arm_b_df['pair_type'] == 'control-control']['J'].dropna()
    ch = arm_b_df[arm_b_df['pair_type'] == 'control-HCDR2']['J'].dropna()
    n_failed = arm_b_df['J'].isna().sum()
    if n_failed:
        print(f"\n({n_failed} of {len(arm_b_df)} pairs failed to fit and are excluded from the "
              f"median/IQR below -- see 'error' column in {out_b.name})")
    real = pd.Series([theta[IDX_J12], theta[IDX_J13], theta[IDX_J23]])
    print(f"\ncontrol-control J: median={cc.median():.3f}, IQR=[{cc.quantile(.25):.3f},{cc.quantile(.75):.3f}], n={len(cc)}")
    print(f"control-HCDR2  J: median={ch.median():.3f}, IQR=[{ch.quantile(.25):.3f},{ch.quantile(.75):.3f}], n={len(ch)}")
    print(f"real HCDR2 (51/55/58) J: median={real.median():.3f}, values={real.tolist()}")
    verdict_b = ("GENERIC CONFOUNDING -- control pairs sit in a similar range to the real HCDR2 Js"
                 if cc.median() > 0.15 else
                 "SPECIFIC -- control pairs are null/near-zero while HCDR2 stays elevated")
    print(f"VERDICT (Arm B): {verdict_b}")

    # =========================================================== Arm C ====
    print("\n" + "=" * 70)
    print("ARM C: specific-residue couplings (pre-specified Omi-32 residues only)")

    # C1: exact-residue nodes. "Exact Omi-32 residue" = mutant AA at that
    # Kabat position equals the Omi-32 target letter, regardless of this
    # read's own germline letter at that position (documented per directive --
    # other IGHV3-* genes may not have Wu's S55/Y58 germline letters).
    def has_exact_mutant(mutations_str, pos_label, target_aa):
        if not mutations_str:
            return 0
        for m in mutations_str.split(','):
            label = m[1:-1]
            if label.lower() == pos_label.lower() and m[-1] == target_aa:
                return 1
        return 0

    hc_pop['has_55G_exact'] = hc_pop['mutations'].apply(lambda m: has_exact_mutant(m, '55', 'G'))
    hc_pop['has_58F_exact'] = hc_pop['mutations'].apply(lambda m: has_exact_mutant(m, '58', 'F'))
    r_hc = generic_2node_fit(hc_pop, 'has_55G_exact', 'has_58F_exact', '55G', '58F')
    print(f"J(exact 55G, exact 58F): {r_hc['J']:.4f} [{r_hc['ci_low']:.4f},{r_hc['ci_high']:.4f}] "
          f"n_weighted={r_hc['n_weighted']:.1f}, cell={r_hc['cell_both_weighted']:.1f}, "
          f"firth={r_hc['firth_applied']}  (vs any-sub J_55_58=0.473)")

    lc_pop = prepare_tier_pop(df, 'LC', 'IGKV3-', 'donor_clonotype', 'inverse_clone', exclude_v28=True)
    print(f"LC family tier (v28-cleared): n={len(lc_pop)}, n_clusters={lc_pop['cluster_id'].nunique()}")
    lc_pop['has_28I_exact'] = lc_pop['mutations'].apply(lambda m: has_exact_mutant(m, '28', 'I'))
    lc_pop['has_32F_exact'] = lc_pop['mutations'].apply(lambda m: has_exact_mutant(m, '32', 'F'))
    r_lc = generic_2node_fit(lc_pop, 'has_28I_exact', 'has_32F_exact', '28I', '32F')
    print(f"J(exact 28I, exact 32F): {r_lc['J']:.4f} [{r_lc['ci_low']:.4f},{r_lc['ci_high']:.4f}] "
          f"n_weighted={r_lc['n_weighted']:.1f}, cell={r_lc['cell_both_weighted']:.1f}, "
          f"firth={r_lc['firth_applied']}  (vs any-sub J_28_32=0.351)")

    arm_c1_df = pd.DataFrame([
        {'chain': 'HC', 'exact_pair': 'S55G,Y58F', 'J_exact': r_hc['J'], 'ci_low': r_hc['ci_low'],
         'ci_high': r_hc['ci_high'], 'n_weighted': r_hc['n_weighted'], 'cell_n': r_hc['cell_both_weighted'],
         'firth_applied': r_hc['firth_applied'], 'J_any_substitution': theta[IDX_J23]},
        {'chain': 'LC', 'exact_pair': 'V28I,Y32F', 'J_exact': r_lc['J'], 'ci_low': r_lc['ci_low'],
         'ci_high': r_lc['ci_high'], 'n_weighted': r_lc['n_weighted'], 'cell_n': r_lc['cell_both_weighted'],
         'firth_applied': r_lc['firth_applied'], 'J_any_substitution': 0.3515},
    ])
    out_c1 = cfg.QC / 'oas_arm_c_exact_residue.tsv'
    arm_c1_df.to_csv(out_c1, sep='\t', index=False)
    print(f"wrote: {out_c1}")

    # C2: position-51 substitution spectrum conditioned on HCDR2 state
    def mutant_at(mutations_str, pos_label):
        if not mutations_str:
            return None
        for m in mutations_str.split(','):
            if m[1:-1].lower() == pos_label.lower():
                return m[-1]
        return None

    pop51 = hc_pop.copy()
    pop51['aa51'] = pop51['mutations'].apply(lambda m: mutant_at(m, '51'))
    has_51_sub = pop51['aa51'].notna()
    print(f"\nreads with any substitution at 51: {int(has_51_sub.sum())} / {len(pop51)}")
    sub51 = pop51[has_51_sub].copy()
    n55 = sub51['has_55']
    n58 = sub51['has_58']
    sub51['hcdr2_context'] = np.select(
        [(n55 == 0) & (n58 == 0), (n55 + n58) == 1, (n55 == 1) & (n58 == 1)],
        ['neither', 'one', 'both'], default='?')
    spectrum = sub51.groupby(['hcdr2_context', 'aa51']).size().rename('count').reset_index()
    spectrum_wide = spectrum.pivot(index='aa51', columns='hcdr2_context', values='count').fillna(0).astype(int)
    for col in ['neither', 'one', 'both']:
        if col not in spectrum_wide.columns:
            spectrum_wide[col] = 0
    spectrum_wide = spectrum_wide[['neither', 'one', 'both']]
    spectrum_wide['total'] = spectrum_wide.sum(axis=1)
    spectrum_wide = spectrum_wide.sort_values('total', ascending=False)
    print("\nPosition-51 substitution spectrum by HCDR2 context (counts):")
    print(spectrum_wide.to_string())
    out_c2 = cfg.QC / 'oas_arm_c_position51_spectrum.tsv'
    spectrum_wide.to_csv(out_c2, sep='\t')
    print(f"wrote: {out_c2}")

    aromatic_large = set('YFWH')
    for ctx in ['neither', 'one', 'both']:
        sub = sub51[sub51['hcdr2_context'] == ctx]
        if len(sub):
            frac_arom = sub['aa51'].isin(aromatic_large).mean()
            print(f"  context={ctx}: n={len(sub)}, fraction aromatic/large (Y/F/W/H) at 51={frac_arom:.3f}")

    # C3: I51Y as a bounded zero
    full_pop_both = df[(df['chain'] == 'HC') & (df['germline_gene'].str.startswith('IGHV3-'))].copy()
    print(f"\nI51Y bounded-zero population (switched+unswitched pooled, family tier): n={len(full_pop_both)}")
    broad_51Y = full_pop_both['mutations'].apply(lambda m: has_any_at_position(m, '51') and mutant_at(m, '51') == 'Y')
    narrow_I51Y = full_pop_both.apply(
        lambda r: any(mm[0] == 'I' and mm[1:-1].lower() == '51' and mm[-1] == 'Y'
                      for mm in (r['mutations'].split(',') if r['mutations'] else [])), axis=1)
    n_broad = int(broad_51Y.sum())
    n_narrow = int(narrow_I51Y.sum())
    n_total = len(full_pop_both)

    def clopper_pearson_upper(k, n, alpha=0.05):
        if k >= n:
            return 1.0
        return float(stats.beta.ppf(1 - alpha, k + 1, n - k))

    ub_broad = clopper_pearson_upper(n_broad, n_total)
    ub_narrow = clopper_pearson_upper(n_narrow, n_total)
    print(f"broad (any-germline ->Y at 51): count={n_broad}/{n_total}, 95% upper bound={ub_broad:.6f}")
    print(f"narrow (exact I51Y): count={n_narrow}/{n_total}, 95% upper bound={ub_narrow:.6f}")

    i51y_df = pd.DataFrame([
        {'definition': 'broad_any_to_Y_at_51', 'count': n_broad, 'n_total': n_total, 'upper_95ci': ub_broad},
        {'definition': 'narrow_exact_I51Y', 'count': n_narrow, 'n_total': n_total, 'upper_95ci': ub_narrow},
    ])
    out_c3 = cfg.QC / 'oas_arm_c_i51y_bound.tsv'
    i51y_df.to_csv(out_c3, sep='\t', index=False)
    print(f"wrote: {out_c3}")

    # ------------------------------------------------------------- summary --
    lines = ["# OAS validation arms B & C -- summary", "",
             f"Benchmark reproduction on this population: J_51_55={theta[IDX_J12]:.4f}, "
             f"J_51_58={theta[IDX_J13]:.4f}, J_55_58={theta[IDX_J23]:.4f}, K={theta[IDX_K]:.4f} "
             f"(established: 0.366/0.577/0.473/-0.854)", "",
             "## Arm B -- negative-control framework positions", "",
             f"Control positions chosen: {chosen}", "",
             f"- control-control J: median={cc.median():.3f}, IQR=[{cc.quantile(.25):.3f},{cc.quantile(.75):.3f}]",
             f"- control-HCDR2 J: median={ch.median():.3f}, IQR=[{ch.quantile(.25):.3f},{ch.quantile(.75):.3f}]",
             f"- real HCDR2 J (51/55/58): {real.tolist()}",
             f"- **VERDICT: {verdict_b}**", "",
             "## Arm C -- specific-residue couplings", "",
             f"- J(exact S55G, Y58F) = {r_hc['J']:.4f} [{r_hc['ci_low']:.4f},{r_hc['ci_high']:.4f}] "
             f"vs any-substitution J_55_58=0.473",
             f"- J(exact V28I, Y32F) = {r_lc['J']:.4f} [{r_lc['ci_low']:.4f},{r_lc['ci_high']:.4f}] "
             f"vs any-substitution J_28_32=0.351",
             f"- Position-51 spectrum: see {out_c2.name}",
             f"- I51Y bounded zero: broad count={n_broad}/{n_total} (95% UB={ub_broad:.2e}), "
             f"narrow exact-I51Y count={n_narrow}/{n_total} (95% UB={ub_narrow:.2e})", ""]
    summary_path = cfg.RESULT / 'SUMMARY_oas_validation_arms.md'
    # Arm A (a separate script) writes its own section to this same shared
    # file first; preserve it rather than clobbering with write_text (a prior
    # run of this script would have silently destroyed Arm A's section here
    # had it ever reached this line -- it crashed earlier, so Arm A's section
    # survived by accident, not by design; fixed properly now).
    existing = summary_path.read_text() if summary_path.exists() else ""
    if "## Arm B -- negative-control framework positions" in existing:
        # a previous B/C run already appended its section -- replace it
        # rather than duplicating, keeping only the Arm A prefix.
        existing = existing.split("## Arm B -- negative-control framework positions")[0].rstrip() + "\n\n"
    summary_path.write_text(existing + "\n".join(lines))
    print(f"\nwrote: {summary_path}")


if __name__ == "__main__":
    main()
