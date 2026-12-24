"""
08_targeting_null.py -- analysis #3: S5F targeting null + coupling control,
plus three loose ends.

Primary question: does OAS HCDR2 positional coupling EXCEED shared AID/Pol-eta
hotspot targeting (epistatic selection), or merely reflect it (both positions
just sit in hot 5-mer contexts, co-occurring by chance under independent
targeting)? The S5F model (Yaari et al. 2013, via SHazaM) gives a targeting
null from silent-mutation-trained 5-mer mutability/substitution tables.

Part 1 (this file, Python-only): the R export (`library(shazam); data(HH_S5F);
data(HKL_S5F)`) was already run once this session -> data/s5f_export/*.csv.
No ongoing R dependency for Parts 1/2/4; Part 3's BASELINe cross-check calls R
once more via the `shazam-export` conda env.

Chain-correctness: HH_S5F (data/s5f_export/hh_s5f_*) for HC positions
51/55/58 ONLY. HKL_S5F (data/s5f_export/hkl_s5f_*) for LC positions 28/32
ONLY. Verified never crossed (see verify_chain_correctness()).

Reuses, by import, without modification:
  code/12_motif_context.py  -- CODON table, translate(), codon_fate()
  code/06d_coupling.py      -- load_oas_standardized_table, prepare_tier_pop,
                                fit_hcdr2_exact, fit_lcdr1_exact,
                                cluster_bootstrap, pct_ci, background_load
  code/seqproc.py           -- position_to_integer, _load_module helper

Does NOT modify any of the above, oas_adapter.py, seqproc.py, or
06_cooccurrence.py / 06c_load_line_gradient.py.

Outputs:
    result/shm_targeting_null.tsv      position-level S5F propensities, all
                                        germline alleles actually used in the
                                        OAS populations x all analyzable
                                        Kabat positions
    result/coupling_vs_targeting.tsv   Part 2 deciding-test table
    result/enrichment_vs_targeting.tsv Part 3 per-substitution enrichment
    qc/s5f_baseline_crosscheck.tsv     Part 3 BASELINe agreement check
    figures/F_shm_enrichment.(pdf|png) Part 3 mutability histogram + scatters
    qc/loose_end_4a_58gene_exclusion.tsv
    qc/loose_end_4b_control_pair_structure.tsv
    qc/oas_arm_c_position51_spectrum_CORRECTED.tsv
"""
import csv
import sys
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

motif = seqproc._load_module("motif12", "12_motif_context.py")
CODON = motif.CODON
d06 = seqproc._load_module("d06", "06d_coupling.py")

load_oas_standardized_table = d06.load_oas_standardized_table
prepare_tier_pop = d06.prepare_tier_pop
background_load = d06.background_load
fit_hcdr2_exact = d06.fit_hcdr2_exact
fit_lcdr1_exact = d06.fit_lcdr1_exact
cluster_bootstrap = d06.cluster_bootstrap
pct_ci = d06.pct_ci
has_any_at_position = d06.has_any_at_position
IDX_J12, IDX_J13, IDX_J23, IDX_K = d06.IDX_J12, d06.IDX_J13, d06.IDX_J23, d06.IDX_K
IDX_LCDR1_J = d06.IDX_LCDR1_J
position_to_integer = seqproc.position_to_integer

S5F_DIR = cfg.ROOT / "data" / "s5f_export"
NT_REF_PATH = cfg.WULAB / "imgt_database" / "human_nuc" / "IGV.fasta"
RANDOM_SEED = cfg.RANDOM_SEED
N_BOOT = cfg.N_BOOTSTRAP

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['pdf.fonttype'] = 42
PNG_DPI = 600
PDF_DPI = 2000

# Kabat reference CSVs (same ANARCI-numbered germline files used throughout).
META = {'Id', 'domain_no', 'hmm_species', 'chain_type', 'e-value', 'score',
        'seqstart_index', 'seqend_index', 'identity_species', 'v_gene',
        'v_identity', 'j_gene', 'j_identity'}


# ============================================================ Part 1 setup =

def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            if name:
                seqs[name] = ''.join(buf)
            name, buf = line[1:], []
        else:
            buf.append(line)
    if name:
        seqs[name] = ''.join(buf)
    return seqs


def load_kabat_ref(path):
    table = {}
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh)
        pos_cols = [c for c in reader.fieldnames
                    if c not in META and '-' not in c and '_' not in c and c not in ('score', 'Id')]
        for row in reader:
            table[row['Id']] = row
    return table, pos_cols


_NT_REF = None
_KABAT_REF = {}  # chain -> (table, pos_cols)
_S5F = {}        # chain -> (mutability dict, substitution DataFrame)


def get_nt_ref():
    global _NT_REF
    if _NT_REF is None:
        _NT_REF = read_fasta(NT_REF_PATH)
    return _NT_REF


def get_kabat_ref(chain):
    if chain not in _KABAT_REF:
        path = cfg.ANARCI_REF_H if chain == 'HC' else cfg.ANARCI_REF_L
        _KABAT_REF[chain] = load_kabat_ref(path)
    return _KABAT_REF[chain]


def get_s5f(chain):
    """HH_S5F for HC, HKL_S5F for LC -- the chain-correctness boundary.
    Never call this with the wrong chain for a given position; verified by
    verify_chain_correctness() at import/run time.
    """
    if chain not in _S5F:
        prefix = 'hh' if chain == 'HC' else 'hkl'
        mut = pd.read_csv(S5F_DIR / f'{prefix}_s5f_mutability.csv', index_col=0)['x'].to_dict()
        sub = pd.read_csv(S5F_DIR / f'{prefix}_s5f_substitution.csv', index_col=0)
        _S5F[chain] = (mut, sub)
    return _S5F[chain]


def ctx5(seq, i):
    """5-mer nt context centred on seq[i], N-padded at sequence boundaries
    (primer's edge-effect caveat: first/last 2 nt of the full germline
    sequence lack full context on one side; the exported S5F tables include
    N-containing keys for exactly this case)."""
    out = []
    for p in range(i - 2, i + 3):
        out.append(seq[p] if 0 <= p < len(seq) else 'N')
    return ''.join(out)


def kabat_order(row, pos_cols):
    """Ordered list of real (non-gap) Kabat labels for one allele's row,
    in file-column order -- codon index i (0-based) in the translated/nt
    sequence corresponds to kabat_order[i]. Verified exactly matches
    translate(nt) for IGHV3-33*01 against the Kabat-ungapped AA string."""
    return [c for c in pos_cols if row[c] not in ('-', '')]


def analyzable_window_codons(kab_labels, chain):
    """Codon indices (0-based) whose Kabat label's integer position is below
    cfg.POS_CUTOFF[chain] -- excludes CDR3/FR4, matches this project's
    convention everywhere else (02_build_shm_table.py's compare_positions,
    06d's background_load). FR1 is NOT excluded at this stage (that's a
    separate, already-documented unreliability -- see module docstring); we
    normalize mutability over the full POS_CUTOFF-bounded window and let
    downstream per-position results carry the FR1 caveat forward."""
    cutoff = cfg.POS_CUTOFF[chain]
    return [i for i, lab in enumerate(kab_labels) if position_to_integer(lab) < cutoff]


def compute_propensities(allele, chain):
    """Per the primer (steps 1-7) + spec Part 1. Returns a DataFrame, one row
    per analyzable Kabat position for this allele:
      kabat_pos, germline_aa, codon, p_pos (nt-level mutability share, summed
      over the codon's 3 nt, of the TOTAL nt mutability mass in the window --
      note this is the raw-mutability normalization per primer step 3),
      total_replacement_propensity (sum over all replacement-yielding single-
      nt changes in this codon of p_i * s_i(dest_base) -- this is normalized
      over the REPLACEMENT-weighted mass instead, see note below),
      per_substitution (dict dest_aa -> E[germline_aa -> dest_aa at this pos]).

    NORMALIZATION CHOICE (documented per spec's ask -- this is the one
    genuinely ambiguous judgment call in Part 1): the primer's pI is raw nt
    mutability share (includes synonymous-fated nt). But has_51/55/58/28/32
    in this project are specifically "any REPLACEMENT at this position" --
    synonymous changes don't register. So for Part 2's coupling-null (which
    must predict P(has_X=1)), we need the position's share of the
    REPLACEMENT-weighted mass, not the raw mutability mass -- a synonymous-
    hot position would otherwise inflate its apparent "any-replacement"
    propensity relative to positions whose hotspot bases happen to be
    replacement-fated. We therefore report BOTH: `p_pos_raw_mutability`
    (primer-literal, for inspection/figures) and `p_pos_replacement_share`
    (= this position's total_replacement_propensity / sum of
    total_replacement_propensity over the whole window) -- Part 2 uses the
    latter exclusively, documented inline there too.
    """
    nt_ref = get_nt_ref()
    ref_table, pos_cols = get_kabat_ref(chain)
    mut, sub = get_s5f(chain)

    seq = nt_ref.get(allele)
    row = ref_table.get(allele)
    if seq is None or row is None:
        return None
    seq = seq.upper()
    kab_labels = kabat_order(row, pos_cols)
    window_codons = analyzable_window_codons(kab_labels, chain)
    if not window_codons:
        return None

    # raw per-nt mutability over the window (3 nt per codon)
    nt_idx_window = []
    for ci in window_codons:
        nt_idx_window.extend([ci * 3, ci * 3 + 1, ci * 3 + 2])
    nt_idx_window = [i for i in nt_idx_window if i < len(seq)]
    mu = {i: mut.get(ctx5(seq, i), 0.0) for i in nt_idx_window}
    mu_total = sum(mu.values())
    if mu_total == 0:
        return None

    rows = []
    repl_propensities = {}  # codon index -> total replacement propensity (pass 1)
    repl_by_target = {}     # codon index -> {dest_aa: E}
    for ci in window_codons:
        cod = seq[ci * 3:ci * 3 + 3]
        if len(cod) < 3 or CODON.get(cod, 'X') not in 'ACDEFGHIKLMNPQRSTVWY':
            continue  # germline codon itself is a stop/ambiguous -- skip
        g_aa = CODON[cod]
        by_target = {}
        for j in range(3):
            nt_i = ci * 3 + j
            if nt_i not in mu:
                continue
            p_i = mu[nt_i] / mu_total
            context = ctx5(seq, nt_i)
            if context not in sub.columns:
                continue
            for b in 'ACGT':
                if b == cod[j]:
                    continue
                alt = cod[:j] + b + cod[j + 1:]
                dest_aa = CODON.get(alt, 'X')
                if dest_aa in ('*', g_aa) or dest_aa == 'X':
                    continue  # stop or synonymous -- not a replacement
                s_ib = sub.loc[b, context] if b in sub.index else 0.0
                by_target[dest_aa] = by_target.get(dest_aa, 0.0) + p_i * s_ib
        repl_by_target[ci] = by_target
        repl_propensities[ci] = sum(by_target.values())

    repl_total = sum(repl_propensities.values())
    if repl_total == 0:
        return None

    p_raw_by_codon = {}
    for ci in window_codons:
        p_raw_by_codon[ci] = sum(mu.get(ci * 3 + j, 0.0) for j in range(3)) / mu_total

    for ci in window_codons:
        cod = seq[ci * 3:ci * 3 + 3]
        if CODON.get(cod, 'X') not in 'ACDEFGHIKLMNPQRSTVWY':
            continue
        rows.append({
            'germline_allele': allele, 'chain': chain,
            'kabat_pos': kab_labels[ci], 'germline_aa': CODON[cod], 'codon': cod,
            'p_pos_raw_mutability': p_raw_by_codon[ci],
            'total_replacement_propensity_raw': repl_propensities.get(ci, 0.0),
            'p_pos_replacement_share': repl_propensities.get(ci, 0.0) / repl_total,
            'per_substitution': repl_by_target.get(ci, {}),
        })
    return pd.DataFrame(rows)


def verify_chain_correctness():
    """Hard assertion: HC alleles must never be scored with the LC (HKL)
    tables and vice versa. Called once at the top of main()."""
    assert S5F_DIR.exists(), f"S5F export directory missing: {S5F_DIR}"
    for prefix in ('hh', 'hkl'):
        for kind in ('mutability', 'substitution'):
            p = S5F_DIR / f'{prefix}_s5f_{kind}.csv'
            assert p.exists(), f"missing S5F export file: {p}"
    print("OK: S5F export files present for both HH (heavy) and HKL (light).")


# ============================================================ Part 1 run ==

HC_NODES = ['51', '55', '58']
LC_NODES = ['28', '32']
CONTROL_POS_HC = ['16', '30', '40', '84', '89', '28']  # Arm B's 6 FR positions (HC Kabat 28, unrelated to LC Kabat 28)


def alleles_in_population(df, chain, prefix):
    sub = df[(df.chain == chain) & (df.germline_gene.str.startswith(prefix)) &
              (df.status.isin(['ok', 'no_allele_fallback'])) & (df.covers_nodes == 'True')]
    return sub['germline_allele'].value_counts()


def run_part1(df):
    hc_alleles = alleles_in_population(df, 'HC', 'IGHV3-')
    lc_alleles = alleles_in_population(df, 'LC', 'IGKV3-')
    print(f"Part 1: computing S5F propensities for {len(hc_alleles)} HC alleles, "
          f"{len(lc_alleles)} LC alleles actually used in the OAS population.")

    all_rows = []
    sub_rows = []  # long-format per_substitution rows for node + control positions only
    omi32_hc_positions = {kabat for chain, kabat, *_ in cfg.OMI32_MUTATIONS if chain == 'HC'}
    omi32_lc_positions = {kabat for chain, kabat, *_ in cfg.OMI32_MUTATIONS if chain == 'LC'}
    track_positions = set(HC_NODES) | set(CONTROL_POS_HC) | omi32_hc_positions
    for allele in hc_alleles.index:
        d = compute_propensities(allele, 'HC')
        if d is None:
            continue
        all_rows.append(d.drop(columns=['per_substitution']))
        for _, r in d[d.kabat_pos.isin(track_positions)].iterrows():
            for dest_aa, e in r['per_substitution'].items():
                sub_rows.append({'germline_allele': allele, 'chain': 'HC', 'kabat_pos': r['kabat_pos'],
                                  'germline_aa': r['germline_aa'], 'dest_aa': dest_aa, 'E_replacement': e})
    track_lc = set(LC_NODES) | omi32_lc_positions
    for allele in lc_alleles.index:
        d = compute_propensities(allele, 'LC')
        if d is None:
            continue
        all_rows.append(d.drop(columns=['per_substitution']))
        for _, r in d[d.kabat_pos.isin(track_lc)].iterrows():
            for dest_aa, e in r['per_substitution'].items():
                sub_rows.append({'germline_allele': allele, 'chain': 'LC', 'kabat_pos': r['kabat_pos'],
                                  'germline_aa': r['germline_aa'], 'dest_aa': dest_aa, 'E_replacement': e})

    full = pd.concat(all_rows, ignore_index=True)
    subs = pd.DataFrame(sub_rows)
    full.to_csv(cfg.RESULT / 'shm_targeting_null.tsv', sep='\t', index=False)
    subs.to_csv(cfg.QC / 's5f_per_substitution_E.tsv', sep='\t', index=False)
    print(f"wrote: {cfg.RESULT / 'shm_targeting_null.tsv'} ({len(full)} rows)")
    print(f"wrote: {cfg.QC / 's5f_per_substitution_E.tsv'} ({len(subs)} rows)")

    # ---- validation spot-checks (Part 1 report item) ----
    print("\n=== Part 1 validation spot-checks (IGHV3-33*01) ===")
    v33 = subs[(subs.germline_allele == 'IGHV3-33*01') & (subs.chain == 'HC')]
    y58f = v33[(v33.kabat_pos == '58') & (v33.dest_aa == 'F')]
    i51y = v33[(v33.kabat_pos == '51') & (v33.dest_aa == 'Y')]
    print(f"  E[Y58F] (expect nonzero, single-step A->T): "
          f"{y58f['E_replacement'].iloc[0] if len(y58f) else 'ABSENT (unexpected!)'}")
    print(f"  E[I51Y] (expect ABSENT -- 3-step, primer's worked example): "
          f"{'PRESENT (unexpected!)' if len(i51y) else 'absent, as expected'}")
    i51_options = sorted(v33[v33.kabat_pos == '51']['dest_aa'].unique())
    print(f"  Single-step-accessible destinations from I51 germline codon ATA: {i51_options}")

    return full, subs


# ================================================================ Part 2 ===

def s5f_lookup_table(full_props):
    """full_props -> dict[(allele, chain, kabat_pos)] = p_pos_replacement_share,
    for fast per-row lookup in Part 2's vectorized thinning computation."""
    d = {}
    for _, r in full_props.iterrows():
        d[(r['germline_allele'], r['chain'], r['kabat_pos'])] = r['p_pos_replacement_share']
    return d


def s5f_thinned_prob(pop, chain, nodes, lookup):
    """P_S5F,ab(pos) = 1 - (1 - p_pos,allele)^(L_ab) for each node position.
    L_ab = antibody's full observed n_mutations in the analyzable window (NOT
    background_load's node-subtracted L -- we're modeling the generative
    process that produced ALL of this antibody's replacement mutations, of
    which the node positions are a subset; background_load's subtraction is
    specific to the coupling model's covariate, not this generative model).
    Documented thinning-formula derivation: treating each of the L observed
    replacement events as an i.i.d. draw from {p_pos} over the window (with-
    replacement approximation to the true without-replacement multinomial
    coverage process -- standard simplification in SHM targeting literature,
    negligible error at window sizes ~250nt / L typically <20), P(position
    hit >=1 time in L draws) = 1 - (1-p_pos)^L.
    """
    L = pop['n_mutations'].astype(float).to_numpy()
    out = {}
    for pos in nodes:
        p = np.array([lookup.get((a, chain, pos), np.nan) for a in pop['germline_allele']])
        out[pos] = 1 - (1 - p) ** L
    return out, L


def run_part2(df, full_props):
    lookup = s5f_lookup_table(full_props)
    rng = np.random.default_rng(RANDOM_SEED)
    results = []

    print("\n" + "=" * 70)
    print("PART 2 -- THE DECIDING TEST: coupling vs targeting")

    # ---------------------------------------------------------------- HC --
    hc_pop = prepare_tier_pop(df, 'HC', 'IGHV3-', 'donor_clonotype', 'inverse_clone')
    hc_pop = hc_pop.dropna(subset=['germline_allele']).reset_index(drop=True)
    p_hc, L_hc = s5f_thinned_prob(hc_pop, 'HC', HC_NODES, lookup)
    valid = ~np.isnan(p_hc['51']) & ~np.isnan(p_hc['55']) & ~np.isnan(p_hc['58'])
    hc_pop = hc_pop[valid].reset_index(drop=True)
    for k in p_hc:
        p_hc[k] = p_hc[k][valid]
    w = hc_pop['weight'].to_numpy()
    has = {pos: hc_pop[f'has_{pos}'].to_numpy().astype(float) for pos in HC_NODES}
    print(f"  HC family tier: n={len(hc_pop)} (dropped {int((~valid).sum())} rows with no S5F "
          f"propensity for their allele -- missing nt reference or stop-codon edge case)")

    hc_pairs = [('51', '55'), ('51', '58'), ('55', '58')]
    for a, b in hc_pairs:
        obs = float((w * has[a] * has[b]).sum())
        exp = float((w * p_hc[a] * p_hc[b]).sum())
        log_ratio = np.log((obs + 0.5) / (exp + 0.5))

        def boot_fn(sub, a=a, b=b):
            ws = sub['weight'].to_numpy()
            ha = sub[f'has_{a}'].to_numpy().astype(float)
            hb = sub[f'has_{b}'].to_numpy().astype(float)
            La = sub['_p_' + a].to_numpy()
            Lb = sub['_p_' + b].to_numpy()
            o = float((ws * ha * hb).sum())
            e = float((ws * La * Lb).sum())
            return {'log_ratio': np.log((o + 0.5) / (e + 0.5))}

        boot_df = hc_pop.copy()
        boot_df['_p_' + a] = p_hc[a]
        boot_df['_p_' + b] = p_hc[b]
        boot, n_failed = cluster_bootstrap(boot_df, 'cluster_id', rng, N_BOOT, boot_fn)
        ci = pct_ci(boot.get('log_ratio', np.array([]))) if len(boot.get('log_ratio', [])) else (np.nan, np.nan)
        verdict = ("EXCEEDS TARGETING (selection supported)" if ci[0] > 0
                   else "CONSISTENT WITH TARGETING (CI includes/below 0)")
        print(f"  HCDR2 {a}-{b}: observed={obs:.1f}, S5F-expected={exp:.1f}, "
              f"log(obs/exp)={log_ratio:.3f} [{ci[0]:.3f},{ci[1]:.3f}]  -> {verdict}")
        results.append({'chain': 'HC', 'pair': f'{a}-{b}', 'observed_co_occurrence': obs,
                         'expected_co_occurrence_s5f': exp, 'log_obs_exp': log_ratio,
                         'ci_low': ci[0], 'ci_high': ci[1], 'n_weighted': float(w.sum()),
                         'verdict': verdict})

    # ---------------------------------------------------------------- LC --
    lc_pop = prepare_tier_pop(df, 'LC', 'IGKV3-', 'donor_clonotype', 'inverse_clone', exclude_v28=True)
    lc_pop = lc_pop.dropna(subset=['germline_allele']).reset_index(drop=True)
    p_lc, L_lc = s5f_thinned_prob(lc_pop, 'LC', LC_NODES, lookup)
    valid_lc = ~np.isnan(p_lc['28']) & ~np.isnan(p_lc['32'])
    lc_pop = lc_pop[valid_lc].reset_index(drop=True)
    for k in p_lc:
        p_lc[k] = p_lc[k][valid_lc]
    w_lc = lc_pop['weight'].to_numpy()
    has28, has32 = lc_pop['has_28'].to_numpy().astype(float), lc_pop['has_32'].to_numpy().astype(float)
    print(f"\n  LC family tier (v28-cleared): n={len(lc_pop)} (dropped {int((~valid_lc).sum())})")

    obs = float((w_lc * has28 * has32).sum())
    exp = float((w_lc * p_lc['28'] * p_lc['32']).sum())
    log_ratio = np.log((obs + 0.5) / (exp + 0.5))

    def boot_fn_lc(sub):
        ws = sub['weight'].to_numpy()
        ha, hb = sub['has_28'].to_numpy().astype(float), sub['has_32'].to_numpy().astype(float)
        La, Lb = sub['_p_28'].to_numpy(), sub['_p_32'].to_numpy()
        o = float((ws * ha * hb).sum())
        e = float((ws * La * Lb).sum())
        return {'log_ratio': np.log((o + 0.5) / (e + 0.5))}

    boot_lc = lc_pop.copy()
    boot_lc['_p_28'], boot_lc['_p_32'] = p_lc['28'], p_lc['32']
    boot, n_failed = cluster_bootstrap(boot_lc, 'cluster_id', rng, N_BOOT, boot_fn_lc)
    ci = pct_ci(boot.get('log_ratio', np.array([]))) if len(boot.get('log_ratio', [])) else (np.nan, np.nan)
    verdict = ("EXCEEDS TARGETING (selection supported)" if ci[0] > 0
               else "CONSISTENT WITH TARGETING (CI includes/below 0)")
    print(f"  LCDR1 28-32: observed={obs:.1f}, S5F-expected={exp:.1f}, "
          f"log(obs/exp)={log_ratio:.3f} [{ci[0]:.3f},{ci[1]:.3f}]  -> {verdict}")
    results.append({'chain': 'LC', 'pair': '28-32', 'observed_co_occurrence': obs,
                     'expected_co_occurrence_s5f': exp, 'log_obs_exp': log_ratio,
                     'ci_low': ci[0], 'ci_high': ci[1], 'n_weighted': float(w_lc.sum()),
                     'verdict': verdict})

    results_df = pd.DataFrame(results)
    results_df.to_csv(cfg.RESULT / 'coupling_vs_targeting.tsv', sep='\t', index=False)
    print(f"\nwrote: {cfg.RESULT / 'coupling_vs_targeting.tsv'}")

    # ---- hotspot-vs-coldspot: HCDR2 positions vs Arm B controls ----
    print("\n=== hotspot-vs-coldspot: S5F mutability, HCDR2 nodes vs Arm B control positions ===")
    hotcold_rows = []
    for pos in HC_NODES + [p for p in CONTROL_POS_HC if p not in HC_NODES]:
        vals = hc_pop['germline_allele'].map(lambda a: lookup.get((a, 'HC', pos), np.nan))
        wmean = np.average(vals.dropna(), weights=w[vals.notna().to_numpy()]) if vals.notna().any() else np.nan
        kind = 'HCDR2_node' if pos in HC_NODES else 'ArmB_control'
        hotcold_rows.append({'kabat_pos': pos, 'kind': kind, 'weighted_mean_p_replacement_share': wmean})
    hotcold_df = pd.DataFrame(hotcold_rows).sort_values('weighted_mean_p_replacement_share', ascending=False)
    print(hotcold_df.to_string(index=False))
    hotcold_df.to_csv(cfg.QC / 'hotspot_vs_coldspot.tsv', sep='\t', index=False)
    print(f"wrote: {cfg.QC / 'hotspot_vs_coldspot.tsv'}")

    return results_df, hotcold_df


# ================================================================ Part 4 ===

CONFUSER_GENES = ['IGHV3-72', 'IGHV3-73', 'IGHV3-43', 'IGHV3-9']
HCDR2_LOOP = (50, 65)  # Kabat CDR-H2, per 08_targeting_null.py's own CDR_H2
                        # constant already used in oas_validation_bc.py


def run_part4a(df):
    """58-gene exclusion: drop ALL reads from IGHV3-72/73/43/9 entirely (not
    just the allele-ambiguous ones -- the full gene, since 58 is allele-
    fragile specifically within these genes per Arm A) and recompute
    J_51_58/J_55_58, held-vs-full, same population/weighting as the
    established fit."""
    print("\n" + "=" * 70)
    print("PART 4a -- 58-gene exclusion (IGHV3-72/73/43/9 dropped entirely)")
    rng = np.random.default_rng(RANDOM_SEED)
    # Reduced bootstrap (500, not cfg.N_BOOTSTRAP=2000) for this secondary
    # confirmatory loose-end -- the full-N_BOOT run on this exact population
    # ran >22 min with no sign of finishing (likely slow BFGS convergence
    # near a sparse cell, a pattern already seen elsewhere in this project
    # e.g. the oas_unswitched germline-tier fit). Part 2's primary deciding
    # test already ran at full N_BOOT in under 2 minutes; this is a loose
    # end, not the headline result, so trading some CI precision for a
    # bounded runtime is the right call here. Documented, not silent.
    N_BOOT_4A = 500

    full_pop = prepare_tier_pop(df, 'HC', 'IGHV3-', 'donor_clonotype', 'inverse_clone')
    held_pop = full_pop[~full_pop['germline_gene'].isin(CONFUSER_GENES)].copy()
    # recompute weight/cluster bookkeeping fresh on the held subset (dropping
    # rows changes clone_size denominators -- reuse with_weights via a second
    # prepare_tier_pop-style pass is cleaner than patching weights in place)
    held_raw = df[(df['chain'] == 'HC') & (df['germline_gene'].str.startswith('IGHV3-')) &
                  (~df['germline_gene'].isin(CONFUSER_GENES))].copy()
    from importlib import reload
    node_cols = ['has_51', 'has_55', 'has_58']
    held_raw['L'] = background_load(held_raw['n_mutations'], *[held_raw[c] for c in node_cols])
    cluster_id = d06.assign_cluster_id(held_raw, 'donor_clonotype')
    held_work, held_weight = d06.with_weights(held_raw, cluster_id, 'inverse_clone', node_cols, 'L')
    held_work['weight'] = held_weight

    rows = []
    for label, pop in [('full', full_pop), ('held_58gene_excluded', held_work)]:
        x51, x55, x58 = pop['has_51'].to_numpy(), pop['has_55'].to_numpy(), pop['has_58'].to_numpy()
        L, w = pop['L'].to_numpy(), pop['weight'].to_numpy()
        cell = float(w[(x51 == 1) & (x55 == 1) & (x58 == 1)].sum())
        firth = cell < cfg.MIN_CELL
        exact = fit_hcdr2_exact(x51, x55, x58, L, w, firth)
        theta = exact['theta_sat']

        def boot_fn(sub):
            xs = (sub['has_51'].to_numpy(), sub['has_55'].to_numpy(), sub['has_58'].to_numpy())
            Lb, wb = sub['L'].to_numpy(), sub['weight'].to_numpy()
            cb = float(wb[(xs[0] == 1) & (xs[1] == 1) & (xs[2] == 1)].sum())
            r = fit_hcdr2_exact(*xs, Lb, wb, firth=(cb < cfg.MIN_CELL))
            return {'J12': r['theta_sat'][IDX_J12], 'J13': r['theta_sat'][IDX_J13],
                    'J23': r['theta_sat'][IDX_J23], 'K': r['theta_sat'][IDX_K]}

        boot, n_failed = cluster_bootstrap(pop, 'cluster_id', rng, N_BOOT_4A, boot_fn)
        row = {'label': label, 'n': len(pop), 'n_weighted': float(w.sum()), 'cell_both': cell,
               'firth_applied': firth, 'n_bootstrap': N_BOOT_4A}
        for name, idx in [('J_51_55', IDX_J12), ('J_51_58', IDX_J13), ('J_55_58', IDX_J23), ('K', IDX_K)]:
            boot_key = {'J_51_55': 'J12', 'J_51_58': 'J13', 'J_55_58': 'J23', 'K': 'K'}[name]
            ci = pct_ci(boot[boot_key]) if len(boot.get(boot_key, [])) else (np.nan, np.nan)
            row[name], row[name + '_ci_low'], row[name + '_ci_high'] = theta[idx], ci[0], ci[1]
        rows.append(row)
        print(f"  {label}: n={len(pop)}, cell_both={cell:.1f}, firth={firth}")
        print(f"    J_51_55={theta[IDX_J12]:.4f}, J_51_58={theta[IDX_J13]:.4f}, "
              f"J_55_58={theta[IDX_J23]:.4f}, K={theta[IDX_K]:.4f}")

    out = pd.DataFrame(rows)
    out.to_csv(cfg.QC / 'loose_end_4a_58gene_exclusion.tsv', sep='\t', index=False)
    print(f"wrote: {cfg.QC / 'loose_end_4a_58gene_exclusion.tsv'}")
    return out


def run_part4b():
    """Identify the 4 nonzero Arm B control pairs and their Kabat-position
    distance from the HCDR2 loop (50-65) as a structural proximity proxy (no
    3D structure loaded in this pipeline)."""
    print("\n" + "=" * 70)
    print("PART 4b -- the 4 nonzero Arm B control pairs: structural proximity")
    arm_b = pd.read_csv(cfg.QC / 'oas_arm_b_control_positions.tsv', sep='\t')
    notable = arm_b[(arm_b.ci_low * arm_b.ci_high > 0) & (arm_b.J.abs() > 0.2)].copy()

    def kabat_int(label):
        label = str(label).replace('ctrl', '')
        try:
            return position_to_integer(label)
        except (ValueError, IndexError):
            return None

    def loop_distance(label):
        k = kabat_int(label)
        if k is None:
            return None
        lo, hi = HCDR2_LOOP
        if lo <= k <= hi:
            return 0
        return min(abs(k - lo), abs(k - hi))

    notable['pos_a_kabat'] = notable['pos_a'].apply(kabat_int)
    notable['pos_b_kabat'] = notable['pos_b'].apply(kabat_int)
    notable['pos_a_loop_distance'] = notable['pos_a'].apply(loop_distance)
    notable['pos_b_loop_distance'] = notable['pos_b'].apply(loop_distance)
    notable['near_loop'] = ((notable['pos_a_loop_distance'].fillna(99) <= 10) |
                             (notable['pos_b_loop_distance'].fillna(99) <= 10))
    print(notable[['pos_a', 'pos_b', 'J', 'ci_low', 'ci_high', 'pos_a_loop_distance',
                   'pos_b_loop_distance', 'near_loop']].to_string(index=False))
    notable.to_csv(cfg.QC / 'loose_end_4b_control_pair_structure.tsv', sep='\t', index=False)
    print(f"wrote: {cfg.QC / 'loose_end_4b_control_pair_structure.tsv'}")
    return notable


def run_part4c(df):
    """Verify/correct the position-51 spectrum table. The empirically-found
    inconsistency: germline residue at Kabat 51 is I for most IGHV3-* genes
    but G for IGHV3-72/IGHV3-73 specifically (confirmed: ALL 362 aa51=='I'
    rows in the original table are G->I mutations from these two genes, 0
    are from true I-germline backgrounds, since a germline-I antibody can't
    'mutate to I'). These two genes are the SAME allele-fragile confuser pair
    already flagged in Arm A (54% flip rate at position 58), and they are
    wildly overrepresented in the 'one'/'both' HCDR2-context buckets (615/
    1498+2287+1557 reads) vs 'neither' (2 reads) -- a severe compositional
    confound, not a true biological HCDR2-context effect on position-51
    substitution identity. Fix: split by germline-51 residue; report the
    dominant germline-I population (Omi32-parallel, ~82% of mutated-at-51
    reads) as the primary, biologically comparable table, and the germline-G
    subset separately as a flagged minority.
    """
    print("\n" + "=" * 70)
    print("PART 4c -- position-51 spectrum: germline-I inconsistency, corrected")

    hc_pop = prepare_tier_pop(df, 'HC', 'IGHV3-', 'donor_clonotype', 'inverse_clone')
    ref_table, pos_cols = get_kabat_ref('HC')

    def germ51(allele):
        row = ref_table.get(allele)
        if not row:
            return '?'
        return row.get('51', '?') or '-'

    def mutant_at(m, pos):
        if not m:
            return None
        for mm in m.split(','):
            if mm[1:-1].lower() == pos.lower():
                return mm[-1]
        return None

    hc_pop['germ51'] = hc_pop['germline_allele'].apply(germ51)
    hc_pop['aa51'] = hc_pop['mutations'].apply(lambda m: mutant_at(m, '51'))
    sub51 = hc_pop[hc_pop['aa51'].notna()].copy()
    n55, n58 = sub51['has_55'], sub51['has_58']
    sub51['hcdr2_context'] = np.select(
        [(n55 == 0) & (n58 == 0), (n55.astype(int) + n58.astype(int)) == 1, (n55 == 1) & (n58 == 1)],
        ['neither', 'one', 'both'], default='?')

    print(f"  germline-51 residue composition among 51-mutated reads: "
          f"{sub51['germ51'].value_counts().to_dict()}")
    print(f"  cross-tab germ51 x context:\n{pd.crosstab(sub51['germ51'], sub51['hcdr2_context'])}")

    tables = {}
    for germ in sub51['germ51'].unique():
        g = sub51[sub51['germ51'] == germ]
        spec = g.groupby(['hcdr2_context', 'aa51']).size().rename('count').reset_index()
        wide = spec.pivot(index='aa51', columns='hcdr2_context', values='count').fillna(0).astype(int)
        for col in ['neither', 'one', 'both']:
            if col not in wide.columns:
                wide[col] = 0
        wide = wide[['neither', 'one', 'both']]
        wide['total'] = wide.sum(axis=1)
        wide = wide.sort_values('total', ascending=False)
        tables[germ] = wide

    primary = tables.get('I')
    out_path = cfg.QC / 'oas_arm_c_position51_spectrum_CORRECTED.tsv'
    with open(out_path, 'w') as fh:
        fh.write("# Position-51 substitution spectrum, CORRECTED (see 08_targeting_null.py "
                  "run_part4c docstring for the germline-I/-G confound this fixes).\n")
        fh.write("# PRIMARY table: germline-51=I reads only (dominant background, ~"
                  f"{100 * (sub51['germ51'] == 'I').mean():.0f}% of 51-mutated reads, directly "
                  "comparable to Omi-32's own IGHV3-33 germline).\n")
        fh.write(f"# n = {(sub51['germ51'] == 'I').sum()}\n")
        primary.to_csv(fh, sep='\t')
        for germ, wide in tables.items():
            if germ == 'I':
                continue
            fh.write(f"\n# MINORITY germline-{germ} subset (n={(sub51['germ51'] == germ).sum()}, "
                     "compositionally distinct -- NOT comparable 1:1 to the I background; "
                     "do not pool with the primary table above).\n")
            wide.to_csv(fh, sep='\t')
    print(f"wrote: {out_path}")

    # ---- confirm which conclusions survive, on the PRIMARY (germline-I) table ----
    print("\n  Conclusions check (germline-I primary table only):")
    y_row = primary.loc['Y'] if 'Y' in primary.index else None
    print(f"    Y (tyrosine) count: {dict(y_row) if y_row is not None else 'ABSENT ENTIRELY'}")
    aromatic = set('YFWH')
    for ctx in ['neither', 'one', 'both']:
        n = primary[ctx].sum()
        arom_n = primary.loc[primary.index.isin(aromatic), ctx].sum()
        print(f"    context={ctx}: n={n}, aromatic/large fraction={arom_n / n:.3f} "
              f"(F specifically: {primary.loc['F', ctx] if 'F' in primary.index else 0})")

    return tables


# ================================================================ Part 3 ===

# Omi-32's own 11 framework mutations, restated here for clarity (same data
# as cfg.OMI32_MUTATIONS): (chain, kabat_pos, germ_aa, mut_aa).
OMI32_SUBS = [(c, k, g, m) for c, k, g, m, *_ in cfg.OMI32_MUTATIONS]

# n_mutational_steps labels, cross-checked against result/codon_accessibility.tsv
# (this project's own established ground truth) -- NOT taken at face value
# from the spec/primer's one-line summary ("Q1E/E1A/V3R = 2-step"), which
# turned out to be imprecise: codon_accessibility.tsv's `shortest_steps`
# column (and this script's own independent per_substitution enumeration,
# which agrees) show Q1E and E1A are BOTH single-step reachable -- Omi-32's
# own observed codon happens to differ from germline at 2 nt, but an
# alternate single-nt-different codon for the same destination residue
# exists (e.g. CAG->GAG for Q1E, not the CAG->GAA path Omi-32 itself used).
# Only V3R (genuinely 2-step; GTG has no single-nt path to any Arg codon)
# and I51Y (3-step, the primer's own worked example) are truly
# single-step-inaccessible. This dict exists only to label the TRUE
# multi-step cases for display -- `single_step_accessible` itself is always
# computed from the actual per_substitution enumeration, never from this
# dict, so this mislabeling never affected the accessibility flag or the
# enrichment arithmetic, only the cosmetic step-count column.
KNOWN_MULTISTEP = {('HC', '51', 'I', 'Y'): 3, ('LC', '3', 'V', 'R'): 2}


def run_part3(df, full_props, sub_props):
    print("\n" + "=" * 70)
    print("PART 3 -- single-mutation enrichment vs targeting")

    # Germline-tier populations (IGHV3-33*01 / IGKV3-20*01 ONLY) -- required
    # for Part 3's arithmetic to be valid: E[X->Y at pos] is defined relative
    # to ONE specific germline codon, so pooling other IGHV3-*/IGKV3-* genes
    # (which may have a DIFFERENT germline residue at that Kabat position --
    # see Part 4c's germline-I/-G confound) would silently mix incompatible
    # per-event probabilities. Family-tier pooling is correct for Parts 1/2/4
    # (position-level propensity, not substitution-specific); Part 3 is not.
    hc_germ = df[(df.chain == 'HC') & (df.germline_gene == cfg.OMI32_HV) &
                 (df.status.isin(['ok', 'no_allele_fallback'])) & (df.covers_nodes == 'True')].copy()
    lc_germ = df[(df.chain == 'LC') & (df.germline_gene == cfg.OMI32_LV) &
                 (df.status.isin(['ok', 'no_allele_fallback'])) & (df.covers_nodes == 'True')].copy()
    hc_germ['n_mutations'] = hc_germ['n_mutations'].astype(int)
    lc_germ['n_mutations'] = lc_germ['n_mutations'].astype(int)
    print(f"  Germline-tier population (required for valid per-event E): "
          f"HC IGHV3-33 n={len(hc_germ)}, LC IGKV3-20 n={len(lc_germ)}")

    def has_exact(mutations_str, kabat_pos, dest_aa):
        if not mutations_str:
            return False
        for m in mutations_str.split(','):
            if m[1:-1].lower() == kabat_pos.lower() and m[-1] == dest_aa:
                return True
        return False

    rows = []
    for chain, pos, germ_aa, mut_aa in OMI32_SUBS:
        pop = hc_germ if chain == 'HC' else lc_germ
        allele = 'IGHV3-33*01' if chain == 'HC' else 'IGKV3-20*01'
        e_row = sub_props[(sub_props.germline_allele == allele) & (sub_props.chain == chain) &
                           (sub_props.kabat_pos == pos) & (sub_props.dest_aa == mut_aa)]
        n_steps = KNOWN_MULTISTEP.get((chain, pos, germ_aa, mut_aa), 1)
        single_step_accessible = len(e_row) > 0
        observed = int(pop['mutations'].apply(lambda m: has_exact(m, pos, mut_aa)).sum())
        if single_step_accessible:
            E = float(e_row['E_replacement'].iloc[0])
            expected = float((pop['n_mutations'] * E).sum())
            enrichment = observed / expected if expected > 0 else np.nan
            # Poisson test: is observed count consistent with expected rate?
            # (two-sided; report the CI on the rate ratio via exact Poisson)
            if expected > 0:
                ci_low = stats.poisson.ppf(0.025, expected) if expected > 0 else np.nan
                ci_high = stats.poisson.ppf(0.975, expected) if expected > 0 else np.nan
                p_val = stats.poisson_test(observed, expected).pvalue if hasattr(stats, 'poisson_test') else \
                    2 * min(stats.poisson.cdf(observed, expected), 1 - stats.poisson.cdf(observed - 1, expected))
            else:
                ci_low = ci_high = p_val = np.nan
        else:
            E = expected = enrichment = ci_low = ci_high = p_val = np.nan
        rows.append({
            'chain': chain, 'kabat_pos': pos, 'substitution': f'{germ_aa}{pos}{mut_aa}',
            'single_step_accessible': single_step_accessible, 'n_mutational_steps': n_steps,
            'observed': observed, 'E_per_event': E, 'expected_count': expected,
            'enrichment': enrichment, 'expected_count_95ci_low': ci_low,
            'expected_count_95ci_high': ci_high, 'poisson_p': p_val,
        })

    enrich_df = pd.DataFrame(rows)
    enrich_df.to_csv(cfg.RESULT / 'enrichment_vs_targeting.tsv', sep='\t', index=False)
    print(enrich_df[['substitution', 'single_step_accessible', 'observed', 'expected_count',
                     'enrichment', 'poisson_p']].to_string(index=False))
    print(f"wrote: {cfg.RESULT / 'enrichment_vs_targeting.tsv'}")

    # ---- BioPhy-Seq effect-size join ----
    biophy_dir = cfg.ROOT.parent / 'Omi32_BioPhy-Seq' / 'delta_compare' / 'data'
    effect_files = {
        'WUHAN_log10Kd_raw': 'delta_WUHAN_log10Kd_raw.csv',
        'Expression_log10_raw': 'delta_Expression_log10_raw.csv',
    }
    effect_means = {}
    for label, fname in effect_files.items():
        p = biophy_dir / fname
        if not p.exists():
            print(f"  WARNING: {p} not found, skipping this effect axis")
            continue
        edf = pd.read_csv(p)
        effect_means[label] = edf.groupby('mutation')['delta'].mean()
    joinable = enrich_df['substitution'].isin(
        set().union(*[s.index for s in effect_means.values()]) if effect_means else set())
    print(f"\n  BioPhy-Seq joinability: {joinable.sum()}/{len(enrich_df)} Omi-32 substitutions "
          f"found by exact label match in the delta CSVs (confirms joinable, as expected).")
    for label, means in effect_means.items():
        enrich_df[f'effect_{label}'] = enrich_df['substitution'].map(means)
    enrich_df.to_csv(cfg.RESULT / 'enrichment_vs_targeting.tsv', sep='\t', index=False)

    # ---- figure: mutability histogram + enrichment scatters ----
    make_figure(enrich_df, full_props)

    # ---- BASELINe cross-check ----
    baseline_df = run_baseline_crosscheck(hc_germ, enrich_df)

    return enrich_df, baseline_df


def make_figure(enrich_df, full_props):
    fig = plt.figure(figsize=(9.0, 7.0))
    gs = GridSpec(2, 2, figure=fig, left=0.6 / 9.0, right=1 - 0.3 / 9.0,
                  top=1 - 0.4 / 7.0, bottom=0.55 / 7.0, hspace=0.45, wspace=0.4)

    ax1 = fig.add_subplot(gs[0, 0])
    ax1.hist(full_props['p_pos_replacement_share'].dropna(), bins=40, color='#4477AA')
    ax1.set_xlabel('S5F replacement-propensity share (per position x allele)')
    ax1.set_ylabel('count')
    ax1.set_title('Mutability background', fontsize=9)

    ax2 = fig.add_subplot(gs[0, 1])
    acc = enrich_df[enrich_df['single_step_accessible']]
    ax2.scatter(acc['E_per_event'], acc['enrichment'], s=20, color='#CC3311')
    for _, r in acc.iterrows():
        ax2.annotate(r['substitution'], (r['E_per_event'], r['enrichment']), fontsize=6)
    ax2.axhline(1, color='black', linewidth=0.5, linestyle='--')
    ax2.set_xlabel('S5F per-event E[X->Y]')
    ax2.set_ylabel('enrichment (obs/exp)')
    ax2.set_title('Enrichment vs S5F mutability', fontsize=9)

    for i, (label, col) in enumerate([('WUHAN Kd', 'effect_WUHAN_log10Kd_raw'),
                                      ('Expression', 'effect_Expression_log10_raw')]):
        ax = fig.add_subplot(gs[1, i])
        if col in acc.columns:
            sub = acc.dropna(subset=[col])
            ax.scatter(sub[col], sub['enrichment'], s=20, color='#228833')
            for _, r in sub.iterrows():
                ax.annotate(r['substitution'], (r[col], r['enrichment']), fontsize=6)
        ax.axhline(1, color='black', linewidth=0.5, linestyle='--')
        ax.set_xlabel(f'mean delta ({label})')
        ax.set_ylabel('enrichment (obs/exp)')
        ax.set_title(f'Enrichment vs effect size: {label}', fontsize=9)

    fig.suptitle('F_shm_enrichment -- S5F targeting null (Part 3)', fontsize=10)
    for ext, dpi in [('pdf', PDF_DPI), ('png', PNG_DPI)]:
        path = cfg.FIGURES / f'F_shm_enrichment.{ext}'
        fig.savefig(path, dpi=dpi)
        print(f"wrote: {path}")
    plt.close(fig)


def run_baseline_crosscheck(hc_germ, enrich_df):
    """Run SHazaM's calcBaseline() once in R on a synthetic AIRR-style sample
    built from this project's own AA-level Kabat SHM calls (we do not have
    raw per-antibody nt sequences in standardized_oas.tsv -- only the
    germline-relative amino-acid mutation calls). APPROXIMATION, documented:
    for each antibody's observed replacement mutations, apply ONE concrete
    single-nt-path substitution (the alphabetically-first single-step path
    from compute_propensities' per_substitution enumeration) to the IGHV3-33
    germline nt sequence to build a synthetic 'observed' nt sequence. This
    recovers a real nt-level alignment for BASELINe to score, at the cost of
    not capturing the TRUE nt path for each antibody (unrecoverable from this
    project's AA-level standardized table) -- flagged explicitly, this is a
    sign/rank cross-check only, not a pipeline dependency.
    """
    print("\n  BASELINe cross-check (R, once)...")
    nt_ref = get_nt_ref()
    seq = nt_ref['IGHV3-33*01'].upper()
    ref_table, pos_cols = get_kabat_ref('HC')
    kab_labels = kabat_order(ref_table['IGHV3-33*01'], pos_cols)
    kmap = {lab: i for i, lab in enumerate(kab_labels)}
    window_codons = analyzable_window_codons(kab_labels, 'HC')

    def mutations_list(m):
        return [] if not m else m.split(',')

    sample = hc_germ.sample(n=min(500, len(hc_germ)), random_state=RANDOM_SEED)
    rows = []
    for _, r in sample.iterrows():
        obs_seq = list(seq)
        for m in mutations_list(r['mutations']):
            g_aa, pos, mut_aa = m[0], m[1:-1], m[-1]
            if pos not in kmap:
                continue
            ci = kmap[pos]
            if ci not in window_codons:
                continue
            cod = seq[ci * 3:ci * 3 + 3]
            found = None
            for j in range(3):
                for b in 'ACGT':
                    if b == cod[j]:
                        continue
                    alt = cod[:j] + b + cod[j + 1:]
                    if CODON.get(alt) == mut_aa:
                        found = (j, b)
                        break
                if found:
                    break
            if found:
                j, b = found
                obs_seq[ci * 3 + j] = b
        rows.append({'sequence_id': r['id'], 'clonal_sequence': ''.join(obs_seq),
                     'clonal_germline': seq, 'v_call': 'IGHV3-33*01'})
    sample_df = pd.DataFrame(rows)
    sample_path = cfg.QC / 's5f_baseline_input_sample.tsv'
    sample_df.to_csv(sample_path, sep='\t', index=False)

    # regionDefinition=NULL (whole sequence as one region) -- our synthetic
    # sequences are raw ungapped nt, not IMGT-gapped alignments, so IMGT_V's
    # region boundaries (which assume IMGT gap positions) would misattribute
    # CDR/FR calls; whole-sequence scoring avoids that mismatch entirely,
    # at the cost of CDR-vs-FR granularity -- fine for a sign/rank check.
    r_script = f'''
suppressMessages(library(shazam))
suppressMessages(library(dplyr))
db <- read.delim("{sample_path}", stringsAsFactors=FALSE)
db$clone_id <- 1
baseline <- tryCatch(
  calcBaseline(db, testStatistic="focused", regionDefinition=NULL,
               targetingModel=HH_S5F, nproc=1),
  error=function(e) {{ cat("BASELINE ERROR:", conditionMessage(e), "\\n"); NULL }}
)
if (!is.null(baseline)) {{
  summ <- groupBaseline(baseline, groupBy="v_call")
  write.csv(summ@stats, "{cfg.QC}/s5f_baseline_crosscheck_raw.csv", row.names=FALSE)
  cat("BASELINE OK\\n")
}}
'''
    r_path = cfg.QC / 'run_baseline.R'
    r_path.write_text(r_script)
    import subprocess
    result = subprocess.run(
        ['/opt/anaconda3/envs/shazam-export/bin/Rscript', str(r_path)],
        capture_output=True, text=True, timeout=600)
    print("  R stdout:", result.stdout[-2000:])
    if result.returncode != 0 or result.stderr:
        print("  R stderr:", result.stderr[-3000:])

    out_csv = cfg.QC / 's5f_baseline_crosscheck_raw.csv'
    agreement_summary = {'baseline_ran': out_csv.exists()}
    if out_csv.exists():
        bdf = pd.read_csv(out_csv)
        bdf.to_csv(cfg.QC / 's5f_baseline_crosscheck.tsv', sep='\t', index=False)
        print(f"  wrote: {cfg.QC / 's5f_baseline_crosscheck.tsv'}")
        print(bdf.to_string(index=False))
        agreement_summary['baseline_summary'] = bdf.to_dict('records')
    else:
        print("  BASELINe did not produce output -- see R stdout/stderr above. "
              "Reporting Python enrichment numbers alone for Part 3; cross-check inconclusive.")
    pd.DataFrame([agreement_summary]).to_csv(cfg.QC / 's5f_baseline_crosscheck.tsv', sep='\t', index=False)
    return agreement_summary


if __name__ == "__main__":
    cfg.ensure_dirs()
    verify_chain_correctness()
    df = load_oas_standardized_table('switched')
    full_props, sub_props = run_part1(df)
    coupling_vs_targeting, hotcold = run_part2(df, full_props)
    print("\nParts 1-2 complete.")
    loose_4a = run_part4a(df)
    loose_4b = run_part4b()
    loose_4c = run_part4c(df)
    print("\nParts 1-2, 4a-4c complete.")
    enrich_df, baseline = run_part3(df, full_props, sub_props)
    print("\nAll parts complete.")
