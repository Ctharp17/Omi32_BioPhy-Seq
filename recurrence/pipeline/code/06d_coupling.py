"""
06d_coupling.py

HCDR2 (3-node) / LCDR1 (2-node) Ising coupling model, load-adjusted, with
clonotype/donor correction. NOT USED IN THE FINAL ANALYSIS -- 
superseded by the simpler model in 06c_load_line_gradient.py. 
However, it is included here for completeness and future reference.
Generalizes 06c from the one-outcome (position
51) model to the symmetric coupling model: does carrying one HCDR2
substitution make a SECOND more likely, after controlling for background
mutation load, repertoire clonal structure, and donor non-independence.

Dataset-agnostic core (`fit_hcdr2_tier`, `fit_lcdr1_tier`, the weight-mode
machinery) consuming ONE standardized table.
This file also contains the WU ADAPTER -- the only adapter built so
far; Cao/OAS adapters depend on the separate seqproc module and are NOT
built here.

`has_any_at_position`, POS51/POS55/POS58, and `pct_ci` are imported
directly from 06c_load_line_gradient.py (not re-implemented), so position
calls and the percentile-CI convention are identical. Background load
generalizes 06c's L = n_mutations - (nodes in this model), clipped >= 0.
Does NOT modify 06_cooccurrence.py or 06c_load_line_gradient.py.

Exact (E) fit: the full 2^3 (HCDR2) / 2^2 (LCDR1) joint distribution is a
multinomial-logit-style model with linear-in-load fields h_i(L)=a_i+b_i*L
and fixed (load-independent) pairwise J_ij / three-way K terms -- fit by
direct weighted maximum likelihood (softmax over the 8/4 combinations),
not through statsmodels (no off-the-shelf model supports this constrained
parameterization). Implemented with an analytic gradient (standard
multinomial-logit score equation) for bootstrap-speed.

Pseudolikelihood (P) fit: node-wise weighted logistic regressions,
couplings = symmetrized cross-terms, exactly per spec Sec 2.

Firth note: true Firth bias-correction for this non-standard multinomial
parameterization would require re-deriving the IRLS/scoring update with a
Jeffreys-prior term (third-derivative machinery). Given the time budget,
this script uses the documented practical equivalent for saturated
categorical log-linear models -- augmenting the data with 8 (or 4)
synthetic pseudo-observations, one per combination of the binary nodes,
each weighted 0.5, at the population mean load -- whenever the all-three
(HCDR2) / co-mutated (LCDR1) weighted cell count falls below MIN_CELL. This
is the standard "add-half" Jeffreys correction for saturated contingency
tables, generalized to carry the linear-in-load fields unperturbed (the
augmentation sits at mean load, not at a specific antibody's load, so it
does not inject spurious load-dependence). Flagged explicitly wherever it
fires (`firth_applied` column) and the term is marked descriptive_only.

Inputs:
    result/shm_calls_full.tsv                      (from 02)
    wu-lab_ab-analysis/result/CDRH3_cluster.tsv     (Wu's own CDR-H3
                                                     clonotype assignment,
                                                     full-table, NOT the
                                                     1,292-ab gated subset)
    wu-lab_ab-analysis/data/SARS-CoV-2-Abs.xlsx     (J-gene/CDR3, for the
                                                     fallback clonotype calc
                                                     only -- unused for Wu,
                                                     see preview report)
    qc/v28i_inspection.tsv                          (from 03; position-28
                                                     alignment-shift QC)

Outputs:
    result/coupling_estimates.tsv       dataset x config x tier x chain x term
    result/coupling_threeway_test.tsv   HCDR2 pairwise-vs-saturated LRT
    qc/coupling_exact_vs_pseudo.tsv     E vs P per J_ij + pseudo asymmetry
    qc/clonotype_summary.tsv            clones per tier, size distribution
    figures/F_coupling_matrix.(pdf|png)
    figures/F_coupling_forest.(pdf|png)
    result/SUMMARY_06d.md
"""

import importlib.util
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from scipy.optimize import minimize

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from config_import import cfg

# --- reuse 06c's position-call logic / percentile-CI helper, byte-identically --
_spec06c = importlib.util.spec_from_file_location(
    "loadline06c", Path(__file__).resolve().parent / "06c_load_line_gradient.py")
ll06c = importlib.util.module_from_spec(_spec06c)
_spec06c.loader.exec_module(ll06c)
has_any_at_position = ll06c.has_any_at_position
POS51, POS55, POS58 = ll06c.POS51, ll06c.POS55, ll06c.POS58
pct_ci = ll06c.pct_ci

POS28, POS32 = '28', '32'

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['pdf.fonttype'] = 42
PNG_DPI = 600
PDF_DPI = 2000

TIERS = {
    'HC': [('germline', 'IGHV3-33'), ('family', 'IGHV3-')],
    'LC': [('germline', 'IGKV3-20'), ('family', 'IGKV3-')],
}

# HCDR2 combination order, fixed throughout: (x51, x55, x58)
HCDR2_COMBOS = list(itertools.product([0, 1], repeat=3))
# LCDR1 combination order: (x28, x32)
LCDR1_COMBOS = list(itertools.product([0, 1], repeat=2))


# ============================================================= Wu adapter =

def load_wu_standardized_table():
    """Builds the SPEC_06d Sec 1 standardized table for Wu: one row per
    antibody-chain, filtered exactly as 06c (natural-somatic,
    status ok/no_allele_fallback), with has_51/55/58 (HC rows) /
    has_28/32 (LC rows), n_mutations, donor, and a clonotype column.
    """
    calls = pd.read_csv(cfg.RESULT / 'shm_calls_full.tsv', sep='\t',
                         dtype=str, keep_default_na=False)
    calls['is_natural_somatic'] = calls['is_natural_somatic'] == 'True'
    df = calls[calls['is_natural_somatic'] &
               calls['status'].isin(['ok', 'no_allele_fallback'])].copy()
    df['n_mutations'] = df['n_mutations'].astype(int)

    is_hc = df['chain'] == 'HC'
    is_lc = df['chain'] == 'LC'
    df['has_51'] = np.where(is_hc, df['mutations'].apply(lambda m: has_any_at_position(m, POS51)), np.nan)
    df['has_55'] = np.where(is_hc, df['mutations'].apply(lambda m: has_any_at_position(m, POS55)), np.nan)
    df['has_58'] = np.where(is_hc, df['mutations'].apply(lambda m: has_any_at_position(m, POS58)), np.nan)
    df['has_28'] = np.where(is_lc, df['mutations'].apply(lambda m: has_any_at_position(m, POS28)), np.nan)
    df['has_32'] = np.where(is_lc, df['mutations'].apply(lambda m: has_any_at_position(m, POS32)), np.nan)

    # --- clonotype: Wu's own CDR-H3 clustering (found), fallback recomputed ---
    cluster = pd.read_csv(cfg.WULAB / 'result' / 'CDRH3_cluster.tsv', sep='\t', dtype=str)
    cluster_map = dict(zip(cluster['ID'], cluster['cluster']))
    df['clonotype'] = df['ID'].map(cluster_map)
    df['clonotype_source'] = np.where(df['clonotype'].notna(), 'wu_cdrh3cluster', None)

    missing_ids = df.loc[df['clonotype'].isna(), 'ID'].unique()
    if len(missing_ids):
        fallback_map = _recompute_clonotype_fallback(df, missing_ids)
        df.loc[df['clonotype'].isna(), 'clonotype'] = df.loc[df['clonotype'].isna(), 'ID'].map(fallback_map)
        df.loc[df['clonotype_source'].isna(), 'clonotype_source'] = 'recomputed_v_j_cdr3'

    # --- position-28 QC: exclude uncleared V28I/S29-shift calls (LC only) ---
    v28i_path = cfg.QC / 'v28i_inspection.tsv'
    uncleared_ids = set()
    if v28i_path.exists():
        v28i = pd.read_csv(v28i_path, sep='\t', dtype=str)
        ab = v28i[v28i['row_type'] == 'antibody']
        uncleared_ids = set(ab.loc[ab['pos29_differs_from_germline'] == 'True', 'ID'])
    df['v28_uncleared'] = is_lc & df['ID'].isin(uncleared_ids)

    return df, len(missing_ids), uncleared_ids


def _recompute_clonotype_fallback(df, missing_ids):
    """SPEC_06d Sec 7 fallback clonotype: V-gene + J-gene + same CDR3 length
    + >=CLONO_ID aa identity, within donor. Only triggers for antibodies
    absent from Wu's own CDR-H3 clustering (0 for Wu in practice -- see
    preview report -- but implemented for completeness / reuse by future
    adapters per the spec's dataset-agnostic design).
    """
    master = pd.read_excel(cfg.AB_TABLE)
    master['ID'] = master['Patient ID'].astype(str) + '|' + master['Name'].astype(str)
    jgene = {'HC': dict(zip(master['ID'], master['Heavy J Gene'])),
             'LC': dict(zip(master['ID'], master['Light J Gene']))}
    cdr3 = {'HC': dict(zip(master['ID'], master['CDRH3'])),
            'LC': dict(zip(master['ID'], master['CDRL3']))}

    fallback = {}
    sub = df[df['ID'].isin(missing_ids)]
    for (donor, chain, vgene), grp in sub.groupby(['donor', 'chain', 'germline_gene']):
        ids = grp['ID'].tolist()
        seqs = {ID: cdr3[chain].get(ID) for ID in ids}
        jg = {ID: jgene[chain].get(ID) for ID in ids}
        assigned = {}
        next_cid = 0
        for ID in ids:
            s = seqs.get(ID)
            if not isinstance(s, str) or not s:
                fallback[ID] = f"singleton_{ID}"
                continue
            found = None
            for cid, rep_id in assigned.items():
                rep_s = seqs[rep_id]
                if jg.get(ID) != jg.get(rep_id) or len(s) != len(rep_s):
                    continue
                ident = sum(a == b for a, b in zip(s, rep_s)) / len(s)
                if ident >= cfg.CLONO_ID:
                    found = cid
                    break
            if found is None:
                found = next_cid
                assigned[found] = ID
                next_cid += 1
            fallback[ID] = f"{donor}_{vgene}_fb{found}"
    return fallback


# ==================================================== weight-mode machinery =

def background_load(n_mutations, *has_cols):
    """Generalizes 06c's L = n_mutations - (this model's nodes), clipped>=0."""
    L = n_mutations.astype(float).copy()
    for col in has_cols:
        L = L - col.astype(float)
    return L.clip(lower=0)


def assign_cluster_id(df, mode):
    """'donor' / 'donor_clonotype' are the Wu modes (donor column required).
    'antibody_id' / 'clonotype' are the no-donor modes for datasets like Cao
    (cluster_id is clonotype alone or the
    antibody id itself when there's no donor to separate public clones).
    """
    if mode == 'donor':
        return df['donor'].astype(str)
    if mode == 'donor_clonotype':
        return df['donor'].astype(str) + '::' + df['clonotype'].astype(str)
    if mode == 'antibody_id':
        return df['id'].astype(str)
    if mode == 'clonotype':
        return df['clonotype'].astype(str)
    raise ValueError(mode)


def with_weights(df, cluster_id, weight_mode, node_cols, load_col):
    """Returns (work_df, weight_array) for 'raw'/'inverse_clone', or a
    COLLAPSED dataframe (one row per cluster) for 'collapse' (weight=1).
    clone_size is computed within `df` as given (i.e. AFTER tier filtering,
    per spec Sec 1).
    """
    df = df.copy()
    df['cluster_id'] = cluster_id.values
    clone_size = df.groupby('cluster_id')['cluster_id'].transform('size')
    df['clone_size'] = clone_size

    if weight_mode == 'raw':
        return df, np.ones(len(df))
    if weight_mode == 'inverse_clone':
        return df, (1.0 / clone_size).to_numpy()
    if weight_mode == 'collapse':
        return _collapse(df, node_cols, load_col), None
    raise ValueError(weight_mode)


def _collapse(df, node_cols, load_col):
    rows = []
    n_ties = 0
    for cid, grp in df.groupby('cluster_id'):
        row = {'cluster_id': cid, 'clone_size': len(grp), 'donor': grp['donor'].iloc[0]}
        for col in node_cols:
            frac = grp[col].astype(float).mean()
            if frac == 0.5:
                n_ties += 1
                row[col] = 0  # documented tie-break: default to 0 (germline)
            else:
                row[col] = int(frac > 0.5)
        row[load_col] = grp[load_col].astype(float).mean()
        rows.append(row)
    out = pd.DataFrame(rows)
    out.attrs['n_ties'] = n_ties
    return out


# ================================================= exact (E) multinomial fit =

def _phi_hcdr2(combos, L, include_K):
    """Feature tensor, shape (n, n_combos, D): [x1,x2,x3,x1L,x2L,x3L,x12,x13,x23,(x123)]."""
    n = len(L)
    D = 10 if include_K else 9
    out = np.zeros((n, len(combos), D))
    for ci, (x1, x2, x3) in enumerate(combos):
        out[:, ci, 0], out[:, ci, 1], out[:, ci, 2] = x1, x2, x3
        out[:, ci, 3], out[:, ci, 4], out[:, ci, 5] = x1 * L, x2 * L, x3 * L
        out[:, ci, 6], out[:, ci, 7], out[:, ci, 8] = x1 * x2, x1 * x3, x2 * x3
        if include_K:
            out[:, ci, 9] = x1 * x2 * x3
    return out


def _phi_lcdr1(combos, L):
    """Feature tensor for the 2-node model: [x1,x2,x1L,x2L,x12]."""
    n = len(L)
    out = np.zeros((n, len(combos), 5))
    for ci, (x1, x2) in enumerate(combos):
        out[:, ci, 0], out[:, ci, 1] = x1, x2
        out[:, ci, 2], out[:, ci, 3] = x1 * L, x2 * L
        out[:, ci, 4] = x1 * x2
    return out


def _combo_index(combos, tup):
    return combos.index(tup)


def _neg_loglik_grad(theta, Phi, obs_idx, weights):
    etas = Phi @ theta  # (n, n_combos)
    m = etas.max(axis=1, keepdims=True)
    exp_etas = np.exp(etas - m)
    Z = exp_etas.sum(axis=1, keepdims=True)
    logZ = np.log(Z).ravel() + m.ravel()
    obs_eta = etas[np.arange(len(obs_idx)), obs_idx]
    loglik = weights * (obs_eta - logZ)
    nll = -loglik.sum()
    probs = exp_etas / Z
    obs_phi = Phi[np.arange(len(obs_idx)), obs_idx, :]
    expected_phi = np.einsum('nc,ncd->nd', probs, Phi)
    grad = -(weights[:, None] * (obs_phi - expected_phi)).sum(axis=0)
    return nll, grad


def fit_exact(Phi, obs_idx, weights, theta0=None):
    D = Phi.shape[2]
    theta0 = np.zeros(D) if theta0 is None else theta0
    res = minimize(_neg_loglik_grad, theta0, args=(Phi, obs_idx, weights),
                    jac=True, method='BFGS')
    llf = -res.fun
    return res.x, llf, res.success


def augment_firth(x_arr_list, L, weights, mean_L, combos):
    """Practical Firth-equivalent: append one pseudo-observation per
    combination, weight 0.5, at mean load. See module docstring.
    """
    n_extra = len(combos)
    extra_L = np.full(n_extra, mean_L)
    extra_w = np.full(n_extra, 0.5)
    extra_xs = [np.array([c[i] for c in combos]) for i in range(len(combos[0]))]
    new_xs = [np.concatenate([x, ex]) for x, ex in zip(x_arr_list, extra_xs)]
    new_L = np.concatenate([L, extra_L])
    new_w = np.concatenate([weights, extra_w])
    return new_xs, new_L, new_w


# ============================================================= HCDR2 (HC) =

def fit_hcdr2_exact(x51, x55, x58, L, weights, firth):
    mean_L = np.average(L, weights=weights)
    if firth:
        (x51, x55, x58), L, weights = augment_firth([x51, x55, x58], L, weights, mean_L, HCDR2_COMBOS)
    obs_idx = np.array([_combo_index(HCDR2_COMBOS, (a, b, c))
                         for a, b, c in zip(x51.astype(int), x55.astype(int), x58.astype(int))])
    Phi_sat = _phi_hcdr2(HCDR2_COMBOS, L, include_K=True)
    Phi_pw = _phi_hcdr2(HCDR2_COMBOS, L, include_K=False)
    theta_sat, llf_sat, ok_sat = fit_exact(Phi_sat, obs_idx, weights)
    theta_pw, llf_pw, ok_pw = fit_exact(Phi_pw, obs_idx, weights)
    return {
        'theta_sat': theta_sat, 'llf_sat': llf_sat, 'converged_sat': ok_sat,
        'theta_pw': theta_pw, 'llf_pw': llf_pw, 'converged_pw': ok_pw,
    }
# theta layout (saturated): [a1,a2,a3,b1,b2,b3,J12,J13,J23,K]  (indices 0-9)
# theta layout (pairwise):  [a1,a2,a3,b1,b2,b3,J12,J13,J23]    (indices 0-8)
IDX_J12, IDX_J13, IDX_J23, IDX_K = 6, 7, 8, 9


def fit_hcdr2_pseudo(x51, x55, x58, L, weights):
    """3 node-wise weighted logistic regressions; couplings = symmetrized
    cross-terms. Returns raw directed betas (for the asymmetry diagnostic)
    and the symmetrized J_ij.
    """
    nodes = {'51': x51.astype(float), '55': x55.astype(float), '58': x58.astype(float)}
    names = ['51', '55', '58']
    beta = {}
    for target in names:
        others = [n for n in names if n != target]
        X = sm.add_constant(np.column_stack([nodes[others[0]], nodes[others[1]], L]), has_constant='add')
        m = sm.GLM(nodes[target], X, family=sm.families.Binomial(), freq_weights=weights).fit()
        beta[(target, others[0])] = m.params[1]
        beta[(target, others[1])] = m.params[2]
    J12 = 0.5 * (beta[('51', '55')] + beta[('55', '51')])
    J13 = 0.5 * (beta[('51', '58')] + beta[('58', '51')])
    J23 = 0.5 * (beta[('55', '58')] + beta[('58', '55')])
    asym = {
        'J12': abs(beta[('51', '55')] - beta[('55', '51')]),
        'J13': abs(beta[('51', '58')] - beta[('58', '51')]),
        'J23': abs(beta[('55', '58')] - beta[('58', '55')]),
    }
    return {'J12': J12, 'J13': J13, 'J23': J23, 'asymmetry': asym, 'directed_beta': beta}


# ============================================================= LCDR1 (LC) =

def fit_lcdr1_exact(x28, x32, L, weights, firth):
    mean_L = np.average(L, weights=weights)
    if firth:
        (x28, x32), L, weights = augment_firth([x28, x32], L, weights, mean_L, LCDR1_COMBOS)
    obs_idx = np.array([_combo_index(LCDR1_COMBOS, (a, b))
                         for a, b in zip(x28.astype(int), x32.astype(int))])
    Phi = _phi_lcdr1(LCDR1_COMBOS, L)
    theta, llf, ok = fit_exact(Phi, obs_idx, weights)
    return {'theta': theta, 'llf': llf, 'converged': ok}
# theta layout: [a28,a32,b28,b32,J2832] (index 4 = coupling)
IDX_LCDR1_J = 4


# =================================================== cluster bootstrap (CIs) =

def cluster_bootstrap(df, cluster_col, rng, n_boot, fit_fn):
    """Resamples whole cluster_id units with replacement; refits `fit_fn`
    on each resample. `fit_fn(sub_df) -> dict-of-floats`; returns a dict of
    arrays, one per key fit_fn returns.
    """
    clusters = df[cluster_col].unique()
    idx_by_cluster = {c: np.flatnonzero(df[cluster_col].to_numpy() == c) for c in clusters}
    collected = None
    n_failed = 0
    for _ in range(n_boot):
        sampled = rng.choice(clusters, size=len(clusters), replace=True)
        idx = np.concatenate([idx_by_cluster[c] for c in sampled])
        sub = df.iloc[idx]
        try:
            out = fit_fn(sub)
        except Exception:
            n_failed += 1
            continue
        if collected is None:
            collected = {k: [] for k in out}
        for k, v in out.items():
            collected[k].append(v)
    if collected is None:
        return {}, n_boot
    return {k: np.array(v) for k, v in collected.items()}, n_failed


# ===================================================== tier/config pipeline =

def run_hcdr2_config(pop, tier, config_name, weight_mode, rng):
    """pop: standardized table already filtered to HC rows + this tier.
    cluster_id/clone_size/weight already assigned by caller.
    """
    if weight_mode == 'collapse':
        work = pop  # already collapsed by caller
        x51, x55, x58 = work['has_51'].to_numpy(), work['has_55'].to_numpy(), work['has_58'].to_numpy()
        L = work['L'].to_numpy()
        weights = np.ones(len(work))
        cluster_col_vals = work['cluster_id'].to_numpy()
    else:
        work = pop
        x51, x55, x58 = work['has_51'].to_numpy(), work['has_55'].to_numpy(), work['has_58'].to_numpy()
        L = work['L'].to_numpy()
        weights = work['weight'].to_numpy()
        cluster_col_vals = work['cluster_id'].to_numpy()

    n_weighted = float(weights.sum())
    cell_both = float(weights[(x51 == 1) & (x55 == 1) & (x58 == 1)].sum())
    firth = cell_both < cfg.MIN_CELL

    exact = fit_hcdr2_exact(x51, x55, x58, L, weights, firth)
    pseudo = fit_hcdr2_pseudo(x51, x55, x58, L, weights)

    lrt_stat = 2 * (exact['llf_sat'] - exact['llf_pw'])
    lrt_p = stats.chi2.sf(lrt_stat, 1)

    work2 = work.copy()
    work2['cluster_id'] = cluster_col_vals

    def boot_fit(sub):
        xs = (sub['has_51'].to_numpy(), sub['has_55'].to_numpy(), sub['has_58'].to_numpy())
        Lb = sub['L'].to_numpy()
        wb = np.ones(len(sub)) if weight_mode == 'collapse' else sub['weight'].to_numpy()
        cb = float(wb[(xs[0] == 1) & (xs[1] == 1) & (xs[2] == 1)].sum())
        r = fit_hcdr2_exact(*xs, Lb, wb, firth=(cb < cfg.MIN_CELL))
        return {'J12': r['theta_sat'][IDX_J12], 'J13': r['theta_sat'][IDX_J13],
                'J23': r['theta_sat'][IDX_J23], 'K': r['theta_sat'][IDX_K]}

    boot, n_failed = cluster_bootstrap(work2, 'cluster_id', rng, cfg.N_BOOTSTRAP, boot_fit)

    return {
        'tier': tier, 'chain': 'HC', 'config': config_name, 'n_weighted': n_weighted,
        'cell_both_weighted': cell_both, 'firth_applied': firth,
        'descriptive_only': firth,
        'exact': exact, 'pseudo': pseudo, 'lrt_stat': lrt_stat, 'lrt_p': lrt_p,
        'boot': boot, 'boot_n_failed': n_failed,
        'n_clusters': work2['cluster_id'].nunique(),
    }


def run_lcdr1_config(pop, tier, config_name, weight_mode, rng):
    if weight_mode == 'collapse':
        work = pop
        x28, x32 = work['has_28'].to_numpy(), work['has_32'].to_numpy()
        L = work['L'].to_numpy()
        weights = np.ones(len(work))
    else:
        work = pop
        x28, x32 = work['has_28'].to_numpy(), work['has_32'].to_numpy()
        L = work['L'].to_numpy()
        weights = work['weight'].to_numpy()

    n_weighted = float(weights.sum())
    cell_both = float(weights[(x28 == 1) & (x32 == 1)].sum())
    firth = cell_both < cfg.MIN_CELL

    exact = fit_lcdr1_exact(x28, x32, L, weights, firth)

    # pseudolikelihood == exact for a 2-node model (both reduce to one
    # weighted logistic regression) -- fit once, report under both labels
    X = sm.add_constant(np.column_stack([x32.astype(float), L]), has_constant='add')
    m = sm.GLM(x28.astype(float), X, family=sm.families.Binomial(), freq_weights=weights).fit()
    pseudo_J = m.params[1]

    work2 = work.copy()

    def boot_fit(sub):
        xa, xb = sub['has_28'].to_numpy(), sub['has_32'].to_numpy()
        Lb = sub['L'].to_numpy()
        wb = np.ones(len(sub)) if weight_mode == 'collapse' else sub['weight'].to_numpy()
        cb = float(wb[(xa == 1) & (xb == 1)].sum())
        r = fit_lcdr1_exact(xa, xb, Lb, wb, firth=(cb < cfg.MIN_CELL))
        return {'J2832': r['theta'][IDX_LCDR1_J]}

    boot, n_failed = cluster_bootstrap(work2, 'cluster_id', rng, cfg.N_BOOTSTRAP, boot_fit)

    return {
        'tier': tier, 'chain': 'LC', 'config': config_name, 'n_weighted': n_weighted,
        'cell_both_weighted': cell_both, 'firth_applied': firth,
        'descriptive_only': firth,
        'exact': exact, 'pseudo_J': pseudo_J,
        'boot': boot, 'boot_n_failed': n_failed,
        'n_clusters': work2['cluster_id'].nunique(),
    }


# ================================================================== driver =

WU_CONFIGS = [
    ('Wu-donor', 'donor', 'raw'),
    ('Wu-clono_x_donor', 'donor_clonotype', 'inverse_clone'),
    ('Wu-clono_x_donor-collapse', 'donor_clonotype', 'collapse'),
]


def prepare_tier_pop(df, chain, tier_prefix, cluster_mode, weight_mode, exclude_v28=False):
    pop = df[(df['chain'] == chain) & (df['germline_gene'].str.startswith(tier_prefix))].copy()
    if exclude_v28:
        pop = pop[~pop['v28_uncleared']]
    node_cols = ['has_51', 'has_55', 'has_58'] if chain == 'HC' else ['has_28', 'has_32']
    pop['L'] = background_load(pop['n_mutations'], *[pop[c] for c in node_cols])
    cluster_id = assign_cluster_id(pop, cluster_mode)
    work, weight = with_weights(pop, cluster_id, weight_mode, node_cols, 'L')
    if weight_mode != 'collapse':
        work['weight'] = weight
    return work


def preview_report(df, n_fallback, uncleared_ids):
    print("=== PREVIEW: Wu clonotype source ===")
    src_counts = df.groupby('clonotype_source', dropna=False).size()
    print(src_counts.to_string())
    print(f"({n_fallback} antibody IDs absent from Wu's CDRH3_cluster.tsv "
          f"needed the recomputed V+J+CDR3 fallback)")
    print(f"\n{len(uncleared_ids)} antibodies excluded from LCDR1 (position-28 "
          f"alignment-shift signature per qc/v28i_inspection.tsv)")

    print("\n=== PREVIEW: clone-size distributions (donor x clonotype, family tier) ===")
    clonotype_rows = []
    for chain, prefix_list in [('HC', 'IGHV3-'), ('LC', 'IGKV3-')]:
        pop = df[(df['chain'] == chain) & (df['germline_gene'].str.startswith(prefix_list))].copy()
        if chain == 'LC':
            pop = pop[~pop['v28_uncleared']]
        cid = assign_cluster_id(pop, 'donor_clonotype')
        sizes = cid.value_counts()
        print(f"\n{chain} family: {len(pop)} antibodies, {cid.nunique()} donor x clonotype units")
        print(f"  size distribution: min={sizes.min()}, median={sizes.median():.0f}, "
              f"mean={sizes.mean():.2f}, max={sizes.max()}, "
              f"%singletons={100 * (sizes == 1).mean():.1f}%")
        clonotype_rows.append({'chain': chain, 'tier': 'family', 'n_antibodies': len(pop),
                                'n_clusters': cid.nunique(), 'min_size': int(sizes.min()),
                                'median_size': float(sizes.median()), 'mean_size': float(sizes.mean()),
                                'max_size': int(sizes.max()), 'pct_singletons': 100 * float((sizes == 1).mean())})

    print("\n=== PREVIEW: exact-vs-pseudolikelihood agreement (HCDR2, family tier, Wu-donor/raw) ===")
    pop = prepare_tier_pop(df, 'HC', 'IGHV3-', 'donor', 'raw')
    x51, x55, x58, L, w = (pop['has_51'].to_numpy(), pop['has_55'].to_numpy(),
                           pop['has_58'].to_numpy(), pop['L'].to_numpy(), pop['weight'].to_numpy())
    cell_both = float(w[(x51 == 1) & (x55 == 1) & (x58 == 1)].sum())
    exact = fit_hcdr2_exact(x51, x55, x58, L, w, firth=(cell_both < cfg.MIN_CELL))
    pseudo = fit_hcdr2_pseudo(x51, x55, x58, L, w)
    print(f"  weighted all-three cell n = {cell_both:.1f} (MIN_CELL={cfg.MIN_CELL}, "
          f"firth={'ON' if cell_both < cfg.MIN_CELL else 'off'})")
    for key, idx in [('J12 (51,55)', IDX_J12), ('J13 (51,58)', IDX_J13), ('J23 (55,58)', IDX_J23)]:
        e = exact['theta_sat'][idx]
        p = pseudo[key.split()[0]]
        print(f"  {key}: exact={e:.4f}, pseudo={p:.4f}, diff={abs(e - p):.4f}")
    print(f"  K (three-way): exact={exact['theta_sat'][IDX_K]:.4f} "
          f"(converged_sat={exact['converged_sat']}, converged_pw={exact['converged_pw']})")
    return pd.DataFrame(clonotype_rows)


def _merge_write(new_df, path, dataset_col, dataset_values):
    """Write new_df to path, replacing only rows whose dataset_col is in
    dataset_values (so re-running one dataset doesn't clobber another
    dataset's already-computed rows in the shared cross-dataset output
    files).
    """
    if path.exists():
        old_df = pd.read_csv(path, sep='\t')
        if dataset_col not in old_df.columns:
            # Pre-existing file predates this column (the original Wu-only
            # build) -- every row in it is implicitly Wu's.
            old_df[dataset_col] = 'wu'
        old_df = old_df[~old_df[dataset_col].isin(dataset_values)]
        combined = pd.concat([old_df, new_df], ignore_index=True)
    else:
        combined = new_df
    combined.to_csv(path, sep='\t', index=False)
    print(f"wrote: {path} ({len(combined)} rows total, {len(new_df)} from this run)")


def _emit_hcdr2_field_rows(estimate_rows, dataset, config, tier, res):
    """h_i(L) = a_i + b_i*L field terms, from
    the exact saturated fit's theta_sat layout [a1,a2,a3,b1,b2,b3,J12,J13,
    J23,K]. Point estimate only -- bootstrap in this module only collects
    J/K (per spec's explicit CI requirement, which names J_ij, not h_i);
    flagged as a known gap, not silently omitted.
    """
    theta = res['exact']['theta_sat']
    for i, pos in enumerate(('51', '55', '58')):
        estimate_rows.append({
            'dataset': dataset, 'config': config, 'tier': tier, 'chain': 'HC', 'term': f'h_{pos}',
            'estimator': 'E', 'estimate': theta[i], 'exp_estimate': float(np.exp(theta[i])),
            'boot_ci_low': np.nan, 'boot_ci_high': np.nan, 'weighted_n': res['n_weighted'],
            'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
            'descriptive_only': res['descriptive_only'],
        })
        estimate_rows.append({
            'dataset': dataset, 'config': config, 'tier': tier, 'chain': 'HC', 'term': f'h_{pos}_load',
            'estimator': 'E', 'estimate': theta[3 + i], 'exp_estimate': float(np.exp(theta[3 + i])),
            'boot_ci_low': np.nan, 'boot_ci_high': np.nan, 'weighted_n': res['n_weighted'],
            'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
            'descriptive_only': res['descriptive_only'],
        })


def _emit_lcdr1_field_rows(estimate_rows, dataset, config, tier, res):
    """theta layout [a28,a32,b28,b32,J2832]."""
    theta = res['exact']['theta']
    for i, pos in enumerate(('28', '32')):
        estimate_rows.append({
            'dataset': dataset, 'config': config, 'tier': tier, 'chain': 'LC', 'term': f'h_{pos}',
            'estimator': 'E', 'estimate': theta[i], 'exp_estimate': float(np.exp(theta[i])),
            'boot_ci_low': np.nan, 'boot_ci_high': np.nan, 'weighted_n': res['n_weighted'],
            'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
            'descriptive_only': res['descriptive_only'],
        })
        estimate_rows.append({
            'dataset': dataset, 'config': config, 'tier': tier, 'chain': 'LC', 'term': f'h_{pos}_load',
            'estimator': 'E', 'estimate': theta[2 + i], 'exp_estimate': float(np.exp(theta[2 + i])),
            'boot_ci_low': np.nan, 'boot_ci_high': np.nan, 'weighted_n': res['n_weighted'],
            'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
            'descriptive_only': res['descriptive_only'],
        })


def run_wu():
    cfg.ensure_dirs()
    rng = np.random.default_rng(cfg.RANDOM_SEED)

    df, n_fallback, uncleared_ids = load_wu_standardized_table()
    clonotype_summary = preview_report(df, n_fallback, uncleared_ids)
    clonotype_summary.to_csv(cfg.QC / 'clonotype_summary.tsv', sep='\t', index=False)
    print(f"\nwrote: {cfg.QC / 'clonotype_summary.tsv'}")

    estimate_rows = []
    threeway_rows = []
    exact_vs_pseudo_rows = []
    hcdr2_results = {}  # (tier, config) -> result dict, for the 06c sanity check + figures
    lcdr1_results = {}

    print("\n" + "=" * 70)
    print("FULL RUN: HCDR2 (HC)")
    for tier, prefix in TIERS['HC']:
        for config_name, cluster_mode, weight_mode in WU_CONFIGS:
            pop = prepare_tier_pop(df, 'HC', prefix, cluster_mode, weight_mode)
            print(f"\n--- HCDR2 {tier} / {config_name} --- n={len(pop)}, "
                  f"n_clusters={pop['cluster_id'].nunique() if 'cluster_id' in pop else pop.get('cluster_id', pd.Series()).nunique()}")
            res = run_hcdr2_config(pop, tier, config_name, weight_mode, rng)
            hcdr2_results[(tier, config_name)] = res
            print(f"  weighted n={res['n_weighted']:.1f}, all-three cell={res['cell_both_weighted']:.1f}, "
                  f"firth={res['firth_applied']}")
            print(f"  exact (saturated): J12={res['exact']['theta_sat'][IDX_J12]:.4f}, "
                  f"J13={res['exact']['theta_sat'][IDX_J13]:.4f}, J23={res['exact']['theta_sat'][IDX_J23]:.4f}, "
                  f"K={res['exact']['theta_sat'][IDX_K]:.4f}")
            print(f"  pairwise-vs-saturated LRT: stat={res['lrt_stat']:.3f}, df=1, p={res['lrt_p']:.4g}")
            print(f"  pseudo: J12={res['pseudo']['J12']:.4f}, J13={res['pseudo']['J13']:.4f}, "
                  f"J23={res['pseudo']['J23']:.4f} (asymmetry={res['pseudo']['asymmetry']})")

            for label, idx in [('J_51_55', IDX_J12), ('J_51_58', IDX_J13), ('J_55_58', IDX_J23), ('K', IDX_K)]:
                beta = res['exact']['theta_sat'][idx]
                boot_vals = res['boot'].get(label.replace('J_51_55', 'J12').replace('J_51_58', 'J13')
                                             .replace('J_55_58', 'J23').replace('K', 'K'), np.array([]))
                ci = pct_ci(boot_vals) if len(boot_vals) else (np.nan, np.nan)
                estimate_rows.append({
                    'dataset': 'wu', 'config': config_name, 'tier': tier, 'chain': 'HC', 'term': label,
                    'estimator': 'E', 'estimate': beta, 'exp_estimate': float(np.exp(beta)),
                    'boot_ci_low': ci[0], 'boot_ci_high': ci[1], 'weighted_n': res['n_weighted'],
                    'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
                    'descriptive_only': res['descriptive_only'],
                })
            for label, key in [('J_51_55', 'J12'), ('J_51_58', 'J13'), ('J_55_58', 'J23')]:
                beta = res['pseudo'][key]
                estimate_rows.append({
                    'dataset': 'wu', 'config': config_name, 'tier': tier, 'chain': 'HC', 'term': label,
                    'estimator': 'P', 'estimate': beta, 'exp_estimate': float(np.exp(beta)),
                    'boot_ci_low': np.nan, 'boot_ci_high': np.nan, 'weighted_n': res['n_weighted'],
                    'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
                    'descriptive_only': res['descriptive_only'],
                })
                exact_vs_pseudo_rows.append({
                    'tier': tier, 'config': config_name, 'term': key,
                    'exact': res['exact']['theta_sat'][{'J12': IDX_J12, 'J13': IDX_J13, 'J23': IDX_J23}[key]],
                    'pseudo': beta, 'pseudo_asymmetry': res['pseudo']['asymmetry'][key],
                })
            _emit_hcdr2_field_rows(estimate_rows, 'wu', config_name, tier, res)
            threeway_rows.append({
                'dataset': 'wu', 'config': config_name, 'tier': tier,
                'lrt_stat': res['lrt_stat'], 'df': 1, 'lrt_p': res['lrt_p'],
                'K': res['exact']['theta_sat'][IDX_K],
                'K_boot_ci_low': pct_ci(res['boot'].get('K', np.array([])))[0] if len(res['boot'].get('K', [])) else np.nan,
                'K_boot_ci_high': pct_ci(res['boot'].get('K', np.array([])))[1] if len(res['boot'].get('K', [])) else np.nan,
                'descriptive_only': res['descriptive_only'],
            })

    print("\n" + "=" * 70)
    print("FULL RUN: LCDR1 (LC)")
    for tier, prefix in TIERS['LC']:
        for config_name, cluster_mode, weight_mode in WU_CONFIGS:
            pop = prepare_tier_pop(df, 'LC', prefix, cluster_mode, weight_mode, exclude_v28=True)
            print(f"\n--- LCDR1 {tier} / {config_name} --- n={len(pop)}")
            res = run_lcdr1_config(pop, tier, config_name, weight_mode, rng)
            lcdr1_results[(tier, config_name)] = res
            beta = res['exact']['theta'][IDX_LCDR1_J]
            boot_vals = res['boot'].get('J2832', np.array([]))
            ci = pct_ci(boot_vals) if len(boot_vals) else (np.nan, np.nan)
            print(f"  weighted n={res['n_weighted']:.1f}, co-mutated cell={res['cell_both_weighted']:.1f}, "
                  f"firth={res['firth_applied']}")
            print(f"  J_28_32: exact={beta:.4f} [{ci[0]:.4f}, {ci[1]:.4f}], pseudo(=exact for k=2)={res['pseudo_J']:.4f}")
            estimate_rows.append({
                'dataset': 'wu', 'config': config_name, 'tier': tier, 'chain': 'LC', 'term': 'J_28_32',
                'estimator': 'E', 'estimate': beta, 'exp_estimate': float(np.exp(beta)),
                'boot_ci_low': ci[0], 'boot_ci_high': ci[1], 'weighted_n': res['n_weighted'],
                'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
                'descriptive_only': res['descriptive_only'],
            })
            exact_vs_pseudo_rows.append({'tier': tier, 'config': config_name, 'term': 'J2832',
                                          'exact': beta, 'pseudo': res['pseudo_J'], 'pseudo_asymmetry': 0.0})
            _emit_lcdr1_field_rows(estimate_rows, 'wu', config_name, tier, res)

    estimates_df = pd.DataFrame(estimate_rows)
    _merge_write(estimates_df, cfg.RESULT / 'coupling_estimates.tsv', 'dataset', ['wu'])

    threeway_df = pd.DataFrame(threeway_rows)
    _merge_write(threeway_df, cfg.RESULT / 'coupling_threeway_test.tsv', 'dataset', ['wu'])

    exact_vs_pseudo_df = pd.DataFrame(exact_vs_pseudo_rows)
    exact_vs_pseudo_df.to_csv(cfg.QC / 'coupling_exact_vs_pseudo.tsv', sep='\t', index=False)
    print(f"wrote: {cfg.QC / 'coupling_exact_vs_pseudo.tsv'}")

    # ---------------------------------------------------- Sec 9 validation --
    print("\n" + "=" * 70)
    print("=== VALIDATION (SPEC Sec 9) ===")
    ref = hcdr2_results[('family', 'Wu-donor')]
    j12 = ref['exact']['theta_sat'][IDX_J12]
    j13 = ref['exact']['theta_sat'][IDX_J13]
    j23 = ref['exact']['theta_sat'][IDX_J23]
    print(f"1. 06c consistency (family, Wu-donor/raw): J_51_55={j12:.4f}, J_51_58={j13:.4f} "
          f"(expect ~0, matching 06c's null on position 51), J_55_58={j23:.4f} (may be >0)")
    print(f"   06c family-tier adjusted OR(both vs neither)=1.24, interaction p=0.0028 (no load-growth) "
          f"-- consistent direction check only, not a numeric identity (different model form).")

    print("2. exact-vs-pseudolikelihood agreement (k=3, family, Wu-donor):")
    for label, idx, key in [('J_51_55', IDX_J12, 'J12'), ('J_51_58', IDX_J13, 'J13'), ('J_55_58', IDX_J23, 'J23')]:
        e, p = ref['exact']['theta_sat'][idx], ref['pseudo'][key]
        flag = "OK" if abs(e - p) < 0.5 else "**MISMATCH**"
        print(f"   {label}: exact={e:.4f}, pseudo={p:.4f}, |diff|={abs(e - p):.4f}  [{flag}]")

    print("3. raw -> inverse_clone movement per coupling (family tier):")
    raw = hcdr2_results[('family', 'Wu-donor')]
    clono = hcdr2_results[('family', 'Wu-clono_x_donor')]
    for label, idx in [('J_51_55', IDX_J12), ('J_51_58', IDX_J13), ('J_55_58', IDX_J23), ('K', IDX_K)]:
        r, c = raw['exact']['theta_sat'][idx], clono['exact']['theta_sat'][idx]
        print(f"   {label}: raw={r:.4f} -> inverse_clone={c:.4f}  (move={c - r:+.4f})")

    print("4. weighted cell counts reconcile to tier population (sum of weights == n antibodies for raw/E):")
    pop_check = prepare_tier_pop(df, 'HC', 'IGHV3-', 'donor', 'raw')
    assert abs(pop_check['weight'].sum() - len(pop_check)) < 1e-6, "raw weights should sum to n"
    pop_check2 = prepare_tier_pop(df, 'HC', 'IGHV3-', 'donor_clonotype', 'inverse_clone')
    n_clusters_check = pop_check2['cluster_id'].nunique()
    assert abs(pop_check2['weight'].sum() - n_clusters_check) < 1e-6, \
        "inverse_clone weights should sum to n_clusters"
    print(f"   OK: raw weights sum to n={len(pop_check)}; "
          f"inverse_clone weights sum to n_clusters={n_clusters_check}")

    print("5. Firth engaged wherever a cell weighted-count < MIN_CELL:")
    for (tier, config), res in {**hcdr2_results}.items():
        if res['firth_applied']:
            print(f"   HCDR2 {tier}/{config}: all-three cell={res['cell_both_weighted']:.1f} "
                  f"< MIN_CELL={cfg.MIN_CELL} -> firth ON, descriptive_only")
    for (tier, config), res in lcdr1_results.items():
        if res['firth_applied']:
            print(f"   LCDR1 {tier}/{config}: co-mutated cell={res['cell_both_weighted']:.1f} "
                  f"< MIN_CELL={cfg.MIN_CELL} -> firth ON, descriptive_only")

    make_figures(estimates_df)
    write_summary(hcdr2_results, lcdr1_results)


# ============================================================= Cao adapter =
# No donor column -- cluster_id is clonotype
# (CDR3-alone) or the antibody id itself. Clonotype computed independently
# per chain (SPEC Sec 7: V+J+CDR3-length+>=CLONO_ID aa identity), same rule
# `_recompute_clonotype_fallback` already uses for Wu's fallback path, minus
# the donor grouping (Cao has none). There is no Wu-style v28i_inspection.tsv
# for Cao -- the position-28 alignment-shift QC has not been built for this
# dataset, so LCDR1 here does NOT exclude any v28-uncleared antibodies. This
# is a flagged gap, not a silent omission (see Checkpoint 2 report).

CAO_CONFIGS = [
    ('Cao-none', 'antibody_id', 'raw'),
    ('Cao-clono', 'clonotype', 'inverse_clone'),
]


def _compute_clonotype_no_donor(df):
    """df: one row per (id, chain), columns id/chain/germline_gene/
    v_gene_raw/j_gene_raw/cdr3_aa. Returns a Series of clonotype labels,
    aligned to df.index, computed independently within each chain.
    """
    clonotype = pd.Series(index=df.index, dtype=object)
    for chain, grp in df.groupby('chain'):
        for vgene, vgrp in grp.groupby('germline_gene'):
            ids = vgrp.index.tolist()
            assigned = {}  # cluster_id -> representative row index
            next_cid = 0
            for idx in ids:
                s = vgrp.at[idx, 'cdr3_aa']
                jg = vgrp.at[idx, 'j_gene_raw']
                if not isinstance(s, str) or not s:
                    clonotype.at[idx] = f"{chain}_{vgene}_singleton_{idx}"
                    continue
                found = None
                for cid, rep_idx in assigned.items():
                    rep_s = vgrp.at[rep_idx, 'cdr3_aa']
                    if jg != vgrp.at[rep_idx, 'j_gene_raw'] or len(s) != len(rep_s):
                        continue
                    ident = sum(a == b for a, b in zip(s, rep_s)) / len(s)
                    if ident >= cfg.CLONO_ID:
                        found = cid
                        break
                if found is None:
                    found = next_cid
                    assigned[found] = idx
                    next_cid += 1
                clonotype.at[idx] = f"{chain}_{vgene}_c{found}"
    return clonotype


def load_cao_standardized_table(dataset_name):
    # dataset_name is the CLI-facing label ('cao_main'/'cao_batch1'); the
    # adapter's files are named by the shorter suffix ('main'/'batch1').
    file_suffix = dataset_name[len('cao_'):] if dataset_name.startswith('cao_') else dataset_name
    path = cfg.RESULT / f'standardized_cao_{file_suffix}.tsv'
    df = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    df = df[df['status'].isin(['ok', 'no_allele_fallback'])].copy()
    df['n_mutations'] = df['n_mutations'].astype(int)
    for col in ('has_51', 'has_55', 'has_58', 'has_28', 'has_32'):
        if col in df.columns:
            df[col] = df[col].replace('', np.nan).astype(float)
    df = df.reset_index(drop=True)
    df['clonotype'] = _compute_clonotype_no_donor(df)
    return df


def print_cao_tier_counts(df, dataset_name):
    print(f"\n=== Cao ({dataset_name}) germline/family/all tier counts ===")
    for chain, germline_gene, family_prefix in [('HC', 'IGHV3-33', 'IGHV3-'), ('LC', 'IGKV3-20', 'IGKV3-')]:
        sub = df[df['chain'] == chain]
        n_germline = (sub['germline_gene'] == germline_gene).sum()
        n_family = sub['germline_gene'].str.startswith(family_prefix).sum()
        n_all = len(sub)
        print(f"  {chain}: germline({germline_gene})={n_germline}, family({family_prefix}*)={n_family}, all={n_all}")


def run_cao(dataset_name):
    cfg.ensure_dirs()
    rng = np.random.default_rng(cfg.RANDOM_SEED)

    df = load_cao_standardized_table(dataset_name)
    print(f"\n{'=' * 70}\nCAO RUN: {dataset_name} ({len(df)} rows after status filter)")
    print_cao_tier_counts(df, dataset_name)

    clono_summary_rows = []
    for chain, prefix in [('HC', 'IGHV3-'), ('LC', 'IGKV3-')]:
        pop = df[(df['chain'] == chain) & (df['germline_gene'].str.startswith(prefix))]
        sizes = pop['clonotype'].value_counts()
        if len(sizes):
            clono_summary_rows.append({
                'dataset': dataset_name, 'chain': chain, 'tier': 'family', 'n_antibodies': len(pop),
                'n_clusters': pop['clonotype'].nunique(), 'min_size': int(sizes.min()),
                'median_size': float(sizes.median()), 'mean_size': float(sizes.mean()),
                'max_size': int(sizes.max()), 'pct_singletons': 100 * float((sizes == 1).mean()),
            })
    clono_df = pd.DataFrame(clono_summary_rows)
    _merge_write(clono_df, cfg.QC / 'clonotype_summary.tsv', 'dataset', [dataset_name])

    estimate_rows, threeway_rows, exact_vs_pseudo_rows = [], [], []

    print(f"\n--- HCDR2 (HC), dataset={dataset_name} ---")
    for tier, prefix in TIERS['HC']:
        for config_name, cluster_mode, weight_mode in CAO_CONFIGS:
            pop = prepare_tier_pop(df, 'HC', prefix, cluster_mode, weight_mode)
            n_clusters = pop['cluster_id'].nunique() if len(pop) else 0
            print(f"\n  {tier} / {config_name} -- n={len(pop)}, n_clusters={n_clusters}")
            if len(pop) == 0:
                print("    (empty population, skipping)")
                continue
            res = run_hcdr2_config(pop, tier, config_name, weight_mode, rng)
            print(f"    weighted n={res['n_weighted']:.1f}, all-three cell={res['cell_both_weighted']:.1f}, "
                  f"firth={res['firth_applied']}")
            theta = res['exact']['theta_sat']
            print(f"    exact: J_51_55={theta[IDX_J12]:.4f}, J_51_58={theta[IDX_J13]:.4f}, "
                  f"J_55_58={theta[IDX_J23]:.4f}, K={theta[IDX_K]:.4f}")
            print(f"    pseudo: J_51_55={res['pseudo']['J12']:.4f}, J_51_58={res['pseudo']['J13']:.4f}, "
                  f"J_55_58={res['pseudo']['J23']:.4f}")

            for label, idx in [('J_51_55', IDX_J12), ('J_51_58', IDX_J13), ('J_55_58', IDX_J23), ('K', IDX_K)]:
                beta = theta[idx]
                boot_key = {'J_51_55': 'J12', 'J_51_58': 'J13', 'J_55_58': 'J23', 'K': 'K'}[label]
                boot_vals = res['boot'].get(boot_key, np.array([]))
                ci = pct_ci(boot_vals) if len(boot_vals) else (np.nan, np.nan)
                estimate_rows.append({
                    'dataset': dataset_name, 'config': config_name, 'tier': tier, 'chain': 'HC', 'term': label,
                    'estimator': 'E', 'estimate': beta, 'exp_estimate': float(np.exp(beta)),
                    'boot_ci_low': ci[0], 'boot_ci_high': ci[1], 'weighted_n': res['n_weighted'],
                    'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
                    'descriptive_only': res['descriptive_only'],
                })
            for label, key in [('J_51_55', 'J12'), ('J_51_58', 'J13'), ('J_55_58', 'J23')]:
                beta = res['pseudo'][key]
                estimate_rows.append({
                    'dataset': dataset_name, 'config': config_name, 'tier': tier, 'chain': 'HC', 'term': label,
                    'estimator': 'P', 'estimate': beta, 'exp_estimate': float(np.exp(beta)),
                    'boot_ci_low': np.nan, 'boot_ci_high': np.nan, 'weighted_n': res['n_weighted'],
                    'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
                    'descriptive_only': res['descriptive_only'],
                })
                exact_vs_pseudo_rows.append({
                    'dataset': dataset_name, 'tier': tier, 'config': config_name, 'term': key,
                    'exact': theta[{'J12': IDX_J12, 'J13': IDX_J13, 'J23': IDX_J23}[key]],
                    'pseudo': beta, 'pseudo_asymmetry': res['pseudo']['asymmetry'][key],
                })
            _emit_hcdr2_field_rows(estimate_rows, dataset_name, config_name, tier, res)
            threeway_rows.append({
                'dataset': dataset_name, 'config': config_name, 'tier': tier,
                'lrt_stat': res['lrt_stat'], 'df': 1, 'lrt_p': res['lrt_p'], 'K': theta[IDX_K],
                'K_boot_ci_low': pct_ci(res['boot'].get('K', np.array([])))[0] if len(res['boot'].get('K', [])) else np.nan,
                'K_boot_ci_high': pct_ci(res['boot'].get('K', np.array([])))[1] if len(res['boot'].get('K', [])) else np.nan,
                'descriptive_only': res['descriptive_only'],
            })

    print(f"\n--- LCDR1 (LC), dataset={dataset_name} ---")
    for tier, prefix in TIERS['LC']:
        for config_name, cluster_mode, weight_mode in CAO_CONFIGS:
            pop = prepare_tier_pop(df, 'LC', prefix, cluster_mode, weight_mode, exclude_v28=False)
            print(f"\n  {tier} / {config_name} -- n={len(pop)}")
            if len(pop) == 0:
                print("    (empty population, skipping)")
                continue
            res = run_lcdr1_config(pop, tier, config_name, weight_mode, rng)
            beta = res['exact']['theta'][IDX_LCDR1_J]
            boot_vals = res['boot'].get('J2832', np.array([]))
            ci = pct_ci(boot_vals) if len(boot_vals) else (np.nan, np.nan)
            print(f"    weighted n={res['n_weighted']:.1f}, co-mutated cell={res['cell_both_weighted']:.1f}, "
                  f"firth={res['firth_applied']}")
            print(f"    J_28_32: exact={beta:.4f} [{ci[0]:.4f}, {ci[1]:.4f}], pseudo={res['pseudo_J']:.4f}")
            estimate_rows.append({
                'dataset': dataset_name, 'config': config_name, 'tier': tier, 'chain': 'LC', 'term': 'J_28_32',
                'estimator': 'E', 'estimate': beta, 'exp_estimate': float(np.exp(beta)),
                'boot_ci_low': ci[0], 'boot_ci_high': ci[1], 'weighted_n': res['n_weighted'],
                'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
                'descriptive_only': res['descriptive_only'],
            })
            exact_vs_pseudo_rows.append({'dataset': dataset_name, 'tier': tier, 'config': config_name,
                                          'term': 'J2832', 'exact': beta, 'pseudo': res['pseudo_J'],
                                          'pseudo_asymmetry': 0.0})
            _emit_lcdr1_field_rows(estimate_rows, dataset_name, config_name, tier, res)

    estimates_df = pd.DataFrame(estimate_rows)
    _merge_write(estimates_df, cfg.RESULT / 'coupling_estimates.tsv', 'dataset', [dataset_name])

    threeway_df = pd.DataFrame(threeway_rows)
    _merge_write(threeway_df, cfg.RESULT / 'coupling_threeway_test.tsv', 'dataset', [dataset_name])

    exact_vs_pseudo_path = cfg.QC / 'coupling_exact_vs_pseudo.tsv'
    exact_vs_pseudo_df = pd.DataFrame(exact_vs_pseudo_rows)
    if exact_vs_pseudo_path.exists():
        old = pd.read_csv(exact_vs_pseudo_path, sep='\t')
        if 'dataset' not in old.columns:
            old['dataset'] = 'wu'  # the Wu-only rows predating this column
        old = old[old['dataset'] != dataset_name]
        exact_vs_pseudo_df = pd.concat([old, exact_vs_pseudo_df], ignore_index=True)
    exact_vs_pseudo_df.to_csv(exact_vs_pseudo_path, sep='\t', index=False)
    print(f"wrote: {exact_vs_pseudo_path}")

    return estimates_df, threeway_df


# ============================================================= OAS adapter =
# Checkpoint 3. Unlike Cao,
# OAS HAS a donor concept (donor_id = study:Subject, from oas_adapter.py) --
# so OAS uses the SAME 'donor_clonotype'/'inverse_clone' machinery already
# built for Wu's Wu-clono_x_donor config, just with ONE config (Cole's
# 2026-10-13 instruction: "subject x CDR3-group" weighting only, not a
# raw/collapse run matrix like Wu/Cao). Clonotype is computed WITHIN donor
# (V+J+CDR3-length+>=CLONO_ID identity per chain), the donor-aware sibling of
# Cao's `_compute_clonotype_no_donor` below. Position-28 QC (v28_uncleared)
# is built by oas_adapter.py's build_oas_v28i_qc and carried through the
# standardized table exactly like Wu's v28_uncleared column.

OAS_CONFIGS = [
    ('OAS-donor_clono', 'donor_clonotype', 'inverse_clone'),
]


def _compute_clonotype_within_donor(df):
    """Donor-aware sibling of _compute_clonotype_no_donor (Cao, above): same
    V+J+CDR3-length+>=CLONO_ID aa-identity rule, computed independently
    within each (donor, chain, germline_gene) group rather than pooling
    across all antibodies regardless of donor. df needs columns donor/
    chain/germline_gene/j_gene_raw/cdr3_aa.
    """
    clonotype = pd.Series(index=df.index, dtype=object)
    for (donor, chain), grp in df.groupby(['donor', 'chain']):
        for vgene, vgrp in grp.groupby('germline_gene'):
            ids = vgrp.index.tolist()
            assigned = {}
            next_cid = 0
            for idx in ids:
                s = vgrp.at[idx, 'cdr3_aa']
                jg = vgrp.at[idx, 'j_gene_raw']
                if not isinstance(s, str) or not s:
                    clonotype.at[idx] = f"{chain}_{vgene}_singleton_{idx}"
                    continue
                found = None
                for cid, rep_idx in assigned.items():
                    rep_s = vgrp.at[rep_idx, 'cdr3_aa']
                    if jg != vgrp.at[rep_idx, 'j_gene_raw'] or len(s) != len(rep_s):
                        continue
                    ident = sum(a == b for a, b in zip(s, rep_s)) / len(s)
                    if ident >= cfg.CLONO_ID:
                        found = cid
                        break
                if found is None:
                    found = next_cid
                    assigned[found] = idx
                    next_cid += 1
                clonotype.at[idx] = f"{chain}_{vgene}_c{found}"
    return clonotype


def load_oas_standardized_table(heavy_population):
    """heavy_population: 'switched' or 'unswitched'. HC rows are filtered to
    this population; LC rows are population-agnostic ('all', no class-switch
    concept) and therefore identical between the two calls of this function.
    """
    path = cfg.RESULT / 'standardized_oas.tsv'
    df = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    df = df[df['status'].isin(['ok', 'no_allele_fallback'])].copy()
    df = df[(df['chain'] == 'LC') | (df['population'] == heavy_population)].copy()
    # the real OAS data-quality gate (OAS load window):
    # a read whose covered_positions doesn't actually reach this
    # chain's node positions (51/55/58 HC, 28/32 LC) -- e.g. severe 5'/3'
    # truncation -- is excluded from the analysis population entirely. This
    # is independent of (and stricter than) the windowed-load accounting in
    # n_mutations below.
    n_before = len(df)
    df = df[df['covers_nodes'] == 'True'].copy()
    print(f"  node-coverage gate: {n_before} -> {len(df)} rows "
          f"({n_before - len(df)} dropped for not covering this chain's node positions)")
    df['n_mutations'] = df['n_mutations'].astype(int)
    df['j_gene_raw'] = df['j_call_oas'].apply(lambda s: s.split(',')[0].split('*')[0] if s else '')
    # has_51/55/58/28/32 computed on the fly from `mutations` (same pattern
    # load_wu_standardized_table uses) -- oas_adapter.py's standardized table
    # carries `mutations`/`covered_positions` strings, not pre-computed has_*
    # columns (that's a Cao-adapter-specific design choice, not shared).
    is_hc = df['chain'] == 'HC'
    is_lc = df['chain'] == 'LC'
    for pos, chain_mask in [('51', is_hc), ('55', is_hc), ('58', is_hc), ('28', is_lc), ('32', is_lc)]:
        df[f'has_{pos}'] = np.where(
            chain_mask, df['mutations'].apply(lambda m, p=pos: has_any_at_position(m, p)), np.nan)
    df['v28_uncleared'] = df.get('v28_uncleared', 'False') == 'True'
    df = df.rename(columns={'donor_id': 'donor'}).reset_index(drop=True)
    df['clonotype'] = _compute_clonotype_within_donor(df)
    return df


def print_oas_tier_counts(df, heavy_population):
    print(f"\n=== OAS ({heavy_population}) germline/family/all tier counts ===")
    for chain, germline_gene, family_prefix in [('HC', 'IGHV3-33', 'IGHV3-'), ('LC', 'IGKV3-20', 'IGKV3-')]:
        sub = df[df['chain'] == chain]
        n_germline = (sub['germline_gene'] == germline_gene).sum()
        n_family = sub['germline_gene'].str.startswith(family_prefix).sum()
        n_all = len(sub)
        n_donors = sub['donor'].nunique()
        print(f"  {chain}: germline({germline_gene})={n_germline}, family({family_prefix}*)={n_family}, "
              f"all={n_all}, n_donors={n_donors}")


def run_oas(heavy_population):
    """heavy_population: 'switched' or 'unswitched'. Mirrors run_cao's
    structure (single OAS_CONFIGS entry instead of a run matrix); dataset
    label in all merge-safe outputs is f'oas_{heavy_population}'.
    """
    cfg.ensure_dirs()
    rng = np.random.default_rng(cfg.RANDOM_SEED)
    dataset_name = f'oas_{heavy_population}'

    df = load_oas_standardized_table(heavy_population)
    print(f"\n{'=' * 70}\nOAS RUN: {dataset_name} ({len(df)} rows after status filter)")
    print_oas_tier_counts(df, heavy_population)

    clono_summary_rows = []
    for chain, prefix in [('HC', 'IGHV3-'), ('LC', 'IGKV3-')]:
        pop = df[(df['chain'] == chain) & (df['germline_gene'].str.startswith(prefix))]
        if chain == 'LC':
            pop = pop[~pop['v28_uncleared']]
        cid = assign_cluster_id(pop, 'donor_clonotype') if len(pop) else pd.Series(dtype=str)
        if len(pop):
            clono_summary_rows.append({
                'dataset': dataset_name, 'chain': chain, 'tier': 'family', 'n_antibodies': len(pop),
                'n_clusters': cid.nunique(),
                'min_size': int(cid.value_counts().min()), 'median_size': float(cid.value_counts().median()),
                'mean_size': float(cid.value_counts().mean()), 'max_size': int(cid.value_counts().max()),
                'pct_singletons': 100 * float((cid.value_counts() == 1).mean()),
            })
    clono_df = pd.DataFrame(clono_summary_rows)
    _merge_write(clono_df, cfg.QC / 'clonotype_summary.tsv', 'dataset', [dataset_name])

    estimate_rows, threeway_rows, exact_vs_pseudo_rows = [], [], []

    print(f"\n--- HCDR2 (HC), dataset={dataset_name} ---")
    for tier, prefix in TIERS['HC']:
        for config_name, cluster_mode, weight_mode in OAS_CONFIGS:
            pop = prepare_tier_pop(df, 'HC', prefix, cluster_mode, weight_mode)
            n_clusters = pop['cluster_id'].nunique() if len(pop) else 0
            print(f"\n  {tier} / {config_name} -- n={len(pop)}, n_clusters={n_clusters}")
            if len(pop) == 0:
                print("    (empty population, skipping)")
                continue
            res = run_hcdr2_config(pop, tier, config_name, weight_mode, rng)
            print(f"    weighted n={res['n_weighted']:.1f}, all-three cell={res['cell_both_weighted']:.1f}, "
                  f"firth={res['firth_applied']}")
            theta = res['exact']['theta_sat']
            print(f"    exact: J_51_55={theta[IDX_J12]:.4f}, J_51_58={theta[IDX_J13]:.4f}, "
                  f"J_55_58={theta[IDX_J23]:.4f}, K={theta[IDX_K]:.4f}")

            for label, idx in [('J_51_55', IDX_J12), ('J_51_58', IDX_J13), ('J_55_58', IDX_J23), ('K', IDX_K)]:
                beta = theta[idx]
                boot_key = {'J_51_55': 'J12', 'J_51_58': 'J13', 'J_55_58': 'J23', 'K': 'K'}[label]
                boot_vals = res['boot'].get(boot_key, np.array([]))
                ci = pct_ci(boot_vals) if len(boot_vals) else (np.nan, np.nan)
                estimate_rows.append({
                    'dataset': dataset_name, 'config': config_name, 'tier': tier, 'chain': 'HC', 'term': label,
                    'estimator': 'E', 'estimate': beta, 'exp_estimate': float(np.exp(beta)),
                    'boot_ci_low': ci[0], 'boot_ci_high': ci[1], 'weighted_n': res['n_weighted'],
                    'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
                    'descriptive_only': res['descriptive_only'],
                })
            for label, key in [('J_51_55', 'J12'), ('J_51_58', 'J13'), ('J_55_58', 'J23')]:
                beta = res['pseudo'][key]
                estimate_rows.append({
                    'dataset': dataset_name, 'config': config_name, 'tier': tier, 'chain': 'HC', 'term': label,
                    'estimator': 'P', 'estimate': beta, 'exp_estimate': float(np.exp(beta)),
                    'boot_ci_low': np.nan, 'boot_ci_high': np.nan, 'weighted_n': res['n_weighted'],
                    'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
                    'descriptive_only': res['descriptive_only'],
                })
                exact_vs_pseudo_rows.append({
                    'dataset': dataset_name, 'tier': tier, 'config': config_name, 'term': key,
                    'exact': theta[{'J12': IDX_J12, 'J13': IDX_J13, 'J23': IDX_J23}[key]],
                    'pseudo': beta, 'pseudo_asymmetry': res['pseudo']['asymmetry'][key],
                })
            _emit_hcdr2_field_rows(estimate_rows, dataset_name, config_name, tier, res)
            threeway_rows.append({
                'dataset': dataset_name, 'config': config_name, 'tier': tier,
                'lrt_stat': res['lrt_stat'], 'df': 1, 'lrt_p': res['lrt_p'], 'K': theta[IDX_K],
                'K_boot_ci_low': pct_ci(res['boot'].get('K', np.array([])))[0] if len(res['boot'].get('K', [])) else np.nan,
                'K_boot_ci_high': pct_ci(res['boot'].get('K', np.array([])))[1] if len(res['boot'].get('K', [])) else np.nan,
                'descriptive_only': res['descriptive_only'],
            })

    print(f"\n--- LCDR1 (LC), dataset={dataset_name} ---")
    for tier, prefix in TIERS['LC']:
        for config_name, cluster_mode, weight_mode in OAS_CONFIGS:
            pop = prepare_tier_pop(df, 'LC', prefix, cluster_mode, weight_mode, exclude_v28=True)
            print(f"\n  {tier} / {config_name} -- n={len(pop)}")
            if len(pop) == 0:
                print("    (empty population, skipping)")
                continue
            res = run_lcdr1_config(pop, tier, config_name, weight_mode, rng)
            beta = res['exact']['theta'][IDX_LCDR1_J]
            boot_vals = res['boot'].get('J2832', np.array([]))
            ci = pct_ci(boot_vals) if len(boot_vals) else (np.nan, np.nan)
            print(f"    weighted n={res['n_weighted']:.1f}, co-mutated cell={res['cell_both_weighted']:.1f}, "
                  f"firth={res['firth_applied']}")
            print(f"    J_28_32: exact={beta:.4f} [{ci[0]:.4f}, {ci[1]:.4f}], pseudo={res['pseudo_J']:.4f}")
            estimate_rows.append({
                'dataset': dataset_name, 'config': config_name, 'tier': tier, 'chain': 'LC', 'term': 'J_28_32',
                'estimator': 'E', 'estimate': beta, 'exp_estimate': float(np.exp(beta)),
                'boot_ci_low': ci[0], 'boot_ci_high': ci[1], 'weighted_n': res['n_weighted'],
                'cell_n': res['cell_both_weighted'], 'firth_applied': res['firth_applied'],
                'descriptive_only': res['descriptive_only'],
            })
            exact_vs_pseudo_rows.append({'dataset': dataset_name, 'tier': tier, 'config': config_name,
                                          'term': 'J2832', 'exact': beta, 'pseudo': res['pseudo_J'],
                                          'pseudo_asymmetry': 0.0})
            _emit_lcdr1_field_rows(estimate_rows, dataset_name, config_name, tier, res)

    estimates_df = pd.DataFrame(estimate_rows)
    _merge_write(estimates_df, cfg.RESULT / 'coupling_estimates.tsv', 'dataset', [dataset_name])

    threeway_df = pd.DataFrame(threeway_rows)
    _merge_write(threeway_df, cfg.RESULT / 'coupling_threeway_test.tsv', 'dataset', [dataset_name])

    exact_vs_pseudo_path = cfg.QC / 'coupling_exact_vs_pseudo.tsv'
    exact_vs_pseudo_df = pd.DataFrame(exact_vs_pseudo_rows)
    if exact_vs_pseudo_path.exists():
        old = pd.read_csv(exact_vs_pseudo_path, sep='\t')
        if 'dataset' not in old.columns:
            old['dataset'] = 'wu'
        old = old[old['dataset'] != dataset_name]
        exact_vs_pseudo_df = pd.concat([old, exact_vs_pseudo_df], ignore_index=True)
    exact_vs_pseudo_df.to_csv(exact_vs_pseudo_path, sep='\t', index=False)
    print(f"wrote: {exact_vs_pseudo_path}")

    return estimates_df, threeway_df


# ====================================================================== figures =
# Figures are built from the saved coupling_estimates.tsv (not the in-memory
# result dicts) -- decouples plotting from the expensive bootstrap pass, so
# figures can be regenerated standalone, and keeps one source of truth for
# the numbers drawn.

HCDR2_HEATMAP_PANELS = [('family', 'Wu-donor'), ('family', 'Wu-clono_x_donor'), ('germline', 'Wu-donor')]
CI_CLIP = 4.0  # forest plot x-range clip -- a couple of germline/small-cell
               # bootstrap CIs blow out past +-20 (Firth-flagged, n~2 cells);
               # clip the DRAWING to +-CI_CLIP and arrow-mark truncated whiskers
               # rather than let two outliers crush every other estimate's scale.


def make_figures(estimates_df):
    e = estimates_df[estimates_df['estimator'] == 'E'].copy()

    fig_w, fig_h = 9.0, 6.5
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = GridSpec(2, 3, figure=fig, left=0.55 / fig_w, right=1 - 0.3 / fig_w,
                  top=1 - 0.4 / fig_h, bottom=0.55 / fig_h, hspace=0.55, wspace=0.5)
    nodes = ['51', '55', '58']
    term_to_ij = {'J_51_55': (0, 1), 'J_51_58': (0, 2), 'J_55_58': (1, 2)}
    for pi, (tier, config) in enumerate(HCDR2_HEATMAP_PANELS):
        ax = fig.add_subplot(gs[0, pi])
        sub = e[(e['tier'] == tier) & (e['config'] == config) & (e['chain'] == 'HC')]
        mat = np.full((3, 3), np.nan)
        for term, (i, j) in term_to_ij.items():
            val = sub.loc[sub['term'] == term, 'estimate']
            if len(val):
                mat[i, j] = mat[j, i] = val.iloc[0]
        k_val = sub.loc[sub['term'] == 'K', 'estimate']
        k_val = k_val.iloc[0] if len(k_val) else np.nan
        desc = bool(sub['descriptive_only'].iloc[0]) if len(sub) else False
        vmax = np.nanmax(np.abs(mat)) or 1.0
        im = ax.imshow(mat, cmap='RdBu_r', vmin=-vmax, vmax=vmax)
        ax.set_xticks(range(3)); ax.set_yticks(range(3))
        ax.set_xticklabels(nodes); ax.set_yticklabels(nodes)
        for i in range(3):
            for j in range(3):
                if not np.isnan(mat[i, j]):
                    ax.text(j, i, f"{mat[i, j]:.2f}", ha='center', va='center', fontsize=7)
        title = f"{tier}/{config}\nK={k_val:.2f}" + (" (descriptive)" if desc else "")
        ax.set_title(title, fontsize=6.5)
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    ax4 = fig.add_subplot(gs[1, 0])
    lc = e[e['chain'] == 'LC'].copy()
    lc['panel_label'] = lc['tier'] + '\n' + lc['config']
    ax4.bar(range(len(lc)), lc['estimate'], color='#4477AA')
    ax4.set_xticks(range(len(lc)))
    ax4.set_xticklabels(lc['panel_label'], fontsize=5, rotation=45, ha='right')
    ax4.set_ylabel('J_28_32')
    ax4.axhline(0, color='black', linewidth=0.5)
    ax4.set_title('LCDR1 coupling', fontsize=8)

    fig.suptitle('F_coupling_matrix -- HCDR2 pairwise J_ij heatmaps + LCDR1', fontsize=10)
    for ext, dpi in [('pdf', PDF_DPI), ('png', PNG_DPI)]:
        path = cfg.FIGURES / f"F_coupling_matrix.{ext}"
        fig.savefig(path, dpi=dpi)
        print(f"wrote: {path}")
    plt.close(fig)

    # ---- forest plot ----
    e['label'] = e['term'].where(e['chain'] != 'LC', 'J_28_32') + ' | ' + e['tier'] + ' | ' + e['config']
    forest = e[e['term'] != 'K'].reset_index(drop=True)
    forest = forest.sort_values(['chain', 'tier', 'config', 'term'], ascending=[False, True, True, True]).reset_index(drop=True)

    fig_w2, fig_h2 = 8.5, 6.5
    left_in = 2.6
    fig2 = plt.figure(figsize=(fig_w2, fig_h2))
    gs2 = GridSpec(1, 1, figure=fig2, left=left_in / fig_w2, right=1 - 0.3 / fig_w2,
                   top=1 - 0.4 / fig_h2, bottom=0.6 / fig_h2)
    ax = fig2.add_subplot(gs2[0])
    y = np.arange(len(forest))
    est = forest['estimate'].to_numpy()
    lo = forest['boot_ci_low'].clip(lower=-CI_CLIP).to_numpy()
    hi = forest['boot_ci_high'].clip(upper=CI_CLIP).to_numpy()
    xerr_lo = np.clip(est - lo, 0, None)
    xerr_hi = np.clip(hi - est, 0, None)
    colors = np.where(forest['descriptive_only'], '#AAAAAA', '#CC3311')
    # errorbar's cap markers need one color per call, not a per-point array --
    # loop per point (trivial cost at this scale) rather than fight matplotlib
    for yi, ei, lo_i, hi_i, ci in zip(y, est, xerr_lo, xerr_hi, colors):
        ax.errorbar([ei], [yi], xerr=[[lo_i], [hi_i]], fmt='none', ecolor=ci,
                    elinewidth=0.9, capsize=2, zorder=2)
    ax.scatter(est, y, s=14, c=colors, zorder=3)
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
    ax.set_yticklabels(forest['label'], fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel('coupling estimate (log-odds), bootstrap 95% CI')
    ax.set_title(f"F_coupling_forest -- all J_ij, Wu configs x tiers\n"
                 f"(CI arrows = truncated at +-{CI_CLIP:g}; grey = descriptive-only / Firth)", fontsize=8.5)
    for ext, dpi in [('pdf', PDF_DPI), ('png', PNG_DPI)]:
        path = cfg.FIGURES / f"F_coupling_forest.{ext}"
        fig2.savefig(path, dpi=dpi)
        print(f"wrote: {path}")
    plt.close(fig2)


def write_summary(hcdr2_results, lcdr1_results):
    lines = ["# SUMMARY_06d -- HCDR2/LCDR1 coupling model (Wu dataset)", ""]
    lines.append("Load-adjusted Ising coupling model, generalizing 06c's single-outcome "
                 "load-line to the full HCDR2 trio (+ LCDR1 pair), with clonotype/donor "
                 "correction. See SPEC_06d_coupling.md.\n")
    for tier in ['family', 'germline']:
        lines.append(f"## HCDR2 -- {tier} tier")
        for config_name, _, _ in WU_CONFIGS:
            res = hcdr2_results[(tier, config_name)]
            theta = res['exact']['theta_sat']
            tag = " **DESCRIPTIVE ONLY (Firth, small cell)**" if res['descriptive_only'] else ""
            lines.append(f"- **{config_name}**{tag}: J_51_55={theta[IDX_J12]:.3f}, "
                         f"J_51_58={theta[IDX_J13]:.3f}, J_55_58={theta[IDX_J23]:.3f}, "
                         f"K={theta[IDX_K]:.3f}; pairwise-vs-saturated LRT p={res['lrt_p']:.3g}")
        lines.append("")
    for tier in ['family', 'germline']:
        lines.append(f"## LCDR1 -- {tier} tier")
        for config_name, _, _ in WU_CONFIGS:
            res = lcdr1_results[(tier, config_name)]
            tag = " **DESCRIPTIVE ONLY (Firth, small cell)**" if res['descriptive_only'] else ""
            lines.append(f"- **{config_name}**{tag}: J_28_32={res['exact']['theta'][IDX_LCDR1_J]:.3f}")
        lines.append("")
    lines.append("## Config comparison (clonal-expansion effect)")
    for label, idx in [('J_51_55', IDX_J12), ('J_51_58', IDX_J13), ('J_55_58', IDX_J23), ('K', IDX_K)]:
        r = hcdr2_results[('family', 'Wu-donor')]['exact']['theta_sat'][idx]
        c = hcdr2_results[('family', 'Wu-clono_x_donor')]['exact']['theta_sat'][idx]
        lines.append(f"- {label}: raw={r:.3f} -> inverse_clone={c:.3f} (move={c - r:+.3f})")
    path = cfg.RESULT / 'SUMMARY_06d.md'
    path.write_text("\n".join(lines))
    print(f"\nwrote: {path}")


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dataset',
                         choices=['wu', 'cao_main', 'cao_batch1', 'oas_switched', 'oas_unswitched'],
                         default='wu',
                         help="Which dataset to run (SPEC_06d_coupling.md Sec 10). Default: wu "
                              "(the original behavior, unchanged). oas_switched/oas_unswitched are "
                              "the two heavy populations (Checkpoint 3) -- LC output is identical "
                              "between them (light has no class-switch split).")
    args = parser.parse_args()
    if args.dataset == 'wu':
        run_wu()
    elif args.dataset in ('cao_main', 'cao_batch1'):
        run_cao(args.dataset)
    else:
        run_oas(args.dataset[len('oas_'):])


if __name__ == "__main__":
    main()
