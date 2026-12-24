"""
19_donor_aware_enrichment.py -- SPEC_19: donor-aware single-mutation
enrichment, estimator comparison (triage before the FR1 rebuild).

Recomputes the focal single-mutation enrichments (HC 51/55/58, LC 28/32;
substitutions S55G/Y58F/V28I/Y32F/A84V/S31N) under FOUR estimators (pooled,
clone-collapsed, two-stage DerSimonian-Laird, Poisson GLMM with an S5F
offset) and BOTH estimands (conditional / marginal), germline + family tier,
on Wu + OAS-switched (donor-aware) and Cao (re-derived per SPEC_19b,
antibody/clonotype-level, no donor). Computes everything; chooses nothing --
main-text vs supplement is a call for Cole, downstream of this table.

Does NOT reimplement the S5F model, the position/substitution restriction
logic, or the cluster-bootstrap algorithm -- reuses, by dynamic import
(seqproc._load_module), without modification:
  code/06d_coupling.py      -- load_wu_standardized_table,
                                load_oas_standardized_table, assign_cluster_id,
                                with_weights, cluster_bootstrap, pct_ci
  code/13_family_enrichment.py -- has_exact, CONFUSER_GENES, FOCAL_SUBS,
                                FLAGGED_SUBS
  code/06_cooccurrence.py (via 06d) -- has_any_at_position
Also reuses, by plain pd.read_csv, the already-computed S5F tables (never
recomputed here):
  result/shm_targeting_null.tsv + result/shm_targeting_null_cao_ext.tsv
  qc/s5f_per_substitution_E.tsv + qc/s5f_per_substitution_E_cao_ext.tsv
  result/standardized_cao_main_full.tsv (SPEC_19b output -- run 19a first)

GLMM env: fit under the BioPhy-Seq conda env (numpy 1.24), MPLBACKEND=Agg --
the device python3 is numpy 2.x, the BLAS-hang trap.
Estimators 1-3 are light sums + bootstrap, fine anywhere, but
this script is a single entry point and is run wholesale under BioPhy-Seq.

JUDGMENT CALL (position-level vs substitution-level germline-tier E lookup):
position-level enrichment uses each antibody's OWN allele's own E throughout
(matches 14_position_s5f_enrichment.py's compute_tier, both tiers) --
substitution-level enrichment's GERMLINE tier uses the single reference
allele's E (IGHV3-33*01 / IGKV3-20*01) applied to the whole germline-gene
population, exactly matching 08_targeting_null.py Part 3 / 13's
run_germline_tier / 15's recompute_enrichment -- required for the pooled
regression gate (Verify 1) to reproduce those numbers to 1e-6. Substitution-
level FAMILY tier uses each antibody's own allele's own E, restricted to
antibodies whose own germline residue at the position matches the
substitution's germline residue (matches 13's run_family_tier / 15's family
branch exactly).

JUDGMENT CALL (bootstrap resampling unit for two_stage_dl): the DL estimator
aggregates PER DONOR before combining, so a naive row-level cluster bootstrap
that just concatenates a resampled donor's rows (as cluster_bootstrap does)
would silently MERGE two copies of the same resampled donor into one group
downstream, destroying the between-donor variance the whole estimator exists
to capture. Implemented instead as: precompute each donor's (O_d, Ex_d,
theta_d, v_d) ONCE (donor-intrinsic, doesn't depend on which OTHER donors are
in a given resample), then bootstrap by resampling WITH REPLACEMENT from this
per-donor table and re-running the DL combine formula on the resampled list
-- a sampled donor's theta_d/v_d pair correctly counts twice if drawn twice.
Mathematically equivalent to a correct cluster bootstrap, much faster (resamples
a size-D table, not antibody-level rows) and avoids the merge bug.

JUDGMENT CALL (GLMM CI): per-estimator CIs are donor-clustered bootstraps for
estimators 1-3 (comparable across all three, per spec). Running that same
2000-iteration donor bootstrap on every GLMM fit (~100+ focal x dataset x
tier x confuser cells, each a from-scratch VB optimization over a parameter
vector sized by the number of donor + donor::clonotype levels) is
computationally prohibitive at this item count. The GLMM instead reports its
own model-based SE on beta (spec's own text: "GLMM also reports model-based
SE on beta") and the marginal/conditional CIs are the normal-approximation
interval on the log scale propagated from that SE (sigma^2 held fixed at its
posterior mean -- sigma^2's own posterior uncertainty is not propagated,
documented, not silently ignored).

JUDGMENT CALL (GLMM optimizer): PoissonBayesMixedGLM's fit_map maintains a
dense (k_fep+k_vcp+k_vc) x (k_vc+...) Hessian and inverts it -- for a family-
tier population with hundreds of donors x thousands of donor::clonotype
clusters that's a multi-thousand-dimension dense inverse. fit_vb (the
variational method) is used instead throughout, with scipy's 'L-BFGS-B'
(not the default dense 'BFGS') so memory/time scale linearly in the number of
random-effect levels rather than quadratically.

JUDGMENT CALL (offset): statsmodels' PoissonBayesMixedGLM has NO offset
parameter in its constructor (verified against the installed 0.14.1 source --
_BayesMixedGLM.__init__ takes no offset arg, and lp = exog@fep + exog_vc@vc
has no additive term for one). Implemented via a small subclass
(_OffsetPoissonBayesMixedGLM below) that stores an `offset` array and adds it
to the linear predictor at the ONE place both fitting paths route through for
the mean structure (`_lp_stats`, which both vb_elbo and vb_elbo_grad call) --
standard, minimal-surgery technique for adding offset support to a GLM class
that lacks it; this is generic statsmodels machinery, not a reimplementation
of the S5F model or any of this project's own analysis logic. Verified
against a simulated null before use (self_test_glmm_offset()).

Output:
    result/enrichment_estimator_comparison.tsv
    figures/FS_estimator_comparison.(pdf|png)
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

d06 = seqproc._load_module("d06", "06d_coupling.py")
d13 = seqproc._load_module("d13", "13_family_enrichment.py")

load_wu_standardized_table = d06.load_wu_standardized_table
load_oas_standardized_table = d06.load_oas_standardized_table
assign_cluster_id = d06.assign_cluster_id
with_weights = d06.with_weights
cluster_bootstrap = d06.cluster_bootstrap
pct_ci = d06.pct_ci
has_any_at_position = d06.has_any_at_position
has_exact = d13.has_exact
CONFUSER_GENES = d13.CONFUSER_GENES

RANDOM_SEED = cfg.RANDOM_SEED
N_BOOT = cfg.N_BOOTSTRAP

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['pdf.fonttype'] = 42
PNG_DPI = 600
PDF_DPI = 2000

# ============================================================== focal quantities =

HC_NODES = ['51', '55', '58']
LC_NODES = ['28', '32']
GERMLINE_GENE = {'HC': cfg.OMI32_HV, 'LC': cfg.OMI32_LV}       # IGHV3-33 / IGKV3-20
GERMLINE_REF_ALLELE = {'HC': 'IGHV3-33*01', 'LC': 'IGKV3-20*01'}

# d13.FOCAL_SUBS = S55G, Y58F, V28I, Y32F, A84V. SPEC_19 adds S31N explicitly.
FOCAL_SUBS = d13.FOCAL_SUBS + [('HC', '31', 'S', 'N')]

# Germline-tier only (matches d13.FLAGGED_SUBS precedent: never a family-tier bar).
INACCESSIBLE_SUBS = [('HC', '51', 'I', 'Y'), ('LC', '3', 'V', 'R')]
NTERM_SUBS = [('HC', '1', 'Q', 'E'), ('LC', '1', 'E', 'A')]

TIERS = ['germline', 'family']
SPARSE_DL_OBS_ZERO_FRAC = 0.5  # >50% of donors with O_d=0 -> sparse_dl_unreliable


def family_match(germline_gene, chain):
    """IGHV3-*/IGKV3-* for Wu/OAS; Cao also carries D-duplicate genes
    (IGKV3D-15/-20) under their own name (see 19a_cao_rederive.py) -- include
    them in the LC family match so Cao's family tier isn't silently thinner."""
    if chain == 'HC':
        return germline_gene.startswith('IGHV3-')
    return germline_gene.startswith('IGKV3-') or germline_gene.startswith('IGKV3D-')


# =================================================================== S5F lookups =

def load_lookups():
    """Union of canonical + SPEC_19b's Cao extension tables. Harmless for
    Wu/OAS (the _cao_ext alleles are, by construction, ones NOT already in
    the canonical tables -- see 19a's `missing_focal_alleles`), and also
    lets Wu's own small number of IGKV3D-15/-20 antibodies (verified present,
    separate from Cao) get real E instead of falling back to E=0."""
    pos_canon = pd.read_csv(cfg.RESULT / 'shm_targeting_null.tsv', sep='\t',
                             dtype={'kabat_pos': str})
    sub_canon = pd.read_csv(cfg.QC / 's5f_per_substitution_E.tsv', sep='\t',
                             dtype={'kabat_pos': str})
    ext_pos_path = cfg.RESULT / 'shm_targeting_null_cao_ext.tsv'
    ext_sub_path = cfg.QC / 's5f_per_substitution_E_cao_ext.tsv'
    if not ext_pos_path.exists() or not ext_sub_path.exists():
        sys.exit("STOP: SPEC_19b outputs missing -- run `python3 code/19a_cao_rederive.py` first.")
    pos_ext = pd.read_csv(ext_pos_path, sep='\t', dtype={'kabat_pos': str})
    sub_ext = pd.read_csv(ext_sub_path, sep='\t', dtype={'kabat_pos': str})

    overlap = set(pos_canon['germline_allele']) & set(pos_ext.get('germline_allele', []))
    assert not overlap, f"cao_ext alleles overlap canonical: {overlap}"

    full_props = pd.concat([pos_canon, pos_ext[pos_canon.columns.intersection(pos_ext.columns).tolist()]],
                            ignore_index=True)
    sub_props = pd.concat([sub_canon, sub_ext[sub_canon.columns]], ignore_index=True)

    pos_lookup = {(r.germline_allele, r.chain, r.kabat_pos): r.p_pos_replacement_share
                  for r in full_props.itertuples()}
    aa_lookup = {(r.germline_allele, r.chain, r.kabat_pos): r.germline_aa
                 for r in full_props.itertuples()}
    sub_lookup = {(r.germline_allele, r.chain, r.kabat_pos, r.dest_aa): r.E_replacement
                  for r in sub_props.itertuples()}
    return pos_lookup, aa_lookup, sub_lookup


# =================================================================== dataset load =

def load_datasets():
    wu_df, _, _ = load_wu_standardized_table()
    wu_df = wu_df.rename(columns={'ID': 'id'})
    oas_df = load_oas_standardized_table('switched')

    cao_path = cfg.RESULT / 'standardized_cao_main_full.tsv'
    if not cao_path.exists():
        sys.exit("STOP: result/standardized_cao_main_full.tsv missing -- run "
                 "`python3 code/19a_cao_rederive.py` first (SPEC_19b).")
    cao_df = pd.read_csv(cao_path, sep='\t', dtype=str, keep_default_na=False)
    cao_df = cao_df[cao_df['status'].isin(['ok', 'no_allele_fallback'])].copy()
    cao_df['n_mutations'] = cao_df['n_mutations'].astype(int)
    cao_df['donor'] = np.nan

    return {
        'wu': {'df': wu_df, 'has_donor': True},
        'oas_switched': {'df': oas_df, 'has_donor': True},
        'cao_main': {'df': cao_df, 'has_donor': False},
    }


# ================================================================ population build =

def base_pop(df, chain, pos, tier, confuser_excluded, germline_gene):
    if tier == 'germline':
        pop = df[(df['chain'] == chain) & (df['germline_gene'] == germline_gene)].copy()
    else:
        pop = df[(df['chain'] == chain) & (df['germline_gene'].apply(lambda g: family_match(g, chain)))].copy()
        if confuser_excluded:
            pop = pop[~pop['germline_gene'].isin(CONFUSER_GENES)]
    pop['n_mutations'] = pop['n_mutations'].astype(float)
    return pop


def build_position_population(df, chain, pos, tier, confuser_excluded, pos_lookup, germline_gene):
    """Position-level: own-allele E throughout, both tiers (matches
    14_position_s5f_enrichment.py's compute_tier)."""
    pop = base_pop(df, chain, pos, tier, confuser_excluded, germline_gene)
    pop['E_ab'] = pop['germline_allele'].map(lambda a: pos_lookup.get((a, chain, pos), 0.0))
    pop['y'] = pop['mutations'].apply(lambda m: float(has_any_at_position(m, pos)))
    pop['e_i'] = pop['n_mutations'] * pop['E_ab']
    return pop


def build_substitution_population(df, chain, pos, germ_aa, mut_aa, tier, confuser_excluded,
                                   pos_lookup, aa_lookup, sub_lookup, germline_gene):
    """Substitution-level: germline tier uses the single reference allele's
    E (08 Part 3 / 13 / 15 convention, required for the regression gate);
    family tier uses own-allele E restricted to matching own germline residue
    (13's run_family_tier / 15's family branch). Returns None if the
    substitution is S5F-inaccessible at this tier (no estimate, ever)."""
    pop = base_pop(df, chain, pos, tier, confuser_excluded, germline_gene)
    if tier == 'germline':
        ref_allele = GERMLINE_REF_ALLELE[chain]
        E = sub_lookup.get((ref_allele, chain, pos, mut_aa))
        if E is None:
            return None  # inaccessible: no single-step path from the reference germline codon
        pop['E_ab'] = float(E)
    else:
        pop['own_germline_aa'] = pop['germline_allele'].map(lambda a: aa_lookup.get((a, chain, pos)))
        pop = pop[pop['own_germline_aa'] == germ_aa].copy()
        pop['E_ab'] = pop['germline_allele'].map(lambda a: sub_lookup.get((a, chain, pos, mut_aa), 0.0))
        if len(pop) == 0 or pop['E_ab'].sum() == 0:
            return None  # inaccessible across the whole restricted family population
    pop['y'] = pop['mutations'].apply(lambda m: float(has_exact(m, pos, mut_aa)))
    pop['e_i'] = pop['n_mutations'] * pop['E_ab']
    return pop


def attach_clustering(pop, has_donor):
    """cluster_id = donor::clonotype (Wu/OAS) or clonotype alone (Cao);
    weight = 1/clone_size on that cluster, computed AFTER tier/restriction
    filtering (06d's with_weights convention)."""
    mode = 'donor_clonotype' if has_donor else 'clonotype'
    pop = pop.copy()
    pop['cluster_id'] = assign_cluster_id(pop, mode).to_numpy()
    work, weight = with_weights(pop, pop['cluster_id'], 'inverse_clone', [], None)
    work['weight'] = weight
    return work


# ====================================================================== estimator 1 =

def est_pooled(pop):
    Y, E = float(pop['y'].sum()), float(pop['e_i'].sum())
    return Y / E if E > 0 else np.nan, Y, E


def boot_pooled(sub):
    Y, E = float(sub['y'].sum()), float(sub['e_i'].sum())
    return {'estimate': Y / E if E > 0 else np.nan}


# ====================================================================== estimator 2 =

def est_clone_collapsed(pop):
    w = pop['weight'].to_numpy()
    Y = float((w * pop['y']).sum())
    E = float((w * pop['e_i']).sum())
    return Y / E if E > 0 else np.nan, Y, E


def boot_clone_collapsed(sub):
    w = sub['weight'].to_numpy()
    Y, E = float((w * sub['y']).sum()), float((w * sub['e_i']).sum())
    return {'estimate': Y / E if E > 0 else np.nan}


# ====================================================================== estimator 3 =

def per_donor_table(pop):
    rows = []
    for donor, grp in pop.groupby('donor'):
        w = grp['weight'].to_numpy()
        O_d = float((w * grp['y']).sum())
        Ex_d = float((w * grp['e_i']).sum())
        theta_d = np.log((O_d + 0.5) / (Ex_d + 0.5))
        v_d = 1.0 / (O_d + 0.5)
        rows.append({'donor': donor, 'O_d': O_d, 'Ex_d': Ex_d, 'theta_d': theta_d, 'v_d': v_d})
    return pd.DataFrame(rows)


def dl_combine(theta, v):
    """DerSimonian-Laird combine, spec's exact formula."""
    w0 = 1.0 / v
    theta_fix = float((w0 * theta).sum() / w0.sum())
    Q = float((w0 * (theta - theta_fix) ** 2).sum())
    D = len(theta)
    denom = w0.sum() - (w0 ** 2).sum() / w0.sum()
    tau2 = max(0.0, (Q - (D - 1)) / denom) if denom > 0 else 0.0
    w = 1.0 / (v + tau2)
    theta_pooled = float((w * theta).sum() / w.sum())
    return theta_pooled, tau2, Q, D


def est_two_stage_dl(donor_tab):
    D = len(donor_tab)
    if D < 2:
        return None
    theta_pooled, tau2, Q, D = dl_combine(donor_tab['theta_d'].to_numpy(), donor_tab['v_d'].to_numpy())
    frac_zero = float((donor_tab['O_d'] == 0).mean())
    flag = 'sparse_dl_unreliable' if (D < cfg.MIN_DONORS or frac_zero > SPARSE_DL_OBS_ZERO_FRAC) else ''
    return {'theta_pooled': theta_pooled, 'lambda': float(np.exp(theta_pooled)), 'tau2': tau2,
            'Q': Q, 'D': D, 'frac_donors_zero': frac_zero, 'flag': flag}


def boot_two_stage_dl(donor_tab, rng, n_boot):
    donors = donor_tab['donor'].to_numpy()
    theta_all = donor_tab['theta_d'].to_numpy()
    v_all = donor_tab['v_d'].to_numpy()
    n = len(donors)
    out_lambda, out_tau2 = [], []
    idx_all = np.arange(n)
    for _ in range(n_boot):
        samp = rng.choice(idx_all, size=n, replace=True)
        theta_pooled, tau2, _, _ = dl_combine(theta_all[samp], v_all[samp])
        out_lambda.append(np.exp(theta_pooled))
        out_tau2.append(tau2)
    return np.array(out_lambda), np.array(out_tau2)


# ====================================================================== estimator 4 =

class _OffsetPoissonBayesMixedGLM:
    """Mixin providing offset support for statsmodels' PoissonBayesMixedGLM
    (which has none -- see module docstring). Adds `offset` to the linear
    predictor at _lp_stats, the one place both vb_elbo and vb_elbo_grad
    route the mean structure through."""

    def _lp_stats(self, fep_mean, fep_sd, vc_mean, vc_sd):
        tm, tv = super()._lp_stats(fep_mean, fep_sd, vc_mean, vc_sd)
        return tm + self.offset, tv


def make_offset_glmm(endog, exog, exog_vc, ident, offset, vc_names=None, vcp_names=None):
    from statsmodels.genmod.bayes_mixed_glm import PoissonBayesMixedGLM

    class OffsetPoissonBayesMixedGLM(_OffsetPoissonBayesMixedGLM, PoissonBayesMixedGLM):
        pass

    model = OffsetPoissonBayesMixedGLM(endog, exog, exog_vc, ident,
                                        vc_names=vc_names, vcp_names=vcp_names)
    model.offset = np.asarray(offset)
    return model


def build_vc_indicator(labels):
    codes, uniques = pd.factorize(np.asarray(labels))
    n = len(codes)
    k = len(uniques)
    mat = sparse.csr_matrix((np.ones(n), (np.arange(n), codes)), shape=(n, k))
    return mat, uniques


def fit_glmm(pop, has_donor, seed):
    """y_i ~ Poisson(mu_i), log(mu_i) = log(e_i) + beta + u_d + v_c (nested,
    c = donor::clonotype); Cao drops u_d -> log(mu_i) = log(e_i) + beta + v_c
    (clonotype-RE only). Rows with e_i<=0 are dropped (log(0) is undefined;
    they carry zero information under this offset model regardless of beta).
    Returns a dict of results, or None if too few informative rows remain.
    """
    pop = pop[pop['e_i'] > 0].copy()
    n = len(pop)
    if n < 10:
        return None

    endog = pop['y'].to_numpy(dtype=float)
    offset = np.log(pop['e_i'].to_numpy(dtype=float))
    exog = np.ones((n, 1))

    if has_donor:
        donor_mat, donor_levels = build_vc_indicator(pop['donor'].to_numpy())
        clone_mat, clone_levels = build_vc_indicator(pop['cluster_id'].to_numpy())
        exog_vc = sparse.hstack([donor_mat, clone_mat]).tocsr()
        ident = np.concatenate([np.zeros(donor_mat.shape[1], dtype=int),
                                 np.ones(clone_mat.shape[1], dtype=int)])
        vcp_names = ['donor', 'clonotype']
        group_sizes = [donor_mat.shape[1], clone_mat.shape[1]]
    else:
        clone_mat, clone_levels = build_vc_indicator(pop['cluster_id'].to_numpy())
        exog_vc = clone_mat.tocsr()
        ident = np.zeros(clone_mat.shape[1], dtype=int)
        vcp_names = ['clonotype']
        group_sizes = [clone_mat.shape[1]]

    if any(gs < 2 for gs in group_sizes):
        return None  # a variance component needs >=2 levels to be identified

    model = make_offset_glmm(endog, exog, exog_vc, ident, offset,
                              vc_names=[f'vc{i}' for i in range(exog_vc.shape[1])],
                              vcp_names=vcp_names)
    rng_state = np.random.RandomState(seed)
    mean0 = rng_state.normal(scale=0.1, size=model.k_fep + model.k_vcp + model.k_vc)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            res = model.fit_vb(mean=mean0, fit_method='L-BFGS-B', minim_opts={'maxiter': 200})
        except Exception as e:
            return {'error': str(e)}

    beta = float(res.fe_mean[0])
    beta_sd = float(res.fe_sd[0])
    var_by_group = {name: float(np.exp(2 * res.vcp_mean[i])) for i, name in enumerate(vcp_names)}
    var_donor = var_by_group.get('donor', 0.0)
    var_clone = var_by_group.get('clonotype', 0.0)
    sigma2_tot = var_donor + var_clone
    singular = any(np.exp(res.vcp_mean[i]) < 1e-3 for i in range(len(vcp_names)))

    z = 1.959963984540054
    cond_est = float(np.exp(beta))
    cond_lo, cond_hi = float(np.exp(beta - z * beta_sd)), float(np.exp(beta + z * beta_sd))
    marg_log = beta + sigma2_tot / 2
    marg_est = float(np.exp(marg_log))
    # sigma^2's own posterior uncertainty is not propagated into this CI
    # (documented in the module docstring) -- only beta's SE is.
    marg_lo, marg_hi = float(np.exp(marg_log - z * beta_sd)), float(np.exp(marg_log + z * beta_sd))

    return {'n': n, 'beta': beta, 'beta_sd': beta_sd, 'var_donor': var_donor, 'var_clone': var_clone,
            'sigma2_tot': sigma2_tot, 'singular': singular,
            'conditional': (cond_est, cond_lo, cond_hi), 'marginal': (marg_est, marg_lo, marg_hi),
            'n_donor_levels': group_sizes[0] if has_donor else None,
            'n_clone_levels': group_sizes[-1]}


def self_test_glmm_offset():
    """Verify the offset wiring on a simulated null (y_i ~ Poisson(e_i)):
    recover beta~=0, exp(beta)~=1, before trusting any real fit."""
    rng = np.random.default_rng(RANDOM_SEED)
    n_donor, per_donor = 40, 15
    donor = np.repeat(np.arange(n_donor), per_donor)
    clonotype = np.array([f"d{d}_c{rng.integers(0, 3)}" for d in donor])
    e_i = rng.uniform(0.01, 0.3, size=len(donor))
    y_i = rng.poisson(e_i)

    pop = pd.DataFrame({'y': y_i, 'e_i': e_i, 'donor': donor})
    pop['cluster_id'] = pop['donor'].astype(str) + '::' + pd.Series(clonotype)
    res = fit_glmm(pop, has_donor=True, seed=RANDOM_SEED)
    if res is None or 'error' in res:
        print(f"GLMM SELF-TEST: FAILED to fit ({res}) -- GLMM disabled for this run.")
        return False
    cond_est = res['conditional'][0]
    ok = abs(np.log(cond_est)) < 0.5 and res['var_donor'] < 0.3 and res['var_clone'] < 0.3
    print(f"GLMM SELF-TEST (simulated null, y~Poisson(e)): exp(beta)={cond_est:.3f} "
          f"(expect ~1), var_donor={res['var_donor']:.4f}, var_clone={res['var_clone']:.4f} "
          f"(expect small) -> {'PASS' if ok else 'FAIL'}")
    return ok


# ====================================================================== CI wrapper =

def bootstrap_ci_13(pop, cluster_col, boot_fn, seed):
    rng = np.random.default_rng(seed)
    boot, _n_failed = cluster_bootstrap(pop, cluster_col, rng, N_BOOT, boot_fn)
    vals = boot.get('estimate', np.array([]))
    vals = vals[~np.isnan(vals)]
    return pct_ci(vals) if len(vals) else (np.nan, np.nan)


# ====================================================================== row builder =

def rows_for_focal(dataset_key, has_donor, chain, focal_type, focal_id, tier, confuser_excluded,
                    pop, seed_seq, glmm_enabled, note_prefix=''):
    rows = []

    def seed():
        return int(seed_seq.spawn(1)[0].generate_state(1)[0])

    n_antibodies = len(pop)
    n_donors = pop['donor'].nunique() if has_donor else 0
    n_clonotypes = pop['cluster_id'].nunique()

    def common(estimator, estimand):
        return dict(dataset=dataset_key, chain=chain, focal_type=focal_type, focal_id=focal_id,
                    tier=tier, confuser_excluded=confuser_excluded, estimator=estimator,
                    estimand=estimand, n_antibodies=n_antibodies, n_donors=n_donors,
                    n_clonotypes=n_clonotypes, var_donor=np.nan, var_clone=np.nan, tau2=np.nan,
                    flag='', note=note_prefix)

    # ---- 1. pooled ----
    est, Y, E = est_pooled(pop)
    ci = bootstrap_ci_13(pop, 'donor' if has_donor else 'clonotype', boot_pooled, seed())
    r = common('pooled', 'marginal')
    r.update(estimate=est, ci_low=ci[0], ci_high=ci[1], note=note_prefix + f'obs={Y:.1f},exp={E:.3f}')
    rows.append(r)

    # ---- 2. clone_collapsed ----
    est2, Y2, E2 = est_clone_collapsed(pop)
    ci2 = bootstrap_ci_13(pop, 'donor' if has_donor else 'clonotype', boot_clone_collapsed, seed())
    r = common('clone_collapsed', 'marginal')
    r.update(estimate=est2, ci_low=ci2[0], ci_high=ci2[1],
              note=note_prefix + f'pooled->clone_collapsed delta={est2 - est:+.3f}')
    rows.append(r)

    tau2 = np.nan
    if has_donor:
        donor_tab = per_donor_table(pop)
        dl = est_two_stage_dl(donor_tab)
        if dl is not None:
            tau2 = dl['tau2']
            boot_lambda, boot_tau2 = boot_two_stage_dl(donor_tab, np.random.default_rng(seed()), N_BOOT)
            ci3 = pct_ci(boot_lambda)
            r = common('two_stage_dl', 'marginal')
            r.update(estimate=dl['lambda'], ci_low=ci3[0], ci_high=ci3[1], tau2=dl['tau2'],
                      flag=dl['flag'], note=note_prefix + f"D={dl['D']},Q={dl['Q']:.2f},"
                      f"frac_donors_O=0={dl['frac_donors_zero']:.2f}")
            rows.append(r)
            # conditional_approx: exp(theta_pooled - tau2/2), tau2 ~= var_donor on log scale
            cond_approx = float(np.exp(dl['theta_pooled'] - dl['tau2'] / 2))
            cond_approx_boot = np.exp(np.log(np.clip(boot_lambda, 1e-300, None)) - boot_tau2 / 2)
            ci3b = pct_ci(cond_approx_boot)
            r = common('two_stage_dl', 'conditional_approx')
            r.update(estimate=cond_approx, ci_low=ci3b[0], ci_high=ci3b[1], tau2=dl['tau2'],
                      flag=dl['flag'], note=note_prefix + 'exp(theta_pooled - tau2/2)')
            rows.append(r)
        else:
            r = common('two_stage_dl', 'marginal')
            r.update(estimate=np.nan, ci_low=np.nan, ci_high=np.nan, flag='sparse_dl_unreliable',
                      note=note_prefix + 'fewer than 2 donors with data')
            rows.append(r)

    # ---- 4. glmm ----
    if glmm_enabled:
        glmm_res = fit_glmm(pop, has_donor, seed())
        if glmm_res is None:
            r = common('glmm', 'marginal')
            r.update(estimate=np.nan, ci_low=np.nan, ci_high=np.nan, flag='singular_fit',
                      note=note_prefix + 'too few rows/levels to identify a variance component')
            rows.append(r)
        elif 'error' in glmm_res:
            r = common('glmm', 'marginal')
            r.update(estimate=np.nan, ci_low=np.nan, ci_high=np.nan, flag='singular_fit',
                      note=note_prefix + f"fit failed: {glmm_res['error'][:200]}")
            rows.append(r)
        else:
            flag = 'singular_fit' if glmm_res['singular'] else ''
            cond, cond_lo, cond_hi = glmm_res['conditional']
            marg, marg_lo, marg_hi = glmm_res['marginal']
            r = common('glmm', 'conditional')
            r.update(estimate=cond, ci_low=cond_lo, ci_high=cond_hi, var_donor=glmm_res['var_donor'],
                      var_clone=glmm_res['var_clone'], flag=flag,
                      note=note_prefix + f"beta={glmm_res['beta']:.4f}+-{glmm_res['beta_sd']:.4f}")
            rows.append(r)
            r = common('glmm', 'marginal')
            r.update(estimate=marg, ci_low=marg_lo, ci_high=marg_hi, var_donor=glmm_res['var_donor'],
                      var_clone=glmm_res['var_clone'], flag=flag,
                      note=note_prefix + f"sigma2_tot={glmm_res['sigma2_tot']:.4f}")
            rows.append(r)

    if not has_donor:
        for r in rows:
            r['flag'] = (r['flag'] + ';no_donor').strip(';') if r['flag'] else 'no_donor'

    return rows, tau2


# =========================================================================== main =

def inaccessible_row(dataset_key, chain, focal_id, note):
    return dict(dataset=dataset_key, chain=chain, focal_type='substitution', focal_id=focal_id,
                tier='germline', confuser_excluded=False, estimator='', estimand='',
                estimate=np.nan, ci_low=np.nan, ci_high=np.nan, n_antibodies=np.nan,
                n_donors=np.nan, n_clonotypes=np.nan, var_donor=np.nan, var_clone=np.nan,
                tau2=np.nan, flag='inaccessible', note=note)


def main():
    cfg.ensure_dirs()
    print("=" * 70)
    glmm_enabled = self_test_glmm_offset()
    if not glmm_enabled:
        print("GLMM disabled for this run -- reporting estimators 1-3 only, per spec's "
              "explicit fallback instruction.")

    pos_lookup, aa_lookup, sub_lookup = load_lookups()
    datasets = load_datasets()
    seed_seq = np.random.SeedSequence(RANDOM_SEED)

    all_rows = []

    for dataset_key, d in datasets.items():
        has_donor = d['has_donor']
        df = d['df']
        print(f"\n{'=' * 70}\nDATASET: {dataset_key} (has_donor={has_donor})")

        # ---------------------------------------------------- position-level --
        for chain, nodes in [('HC', HC_NODES), ('LC', LC_NODES)]:
            germline_gene = GERMLINE_GENE[chain]
            for pos in nodes:
                for tier in TIERS:
                    confuser_settings = [False] if tier == 'germline' else [True, False]
                    for confuser_excluded in confuser_settings:
                        pop = build_position_population(df, chain, pos, tier, confuser_excluded,
                                                          pos_lookup, germline_gene)
                        if len(pop) == 0 or pop['e_i'].sum() == 0:
                            continue
                        pop = attach_clustering(pop, has_donor)
                        rows, _ = rows_for_focal(dataset_key, has_donor, chain, 'position', pos,
                                                  tier, confuser_excluded, pop, seed_seq, glmm_enabled)
                        all_rows.extend(rows)
                print(f"  position {chain} {pos}: done")

        # ------------------------------------------------- substitution-level --
        for chain, pos, germ_aa, mut_aa in FOCAL_SUBS:
            sub_label = f'{germ_aa}{pos}{mut_aa}'
            germline_gene = GERMLINE_GENE[chain]
            for tier in TIERS:
                confuser_settings = [False] if tier == 'germline' else [True, False]
                for confuser_excluded in confuser_settings:
                    pop = build_substitution_population(df, chain, pos, germ_aa, mut_aa, tier,
                                                         confuser_excluded, pos_lookup, aa_lookup,
                                                         sub_lookup, germline_gene)
                    if pop is None or len(pop) == 0:
                        continue
                    pop = attach_clustering(pop, has_donor)
                    rows, _ = rows_for_focal(dataset_key, has_donor, chain, 'substitution', sub_label,
                                              tier, confuser_excluded, pop, seed_seq, glmm_enabled)
                    all_rows.extend(rows)
            print(f"  substitution {sub_label}: done")

        # ------------------------------------- inaccessible / n_terminal, germline only --
        for chain, pos, germ_aa, mut_aa in INACCESSIBLE_SUBS:
            sub_label = f'{germ_aa}{pos}{mut_aa}'
            ref_allele = GERMLINE_REF_ALLELE[chain]
            e_check = sub_lookup.get((ref_allele, chain, pos, mut_aa))
            assert e_check is None, f"{sub_label} expected S5F-inaccessible but found E={e_check}"
            all_rows.append(inaccessible_row(dataset_key, chain, sub_label,
                             f'{sub_label}: no single-step nt path from the reference germline codon'))
            print(f"  {sub_label}: inaccessible (flagged, no estimate)")

        for chain, pos, germ_aa, mut_aa in NTERM_SUBS:
            sub_label = f'{germ_aa}{pos}{mut_aa}'
            germline_gene = GERMLINE_GENE[chain]
            pop = build_substitution_population(df, chain, pos, germ_aa, mut_aa, 'germline', False,
                                                 pos_lookup, aa_lookup, sub_lookup, germline_gene)
            if pop is None or len(pop) == 0:
                continue
            pop = attach_clustering(pop, has_donor)
            rows, _ = rows_for_focal(dataset_key, has_donor, chain, 'substitution', sub_label,
                                      'germline', False, pop, seed_seq, glmm_enabled,
                                      note_prefix='n_terminal;')
            for r in rows:
                r['flag'] = (r['flag'] + ';n_terminal').strip(';') if r['flag'] else 'n_terminal'
            all_rows.extend(rows)
            print(f"  {sub_label}: n_terminal (computed, flagged)")

    out = pd.DataFrame(all_rows)
    out_path = cfg.RESULT / 'enrichment_estimator_comparison.tsv'
    out.to_csv(out_path, sep='\t', index=False)
    print(f"\nwrote: {out_path} ({len(out)} rows)")

    verify(out)
    make_figure(out)


# ========================================================================= verify =

def verify(out):
    print("\n" + "=" * 70)
    print("VERIFY 1 -- pooled reproduces 08/13/14 numbers to 1e-6:")
    cited_sub = {'S55G': 4.21, 'Y58F': 4.11, 'V28I': 4.90, 'Y32F': 2.72}
    for sub_label, cited in cited_sub.items():
        row = out[(out.dataset == 'oas_switched') & (out.focal_type == 'substitution') &
                   (out.focal_id == sub_label) & (out.tier == 'germline') & (out.estimator == 'pooled')]
        if len(row) == 0:
            print(f"  {sub_label}: NO ROW FOUND")
            continue
        est = row['estimate'].iloc[0]
        ok = abs(est - cited) < 0.01
        print(f"  {sub_label}: computed={est:.4f} (08/13 cite {cited})  {'OK' if ok else '** MISMATCH **'}")

    pos_ref = pd.read_csv(cfg.RESULT / 'position_s5f_enrichment.tsv', sep='\t', dtype={'kabat_pos': str})
    print("\n  position-level pooled vs position_s5f_enrichment.tsv (germline tier, OAS-switched):")
    for chain, pos in [('HC', '51'), ('HC', '55'), ('HC', '58'), ('LC', '28'), ('LC', '32')]:
        ref_row = pos_ref[(pos_ref.chain == chain) & (pos_ref.kabat_pos == pos) & (pos_ref.tier == 'germline')]
        row = out[(out.dataset == 'oas_switched') & (out.focal_type == 'position') &
                   (out.focal_id == pos) & (out.chain == chain) & (out.tier == 'germline') &
                   (out.estimator == 'pooled')]
        if len(ref_row) == 0 or len(row) == 0:
            print(f"  {chain} {pos}: reference or computed row missing")
            continue
        ref_val, got = ref_row['enrichment'].iloc[0], row['estimate'].iloc[0]
        ok = abs(ref_val - got) < 1e-6
        print(f"  {chain} {pos}: computed={got:.6f} reference={ref_val:.6f}  {'OK' if ok else '** MISMATCH **'}")

    print("\nVERIFY 2 -- pooled -> clone_collapsed delta (expansion magnitude), by focal/dataset:")
    cc = out[out.estimator.isin(['pooled', 'clone_collapsed']) & (out.tier == 'family') &
             (out.confuser_excluded == False)]
    piv = cc.pivot_table(index=['dataset', 'chain', 'focal_type', 'focal_id'], columns='estimator',
                          values='estimate')
    if 'pooled' in piv.columns and 'clone_collapsed' in piv.columns:
        piv['delta'] = piv['clone_collapsed'] - piv['pooled']
        print(piv.dropna().to_string())

    print("\nVERIFY 3 -- two_stage_dl[marginal] vs glmm[marginal] agreement (family, Wu/OAS):")
    for dataset_key in ('wu', 'oas_switched'):
        dl = out[(out.dataset == dataset_key) & (out.estimator == 'two_stage_dl') &
                 (out.estimand == 'marginal') & (out.tier == 'family') & (out.confuser_excluded == False)]
        gl = out[(out.dataset == dataset_key) & (out.estimator == 'glmm') &
                 (out.estimand == 'marginal') & (out.tier == 'family') & (out.confuser_excluded == False)]
        merged = dl.merge(gl, on=['chain', 'focal_type', 'focal_id'], suffixes=('_dl', '_glmm'))
        if len(merged):
            print(f"\n  {dataset_key}:")
            print(merged[['chain', 'focal_id', 'estimate_dl', 'estimate_glmm']].to_string(index=False))

    print("\nVERIFY 4 -- Cao rows present, correctly restricted estimator set:")
    cao = out[out.dataset == 'cao_main']
    print(f"  Cao rows: {len(cao)}, estimators present: {sorted(cao.estimator.unique())}")
    bad = cao[cao.estimator.isin(['two_stage_dl'])]
    print(f"  two_stage_dl rows in Cao (expect 0): {len(bad)}")
    bad2 = cao[(cao.estimator == 'glmm') & (cao.estimand == 'conditional') & (cao.flag.str.contains('donor', na=False))]
    print(f"  Cao all no_donor-flagged where applicable: "
          f"{(cao['flag'].str.contains('no_donor', na=False)).sum()} / {len(cao[cao.estimator != ''])}")

    print("\nVERIFY 5 -- I51Y / V3R inaccessible, no estimate; Q1E / E1A n_terminal flag, computed:")
    inacc = out[out.flag.str.contains('inaccessible', na=False)]
    print(inacc[['dataset', 'chain', 'focal_id', 'flag', 'note']].drop_duplicates(subset=['dataset', 'focal_id']).to_string(index=False))
    nterm = out[out.flag.str.contains('n_terminal', na=False)]
    print(f"\n  n_terminal rows: {len(nterm)} (expect nonzero -- Q1E/E1A computed, flagged)")


# ========================================================================= figure =

def make_figure(out):
    e = out[out.estimator != ''].copy()
    e = e[(e.confuser_excluded == False)]

    focal_ids = list(dict.fromkeys(e[e.focal_type == 'position']['focal_id'])) + \
        list(dict.fromkeys(e[e.focal_type == 'substitution']['focal_id']))
    datasets = ['wu', 'oas_switched', 'cao_main']
    estimator_colors = {'pooled': '#4477AA', 'clone_collapsed': '#66CCEE',
                        'two_stage_dl': '#CCBB44', 'glmm': '#CC3311'}
    estimand_marker = {'marginal': 'o', 'conditional': 's', 'conditional_approx': '^'}

    rows_per_focal = 2  # germline + family
    n_focal = len(focal_ids)
    fig_h = max(6.0, 0.55 * n_focal * rows_per_focal + 1.0)
    fig_w = 11.0
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = GridSpec(1, len(datasets), figure=fig, left=1.6 / fig_w, right=1 - 0.2 / fig_w,
                  top=1 - 0.5 / fig_h, bottom=0.5 / fig_h, wspace=0.15)

    y_labels, y_positions = [], []
    yi = 0
    label_map = {}
    for fid in focal_ids:
        for tier in ['germline', 'family']:
            label_map[(fid, tier)] = yi
            y_labels.append(f"{fid} | {tier}")
            y_positions.append(yi)
            yi += 1

    for di, dataset_key in enumerate(datasets):
        ax = fig.add_subplot(gs[0, di])
        sub = e[e.dataset == dataset_key]
        for _, r in sub.iterrows():
            key = (r['focal_id'], r['tier'])
            if key not in label_map:
                continue
            y = label_map[key]
            jitter = {'pooled': -0.25, 'clone_collapsed': -0.1, 'two_stage_dl': 0.1, 'glmm': 0.25}.get(r['estimator'], 0)
            if r['estimand'] == 'conditional':
                jitter += 0.03
            color = estimator_colors.get(r['estimator'], 'gray')
            marker = estimand_marker.get(r['estimand'], 'o')
            est, lo, hi = r['estimate'], r['ci_low'], r['ci_high']
            if pd.isna(est):
                continue
            yv = y + jitter
            if pd.notna(lo) and pd.notna(hi):
                ax.plot([max(lo, 1e-3), min(hi, 50)], [yv, yv], color=color, linewidth=0.7, alpha=0.6, zorder=1)
            ax.scatter([np.clip(est, 1e-3, 50)], [yv], s=10, color=color, marker=marker, zorder=2)
        ax.axvline(1, color='black', linewidth=0.5, linestyle='--')
        ax.set_xscale('log')
        ax.set_xlim(0.1, 20)
        ax.set_title(dataset_key, fontsize=8.5)
        ax.set_yticks(y_positions)
        if di == 0:
            ax.set_yticklabels(y_labels, fontsize=6)
        else:
            ax.set_yticklabels([])
        ax.invert_yaxis()
        ax.set_xlabel('enrichment', fontsize=7)

    legend_elems = [plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=c, label=est, markersize=5)
                    for est, c in estimator_colors.items()]
    fig.legend(handles=legend_elems, loc='upper center', ncol=4, fontsize=7, bbox_to_anchor=(0.5, 1.0))
    fig.suptitle('FS_estimator_comparison -- diagnostic (triage, confuser_excluded=False shown)',
                 fontsize=9, y=1.03)

    for ext, dpi in [('pdf', PDF_DPI), ('png', PNG_DPI)]:
        path = cfg.FIGURES / f'FS_estimator_comparison.{ext}'
        fig.savefig(path, dpi=dpi, bbox_inches='tight')
        print(f"wrote: {path}")
    plt.close(fig)


if __name__ == "__main__":
    main()
