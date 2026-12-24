"""
06c_load_line_gradient.py

Continuous-load replacement for 06_cooccurrence.py's quartile-binned
Mantel-Haenszel test of the position-51 / HCDR2 co-occurrence gradient.
Additive script -- 06_cooccurrence.py is NOT modified. Standalone,
numbered after 06b.

Two fixes over the old test:

  Q1 -- load definition. 06's `mantel_haenszel_both_vs_neither()` bins on
  `n_mutations`, which INCLUDES positions 51/55/58 -- the outcome and the
  exposure are inside the "control" variable. Here, background load
  `L = n_mutations - has_51 - has_55 - has_58` (clipped at 0) excludes both.

  Q2 -- continuous load, not quartile bins. Load is a small-integer count;
  quartile bins collapse it into 4 coarse strata. Here the load-line is
  continuous: logit P(has_51) = f(L), with group (neither/single/both) and
  a load x group interaction, fit by GLM with donor-clustered SEs.

Primary inference (Step B) is the joint logistic model with the
interaction; Step A's baseline (neither-group-only) load-line is used only
to produce p_base(L) for the excess-count statistic and the figure -- it is
not itself the inferential claim. Step C (within-load-strata permutation,
refit each time) and Step D (donor bootstrap) provide non-parametric
confirmation and CIs.

`has_any_at_position()` and the POS51/POS55/POS58 labels are imported
directly from 06_cooccurrence.py (not re-implemented) so position calls are
byte-identical between the two scripts.

Inputs:
    result/shm_calls_full.tsv   (from 02)

Outputs:
    result/cooccurrence_load_line.tsv   tier x group/interaction/excess rows
    qc/load_line_baseline_fit.tsv       baseline (neither) fit + p_base(L)
    qc/load_line_group_counts.tsv       tier x integer-load x group counts
    figures/F4_load_line.(pdf|png)              family tier (headline)
    figures/F4_load_line_germline.(pdf|png)     germline tier (supplement)
    result/SUMMARY_06c.md               headline numbers, old-vs-new OR
"""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from patsy import dmatrix
from scipy import stats
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.proportion import proportion_confint

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from config_import import cfg

# --- reuse 06_cooccurrence.py's position-call logic, byte-identically -----
_spec06 = importlib.util.spec_from_file_location(
    "cooccurrence06", Path(__file__).resolve().parent / "06_cooccurrence.py")
cooc06 = importlib.util.module_from_spec(_spec06)
_spec06.loader.exec_module(cooc06)
has_any_at_position = cooc06.has_any_at_position
POS51, POS55, POS58 = cooc06.POS51, cooc06.POS55, cooc06.POS58

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['pdf.fonttype'] = 42
PNG_DPI = 600
PDF_DPI = 2000

TIERS = [('germline_IGHV3-33', 'IGHV3-33'), ('family_IGHV3', 'IGHV3-')]

# column order used by every design matrix below -- keep in sync with the
# index constants (IDX_*) used to pull coefficients back out.
IDX_INTERCEPT, IDX_L, IDX_SINGLE, IDX_BOTH, IDX_SINGLE_L, IDX_BOTH_L = range(6)


# ------------------------------------------------------------- population --

def load_population(calls, prefix):
    """HC, natural-somatic, status ok/no_allele_fallback, germline_gene
    startswith `prefix` -- same filter as 06_cooccurrence.load_hc_population.
    """
    natural = calls[calls['is_natural_somatic'] & (calls['chain'] == 'HC') &
                     calls['status'].isin(['ok', 'no_allele_fallback'])]
    pop = natural[natural['germline_gene'].str.startswith(prefix)].copy()
    pop['n_mutations'] = pop['n_mutations'].astype(int)
    pop['has_51'] = pop['mutations'].apply(lambda m: has_any_at_position(m, POS51))
    pop['has_55'] = pop['mutations'].apply(lambda m: has_any_at_position(m, POS55))
    pop['has_58'] = pop['mutations'].apply(lambda m: has_any_at_position(m, POS58))

    # Q1 fix: background load excludes the outcome (51) and the exposure (55/58)
    pop['L'] = (pop['n_mutations'] - pop['has_51'].astype(int)
                - pop['has_55'].astype(int) - pop['has_58'].astype(int)).clip(lower=0)

    def grp(row):
        if row['has_55'] and row['has_58']:
            return 'both'
        if row['has_55'] or row['has_58']:
            return 'single'
        return 'neither'

    pop['group'] = pd.Categorical(pop.apply(grp, axis=1),
                                   categories=['neither', 'single', 'both'])
    return pop


def group_counts_table(pop, tier):
    rows = []
    for g in ['neither', 'single', 'both']:
        sub = pop[pop['group'] == g]
        rows.append({
            'tier': tier, 'group': g, 'n_antibodies': len(sub),
            'n_donors': sub['donor'].nunique(), 'n_has_51': int(sub['has_51'].sum()),
            'observed_51_rate': sub['has_51'].mean() if len(sub) else np.nan,
            'mean_L': sub['L'].mean() if len(sub) else np.nan,
        })
    return pd.DataFrame(rows)


def load_group_counts_table(pop, tier):
    rows = []
    for L_val, sub_L in pop.groupby('L'):
        for g in ['neither', 'single', 'both']:
            sub = sub_L[sub_L['group'] == g]
            rows.append({'tier': tier, 'L': int(L_val), 'group': g,
                         'n': len(sub), 'n_has_51': int(sub['has_51'].sum())})
    return pd.DataFrame(rows)


# ----------------------------------------------- Step A: baseline load-line --

def fit_baseline(pop):
    """Fit on the 'neither' group only: linear and natural-cubic-spline
    (df=4) logit models of P(has_51) ~ L, with an LRT justifying linear vs
    spline. Returns a dict including p_base(L), the chosen baseline
    function (linear unless the spline LRT is significant at p<0.05).
    """
    neither = pop[pop['group'] == 'neither']
    y = neither['has_51'].astype(int).to_numpy()
    L = neither['L'].to_numpy(dtype=float)

    X_lin = sm.add_constant(L, has_constant='add')
    m_lin = sm.GLM(y, X_lin, family=sm.families.Binomial()).fit()

    basis = dmatrix("cr(L, df=4)", {"L": L}, return_type='dataframe')
    X_spl = sm.add_constant(basis.to_numpy(), has_constant='add')
    m_spl = sm.GLM(y, X_spl, family=sm.families.Binomial()).fit()

    lrt_stat = 2 * (m_spl.llf - m_lin.llf)
    df_diff = X_spl.shape[1] - X_lin.shape[1]
    lrt_p = stats.chi2.sf(lrt_stat, df_diff)
    design_info = basis.design_info

    # Load is a small-integer count with a long, sparse tail (singleton L
    # values with y=0 are common past ~15-20) -- the df=4 spline can hit
    # quasi-separation there, diverging to huge coefficients (~1e12) that
    # still LOOK smooth in-sample but make the AIC/LRT meaningless. Gate
    # spline selection on convergence, not just the LRT p-value.
    spline_converged = bool(getattr(m_spl, 'converged', True)) and np.all(np.isfinite(m_spl.params)) \
        and np.max(np.abs(m_spl.params)) < 1e6
    if not spline_converged:
        print("  WARNING: spline baseline fit did not converge (quasi-separation in the "
              "sparse load tail, max|coef|=%.3g) -- its AIC/LRT are unreliable; "
              "forcing linear baseline" % np.max(np.abs(m_spl.params)))
        use_spline = False
    else:
        use_spline = lrt_p < 0.05

    def p_base(L_arr):
        L_arr = np.asarray(L_arr, dtype=float)
        if use_spline:
            new_basis = dmatrix(design_info, {"L": L_arr}, return_type='dataframe')
            X_new = sm.add_constant(new_basis.to_numpy(), has_constant='add')
            return m_spl.predict(X_new)
        X_new = sm.add_constant(L_arr, has_constant='add')
        return m_lin.predict(X_new)

    return {
        'm_lin': m_lin, 'm_spl': m_spl, 'lrt_stat': lrt_stat, 'df_diff': df_diff,
        'lrt_p': lrt_p, 'use_spline': use_spline, 'spline_converged': spline_converged,
        'p_base': p_base, 'n_neither': len(neither),
        'L_observed': np.sort(neither['L'].unique()),
    }


# ----------------------------------------------- Step B: joint interaction --

def design_from_group(L_arr, group_arr):
    is_single = (group_arr == 'single').astype(float)
    is_both = (group_arr == 'both').astype(float)
    return np.column_stack([np.ones(len(L_arr)), L_arr, is_single, is_both,
                             is_single * L_arr, is_both * L_arr])


def fit_joint_model(L_arr, y_arr, group_arr, donor_arr=None):
    X = design_from_group(L_arr, group_arr)
    if donor_arr is not None:
        m_full = sm.GLM(y_arr, X, family=sm.families.Binomial()).fit(
            cov_type='cluster', cov_kwds={'groups': donor_arr})
        m_noint = sm.GLM(y_arr, X[:, :4], family=sm.families.Binomial()).fit(
            cov_type='cluster', cov_kwds={'groups': donor_arr})
    else:
        m_full = sm.GLM(y_arr, X, family=sm.families.Binomial()).fit()
        m_noint = sm.GLM(y_arr, X[:, :4], family=sm.families.Binomial()).fit()
    return m_full, m_noint


# -------------------------------------------- Step C: load-line permutation --

def make_strata_indices(L_arr):
    """Index groups of rows sharing the same integer load, precomputed once
    so the permutation loop only has to shuffle within each stratum.
    """
    order = np.argsort(L_arr, kind='stable')
    L_sorted = L_arr[order]
    uniq, start_idx = np.unique(L_sorted, return_index=True)
    boundaries = list(start_idx) + [len(L_sorted)]
    return [order[boundaries[k]:boundaries[k + 1]] for k in range(len(uniq))]


def permute_within_strata(group_arr, strata_indices, rng):
    out = group_arr.copy()
    for idx in strata_indices:
        if len(idx) > 1:
            out[idx] = rng.permutation(out[idx])
    return out


def run_permutation(L_arr, y_arr, group_arr, p_base, rng, n_perm):
    strata_indices = make_strata_indices(L_arr)
    beta_s = np.full(n_perm, np.nan)
    beta_b = np.full(n_perm, np.nan)
    beta_sL = np.full(n_perm, np.nan)
    beta_bL = np.full(n_perm, np.nan)
    excess = np.full(n_perm, np.nan)
    n_failed = 0
    for i in range(n_perm):
        pg = permute_within_strata(group_arr, strata_indices, rng)
        X = design_from_group(L_arr, pg)
        try:
            m = sm.GLM(y_arr, X, family=sm.families.Binomial()).fit()
            beta_s[i], beta_b[i] = m.params[IDX_SINGLE], m.params[IDX_BOTH]
            beta_sL[i], beta_bL[i] = m.params[IDX_SINGLE_L], m.params[IDX_BOTH_L]
        except Exception:
            n_failed += 1
        both_mask = pg == 'both'
        excess[i] = (y_arr[both_mask] - p_base(L_arr[both_mask])).sum() if both_mask.any() else 0.0
    if n_failed:
        print(f"  WARNING: {n_failed}/{n_perm} permutation refits failed to converge")
    return {'beta_s': beta_s, 'beta_b': beta_b, 'beta_sL': beta_sL, 'beta_bL': beta_bL,
            'excess': excess}


def two_sided_perm_p(null, observed):
    null = null[~np.isnan(null)]
    if len(null) == 0:
        return np.nan
    return (np.sum(np.abs(null) >= np.abs(observed)) + 1) / (len(null) + 1)


# -------------------------------------------------- Step D: donor bootstrap --

def run_bootstrap(L_arr, y_arr, group_arr, donor_arr, p_base, rng, n_boot):
    donors_unique = np.unique(donor_arr)
    donor_to_idx = {d: np.flatnonzero(donor_arr == d) for d in donors_unique}
    n_donors = len(donors_unique)

    beta_s = np.full(n_boot, np.nan)
    beta_b = np.full(n_boot, np.nan)
    beta_sL = np.full(n_boot, np.nan)
    beta_bL = np.full(n_boot, np.nan)
    excess = np.full(n_boot, np.nan)
    n_failed = 0
    for i in range(n_boot):
        sampled = rng.choice(donors_unique, size=n_donors, replace=True)
        idx = np.concatenate([donor_to_idx[d] for d in sampled])
        Lb, yb, gb = L_arr[idx], y_arr[idx], group_arr[idx]
        if len(np.unique(gb)) < 3:
            n_failed += 1
            continue
        X = design_from_group(Lb, gb)
        try:
            m = sm.GLM(yb, X, family=sm.families.Binomial()).fit()
            beta_s[i], beta_b[i] = m.params[IDX_SINGLE], m.params[IDX_BOTH]
            beta_sL[i], beta_bL[i] = m.params[IDX_SINGLE_L], m.params[IDX_BOTH_L]
        except Exception:
            n_failed += 1
            continue
        both_mask = gb == 'both'
        excess[i] = (yb[both_mask] - p_base(Lb[both_mask])).sum() if both_mask.any() else 0.0
    if n_failed:
        print(f"  note: {n_failed}/{n_boot} bootstrap resamples skipped "
              f"(missing a group -- expected when a group is small)")
    return {'beta_s': beta_s, 'beta_b': beta_b, 'beta_sL': beta_sL, 'beta_bL': beta_bL,
            'excess': excess}


def pct_ci(arr, lo=2.5, hi=97.5):
    arr = arr[~np.isnan(arr)]
    if len(arr) == 0:
        return np.nan, np.nan
    a, b = np.nanpercentile(arr, [lo, hi])
    return float(a), float(b)


# --------------------------------------------- old quartile-binned MH test --

def mantel_haenszel_both_vs_neither(pop, n_bins=4):
    """Recompute 06_cooccurrence.py's quartile-binned MH OR (on raw
    n_mutations, NOT the Q1-corrected background load) inside this script,
    per validation assert 4, so old-vs-new sits side by side for any tier
    (06 only ever computed this for the family tier).
    """
    pop = pop.copy()
    try:
        pop['load_bin'] = pd.qcut(pop['n_mutations'], n_bins, duplicates='drop')
    except ValueError:
        return np.nan, np.nan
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
    if not tables:
        return np.nan, np.nan
    st = StratifiedTable(tables)
    test = st.test_null_odds()
    return float(st.oddsratio_pooled), float(test.pvalue)


def load_fix_diagnostic(pop):
    """Validation assert 3: show the load fix actually bites for the
    'both' group -- mean total n_mutations vs mean background L, and the
    fraction of 'both' antibodies whose quartile membership changes when
    switching total->background load.
    """
    both = pop['group'] == 'both'
    mean_total = pop.loc[both, 'n_mutations'].mean()
    mean_L = pop.loc[both, 'L'].mean()
    try:
        old_bins = pd.qcut(pop['n_mutations'], 4, duplicates='drop').cat.codes
        new_bins = pd.qcut(pop['L'], 4, duplicates='drop').cat.codes
        frac_changed = (old_bins[both] != new_bins[both]).mean()
    except ValueError:
        frac_changed = np.nan
    return mean_total, mean_L, frac_changed


# ------------------------------------------------------------------ figure --

def binomial_ci_per_cell(n, k):
    if n == 0:
        return np.nan, np.nan
    return proportion_confint(k, n, method='wilson')


def logit(p, eps=1e-4):
    p = np.clip(p, eps, 1 - eps)
    return np.log(p / (1 - p))


def display_load(L):
    """Pool L >= LOAD_CAP into one tail group, positioned at its own mean."""
    return np.minimum(L, cfg.LOAD_CAP)


def make_figure(pop, p_base, m_full, perm, boot, tier_label, descriptive_only,
                 interaction_p, out_path_stub):
    pop = pop.copy()
    pop['L_disp'] = display_load(pop['L'])

    colors = {'neither': '#4477AA', 'single': '#CCBB44', 'both': '#CC3311'}
    rows_by_group = {}
    for g in ['neither', 'single', 'both']:
        sub = pop[pop['group'] == g]
        pts = []
        for Ld, s in sub.groupby('L_disp'):
            n = len(s)
            k = int(s['has_51'].sum())
            lo, hi = binomial_ci_per_cell(n, k)
            x = s['L'].mean() if Ld >= cfg.LOAD_CAP else Ld
            pts.append({'x': x, 'n': n, 'rate': k / n, 'ci_lo': lo, 'ci_hi': hi})
        rows_by_group[g] = pd.DataFrame(pts).sort_values('x') if pts else pd.DataFrame()

    n_max = max((df['n'].max() for df in rows_by_group.values() if len(df)), default=1)
    area_scale = 220.0 / n_max

    # draw the baseline line across the DISPLAYED x-range (points, including
    # the pooled tail bucket's true mean) -- not pop['L'].max(), which can be
    # a single extreme-outlier antibody far beyond anything actually plotted
    x_max_plotted = max((df['x'].max() for df in rows_by_group.values() if len(df)), default=cfg.LOAD_CAP)
    L_line = np.linspace(0, x_max_plotted * 1.08, 200)
    p_line = p_base(L_line)

    # figsize in inches; GridSpec margins given as fractions of that figsize,
    # so a fixed figsize <-> fixed inch margin (house convention, see 09_figures.py)
    fig_w, fig_h = 6.5, 7.5
    left_in, right_in, top_in, bottom_in = 0.7, 0.3, 0.45, 0.55
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = GridSpec(2, 1, figure=fig,
                  left=left_in / fig_w, right=1 - right_in / fig_w,
                  top=1 - top_in / fig_h, bottom=bottom_in / fig_h, hspace=0.3)
    ax_p = fig.add_subplot(gs[0])
    ax_logit = fig.add_subplot(gs[1])

    for g in ['neither', 'single', 'both']:
        df = rows_by_group[g]
        if len(df) == 0:
            continue
        # clip: Wilson CI bounds can be off the point estimate by ~1e-17 float
        # noise at rate==0 or 1, which matplotlib's errorbar rejects outright
        yerr_lo = (df['rate'] - df['ci_lo']).clip(lower=0)
        yerr_hi = (df['ci_hi'] - df['rate']).clip(lower=0)
        ax_p.errorbar(df['x'], df['rate'], yerr=[yerr_lo, yerr_hi], fmt='none',
                      ecolor=colors[g], elinewidth=0.8, capsize=2, zorder=2)
        ax_p.scatter(df['x'], df['rate'], s=df['n'] * area_scale, color=colors[g],
                     label=g, alpha=0.85, edgecolor='white', linewidth=0.5, zorder=3)

        logit_rate = logit(df['rate'].to_numpy())
        logit_lo = logit(df['ci_lo'].to_numpy())
        logit_hi = logit(df['ci_hi'].to_numpy())
        logit_yerr_lo = np.clip(logit_rate - logit_lo, 0, None)
        logit_yerr_hi = np.clip(logit_hi - logit_rate, 0, None)
        ax_logit.errorbar(df['x'], logit_rate, yerr=[logit_yerr_lo, logit_yerr_hi],
                          fmt='none', ecolor=colors[g], elinewidth=0.8, capsize=2, zorder=2)
        ax_logit.scatter(df['x'], logit_rate, s=df['n'] * area_scale, color=colors[g],
                         alpha=0.85, edgecolor='white', linewidth=0.5, zorder=3)

    ax_p.plot(L_line, p_line, color='black', linewidth=1.2, linestyle='--',
              label='neither baseline', zorder=1)
    ax_logit.plot(L_line, logit(p_line), color='black', linewidth=1.2, linestyle='--', zorder=1)

    ax_p.set_xlabel(f"background load L  (≥{cfg.LOAD_CAP} pooled)")
    ax_p.set_ylabel("P(any substitution at 51)")
    ax_p.set_ylim(-0.02, 1.02)
    ax_p.set_xlim(-0.5, x_max_plotted * 1.08)
    ax_logit.set_xlabel(f"background load L  (≥{cfg.LOAD_CAP} pooled)")
    ax_logit.set_ylabel("logit P(has 51)")
    ax_logit.set_xlim(-0.5, x_max_plotted * 1.08)
    ax_p.legend(frameon=False, fontsize=8, loc='upper left')

    beta_b = m_full.params[IDX_BOTH]
    ci_b = m_full.conf_int()[IDX_BOTH]
    p_b = m_full.pvalues[IDX_BOTH]
    annot = (f"adj. OR(both vs neither) = {np.exp(beta_b):.2f} "
             f"[{np.exp(ci_b[0]):.2f}, {np.exp(ci_b[1]):.2f}], p = {p_b:.3g}\n"
             f"interaction p = {interaction_p:.3g}")
    if descriptive_only:
        annot = "DESCRIPTIVE ONLY -- 'both' group n < MIN_GROUP_N\n" + annot
    ax_p.text(0.98, 0.02, annot, transform=ax_p.transAxes, ha='right', va='bottom', fontsize=7,
              bbox=dict(boxstyle='round', facecolor='white', edgecolor='#999999', linewidth=0.5))

    fig.suptitle(f"F4 -- load line, position 51 vs HCDR2 group ({tier_label})", fontsize=10)

    pdf_path = cfg.FIGURES / f"{out_path_stub}.pdf"
    png_path = cfg.FIGURES / f"{out_path_stub}.png"
    fig.savefig(pdf_path, dpi=PDF_DPI)
    fig.savefig(png_path, dpi=PNG_DPI)
    plt.close(fig)
    print(f"wrote: {pdf_path}")
    print(f"wrote: {png_path}")


# ------------------------------------------------------------------- main --

def analyze_tier(pop, tier, rng):
    """Runs Steps A-D for one tier; returns a dict of everything the
    caller needs for printing / writing outputs / the figure.
    """
    n_total = len(pop)
    n_neither = (pop['group'] == 'neither').sum()
    n_single = (pop['group'] == 'single').sum()
    n_both = (pop['group'] == 'both').sum()
    assert n_neither + n_single + n_both == n_total, (
        f"{tier}: group counts {n_neither}+{n_single}+{n_both} != {n_total}")

    baseline = fit_baseline(pop)
    p_base_vals = baseline['p_base'](baseline['L_observed'])
    assert np.all((p_base_vals > 0) & (p_base_vals < 1)), (
        f"{tier}: p_base(L) outside (0,1) for an observed L")

    mean_total, mean_L, frac_changed = load_fix_diagnostic(pop)
    old_mh_or, old_mh_p = mantel_haenszel_both_vs_neither(pop)

    descriptive_only = n_both < cfg.MIN_GROUP_N

    L_arr = pop['L'].to_numpy(dtype=float)
    y_arr = pop['has_51'].astype(int).to_numpy()
    group_arr = pop['group'].to_numpy(dtype=object)
    donor_arr = pop['donor'].to_numpy(dtype=object)

    m_full, m_noint = fit_joint_model(L_arr, y_arr, group_arr, donor_arr)
    lrt_int_stat = 2 * (m_full.llf - m_noint.llf)
    lrt_int_p = stats.chi2.sf(lrt_int_stat, 2)

    beta_obs = {
        's': m_full.params[IDX_SINGLE], 'b': m_full.params[IDX_BOTH],
        'sL': m_full.params[IDX_SINGLE_L], 'bL': m_full.params[IDX_BOTH_L],
    }
    excess_obs = float((y_arr[group_arr == 'both'] -
                        baseline['p_base'](L_arr[group_arr == 'both'])).sum())

    print(f"\n--- {tier} ---")
    print(f"n={n_total} antibodies, {pop['donor'].nunique()} donors "
          f"(neither={n_neither}, single={n_single}, both={n_both})")
    print(f"baseline (neither-only) load-line: linear slope={baseline['m_lin'].params[1]:.4f}, "
          f"AIC(lin)={baseline['m_lin'].aic:.2f}, AIC(spline)={baseline['m_spl'].aic:.2f} "
          f"(spline_converged={baseline['spline_converged']}), "
          f"LRT stat={baseline['lrt_stat']:.3f} (df={baseline['df_diff']}), p={baseline['lrt_p']:.4g} "
          f"-> {'SPLINE' if baseline['use_spline'] else 'linear'} chosen as p_base")
    print(f"load fix diagnostic ('both' group): mean total n_mutations={mean_total:.2f} "
          f"vs mean background L={mean_L:.2f}; "
          f"{frac_changed * 100:.1f}% of 'both' antibodies change load quartile "
          f"when switching total->background")
    print(f"old quartile-binned MH OR (raw n_mutations) = {old_mh_or:.3f}, p = {old_mh_p:.3f}")
    if descriptive_only:
        print(f"*** 'both' group n={n_both} < MIN_GROUP_N={cfg.MIN_GROUP_N} -- "
              f"TIER IS DESCRIPTIVE-ONLY, inferential claims below are not to be trusted ***")
    print(f"joint model (donor-clustered SE): "
          f"beta_b={beta_obs['b']:.4f} (OR={np.exp(beta_obs['b']):.3f}), "
          f"beta_s={beta_obs['s']:.4f} (OR={np.exp(beta_obs['s']):.3f}), "
          f"beta_bL={beta_obs['bL']:.4f}, beta_sL={beta_obs['sL']:.4f}")
    print(f"interaction LRT (full vs no-interaction): stat={lrt_int_stat:.3f}, p={lrt_int_p:.4g}")
    no_int_b = m_noint.params[IDX_BOTH]
    print(f"no-interaction adjusted OR (both vs neither) = {np.exp(no_int_b):.3f}  "
          f"<-- compare to old MH OR = {old_mh_or:.3f}")

    print(f"running Step C permutation ({cfg.N_PERMUTATIONS} refits)...")
    perm = run_permutation(L_arr, y_arr, group_arr, baseline['p_base'], rng, cfg.N_PERMUTATIONS)
    perm_p_b = two_sided_perm_p(perm['beta_b'], beta_obs['b'])
    perm_p_s = two_sided_perm_p(perm['beta_s'], beta_obs['s'])
    perm_p_bL = two_sided_perm_p(perm['beta_bL'], beta_obs['bL'])
    perm_p_sL = two_sided_perm_p(perm['beta_sL'], beta_obs['sL'])
    perm_p_excess = two_sided_perm_p(perm['excess'], excess_obs)
    print(f"  permutation p: beta_b={perm_p_b:.4g}, beta_s={perm_p_s:.4g}, "
          f"beta_bL={perm_p_bL:.4g}, beta_sL={perm_p_sL:.4g}")
    print(f"  excess_both observed={excess_obs:.2f}, expected={excess_obs_expected(y_arr, group_arr, baseline, L_arr):.2f}, "
          f"permutation p={perm_p_excess:.4g}")

    print(f"running Step D donor bootstrap ({cfg.N_BOOTSTRAP} resamples)...")
    boot = run_bootstrap(L_arr, y_arr, group_arr, donor_arr, baseline['p_base'], rng, cfg.N_BOOTSTRAP)
    ci_or_b = tuple(np.exp(c) for c in pct_ci(boot['beta_b']))
    ci_or_s = tuple(np.exp(c) for c in pct_ci(boot['beta_s']))
    ci_bL = pct_ci(boot['beta_bL'])
    ci_excess = pct_ci(boot['excess'])
    print(f"  bootstrap 95% CI: OR_both={ci_or_b}, OR_single={ci_or_s}, "
          f"beta_bL={ci_bL}, excess_both={ci_excess}")

    return dict(
        tier=tier, pop=pop, baseline=baseline, m_full=m_full, m_noint=m_noint,
        n_total=n_total, n_neither=n_neither, n_single=n_single, n_both=n_both,
        descriptive_only=descriptive_only, mean_total=mean_total, mean_L=mean_L,
        frac_changed=frac_changed, old_mh_or=old_mh_or, old_mh_p=old_mh_p,
        lrt_int_stat=lrt_int_stat, lrt_int_p=lrt_int_p, beta_obs=beta_obs,
        excess_obs=excess_obs, perm=perm, boot=boot,
        perm_p={'s': perm_p_s, 'b': perm_p_b, 'sL': perm_p_sL, 'bL': perm_p_bL,
                'excess': perm_p_excess},
        boot_ci={'OR_both': ci_or_b, 'OR_single': ci_or_s, 'beta_bL': ci_bL, 'excess': ci_excess},
    )


def excess_obs_expected(y_arr, group_arr, baseline, L_arr):
    both_mask = group_arr == 'both'
    return float(baseline['p_base'](L_arr[both_mask]).sum())


def build_result_rows(res):
    tier = res['tier']
    m_full, m_noint = res['m_full'], res['m_noint']
    note = 'descriptive_only (both n < MIN_GROUP_N)' if res['descriptive_only'] else ''
    rows = []

    for g, idx in [('neither', None), ('single', IDX_SINGLE), ('both', IDX_BOTH)]:
        sub = res['pop'][res['pop']['group'] == g]
        raw_rate = sub['has_51'].mean() if len(sub) else np.nan
        Lg = sub['L'].to_numpy(dtype=float)
        adj_rate = float(m_full.predict(design_from_group(
            Lg, np.full(len(Lg), g, dtype=object))).mean()) if len(sub) else np.nan
        if idx is None:
            beta = np.nan; exp_beta = 1.0; ci_lo = ci_hi = np.nan; wald_p = np.nan
            perm_p = np.nan; boot_lo = boot_hi = np.nan
        else:
            beta = m_full.params[idx]
            exp_beta = float(np.exp(beta))
            ci = m_full.conf_int()[idx]
            ci_lo, ci_hi = float(np.exp(ci[0])), float(np.exp(ci[1]))
            wald_p = m_full.pvalues[idx]
            key = 's' if g == 'single' else 'b'
            perm_p = res['perm_p'][key]
            boot_lo, boot_hi = res['boot_ci']['OR_single'] if g == 'single' else res['boot_ci']['OR_both']
        rows.append({
            'tier': tier, 'row_type': 'group', 'group': g,
            'n_antibodies': len(sub), 'n_donors': sub['donor'].nunique(),
            'observed_51_rate': raw_rate, 'load_adjusted_rate': adj_rate,
            'beta': beta, 'exp_beta': exp_beta, 'ci_low': ci_lo, 'ci_high': ci_hi,
            'wald_p': wald_p, 'permutation_p': perm_p,
            'bootstrap_ci_low': boot_lo, 'bootstrap_ci_high': boot_hi, 'note': note,
        })

    for g, idx, key in [('single', IDX_SINGLE_L, 'sL'), ('both', IDX_BOTH_L, 'bL')]:
        beta = m_full.params[idx]
        ci = m_full.conf_int()[idx]
        rows.append({
            'tier': tier, 'row_type': 'interaction', 'group': g,
            'n_antibodies': np.nan, 'n_donors': np.nan,
            'observed_51_rate': np.nan, 'load_adjusted_rate': np.nan,
            'beta': beta, 'exp_beta': np.nan, 'ci_low': ci[0], 'ci_high': ci[1],
            'wald_p': m_full.pvalues[idx], 'permutation_p': res['perm_p'][key],
            'bootstrap_ci_low': res['boot_ci']['beta_bL'][0] if key == 'bL' else np.nan,
            'bootstrap_ci_high': res['boot_ci']['beta_bL'][1] if key == 'bL' else np.nan,
            'note': note + ('; interaction LRT (2df) p=%.4g' % res['lrt_int_p'] if g == 'both' else ''),
        })

    rows.append({
        'tier': tier, 'row_type': 'excess_count', 'group': 'both',
        'n_antibodies': res['n_both'], 'n_donors': np.nan,
        'observed_51_rate': np.nan, 'load_adjusted_rate': np.nan,
        'beta': np.nan, 'exp_beta': np.nan, 'ci_low': res['boot_ci']['excess'][0],
        'ci_high': res['boot_ci']['excess'][1], 'wald_p': np.nan,
        'permutation_p': res['perm_p']['excess'],
        'bootstrap_ci_low': res['boot_ci']['excess'][0],
        'bootstrap_ci_high': res['boot_ci']['excess'][1],
        'note': f"excess_both={res['excess_obs']:.2f}; " + note,
    })

    no_int_beta = m_noint.params[IDX_BOTH]
    ci_noint = m_noint.conf_int()[IDX_BOTH]
    rows.append({
        'tier': tier, 'row_type': 'no_interaction_or', 'group': 'both',
        'n_antibodies': np.nan, 'n_donors': np.nan,
        'observed_51_rate': np.nan, 'load_adjusted_rate': np.nan,
        'beta': no_int_beta, 'exp_beta': float(np.exp(no_int_beta)),
        'ci_low': float(np.exp(ci_noint[0])), 'ci_high': float(np.exp(ci_noint[1])),
        'wald_p': m_noint.pvalues[IDX_BOTH], 'permutation_p': np.nan,
        'bootstrap_ci_low': np.nan, 'bootstrap_ci_high': np.nan,
        'note': f"parallel-shift (no load x group interaction); compare to old_mh_or; {note}",
    })

    rows.append({
        'tier': tier, 'row_type': 'old_mh_or', 'group': 'both',
        'n_antibodies': np.nan, 'n_donors': np.nan,
        'observed_51_rate': np.nan, 'load_adjusted_rate': np.nan,
        'beta': np.nan, 'exp_beta': res['old_mh_or'], 'ci_low': np.nan, 'ci_high': np.nan,
        'wald_p': res['old_mh_p'], 'permutation_p': np.nan,
        'bootstrap_ci_low': np.nan, 'bootstrap_ci_high': np.nan,
        'note': 'quartile-binned MH OR on raw n_mutations (the old, over-adjusted test)',
    })

    return pd.DataFrame(rows)


def build_baseline_rows(res):
    tier = res['tier']
    b = res['baseline']
    rows = [
        {'tier': tier, 'row_type': 'coef', 'model': 'linear', 'label': 'intercept', 'value': b['m_lin'].params[0]},
        {'tier': tier, 'row_type': 'coef', 'model': 'linear', 'label': 'slope_L', 'value': b['m_lin'].params[1]},
        {'tier': tier, 'row_type': 'fit', 'model': 'linear', 'label': 'aic', 'value': b['m_lin'].aic},
        {'tier': tier, 'row_type': 'fit', 'model': 'linear', 'label': 'bic_llf', 'value': b['m_lin'].bic_llf},
        {'tier': tier, 'row_type': 'fit', 'model': 'spline', 'label': 'aic', 'value': b['m_spl'].aic},
        {'tier': tier, 'row_type': 'fit', 'model': 'spline', 'label': 'bic_llf', 'value': b['m_spl'].bic_llf},
        {'tier': tier, 'row_type': 'lrt', 'model': 'spline_vs_linear', 'label': 'stat', 'value': b['lrt_stat']},
        {'tier': tier, 'row_type': 'lrt', 'model': 'spline_vs_linear', 'label': 'df', 'value': b['df_diff']},
        {'tier': tier, 'row_type': 'lrt', 'model': 'spline_vs_linear', 'label': 'p', 'value': b['lrt_p']},
        {'tier': tier, 'row_type': 'diagnostic', 'model': 'spline', 'label': 'converged',
         'value': float(b['spline_converged'])},
        {'tier': tier, 'row_type': 'selection', 'model': 'spline' if b['use_spline'] else 'linear',
         'label': 'chosen_for_p_base', 'value': 1.0},
    ]
    for L_val in b['L_observed']:
        rows.append({'tier': tier, 'row_type': 'predicted', 'model': 'chosen',
                     'label': f"L={int(L_val)}", 'value': float(b['p_base'](np.array([L_val]))[0])})
    return pd.DataFrame(rows)


def write_summary(all_results):
    lines = ["# SUMMARY_06c -- load-line gradient (position 51 vs HCDR2 group)", ""]
    lines.append("Q1/Q2 fixes over the old quartile-binned Mantel-Haenszel test: "
                  "background load excludes the outcome/exposure positions (51/55/58), "
                  "and the load relationship is fit continuously instead of in quartile bins.\n")
    for res in all_results:
        tier = res['tier']
        lines.append(f"## {tier}")
        lines.append(f"n = {res['n_total']} antibodies, {res['pop']['donor'].nunique()} donors "
                     f"(neither={res['n_neither']}, single={res['n_single']}, both={res['n_both']})")
        if res['descriptive_only']:
            lines.append(f"**DESCRIPTIVE ONLY** -- 'both' group n={res['n_both']} < "
                         f"MIN_GROUP_N={cfg.MIN_GROUP_N}. Numbers below are reported but "
                         f"should not be treated as a powered inferential claim.")
        beta_b = res['beta_obs']['b']
        ci_b = res['m_full'].conf_int()[IDX_BOTH]
        lines.append(f"- Adjusted OR (both vs neither), load x group model: "
                     f"**{np.exp(beta_b):.2f}** [{np.exp(ci_b[0]):.2f}, {np.exp(ci_b[1]):.2f}], "
                     f"p = {res['m_full'].pvalues[IDX_BOTH]:.3g}; "
                     f"permutation p = {res['perm_p']['b']:.3g}; "
                     f"bootstrap 95% CI {tuple(round(x, 2) for x in res['boot_ci']['OR_both'])}")
        no_int_b = res['m_noint'].params[IDX_BOTH]
        lines.append(f"- No-interaction (parallel-shift) adjusted OR = {np.exp(no_int_b):.2f} "
                     f"-- compare to **old MH OR = {res['old_mh_or']:.2f}** (p={res['old_mh_p']:.2f}, "
                     f"quartile-binned on raw, uncorrected n_mutations)")
        lines.append(f"- Interaction (load x both): beta_bL = {res['beta_obs']['bL']:.4f}, "
                     f"LRT p = {res['lrt_int_p']:.3g} "
                     f"({'coupling emerges at high load' if res['beta_obs']['bL'] > 0 and res['lrt_int_p'] < 0.05 else 'no evidence load modulates the lift -- report the parallel-shift OR'})")
        lines.append(f"- Excess count (both, observed - load-predicted): {res['excess_obs']:.2f}, "
                     f"permutation p = {res['perm_p']['excess']:.3g}, "
                     f"bootstrap 95% CI {tuple(round(x, 2) for x in res['boot_ci']['excess'])}")
        lines.append(f"- Load fix diagnostic: mean total n_mutations (both) = {res['mean_total']:.2f} "
                     f"vs mean background L = {res['mean_L']:.2f}; "
                     f"{res['frac_changed'] * 100:.1f}% of 'both' antibodies change load quartile "
                     f"when switching total->background")
        lines.append("")
    path = cfg.RESULT / 'SUMMARY_06c.md'
    path.write_text("\n".join(lines))
    print(f"wrote: {path}")


def main():
    cfg.ensure_dirs()
    calls = pd.read_csv(cfg.RESULT / 'shm_calls_full.tsv', sep='\t',
                        dtype=str, keep_default_na=False)
    calls['is_natural_somatic'] = calls['is_natural_somatic'] == 'True'
    rng = np.random.default_rng(cfg.RANDOM_SEED)

    print("=== group counts per tier (preview) ===")
    group_count_frames = []
    load_group_frames = []
    pops = {}
    for tier, prefix in TIERS:
        pop = load_population(calls, prefix)
        pops[tier] = pop
        gc = group_counts_table(pop, tier)
        group_count_frames.append(gc)
        load_group_frames.append(load_group_counts_table(pop, tier))
        print(f"\n{tier}:")
        print(gc.to_string(index=False))

    group_counts_path = cfg.QC / 'load_line_group_counts.tsv'
    pd.concat(load_group_frames, ignore_index=True).to_csv(group_counts_path, sep='\t', index=False)
    print(f"\nwrote: {group_counts_path}")

    all_results = []
    all_result_rows = []
    all_baseline_rows = []
    for tier, prefix in TIERS:
        res = analyze_tier(pops[tier], tier, rng)
        all_results.append(res)
        all_result_rows.append(build_result_rows(res))
        all_baseline_rows.append(build_baseline_rows(res))

    result_path = cfg.RESULT / 'cooccurrence_load_line.tsv'
    pd.concat(all_result_rows, ignore_index=True).to_csv(result_path, sep='\t', index=False)
    print(f"\nwrote: {result_path}")

    baseline_path = cfg.QC / 'load_line_baseline_fit.tsv'
    pd.concat(all_baseline_rows, ignore_index=True).to_csv(baseline_path, sep='\t', index=False)
    print(f"wrote: {baseline_path}")

    print("\n=== figures ===")
    # family is the headline figure (F4_load_line); germline is the supplement --
    # match explicitly on tier name, not list position, since TIERS lists germline first
    FIGURE_STUBS = {'family_IGHV3': 'F4_load_line', 'germline_IGHV3-33': 'F4_load_line_germline'}
    for res in all_results:
        make_figure(res['pop'], res['baseline']['p_base'], res['m_full'],
                   res['perm'], res['boot'], res['tier'], res['descriptive_only'],
                   res['lrt_int_p'], FIGURE_STUBS[res['tier']])

    write_summary(all_results)

    print("\n=== headline: old MH OR vs new adjusted OR ===")
    for res in all_results:
        tag = " (DESCRIPTIVE ONLY)" if res['descriptive_only'] else ""
        print(f"{res['tier']}{tag}: old MH OR = {res['old_mh_or']:.3f}  ->  "
              f"new adjusted OR (both vs neither) = {np.exp(res['beta_obs']['b']):.3f} "
              f"[{np.exp(res['m_full'].conf_int()[IDX_BOTH][0]):.3f}, "
              f"{np.exp(res['m_full'].conf_int()[IDX_BOTH][1]):.3f}], "
              f"p = {res['m_full'].pvalues[IDX_BOTH]:.3g}, "
              f"interaction p = {res['lrt_int_p']:.3g}")


if __name__ == "__main__":
    main()
