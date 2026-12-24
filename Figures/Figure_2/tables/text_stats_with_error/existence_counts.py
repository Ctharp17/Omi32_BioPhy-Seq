# Existence version of the Figure 2 trade-off statements: how many individual variants are CONFIDENTLY in a
# "one phenotype better, another worse than germline" quadrant.
# Per variant and condition: one-sided z-test of (variant - germline), SE = sqrt(SE_var^2 + SE_gl^2),
# SE_var floored at the library-median SEM. Both conditions required -> intersection-union p = max(p1, p2).
# Benjamini-Hochberg across variants; report discoveries at FDR 5% (and 1%).
# Germline reference: (a) measured germline (with its SEM), (b) linear-interaction-model germline, 2nd / 3rd order.
# BA.1 germline stays at the measured 7.0 floor (exact; conservative for "improved"); floor variants never "improved".
import numpy as np, pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
BASE = '../../../../biophy_seq_measurements/high-throughput_measurements/results_Omi-32/cleaned_datasets'
LIM = '../../../../epistasis_inference/linear_interaction_models'
GL = '0' * 13; FLOOR = 7.0
def ld(f, m, s, n):
    d = pd.read_csv(f'{BASE}/{f}', dtype={'geno': str}); d['geno'] = d.geno.str.zfill(13)
    return d[['geno', m, s]].rename(columns={m: n, s: n + '_se'})
df = ld('affinity/ba1_affinity_cleaned.csv', 'ba1_log10Kd_mean', 'ba1_log10Kd_sem', 'ba1')
df = df.merge(ld('expression/filtered_expression_replicates.csv', 'expr_mednorm_mean', 'expr_mednorm_sem', 'expr'), on='geno', how='outer')
df = df.merge(ld('polyreactivity_half-log/psr_cleaned.csv', 'mean_EC50_3p', 'SEM_EC50_3p', 'psr'), on='geno', how='outer')
glrow = df.set_index('geno').loc[GL]
df = df[df.geno != GL].reset_index(drop=True)
for p in ['ba1', 'expr', 'psr']:
    ref = df.loc[df[p] > FLOOR, p + '_se'] if p == 'ba1' else df[p + '_se']
    med = ref.median()
    df[p + '_se'] = np.maximum(df[p + '_se'], med)
    if p != 'ba1':
        glrow[p + '_se'] = max(glrow[p + '_se'], med)
def model_gl(folder, order):
    d = pd.read_csv(f'{LIM}/{folder}/reference-based/predicted_phenotypes/{folder}_raw_{order}order_full_biochem_predictions.csv', dtype={'geno': str})
    d['geno'] = d.geno.str.zfill(13); r = d.set_index('geno').loc[GL]
    return r.predicted_phenotype, r.prediction_se
REFS = {
    'measured germline': {'ba1': (FLOOR, 0.0), 'expr': (glrow.expr, glrow.expr_se), 'psr': (glrow.psr, glrow.psr_se)},
    'model germline (2nd order)': {'ba1': (FLOOR, 0.0), 'expr': model_gl('expression', 2), 'psr': model_gl('psr_half-log', 2)},
    'model germline (3rd order)': {'ba1': (FLOOR, 0.0), 'expr': model_gl('expression', 3), 'psr': model_gl('psr_half-log', 3)},
}
# direction +1: variant above germline; -1: below. Higher PSR = more polyreactive (worse specificity).
TRADEOFFS = {
    'better BA.1 affinity, worse expression': [('ba1', +1), ('expr', -1)],
    'better BA.1 affinity, worse specificity (higher PSR)': [('ba1', +1), ('psr', +1)],
    'better specificity (lower PSR), worse expression': [('psr', -1), ('expr', -1)],
    # single-phenotype statements in the same paragraph
    'worse expression than germline': [('expr', -1)],
    'worse specificity than germline (higher PSR)': [('psr', +1)],
}
def pval(p, sign, ref):
    v, s = df[p].values, df[p + '_se'].values
    g, gs = ref[p]
    z = sign * (v - g) / np.sqrt(s ** 2 + gs ** 2)
    pv = norm.sf(z)
    if p == 'ba1':
        pv = np.where(v <= FLOOR, 1.0, pv)
    return pv
rows = []
for rname, ref in REFS.items():
    for tname, conds in TRADEOFFS.items():
        m = np.ones(len(df), bool)
        for p, _ in conds: m &= df[p].notna().values
        P = np.max([pval(p, s, ref) for p, s in conds], axis=0)[m]
        point = np.ones(m.sum(), bool)
        for p, s in conds: point &= (s * (df[p].values[m] - ref[p][0]) > 0)
        r = dict(reference=rname, statement=tname, n_measured=int(m.sum()), n_point=int(point.sum()))
        for q in [0.05, 0.01]:
            rej = multipletests(P, alpha=q, method='fdr_bh')[0]
            r[f'n_FDR{int(q*100)}'] = int(rej.sum()); r[f'pct_FDR{int(q*100)}'] = rej.mean()
        rows.append(r)
out = pd.DataFrame(rows); out.to_csv('existence_counts.csv', index=False)
pd.set_option('display.width', 250)
print(out.round(3).to_string())
print('germline measured', glrow[['expr', 'expr_se', 'psr', 'psr_se']].round(3).to_dict())
