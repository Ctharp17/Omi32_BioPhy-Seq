# Non-overlapping error bars vs germline: a variant counts as better/worse on a phenotype only if the edge of its
# error bar clears the edge of germline's error bar (variant - k*SE_v > germline + k*SE_gl, or the mirror).
# k = 1 (+/- 1 SEM) and k = 1.96 (95% CI). Measured germline as reference; BA.1 germline sits at the 7.0 floor (SEM 0),
# floor variants are never "improved". SE = reported SEM; 'floored' = SEM raised to the library median (sensitivity).
# No multiple-testing correction (Cole, 2026-11-19).
import numpy as np, pandas as pd
BASE = '../../../../biophy_seq_measurements/high-throughput_measurements/results_Omi-32/cleaned_datasets'
GL = '0' * 13; FLOOR = 7.0; TOL = 1e-9  # error bar exactly touching germline/floor does not count
def ld(f, m, s, n):
    d = pd.read_csv(f'{BASE}/{f}', dtype={'geno': str}); d['geno'] = d.geno.str.zfill(13)
    return d[['geno', m, s]].rename(columns={m: n, s: n + '_se'})
df = ld('affinity/ba1_affinity_cleaned.csv', 'ba1_log10Kd_mean', 'ba1_log10Kd_sem', 'ba1')
df = df.merge(ld('expression/filtered_expression_replicates.csv', 'expr_mednorm_mean', 'expr_mednorm_sem', 'expr'), on='geno', how='outer')
df = df.merge(ld('polyreactivity_half-log/psr_cleaned.csv', 'mean_EC50_3p', 'SEM_EC50_3p', 'psr'), on='geno', how='outer')
gl = df.set_index('geno').loc[GL].copy(); df = df[df.geno != GL].reset_index(drop=True)
# direction +1 = variant above germline. Higher PSR = more polyreactive (worse specificity).
STAT = {
    'worse expression than germline': [('expr', -1)],
    'more polyreactive than germline': [('psr', +1)],
    'better BA.1 affinity than germline': [('ba1', +1)],
    'better BA.1 affinity, worse expression': [('ba1', +1), ('expr', -1)],
    'better BA.1 affinity, worse specificity (higher PSR)': [('ba1', +1), ('psr', +1)],
    'better specificity (lower PSR), worse expression': [('psr', -1), ('expr', -1)],
}
rows = []
for se_mode in ['reported', 'floored']:
    se = {}; gse = {}
    for p in ['ba1', 'expr', 'psr']:
        s = df[p + '_se']; g = gl[p + '_se']
        if se_mode == 'floored':
            med = (df.loc[df[p] > FLOOR, p + '_se'] if p == 'ba1' else s).median()
            s = np.maximum(s, med); g = g if p == 'ba1' else max(g, med)
        se[p] = s.values; gse[p] = 0.0 if p == 'ba1' else g
    for k in [1.0, 1.96]:
        for name, conds in STAT.items():
            m = np.ones(len(df), bool); ok = np.ones(len(df), bool); pt = np.ones(len(df), bool)
            for p, d in conds:
                v = df[p].values; m &= ~np.isnan(v)
                with np.errstate(invalid='ignore'):
                    ok &= d * (v - gl[p]) - k * se[p] > k * gse[p] + TOL
                    pt &= d * (v - gl[p]) > 0
                if p == 'ba1':
                    ok &= v > FLOOR; pt &= v > FLOOR
            rows.append(dict(se=se_mode, k=k, statement=name, n_measured=int(m.sum()),
                             n_point=int((pt & m).sum()), n_nonoverlap=int((ok & m).sum()), pct_nonoverlap=(ok & m).sum() / m.sum()))
out = pd.DataFrame(rows); out.to_csv('errorbar_overlap_counts.csv', index=False)
pd.set_option('display.width', 250); print(out.round(3).to_string())
print('germline', gl[['expr', 'expr_se', 'psr', 'psr_se']].round(3).to_dict())
