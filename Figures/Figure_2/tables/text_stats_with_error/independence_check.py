# Are the joint fractions in the Figure 2 text different from what independence of the two properties predicts?
# Observed joint fraction vs product of marginals (same variant set), Fisher exact test, and Spearman rho.
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, spearmanr
BASE = '../../../../biophy_seq_measurements/high-throughput_measurements/results_Omi-32/cleaned_datasets'
GL = '0' * 13
def ld(f, c, n):
    d = pd.read_csv(f'{BASE}/{f}', dtype={'geno': str}); d['geno'] = d.geno.str.zfill(13)
    return d[['geno', c]].rename(columns={c: n})
df = ld('affinity/ba1_affinity_cleaned.csv', 'ba1_log10Kd_mean', 'ba1')
df = df.merge(ld('expression/filtered_expression_replicates.csv', 'expr_mednorm_mean', 'expr'), on='geno', how='outer')
df = df.merge(ld('polyreactivity_half-log/psr_cleaned.csv', 'mean_EC50_3p', 'psr'), on='geno', how='outer')
g = df.set_index('geno').loc[GL]; df = df[df.geno != GL]
tests = {
    'improved BA.1 & reduced expression': (('ba1', lambda v: v > g.ba1), ('expr', lambda v: v <= g.expr)),
    'improved BA.1 & higher polyreactivity': (('ba1', lambda v: v > g.ba1), ('psr', lambda v: v >= g.psr)),
    'lower polyreactivity & reduced expression': (('psr', lambda v: v < g.psr), ('expr', lambda v: v <= g.expr)),
}
rows = []
for name, ((a, fa), (b, fb)) in tests.items():
    s = df.dropna(subset=[a, b]); A = fa(s[a]); B = fb(s[b])
    tab = pd.crosstab(A, B).reindex(index=[True, False], columns=[True, False], fill_value=0).values
    orr, p = fisher_exact(tab)
    sub = s[s[a] > 7] if a == 'ba1' else s
    rho = spearmanr(sub[a], sub[b]).correlation
    rows.append(dict(statement=name, n=len(s), observed=(A & B).mean(), expected_if_independent=A.mean() * B.mean(),
                     odds_ratio=orr, fisher_p=p, spearman_rho_raw_values=rho))
out = pd.DataFrame(rows); out.to_csv('independence_check.csv', index=False)
print(out.round(4).to_string())
