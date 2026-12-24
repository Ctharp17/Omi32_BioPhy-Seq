# Ranges for the Figure 2 text statistics by +/-1 SEM error-bar overlap with germline (measured germline, reported SEMs).
# Per phenotype a variant is: 'better/higher' (error bars don't overlap, above), 'lower' (don't overlap, below), or 'same' (overlap).
#   low end  = variants that CONFIDENTLY meet every condition (non-overlapping bars in the stated direction)
#   high end = variants that do NOT confidently violate any condition (overlap counted as consistent)
# BA.1 germline sits at the 7.0 floor (SEM 0); floor variants are never 'improved'.
# Denominator = variants measured for every phenotype in the statement (germline excluded).
# Conditional statements ('of variants with improved affinity') use the confidently improved-affinity set as denominator.
import sys
import numpy as np, pandas as pd
# K = error-bar half-width in SEMs: 1 = +/-1 SEM (default), 1.96 = 95% CI (normal approximation). Usage: python3 errorbar_ranges.py [K]
K = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
BASE = '../../../../biophy_seq_measurements/high-throughput_measurements/results_Omi-32/cleaned_datasets'
GL = '0' * 13; FLOOR = 7.0; TOL = 1e-9  # lower error bar exactly touching the floor (one replicate at 7.0) is not 'improved'
def ld(f, m, s, n):
    d = pd.read_csv(f'{BASE}/{f}', dtype={'geno': str}); d['geno'] = d.geno.str.zfill(13)
    return d[['geno', m, s]].rename(columns={m: n, s: n + '_se'})
df = ld('affinity/ba1_affinity_cleaned.csv', 'ba1_log10Kd_mean', 'ba1_log10Kd_sem', 'ba1')
df = df.merge(ld('expression/filtered_expression_replicates.csv', 'expr_mednorm_mean', 'expr_mednorm_sem', 'expr'), on='geno', how='outer')
df = df.merge(ld('polyreactivity_half-log/psr_cleaned.csv', 'mean_EC50_3p', 'SEM_EC50_3p', 'psr'), on='geno', how='outer')
g = df.set_index('geno').loc[GL]; df = df[df.geno != GL].reset_index(drop=True)
gse = {'ba1': 0.0, 'expr': K * g.expr_se, 'psr': K * g.psr_se}
def calls(p):
    v, s = df[p], K * df[p + '_se']
    hi = (v - s) > (g[p] + gse[p] + TOL); lo = (v + s) < (g[p] - gse[p] - TOL); pt_hi = v > g[p]; pt_lo = v < g[p]
    if p == 'ba1':
        hi &= v > FLOOR; pt_hi &= v > FLOOR; lo &= False  # nothing is confidently below a floored germline
    return dict(hi=hi.values, lo=lo.values, pt_hi=pt_hi.values, pt_lo=pt_lo.values, meas=v.notna().values)
C = {p: calls(p) for p in ['ba1', 'expr', 'psr']}
# conditions: (phenotype, 'hi' | 'lo' | 'hi_or_same' | 'lo_or_same')
def evaluate(conds):
    low = np.ones(len(df), bool); high = np.ones(len(df), bool); pt = np.ones(len(df), bool); m = np.ones(len(df), bool)
    for p, d in conds:
        c = C[p]; m &= c['meas']
        if d == 'hi':
            low &= c['hi']; high &= ~c['lo']; pt &= c['pt_hi']
        elif d == 'lo':
            low &= c['lo']; high &= ~c['hi']; pt &= c['pt_lo']
        elif d == 'hi_or_same':   # not confidently lower
            low &= ~c['lo']; high &= ~c['lo']; pt &= ~c['pt_lo']
        elif d == 'lo_or_same':   # not confidently higher
            low &= ~c['hi']; high &= ~c['hi']; pt &= ~c['pt_hi']
    return low & m, high & m, pt & m, m
STAT = [
    ('Reduced expression vs germline', [('expr', 'lo')], None),
    ('Higher polyreactivity vs germline', [('psr', 'hi')], None),
    ('Improved BA.1 affinity vs germline', [('ba1', 'hi')], None),
    ('Improved affinity AND reduced expression (of all)', [('ba1', 'hi'), ('expr', 'lo')], None),
    ('Reduced expression, of variants with improved affinity', [('expr', 'lo')], [('ba1', 'hi')]),
    ('Improved affinity AND higher polyreactivity (of all)', [('ba1', 'hi'), ('psr', 'hi')], None),
    ('Higher polyreactivity, of variants with improved affinity', [('psr', 'hi')], [('ba1', 'hi')]),
    ('Improved affinity AND polyreactivity worse or same (of all)', [('ba1', 'hi'), ('psr', 'hi_or_same')], None),
    ('Polyreactivity worse or same, of variants with improved affinity', [('psr', 'hi_or_same')], [('ba1', 'hi')]),
    ('Improved specificity AND reduced expression (of all)', [('psr', 'lo'), ('expr', 'lo')], None),
    ('Reduced expression, of variants with improved specificity', [('expr', 'lo')], [('psr', 'lo')]),
]
rows = []
for name, conds, given in STAT:
    if given is None:
        low, high, pt, m = evaluate(conds); den = m.sum()
    else:
        # denominator: variants measured for all phenotypes that confidently meet the 'given' condition
        gl_low, _, _, gm = evaluate(given + conds)  # only for measured mask
        _, _, _, m = evaluate(given + conds)
        gconf, _, _, _ = evaluate(given); gset = gconf & m
        low, high, pt, _ = evaluate(conds); low &= gset; high &= gset; pt &= gset; den = gset.sum()
    rows.append(dict(statement=name, denominator=int(den), n_low=int(low.sum()), n_high=int(high.sum()), n_point=int(pt.sum()),
                     pct_low=100 * low.sum() / den, pct_point=100 * pt.sum() / den, pct_high=100 * high.sum() / den))
out = pd.DataFrame(rows); out.to_csv('errorbar_ranges.csv' if K == 1.0 else f'errorbar_ranges_k{K:g}.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 80)
print(out.round(1).to_string())
