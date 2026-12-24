# Same existence counts as existence_counts.py, but on the reference-based model predictions (prediction_se),
# which pool information across genotypes. Germline = model germline for every phenotype. BH FDR across variants.
import numpy as np, pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
LIM = '../../../../epistasis_inference/linear_interaction_models'
GL = '0' * 13
def lp(folder, order):
    d = pd.read_csv(f'{LIM}/{folder}/reference-based/predicted_phenotypes/{folder}_raw_{order}order_full_biochem_predictions.csv', dtype={'geno': str})
    d['geno'] = d.geno.str.zfill(13); return d.set_index('geno')
rows = []
for order in [2, 3]:
    P = {'ba1': lp('ba1', order), 'expr': lp('expression', order), 'psr': lp('psr_half-log', order)}
    TR = {'better BA.1 affinity, worse expression': [('ba1', +1), ('expr', -1)],
          'better BA.1 affinity, worse specificity (higher PSR)': [('ba1', +1), ('psr', +1)],
          'better specificity (lower PSR), worse expression': [('psr', -1), ('expr', -1)]}
    for t, conds in TR.items():
        ps = []; pt = None
        for p, s in conds:
            d = P[p]; g = d.loc[GL]; x = d.drop(GL).reindex(P['ba1'].drop(GL).index)
            z = s * (x.predicted_phenotype - g.predicted_phenotype) / np.sqrt(x.prediction_se ** 2 + g.prediction_se ** 2)
            ps.append(norm.sf(z.values)); ok = (z > 0).values; pt = ok if pt is None else pt & ok
        pm = np.max(ps, axis=0); rej = multipletests(pm, alpha=0.05, method='fdr_bh')[0]
        rows.append(dict(model_order=order, statement=t, n=len(pm), n_point=int(pt.sum()), n_FDR5=int(rej.sum()), pct_FDR5=rej.mean()))
out = pd.DataFrame(rows); out.to_csv('existence_counts_predicted.csv', index=False); print(out.round(3).to_string())
