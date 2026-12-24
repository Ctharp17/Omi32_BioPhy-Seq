# Germline/UCA lineages, cross-structure distances, step 3: aggregate cross_raw.tsv -> <SG>/published/lineage_cross_distances.tsv (long: lineage x CDR x comparison; median / min / max over all germline x mature x copy comparisons)
# and lineage_cross_distances_H2win_wide.tsv (HCDR2 window, one row per lineage incl. d2-d3 'preconfiguration' = median over matched mature-bound copies).   Run: python 35b_gl_cross_tables.py
import numpy as np, pandas as pd
from hcdr2_common import RUN, PUB
R = f'{RUN}/results/germline_pairs'
d = pd.read_csv(f'{PUB}/cross_raw.tsv', sep='\t'); d['partner_differs'] = d.partner_differs.astype(str).eq('True')
# overlap guard: a CDR value counts only if the compared residues cover >= 70% of the (equal) loop length (guards unmodelled stretches that shift ANARCI numbering, e.g. 4LRN HCDR1); H2 window expects len+1 (max 9) keys
exp = np.where(d.cdr == 'H2win', np.minimum(d.lenA + 1, 9), d.lenA); bad = (d.status == 'ok') & (d.n_res < np.maximum(3, np.ceil(0.7 * exp)))
d.loc[bad, 'status'] = 'insufficient_overlap'; d.loc[bad, 'ca'] = np.nan
ok = d[d.status == 'ok']; key = ['lineage', 'germline_ab', 'mature_ab', 'cdr', 'B_entry', 'B_copy']
pre = ok[ok.comp == 'd2'].merge(ok[ok.comp == 'd3'], on=key, suffixes=('_d2', '_d3')); pre['d2_minus_d3'] = pre.ca_d2 - pre.ca_d3
rows = []
for (lin, cdr, comp), g in d.groupby(['lineage', 'cdr', 'comp']):
    o = g[g.status == 'ok']
    rows.append(dict(lineage=lin, cdr=cdr, comp=comp, n=len(o), median=o.ca.median(), min=o.ca.min(), max=o.ca.max(), n_length_mismatch=int((g.status == 'length_mismatch').sum()), n_no_light_fit=int((g.status == 'no_light_chain_fit').sum()), n_insufficient_overlap=int((g.status == 'insufficient_overlap').sum()),
                     n_germline_ab=g.germline_ab.nunique(), n_mature_ab=g.mature_ab.nunique(), bound_partners_differ=bool(g.partner_differs.any())))
    if comp == 'd3':
        p = pre[(pre.lineage == lin) & (pre.cdr == cdr)]
        rows.append(dict(lineage=lin, cdr=cdr, comp='d2-d3', n=len(p), median=p.d2_minus_d3.median(), min=p.d2_minus_d3.min(), max=p.d2_minus_d3.max(), n_germline_ab=g.germline_ab.nunique(), n_mature_ab=g.mature_ab.nunique(), bound_partners_differ=bool(g.partner_differs.any())))
L = pd.DataFrame(rows); L['cdr'] = L.cdr.replace({'H2win': 'HCDR2 window (IMGT 56-66)', 'H1': 'HCDR1', 'H2': 'HCDR2 (56-65)', 'H3': 'HCDR3', 'L1': 'LCDR1', 'L2': 'LCDR2', 'L3': 'LCDR3'})
order = ['HCDR2 window (IMGT 56-66)', 'HCDR2 (56-65)', 'HCDR1', 'HCDR3', 'LCDR1', 'LCDR2', 'LCDR3']; L['o'] = L.cdr.map(order.index); L = L.sort_values(['lineage', 'o', 'comp']).drop(columns='o')
L.to_csv(f'{PUB}/lineage_cross_distances.tsv', sep='\t', index=False)
w = L[L.cdr == 'HCDR2 window (IMGT 56-66)'].pivot(index='lineage', columns='comp', values='median'); r_ = L[L.cdr == 'HCDR2 window (IMGT 56-66)'].pivot(index='lineage', columns='comp', values=['min', 'max'])
for c in ('d1', 'd2', 'd3', 'd4', 'd2-d3'): w[f'{c}_range'] = [f'{r_[("min", c)].get(i, np.nan):.2f}-{r_[("max", c)].get(i, np.nan):.2f}' for i in w.index]
w['partners_differ'] = L[L.cdr == 'HCDR2 window (IMGT 56-66)'].groupby('lineage').bound_partners_differ.any(); w.to_csv(f'{R}/lineage_cross_distances_H2win_wide.tsv', sep='\t')
pd.set_option('display.width', 250, 'display.max_columns', 30); print(w[['d1', 'd2', 'd3', 'd4', 'd2-d3', 'partners_differ']].round(2).to_string())
print(w[['d1_range', 'd2_range', 'd3_range', 'd4_range', 'd2-d3_range']].to_string())
for c in ['HCDR1', 'HCDR3', 'LCDR1', 'LCDR2', 'LCDR3']:
    x = L[(L.cdr == c) & (L.comp.isin(['d1', 'd2', 'd3', 'd4', 'd2-d3']))].pivot(index='lineage', columns='comp', values='median'); print('\n', c); print(x.round(2).to_string())
mm = d[d.status.isin(['length_mismatch', 'insufficient_overlap'])].groupby(['lineage', 'cdr', 'status', 'comp']).size().unstack(fill_value=0); print('\nlength mismatches / insufficient overlap (rows):'); print(mm.to_string())
