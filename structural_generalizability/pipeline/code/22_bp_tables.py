# Broader unbound->bound pairs, step 4: merge measurements, per-VH values (primary rep = contact-first within <=3.5 A; sensitivity = resolution-first; median/range across all entries), splits, exceedances.
# Run: python 22_bp_tables.py   Outputs (new) in <RUN>/results/bound_pairs/: pairs_all.tsv, per_vh.tsv, splits.tsv, exceedances.tsv
import glob
import numpy as np, pandas as pd
from hcdr2_common import RUN
BP = f'{RUN}/results/bound_pairs'
m = pd.concat([pd.read_csv(f, sep='\t', dtype={'primary_unbound': str, 'rep_primary': str, 'rep_resfirst': str}) for f in sorted(glob.glob(f'{BP}/measure/batch_*/pairs_raw.tsv'))])
for c in ('primary_unbound', 'rep_primary', 'rep_resfirst'): m[c] = m[c] == 'True'
cs = pd.read_csv(f'{BP}/bound_chain_selection.tsv', sep='\t', dtype={'Hchain': str}); E = pd.read_csv(f'{BP}/entry_table.tsv', sep='\t'); S = pd.read_csv(f'{BP}/scope_vh.tsv', sep='\t').set_index('VH')
cc = pd.read_csv(f'{RUN}/results/crystal_contacts_setD.tsv', sep='\t', dtype=str); cc['unbound_label'] = cc.entry + '_' + cc.chain
m = m.merge(cs[['label', 'hcdr2_contact_4A', 'hcdr2_min_dist']].rename(columns={'label': 'bound_label'}), on='bound_label', how='left')
m = m.merge(cc[['unbound_label', 'window_contact']].rename(columns={'window_contact': 'u_crystal_contact_window'}), on='unbound_label', how='left')
m = m.merge(E[['VH', 'bound_entry', 'res', 'method', 'ag_class']], on=['VH', 'bound_entry'], how='left')
m['same_entry'] = m.unbound_entry == m.bound_entry; m['identical_coords'] = (m.ca_w1 < 0.001) & m.same_entry
m['fit_flag'] = np.where(m.fit_rmsd_pruned > 1.5, 'fail', np.where(m.fit_rmsd_pruned > 1.0, 'flag', 'pass'))
m.to_csv(f'{BP}/pairs_all.tsv', sep='\t', index=False)
# ---- entry values: primary unbound copy x all bound copies of the entry
u = m[m.primary_unbound & ~m.identical_coords]
ev = u.groupby(['VH', 'bound_entry']).agg(res=('res', 'first'), ag_class=('ag_class', 'first'), n_copies=('bound_label', 'nunique'), val=('ca_w1', 'median'), vmin=('ca_w1', 'min'), vmax=('ca_w1', 'max'),
        contact_frac=('hcdr2_contact_4A', lambda x: float(x.fillna(False).astype(bool).mean())), same_entry=('same_entry', 'first'), crystal_u=('u_crystal_contact_window', 'first'), bb=('bb_w1', 'median'),
        rep_primary=('rep_primary', 'first'), rep_resfirst=('rep_resfirst', 'first'), fit_max=('fit_rmsd_pruned', 'max')).reset_index()
ev['contact'] = ev.contact_frac > 0
def one(d, col):
    x = d[d[col]]; return x.iloc[0] if len(x) else None
rows = []
for vh, d in ev.groupby('VH'):
    p, r = one(d, 'rep_primary'), one(d, 'rep_resfirst')
    if p is None or r is None: continue
    s = S.loc[vh]
    rows.append(dict(VH=vh, rep_unbound=s.rep_label, gene=s.gene, in_set_A=bool(s.in_set_A), in_set_C=bool(s.in_set_C), cluster=s.cluster, germline_like=bool(s.germline_like), unmutated_loop=bool(s.unmutated_loop), spike_binder=bool(s.spike_binder),
                     n_entries=len(d), rep_entry=p.bound_entry, rep_res=p.res, rep_class=p.ag_class, rep_contact=bool(p.contact), rep_same_entry=bool(p.same_entry), rep_value=p.val, rep_min=p.vmin, rep_max=p.vmax, rep_n_copies=p.n_copies, rep_crystal_u=p.crystal_u,
                     resfirst_entry=r.bound_entry, resfirst_res=r.res, resfirst_contact=bool(r.contact), resfirst_value=r.val, median_all_entries=d.val.median(), min_all_entries=d.val.min(), max_all_entries=d.val.max(),
                     n_entries_contact=int(d.contact.sum()), n_entries_independent=int((~d.same_entry).sum())))
V = pd.DataFrame(rows)
V['state'] = np.where(V.germline_like, 'germline-like', np.where(V.cluster == 1, 'cluster 1', np.where(V.cluster == 2, 'cluster 2', 'other')))
V['contact_s'] = np.where(V.rep_contact, 'contact', 'no contact'); V.to_csv(f'{BP}/per_vh.tsv', sep='\t', index=False); ev.to_csv(f'{BP}/per_vh_entry.tsv', sep='\t', index=False)
def st(d, name, col='rep_value'):
    x = d[col].dropna(); return dict(split=name, n=len(x), median=round(x.median(), 2) if len(x) else np.nan, q25=round(x.quantile(.25), 2) if len(x) else np.nan, q75=round(x.quantile(.75), 2) if len(x) else np.nan,
                                     min=round(x.min(), 2) if len(x) else np.nan, max=round(x.max(), 2) if len(x) else np.nan, n_gt1p5=int((x > 1.5).sum()), n_gt2p59=int((x > 2.59).sum()))
R = [st(V, 'ALL (primary rep)'), st(V, 'ALL (resolution-first rep)', 'resfirst_value'), st(V, 'ALL (median across entries)', 'median_all_entries'), st(V[~V.rep_same_entry], 'excl. same-entry rep pairs'),
     st(V[V.rep_class == 'protein/peptide'], 'class: protein/peptide'), st(V[V.rep_class == 'hapten'], 'class: hapten'), st(V[V.rep_class == 'carbohydrate'], 'class: carbohydrate')]
for k in ('germline-like', 'cluster 1', 'cluster 2', 'other'): R.append(st(V[V.state == k], f'state: {k}'))
R += [st(V[V.in_set_A], 'set A'), st(V[V.in_set_C], 'set C'), st(V, 'set D (all)'), st(V[V.rep_contact], 'HCDR2 contacts antigen'), st(V[~V.rep_contact], 'HCDR2 no contact'), st(V[V.unmutated_loop], 'unmutated loop'), st(V[~V.unmutated_loop], 'mutated loop'), st(V[V.spike_binder], 'spike binders'), st(V[V.rep_class == 'protein/peptide'][V[V.rep_class == 'protein/peptide'].rep_contact], 'protein/peptide & contact')]
for k in ('germline-like', 'cluster 1', 'cluster 2', 'other'):
    for c in ('contact', 'no contact'): R.append(st(V[(V.state == k) & (V.contact_s == c)], f'HEADLINE {k} x {c}'))
Sp = pd.DataFrame(R); Sp.to_csv(f'{BP}/splits.tsv', sep='\t', index=False)
X = V[V.rep_value > 1.5].sort_values('rep_value', ascending=False)[['VH', 'rep_unbound', 'gene', 'state', 'rep_entry', 'rep_res', 'rep_class', 'rep_contact', 'rep_same_entry', 'rep_value', 'rep_min', 'rep_max', 'resfirst_value', 'median_all_entries', 'n_entries', 'spike_binder']]
X['VH'] = X.VH.str[:12] + '...'; X.to_csv(f'{BP}/exceedances.tsv', sep='\t', index=False)
pd.set_option('display.width', 250, 'display.max_rows', 200, 'display.max_columns', 30)
print(Sp.to_string(index=False)); print(); print(X.round(2).to_string(index=False))
print('\nVH', len(V), '| rep same-entry', int(V.rep_same_entry.sum()), '| rep != resfirst entry', int((V.rep_entry != V.resfirst_entry).sum()), '| fit flags in rep pairs', int((u[u.rep_primary].fit_rmsd_pruned > 1.0).sum()))
print('primary vs resfirst Spearman', V[['rep_value', 'resfirst_value']].corr(method='spearman').iloc[0, 1].round(3), '| VH whose resfirst>1.5 but primary<=1.5:', int(((V.resfirst_value > 1.5) & (V.rep_value <= 1.5)).sum()))
