# Validation set for the new all-CDR/VL measurement script: Omi-32 pairs (11OU->11OO, 11OR->11OL) + ~16 primary pairs of the existing bound-pairs run, spanning RMSD 0.1-3.6 A.
# Writes <RUN>/results/germline_pairs/gl_validation_pairs.tsv (same columns as gl_pair_table.tsv, role=validation) and gl_validation_expected.tsv (existing-pipeline values).
import os
import numpy as np, pandas as pd
from hcdr2_common import RUN, SABDAB, SENS
OUT = f'{RUN}/results/germline_pairs'
s = pd.read_csv(f'{os.path.dirname(SABDAB)}/sabdab_summary_all_20261117T135601.csv', dtype=str, keep_default_na=False); s['entry'] = s.PDB.str[-4:].str.upper()
m = pd.read_csv(f'{RUN}/results/bound_pairs/pairs_all.tsv', sep='\t'); m = m[m.rep_primary & m.primary_unbound & ~m.identical_coords].copy()
m['ue'] = m.unbound_label.str.split('_').str[0]; m['uh'] = m.unbound_label.str.split('_').str[1]; m['be'] = m.bound_label.str.split('_').str[0]; m['bh'] = m.bound_label.str.split('_').str[1]
ok = m[[((s.entry == e) & (s.Hchain == h)).any() for e, h in zip(m.ue, m.uh)] & m.apply(lambda r: ((s.entry == r.be) & (s.Hchain == r.bh)).any(), axis=1)].sort_values('ca_w1')
pick = ok.iloc[np.linspace(0, len(ok) - 1, 14).astype(int)]
sp = pd.read_csv(f'{RUN}/spike_pairs/spike_pairs_unbound_vs_bound.tsv', sep='\t')
om = sp[sp.group.astype(str).str.contains('->') & sp.unbound_label.isin(['germline_unbound', 'Omi32_unbound'])]
rows, exp = [], []
def add(ue, uh, be, bh, tag, v):
    u = s[(s.entry == ue) & (s.Hchain == uh)].iloc[0]; b = s[(s.entry == be) & (s.Hchain == bh)].iloc[0]
    rows.append(dict(ab=tag, role='validation', unbound_entry=ue, unbound_H=uh, unbound_L=u.Lchain, unbound_state='unbound', unbound_res=u.resolution, bound_entry=be, bound_H=bh, bound_L=b.Lchain, bound_res=b.resolution,
                     antigen_chain=b.antigen_chain, antigen_type=b.antigen_type, same_entry=(ue == be))); exp.append(dict(tag=tag, unbound_entry=ue, bound_entry=be, bound_H=bh, **v))
for r in pick.itertuples(): add(r.ue, r.uh, r.be, r.bh, f'{r.ue}->{r.be}', dict(fit_rmsd_pruned=r.fit_rmsd_pruned, ca_w1=r.ca_w1, ca_w2=r.ca_w2, bb_w1=r.bb_w1))
for r in om.itertuples():
    ue, be = r.group.split('->'); add(ue, 'H', be, 'H', r.group, dict(fit_rmsd_pruned=r.fit_rmsd_pruned, ca_w1=r.ca_w1, ca_w2=r.ca_w2, bb_w1=r.bb_w1))
pd.DataFrame(rows).to_csv(f'{SENS}/germline_pairs/gl_validation_pairs.tsv', sep='\t', index=False); pd.DataFrame(exp).to_csv(f'{SENS}/germline_pairs/gl_validation_expected.tsv', sep='\t', index=False); print(len(rows)); print(pd.DataFrame(exp).round(3).to_string())
