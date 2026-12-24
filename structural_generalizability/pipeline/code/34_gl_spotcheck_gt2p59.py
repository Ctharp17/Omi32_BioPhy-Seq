# Germline/UCA pairs, review round 2: spot-check of every background antibody with representative HCDR2 window RMSD > 2.59 A (chain IDs, numbering route/QC, partner at unbound paratope, same-entry, copy agreement, window residue match).
# Run: PATH=/opt/anaconda3/envs/hcdr2-structure/bin:$PATH python 34_gl_spotcheck_gt2p59.py    Output: <RUN>/results/germline_pairs/background_gt2p59_spotcheck.tsv
import pandas as pd
from hcdr2_common import RUN, PUB, SENS
R = f'{RUN}/results/germline_pairs'
P = pd.read_csv(f'{PUB}/per_antibody.tsv', sep='\t'); m = pd.read_csv(f'{SENS}/germline_pairs/pairs_all.tsv', sep='\t', low_memory=False); T = pd.read_csv(f'{R}/gl_pair_table.tsv', sep='\t')
cs = pd.read_csv(f'{R}/gl_chain_selection.tsv', sep='\t', dtype=str, keep_default_na=False); pp = pd.read_csv(f'{R}/gl_unbound_partner.tsv', sep='\t', dtype=str)
bg = P[P.bg_eligible & (P.species == 'human') & (P.role != 'germline')]; rows = []
for r in bg[bg.rep_H2win_ca > 2.59].sort_values('rep_H2win_ca', ascending=False).itertuples():
    mm = m[(m.ab == r.ab) & (m.bound_entry == r.rep_entry) & (m.excl_reason.fillna('') == '')]; t = T[(T.ab == r.ab) & (T.bound_entry == r.rep_entry)].iloc[0]; row = mm.iloc[0]
    u = cs[(cs.entry == row.unbound_entry) & (cs.H == row.unbound_H)].iloc[0]; b = cs[(cs.entry == row.bound_entry) & (cs.H == row.bound_H) & (cs.L == row.bound_L)].iloc[0]; pa = pp[(pp.entry == row.unbound_entry) & (pp.H == row.unbound_H)]
    rows.append(dict(ab=r.ab, pair=f'{row.unbound_entry}->{row.bound_entry}', gene=t.vh_gene, H2len=int(r.cdrH2_len), partner=r.partner_class, antigen=str(r.antigen_name)[:30], unbound=f'{t.unbound_method[:4]} {t.unbound_res}', bound=f'{t.bound_method[:4]} {t.bound_res}',
                     unbound_state=r.state, HCDR2_contact=r.H2_contact, unbound_crystal_contact=r.u_H2_crystal, unbound_chain=f'{row.unbound_H}->{u.H_chain} ({u.H_route}, QC {u.H_qc})', bound_chain=f'{row.bound_H}->{b.H_chain} ({b.H_route}, QC {b.H_qc})',
                     partner_at_unbound_paratope=pa.partner_at_paratope.iloc[0] if len(pa) else '?', same_entry=row.same_entry, fit_rmsd=row.H_fit_rmsd, n_copies=mm.bound_H.nunique(), H2win_copies=';'.join(f'{v:.2f}' for v in mm.H2win_ca.head(6)),
                     window_residues_compared=row.H2win_n, window_aa_mismatch=row.win_aa_mismatch, H2win=r.rep_H2win_ca, H2cdr_56_65=row.H2cdr_ca, backbone=row.H2win_bb, HCDR3=r.rep_ca_H3))
d = pd.DataFrame(rows); d.to_csv(f'{R}/background_gt2p59_spotcheck.tsv', sep='\t', index=False); pd.set_option('display.width', 250, 'display.max_colwidth', 40); print(d.T.to_string())
