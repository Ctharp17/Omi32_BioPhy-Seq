# SPEC_spike_bound_pairs step 3 tables: merge 14_ measurements with unbound crystal/partner contacts, bound HCDR2-antigen contacts, S4 framework fit-check.
# Outputs (new files in <RUN>/spike_pairs/): spike_pairs_unbound_vs_bound.tsv (all copy pairs), spike_pairs_summary.tsv (per antibody x bound entry), fit_check.tsv
import numpy as np
import pandas as pd
from hcdr2_common import RUN, SENS
SP = f'{RUN}/spike_pairs'
m = pd.read_csv(f'{SP}/measure/pairs_raw.tsv', sep='\t', dtype={'primary_unbound': str})
cc = pd.read_csv(f'{RUN}/results/crystal_contacts_setD.tsv', sep='\t', dtype=str).rename(columns={'entry': 'unbound_entry'})
cc['unbound_label'] = cc.unbound_entry + '_' + cc.chain
ps = pd.read_csv(f'{SENS}/setD_analysis/partner_screen_chains.tsv', sep='\t', dtype=str)
ct = pd.read_csv(f'{SP}/bound_contacts_epitope.tsv', sep='\t')
m = m.merge(cc[['unbound_label', 'window_contact', 'n_window_atom_contacts', 'partner_chains', 'min_dist']].rename(columns={'window_contact': 'u_crystal_contact_window', 'n_window_atom_contacts': 'u_n_crystal_atom_contacts', 'partner_chains': 'u_crystal_partner_chains', 'min_dist': 'u_crystal_min_dist'}), on='unbound_label', how='left')
m = m.merge(ps[['label', 'partner_at_paratope']].rename(columns={'label': 'unbound_label', 'partner_at_paratope': 'u_partner_at_paratope'}), on='unbound_label', how='left')
m = m.merge(ct[['label', 'hcdr2_antigen_contact_4A', 'hcdr2_min_dist_to_antigen', 'epitope_class']].rename(columns={'label': 'bound_label'}), on='bound_label', how='left')
m['res_num'] = pd.to_numeric(m.res, errors='coerce'); m['partner_gt3p5A'] = m.res_num > 3.5
m['fit_flag'] = np.where(m.fit_rmsd_pruned > 1.5, 'fail', np.where(m.fit_rmsd_pruned > 1.0, 'flag', 'pass'))
m.to_csv(f'{SP}/spike_pairs_unbound_vs_bound.tsv', sep='\t', index=False)
# S4 framework RMSD check (unbound copies that are in set D, frame 11OU)
s4 = pd.read_csv(f'{RUN}/results/setD/11OU/per_chain_raw.tsv', sep='\t') if False else pd.concat([pd.read_csv(f'{RUN}/results/setD/11OU/batch_{i:03d}/per_chain_raw.tsv', sep='\t') for i in range(40) if __import__('os').path.exists(f'{RUN}/results/setD/11OU/batch_{i:03d}/per_chain_raw.tsv')])
s4 = s4[s4.kind == 'chain'][['label', 'rmsd_pruned', 'n_pairs', 'n_kept']].rename(columns={'label': 'unbound_label', 'rmsd_pruned': 's4_fw_rmsd_to_11OU', 'n_pairs': 's4_n_pairs', 'n_kept': 's4_n_kept'})
fc = m[['group', 'unbound_label', 'bound_label', 'n_pairs', 'n_kept', 'fit_rmsd_pruned', 'fit_flag']].merge(s4, on='unbound_label', how='left')
fc.to_csv(f'{SP}/fit_check.tsv', sep='\t', index=False)
# summary: primary unbound copy x all bound copies -> median over bound copies; all copies kept in the big table
pr = m[(m.primary_unbound == 'True')]
g = pr.groupby(['group', 'bound_entry', 'role'], sort=False).agg(method=('method', 'first'), res=('res', 'first'), n_bound_copies=('bound_label', 'nunique'), ca_w1_median=('ca_w1', 'median'), ca_w1_min=('ca_w1', 'min'), ca_w1_max=('ca_w1', 'max'),
    bb_w1_median=('bb_w1', 'median'), fit_rmsd_max=('fit_rmsd_pruned', 'max'), hcdr2_contact_any=('hcdr2_antigen_contact_4A', lambda x: bool(x.fillna(False).astype(bool).any())), epitope=('epitope_class', 'first'),
    u_crystal_contact=('u_crystal_contact_window', 'first'), u_partner_at_paratope=('u_partner_at_paratope', 'first'), gt3p5=('partner_gt3p5A', 'first')).reset_index()
g.to_csv(f'{SP}/spike_pairs_summary.tsv', sep='\t', index=False)
pd.set_option('display.width', 250, 'display.max_rows', 200)
print(g.round(2).to_string(index=False))
print(m[m.role == 'omi32_reference'][['group', 'ca_w1', 'bb_w1', 'fit_rmsd_pruned', 'n_kept', 'n_pairs']].round(3).to_string(index=False))
print(fc.fit_flag.value_counts().to_string()); print(fc[fc.fit_flag != 'pass'].round(2).to_string(index=False))
