# Germline/UCA pairs, review round (checkpoint 2 items 2 and 5): (2) reconcile the length-8 background (new, 195) with the earlier bound_pairs run (171 VH); (5) spot-check lineage mature BG24 / PGT121 values.
# Run: PATH=/opt/anaconda3/envs/hcdr2-structure/bin:$PATH python 31_gl_review.py    Outputs <RUN>/results/germline_pairs/: reconcile_len8.tsv, reconcile_len8_summary.tsv, spotcheck_lineage_mature.tsv
import numpy as np, pandas as pd
from hcdr2_common import RUN, PUB, SENS
OUT = f'{RUN}/results/germline_pairs'
rd = lambda p: pd.read_csv(p, sep='\t', low_memory=False, keep_default_na=False, na_values=[''])  # noqa: E731
old = rd(f'{RUN}/results/bound_pairs/per_vh.tsv'); P = rd(f'{PUB}/per_antibody.tsv'); A = rd(f'{OUT}/gl_antibodies.tsv').set_index('ab'); R = rd(f'{OUT}/ab_rows.tsv'); m = rd(f'{SENS}/germline_pairs/pairs_all.tsv')
av = rd(f'{RUN}/spike_pairs/bound_availability/bound_availability_per_vh.tsv').set_index('VH')
vh2ab = R.drop_duplicates('VH').set_index('VH').ab
bg = P[P.bg_eligible & (P.species == 'human') & (P.role != 'germline') & (P.cdrH2_len == 8)]
new_ab = set(bg.ab); old['ab'] = old.VH.map(vh2ab); old_ab = set(old.ab.dropna())
rows = []
def reason_old(ab, vh):
    if pd.isna(ab): return 'VH not found in summary (numbering)'
    a = A.loc[ab]
    if a.germline: return 'now classified germline/UCA (a|b) -> excluded from background by design' + (' [intermediate]' if a.intermediate else '')
    if a.omi32_anchor: return 'Omi-32 anchor'
    if a.n_bound_le3p5 == 0: return 'no real-antigen bound entry <=3.5 A under the new rule (old bound entries were additive/ion/glycan-only "antigens" or >3.5 A after clustering)'
    if a.n_unbound_le3p5 == 0: return 'no unbound entry <=3.5 A'
    x = m[(m.ab == ab) & (m.excl_reason.fillna('') != '')]
    mm = m[(m.ab == ab)]
    if len(mm) == 0: return f'not in pair table (role={a.role or "none"})'
    if (mm.excl_reason.fillna('') != '').all(): return 'all pairs excluded: ' + ','.join(sorted(set(mm.excl_reason.fillna(''))))
    if a.role == '' : return 'no role'
    if ab not in set(P.ab): return 'no usable pair after measurement'
    if not (P.set_index('ab').loc[ab].cdrH2_len == 8): return f'CDR-H2 length {int(P.set_index("ab").loc[ab].cdrH2_len)} in the new clustering'
    return 'same antibody present in new background (representative/key differs)'
for r in old.itertuples():
    rows.append(dict(side='old_only' if r.ab not in new_ab else 'both', VH_rep=r.rep_unbound, old_rep_entry=r.rep_entry, old_value=r.rep_value, ab=r.ab, reason='' if r.ab in new_ab else reason_old(r.ab, r.VH)))
vhs_of = R.groupby('ab').VH.agg(lambda x: set(x))
for ab in sorted(new_ab - old_ab):
    a = A.loc[ab]; v = [x for x in vhs_of[ab] if x in av.index]
    if not v: why = 'VH not in the old set-D distinct-VH table (old set D = SAbDab unbound export; antibody has no unbound entry in that export or fails old chain QC)'
    else:
        d = av.loc[v]
        if (d.in_main == False).all(): why = 'old set D but not main layer (7a/7b/7e screens: paired-only, <=3.5 A, partner at paratope)'
        elif (d.n_ambiguous_chains.fillna(0) > 0).any(): why = 'old: ambiguous bound-chain match (32 VH excluded); new clustering assigns the chain to one antibody'
        elif (d.n_bound_entries_leq3p5.fillna(0) == 0).all(): why = 'old: no bound <=3.5 A non-ion entry; new: real-antigen bound found via cluster (other sequence keys of the same antibody)'
        else: why = 'old search found the VH but it was dropped later (numbering/same-entry/contact selection); new run keeps it'
    pr = P.set_index('ab').loc[ab]
    rows.append(dict(side='new_only', VH_rep=pr.unbound_entry, old_rep_entry='', old_value=np.nan, ab=ab, reason=why, new_rep_entry=pr.rep_entry, new_value=pr.rep_H2win_ca, new_role=pr.role))
Rn = pd.DataFrame(rows); Rn.to_csv(f'{OUT}/reconcile_len8.tsv', sep='\t', index=False)
S = Rn.assign(reason2=Rn.reason.str[:70]).groupby(['side', 'reason2']).size().rename('n').reset_index(); S.to_csv(f'{OUT}/reconcile_len8_summary.tsv', sep='\t', index=False)
print(f'old {len(old)} VH -> {len(old_ab)} antibodies | new len-8 background {len(new_ab)} | both {len(old_ab & new_ab)} | old-only {len(old_ab - new_ab)} | new-only {len(new_ab - old_ab)}')
pd.set_option('display.width', 250, 'display.max_colwidth', 110); print(S.to_string(index=False))
ov = old[old.ab.isin(new_ab)].merge(P[['ab', 'rep_H2win_ca']], on='ab'); print('both: median |new-old| =', (ov.rep_H2win_ca - ov.rep_value).abs().median().round(3), ' n changed >0.3 A:', int(((ov.rep_H2win_ca - ov.rep_value).abs() > 0.3).sum()), ' corr', round(ov[['rep_H2win_ca', 'rep_value']].corr().iloc[0, 1], 3))
print('median old-only', old[~old.ab.isin(new_ab)].rep_value.median().round(2), '| median new-only', bg[~bg.ab.isin(old_ab)].rep_H2win_ca.median().round(2))
# ---- (5) spot-check lineage mature
lin = rd(f'{OUT}/lineages.tsv'); T = rd(f'{OUT}/gl_pair_table.tsv'); cs = rd(f'{OUT}/gl_chain_selection.tsv'); qc = rd(f'{OUT}/gl_numbering_qc.tsv').set_index('label'); pp = rd(f'{OUT}/gl_unbound_partner.tsv')
out = []
for name in ('BG24', 'PGT121'):
    for r in lin[(lin.germline_lineage_name.str.contains(name)) & lin.confidence.isin(['high', 'medium'])].itertuples():
        ab = r.mature_ab; pa = P[P.ab == ab]
        if not len(pa): out.append(dict(lineage=name, ab=ab, note='not in per_antibody (no usable pair)')); continue
        pa = pa.iloc[0]; mm = m[(m.ab == ab) & (m.excl_reason.fillna('') == '')]
        rep = mm[mm.bound_entry == pa.rep_entry]; row = rep.iloc[0] if len(rep) else mm.iloc[0]
        u = cs[(cs.entry == row.unbound_entry) & (cs.H == row.unbound_H)].iloc[0]; b = cs[(cs.entry == row.bound_entry) & (cs.H == row.bound_H) & (cs.L == row.bound_L)].iloc[0]
        part = pp[(pp.entry == row.unbound_entry) & (pp.H == row.unbound_H)]
        out.append(dict(lineage=name, ab=ab, mature_title=str(row.bound_title)[:60], unbound_entry=row.unbound_entry, unbound_H=row.unbound_H, unbound_L=row.unbound_L, u_H_resolved=u.H_chain, u_route=u.H_route, u_qc=u.H_qc,
                        bound_entry=row.bound_entry, bound_H=row.bound_H, bound_L=row.bound_L, b_H_resolved=b.H_chain, b_route=b.H_route, b_qc=b.H_qc, bound_res=row.bound_res, partner_at_unbound_paratope=(part.partner_at_paratope.iloc[0] if len(part) else ''),
                        same_entry=row.same_entry, fit_rmsd=row.H_fit_rmsd, rep_H2win=pa.rep_H2win_ca, n_copies=pa.n_entries, H2win_per_copy=';'.join(f'{x:.2f}' for x in mm[mm.bound_entry == pa.rep_entry].H2win_ca), HCDR2_contact=pa.H2_contact, partner=pa.partner_class))
Sp = pd.DataFrame(out); Sp.to_csv(f'{OUT}/spotcheck_lineage_mature.tsv', sep='\t', index=False)
print(Sp.T.to_string())
