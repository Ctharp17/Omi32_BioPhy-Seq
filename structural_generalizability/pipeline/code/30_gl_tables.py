# Germline/UCA pairs, step 7: merge measurements, per-antibody values (contact-first representative within <=3.5 A, resolution-first sensitivity, median/range across entries), comparisons 1-5.
# Run: PATH=/opt/anaconda3/envs/hcdr2-structure/bin:$PATH python 30_gl_tables.py   Outputs <RUN>/results/germline_pairs/: pairs_all.tsv, per_antibody.tsv, comparisons.tsv, lineage_pairs.tsv, per_residue_profiles.tsv,
#   and the background copy under <RUN>/results/bound_pairs_alllen/ (background rows only).
# per_antibody.tsv and per_antibody_entry.tsv (Figure 7f) are written to <SG>/published/, not to <RUN>/results/germline_pairs/
import glob, os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, wilcoxon
from hcdr2_common import RUN, PUB, SENS
OUT = f'{RUN}/results/germline_pairs'; BGO = f'{SENS}/bound_pairs_alllen'; os.makedirs(BGO, exist_ok=True)
rd = lambda p, **k: pd.read_csv(p, sep='\t', low_memory=False, keep_default_na=False, na_values=[''], **k)  # noqa: E731
m = pd.concat([rd(f) for f in sorted(glob.glob(f'{OUT}/measure/batch_*/pairs_raw.tsv'))], ignore_index=True)
c = pd.concat([rd(f) for f in sorted(glob.glob(f'{OUT}/measure/batch_*/cdr_raw.tsv'))], ignore_index=True)
pr = pd.concat([rd(f) for f in sorted(glob.glob(f'{OUT}/measure/batch_*/per_residue.tsv'))], ignore_index=True)
key = ['ab', 'unbound_entry', 'bound_entry', 'bound_H']
w = c.pivot_table(index=key, columns='cdr', values=['ca', 'bb', 'n_res', 'n_in_u', 'n_in_b'], aggfunc='first'); w.columns = [f'{a}_{b}' for a, b in w.columns]; w = w.reset_index()
m = m[m.get('error').isna()] if 'error' in m else m
m = m.merge(w, on=key, how='left')
# a CDR value is valid only when the compared residues cover the loop (guards numbering offsets between unbound and bound chains, e.g. 4LRN HCDR1 had 1 common key)
for _c in ('H1', 'H2', 'H3', 'L1', 'L2', 'L3'):
    if f'ca_{_c}' in m:
        nr, a, b = (pd.to_numeric(m[f'{k}_{_c}'], errors='coerce') for k in ('n_res', 'n_in_u', 'n_in_b'))
        bad = nr < np.maximum(3, 0.8 * np.minimum(a, b)); m[f'cdr_{_c}_valid'] = ~bad
        for pre in ('ca', 'bb'): m.loc[bad, f'{pre}_{_c}'] = np.nan
# flags: numbering QC of both H chains, partner at unbound paratope, bound contacts per CDR, unbound crystal contacts
cs = rd(f'{OUT}/gl_chain_selection.tsv', dtype=str)
for side, pre in (('unbound', 'u'), ('bound', 'b')):
    x = cs[['entry', 'H', 'L', 'H_qc']].rename(columns={'entry': f'{side}_entry', 'H': f'{side}_H', 'L': f'{side}_L', 'H_qc': f'{pre}H_qc'})
    m = m.merge(x, on=[f'{side}_entry', f'{side}_H', f'{side}_L'], how='left')
pp = rd(f'{OUT}/gl_unbound_partner.tsv', dtype=str).rename(columns={'entry': 'unbound_entry', 'H': 'unbound_H', 'L': 'unbound_L'})
m = m.merge(pp[['unbound_entry', 'unbound_H', 'unbound_L', 'partner_at_paratope', 'partner_chains']], on=['unbound_entry', 'unbound_H', 'unbound_L'], how='left')
ct = rd(f'{OUT}/gl_bound_cdr_contacts.tsv', dtype=str).rename(columns={'entry': 'bound_entry', 'H': 'bound_H', 'L': 'bound_L'})
cc = [x for x in ct.columns if x.endswith('_contact')]
m = m.merge(ct[['bound_entry', 'bound_H', 'bound_L'] + cc], on=['bound_entry', 'bound_H', 'bound_L'], how='left')
if os.path.exists(f'{OUT}/gl_unbound_crystal_contacts.tsv'):
    xc = rd(f'{OUT}/gl_unbound_crystal_contacts.tsv', dtype=str); xc['uH_label'] = xc.label
    m = m.merge(xc[['uH_label'] + [x for x in xc.columns if x.endswith('_crystal')]].rename(columns={x: f'u_{x}' for x in xc.columns if x.endswith('_crystal')}), on='uH_label', how='left')
for x in cc: m[x] = m[x].map({'True': True, 'False': False})
m['partner_at_paratope'] = m.partner_at_paratope.map({'True': True, 'False': False})
for col in ('H_fit_rmsd', 'H2win_ca'): m[col] = pd.to_numeric(m[col], errors='coerce')
m['same_entry'] = m.unbound_entry == m.bound_entry; m['identical_coords'] = (m.H2win_ca < 0.001) & m.same_entry
m['bound_res'] = pd.to_numeric(m.bound_res, errors='coerce'); m['unbound_res'] = pd.to_numeric(m.unbound_res, errors='coerce')
m['fit_flag'] = np.where(m.H_fit_rmsd > 1.5, 'fail', np.where(m.H_fit_rmsd > 1.0, 'flag', 'pass'))
# residue-identity guard on the HCDR2 window: same-antibody pairs have an identical window (rule), so any residue-type mismatch at a shared IMGT key means the two chains were numbered out of register
# (ANARCI numbers the modelled sequence, so an unmodelled stretch inside CDR-H2 shifts the numbering; e.g. 7KZA->7KZB: 6.6 A on 6 residues across a gap)
pp_ = pd.concat([rd(f) for f in sorted(glob.glob(f'{OUT}/measure/batch_*/phi_psi.tsv'))], ignore_index=True)
_N = {'MSE': 'MET'}; pp_['mm'] = (pp_.res_u.replace(_N) != pp_.res_b.replace(_N)) & pp_.res_u.notna() & pp_.res_b.notna()
wm = pp_[pp_.imgt_pos.between(56, 66)].groupby(['ab', 'unbound_entry', 'bound_entry', 'bound_H']).mm.sum().rename('win_aa_mismatch').reset_index()
m = m.merge(wm, on=['ab', 'unbound_entry', 'bound_entry', 'bound_H'], how='left')
m['excl_reason'] = np.select([m.uH_qc.eq('fail') | m.bH_qc.eq('fail'), m.fit_flag.eq('fail'), m.partner_at_paratope.eq(True), m.win_aa_mismatch.fillna(0) > 0, m.identical_coords], ['numbering_fail', 'fit_fail', 'partner_at_unbound_paratope', 'window_residue_mismatch', 'identical_coords'], '')
m.to_csv(f'{SENS}/germline_pairs/pairs_all.tsv', sep='\t', index=False)
ok = m[m.excl_reason == ''].copy()
# ---- state of unbound HCDR2 (length-8 loops in set D): germline-like / cluster
V = rd(f'{SENS}/setD_analysis/distinct_vh_master.tsv')
cl = rd(f'{RUN}/results/setD/analysis/window_clusters_11OL_i+ii+pap_cut1.5.tsv'); cl = cl[cl.kind == 'VH'].set_index('label').cluster
V['state'] = np.where(V.U_germline_unbound <= 1.5, 'germline-like', np.where(V.label.map(cl) == 1, 'cluster 1', 'other')) if 'label' in V else np.where(V.U_germline_unbound <= 1.5, 'germline-like', 'other')
st = V.drop_duplicates('VH').set_index('VH').state
ok['state'] = ok.VH_u.map(st).fillna('n/a (not in set D)')
# ---- per (ab, bound entry): primary unbound x all bound copies
METR = ['H2win_ca', 'H2cdr_ca', 'H2win_bb', 'ca_H1', 'ca_H3', 'ca_L1', 'ca_L2', 'ca_L3', 'bb_H1', 'bb_H3', 'VHVL_rot_deg', 'VL_rmsd_after_VH_fit']
for x in METR: ok[x] = pd.to_numeric(ok[x], errors='coerce')
ok['ca_H2'] = ok.H2win_ca
ag = {'H2win_ca': 'median', 'ca_H1': 'median', 'ca_H3': 'median', 'ca_L1': 'median', 'ca_L2': 'median', 'ca_L3': 'median', 'VHVL_rot_deg': 'median', 'H2win_ca ': 'median'}
E = ok.groupby(['ab', 'bound_entry']).agg(role=('role', 'first'), species=('species', 'first'), germline_def=('germline_def', 'first'), intermediate=('intermediate', 'first'), unbound_entry=('unbound_entry', 'first'), unbound_res=('unbound_res', 'first'),
        bound_res=('bound_res', 'first'), partner_class=('partner_class', 'first'), antigen_name=('antigen_name', 'first'), cdrH2_len=('cdrH2_len', 'first'), same_entry=('same_entry', 'first'), state=('state', 'first'), n_copies=('bound_H', 'nunique'),
        H2_contact=('H2_contact', lambda x: bool(x.fillna(False).astype(bool).any())), H1_contact=('H1_contact', lambda x: bool(x.fillna(False).astype(bool).any())), H3_contact=('H3_contact', lambda x: bool(x.fillna(False).astype(bool).any())),
        u_H2_crystal=('u_H2_crystal', 'first') if 'u_H2_crystal' in ok else ('H2win_ca', 'size'),
        **{x: (x, 'median') for x in ['H2win_ca', 'H2cdr_ca', 'ca_H1', 'ca_H3', 'ca_L1', 'ca_L2', 'ca_L3', 'bb_H1', 'bb_H3', 'H2win_bb', 'VHVL_rot_deg']}, H2_min=('H2win_ca', 'min'), H2_max=('H2win_ca', 'max'), fit_max=('H_fit_rmsd', 'max')).reset_index()
def pick(g, contact_first):
    g = g.sort_values(['bound_res', 'bound_entry'], na_position='last'); small = g[g.bound_res <= 3.5]
    if len(small): g = small
    if contact_first and g.H2_contact.any(): g = g[g.H2_contact]
    return g.iloc[0]
rows = []
for a, g in E.groupby('ab'):
    p, r = pick(g, True), pick(g, False)
    rows.append(dict(ab=a, role=p.role, species=p.species, germline_def=p.germline_def, intermediate=p.intermediate, cdrH2_len=p.cdrH2_len, state=p.state, unbound_entry=p.unbound_entry, n_entries=len(g),
                     rep_entry=p.bound_entry, rep_res=p.bound_res, rep_gt3p5=bool(p.bound_res > 3.5), partner_class=p.partner_class, antigen_name=p.antigen_name, rep_same_entry=bool(p.same_entry), H2_contact=bool(p.H2_contact), u_H2_crystal=p.u_H2_crystal,
                     **{f'rep_{x}': p[x] for x in ['H2win_ca', 'H2cdr_ca', 'ca_H1', 'ca_H3', 'ca_L1', 'ca_L2', 'ca_L3', 'bb_H1', 'bb_H3', 'H2win_bb', 'VHVL_rot_deg']}, rep_H2_min=p.H2_min, rep_H2_max=p.H2_max,
                     resfirst_entry=r.bound_entry, resfirst_H2win_ca=r.H2win_ca, median_all_entries_H2win_ca=g.H2win_ca.median(), min_all_entries=g.H2win_ca.min(), max_all_entries=g.H2win_ca.max(), n_entries_independent=int((~g.same_entry).sum())))
Pa = pd.DataFrame(rows)
for _c in ('intermediate', 'rep_same_entry', 'H2_contact', 'rep_gt3p5'): Pa[_c] = Pa[_c].astype(str).eq('True')
Pa.to_csv(f'{PUB}/per_antibody.tsv', sep='\t', index=False); E.to_csv(f'{PUB}/per_antibody_entry.tsv', sep='\t', index=False)
Pa[Pa.role.isin(['background', 'mature_lineage'])].to_csv(f'{BGO}/per_antibody.tsv', sep='\t', index=False)
# ---- comparisons
def cliff(x, y):
    x, y = np.asarray(x), np.asarray(y); return float(((x[:, None] > y[None, :]).sum() - (x[:, None] < y[None, :]).sum()) / (len(x) * len(y)))
def desc(x): x = pd.Series(x).dropna(); return dict(n=len(x), median=x.median(), q25=x.quantile(.25), q75=x.quantile(.75), frac_gt1p5=(x > 1.5).mean() if len(x) else np.nan, frac_gt2p59=(x > 2.59).mean() if len(x) else np.nan)
def cmp(g, bg, cdr, metric, label, bglabel):
    gx, bx = g[metric].dropna(), bg[metric].dropna(); d = desc(gx); b = desc(bx)
    if len(gx) >= 3 and len(bx) >= 3: u, p = mannwhitneyu(gx, bx, alternative='two-sided'); cd = cliff(gx, bx)
    else: p = cd = np.nan
    return dict(cdr=cdr, group=label, background=bglabel, n=d['n'], median=d['median'], q25=d['q25'], q75=d['q75'], frac_gt1p5=d['frac_gt1p5'], frac_gt2p59=d['frac_gt2p59'], bg_n=b['n'], bg_median=b['median'], bg_q25=b['q25'], bg_q75=b['q75'], bg_frac_gt1p5=b['frac_gt1p5'], bg_frac_gt2p59=b['frac_gt2p59'],
                diff_median=d['median'] - b['median'], MWU_p=p, cliffs_delta=cd, direction='germline>bg' if d['median'] > b['median'] else 'germline<=bg')
CD = {'HCDR2 window (IMGT 56-66)': 'rep_H2win_ca', 'HCDR2 CDR (56-65)': 'rep_H2cdr_ca', 'HCDR1': 'rep_ca_H1', 'HCDR3': 'rep_ca_H3', 'LCDR1': 'rep_ca_L1', 'LCDR2': 'rep_ca_L2', 'LCDR3': 'rep_ca_L3'}
ANCHOR_REP = {'11OU': '11OO', '11OR': '11OL'}     # Omi-32 anchors: germline 11OU->11OO (BA.4 RBD, 2.59 A), mature 11OR->11OL; 11OQ (BA.1 RBD) is reported alongside, not as the anchor
for _i, _r in Pa.iterrows():
    if _r.unbound_entry in ANCHOR_REP:
        _e = E[(E.ab == _r.ab) & (E.bound_entry == ANCHOR_REP[_r.unbound_entry])]
        if len(_e):
            _e = _e.iloc[0]
            for _k, _c in (('rep_entry', 'bound_entry'), ('rep_res', 'bound_res'), ('rep_H2win_ca', 'H2win_ca'), ('rep_H2cdr_ca', 'H2cdr_ca'), ('rep_ca_H1', 'ca_H1'), ('rep_ca_H3', 'ca_H3'), ('rep_ca_L1', 'ca_L1'), ('rep_ca_L2', 'ca_L2'), ('rep_ca_L3', 'ca_L3')): Pa.at[_i, _k] = _e[_c]
om_ab = set(pd.read_csv(f'{OUT}/gl_antibodies.tsv', sep='\t').query('omi32_anchor').ab)
Pa['omi32_anchor'] = Pa.ab.isin(om_ab)
_rows = pd.read_csv(f'{OUT}/ab_rows.tsv', sep='\t', keep_default_na=False)
_ti = _rows.groupby('ab').compound.agg(lambda x: ' || '.join(sorted(set(x))))
import re as _re
_INT = _re.compile(r'intermediate(?! affinity)|ancestor|\bUCA|precursor|germline|germ-line|\biGL|\bgl-|revert|LMCA|\.I[0-9]', _re.I)
Pa['title_regex_hit'] = Pa.ab.map(lambda a: bool(_INT.search(_ti.get(a, ''))))
# hand-check (2026-11-18): of 4 regex hits among background/lineage antibodies only G04016 (inferred intermediate I-7 of lineage 652) is a lineage intermediate; the others are companion antibodies (35O22, 10-1074, PGT124) in titles that name a germline/precursor Fab
INT_TRUE = {'G04016'}
Pa['lineage_intermediate_title'] = Pa.ab.isin(INT_TRUE)
Pa[Pa.title_regex_hit & Pa.role.isin(['background', 'mature_lineage']) & ~Pa.omi32_anchor][['ab', 'role', 'unbound_entry', 'rep_entry', 'rep_H2win_ca', 'lineage_intermediate_title']].assign(title=lambda d: d.ab.map(_ti).str[:160]).to_csv(f'{OUT}/background_title_intermediate_flags.tsv', sep='\t', index=False)
_ga = pd.read_csv(f'{OUT}/gl_antibodies.tsv', sep='\t').set_index('ab')
Pa['bg_eligible'] = (Pa.ab.map(_ga.also_background_eligible).fillna(False).astype(bool) | (Pa.role == 'background')) & ~Pa.omi32_anchor & ~Pa.lineage_intermediate_title
Pa.to_csv(f'{PUB}/per_antibody.tsv', sep='\t', index=False)
H = Pa[(Pa.species == 'human') & ~Pa.omi32_anchor]; bg = Pa[Pa.bg_eligible & (Pa.species == 'human') & (Pa.role != 'germline')]; bg8 = bg[bg.cdrH2_len == 8]
gl = H[H.role == 'germline']
def defs():
    return {'a|b (primary: intermediates excluded)': gl[~gl.intermediate], '(a) annotated': gl[~gl.intermediate & gl.germline_def.isin(['a', 'a&b'])], '(b) sequence': gl[~gl.intermediate & gl.germline_def.isin(['b', 'a&b'])],
            'a|b incl. intermediates (sens.)': gl, 'a|b excl. same-entry pairs (sens.)': gl[~gl.intermediate & ~gl.rep_same_entry],
            'a|b protein/peptide partners only': gl[~gl.intermediate & gl.partner_class.isin(['native_protein_peptide', 'engineered_GT'])],
            'a|b partner=native protein/peptide': gl[~gl.intermediate & (gl.partner_class == 'native_protein_peptide')], 'a|b partner=engineered_GT': gl[~gl.intermediate & (gl.partner_class == 'engineered_GT')],
            'a|b partner=hapten': gl[~gl.intermediate & (gl.partner_class == 'hapten')], 'a|b HCDR2 contacts antigen': gl[~gl.intermediate & gl.H2_contact], 'a|b HCDR2 no contact': gl[~gl.intermediate & ~gl.H2_contact]}
Cm = []
for cdr, metric in CD.items():
    for lab, g in defs().items():
        bgm = bg
        if 'protein/peptide' in lab or 'native' in lab or 'engineered' in lab: bgm = bg[bg.partner_class.isin(['native_protein_peptide', 'engineered_GT'])] if 'engineered' not in lab else bg[bg.partner_class.isin(['native_protein_peptide', 'engineered_GT'])]
        if 'hapten' in lab: bgm = bg[bg.partner_class == 'hapten']
        if 'contacts' in lab: bgm = bg[bg.H2_contact]
        if 'no contact' in lab: bgm = bg[~bg.H2_contact]
        Cm.append(cmp(g, bgm, cdr, metric, lab, 'human background, all CDR-H2 lengths' + (' (matched stratum)' if bgm is not bg else '')))
    if cdr in ('HCDR2 window (IMGT 56-66)', 'HCDR3'):
        Cm.append(cmp(gl[~gl.intermediate & (gl.cdrH2_len == 8)], bg8, cdr, metric, 'a|b length-8 CDR-H2 only', 'human background, length-8 CDR-H2'))
    # non-human sensitivity row
    nh = Pa[(Pa.role == 'germline') & (Pa.species != 'human') & ~Pa.omi32_anchor]
    Cm.append(cmp(nh, Pa[(Pa.role == 'background') & (Pa.species != 'human')] if False else bg, cdr, metric, 'non-human germline (mouse/macaque), sens.', 'human background, all CDR-H2 lengths'))
Cm = pd.DataFrame(Cm)
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); n = len(p); adj = np.empty(n); run = 0.0
    for i, j in enumerate(o): run = max(run, (n - i) * p[j]); adj[j] = min(1.0, run)
    return adj
SIX = ['HCDR1', 'HCDR2 window (IMGT 56-66)', 'HCDR3', 'LCDR1', 'LCDR2', 'LCDR3']
Cm['holm_p_6cdr'] = np.nan
for lab, d in Cm[Cm.cdr.isin(SIX)].groupby('group'):
    if len(d) == 6 and d.MWU_p.notna().all(): Cm.loc[d.index, 'holm_p_6cdr'] = holm(d.MWU_p.values)
# rank of the Omi-32 anchors (measured here: 11OU->11OO, 11OR->11OL) among background / background + a|b germline
_v = ok[ok.role == 'validation'].groupby('ab').H2win_ca.median(); RK = []
bgv = bg.rep_H2win_ca.dropna(); glv = gl[~gl.intermediate].rep_H2win_ca.dropna()
for nm_, val in (('Omi-32 germline 11OU->11OO', _v['11OU->11OO']), ('Omi-32 mature 11OR->11OL', _v['11OR->11OL'])):
    for pool_name, pool in (('(i) mature background', bgv), ('(ii) background + a|b germline (primary)', pd.concat([bgv, glv]))):
        k = int((pool > val).sum()); RK.append(dict(cdr='HCDR2 window (IMGT 56-66)', group=f'{nm_} = {val:.2f} A vs {pool_name}', n=len(pool), value=val, k_exceeding=k, pct_exceeding=100 * k / len(pool), percentile_rank=100 * float((pool <= val).mean()),
                                                      bg_n=len(pool), bg_median=pool.median()))
RK = pd.DataFrame(RK); RK.to_csv(f'{OUT}/omi32_ranks.tsv', sep='\t', index=False)
Cm = pd.concat([Cm, RK.rename(columns={'value': 'median'})[['cdr', 'group', 'n', 'median', 'k_exceeding', 'pct_exceeding', 'percentile_rank', 'bg_n', 'bg_median']]], ignore_index=True)
Cm.to_csv(f'{SENS}/germline_pairs/comparisons.tsv', sep='\t', index=False)
# state strata (length-8 loops with set-D state) for germline vs background
S = []
for s_ in ['germline-like', 'cluster 1', 'other', 'n/a (not in set D)']:
    S.append(cmp(gl[~gl.intermediate & (gl.state == s_)], bg[bg.state == s_], 'HCDR2 window (IMGT 56-66)', 'rep_H2win_ca', f'a|b, unbound state: {s_}', f'background, same state'))
pd.DataFrame(S).to_csv(f'{SENS}/germline_pairs/comparisons_by_unbound_state.tsv', sep='\t', index=False)
# ---- lineages
lin = rd(f'{OUT}/lineages.tsv'); lin = lin[lin.confidence.isin(['high', 'medium'])]
LN = []
for name, g in lin.groupby(lin.germline_lineage_name.map(lambda x: 'VRC01-class' if 'VRC01' in str(x) else x)):
    gabs = {y for x in g.germline_ab for y in str(x).split(',') if y}; mabs = {y for x in g.mature_ab for y in str(x).split(',') if y}
    gv, mv = Pa[Pa.ab.isin(gabs) & Pa.role.eq('germline')], Pa[Pa.ab.isin(mabs)]
    if not len(gv) or not len(mv): continue
    for metric, lab in (('rep_H2win_ca', 'HCDR2'), ('rep_ca_H3', 'HCDR3'), ('rep_ca_H1', 'HCDR1')):
        gx, mx = gv[metric].dropna(), mv[metric].dropna()
        if not len(gx) or not len(mx): continue
        LN.append(dict(lineage=name, cdr=lab, n_germline_ab=len(gx), n_mature_ab=len(mx), germline_value=gx.median(), mature_value=mx.median(), delta=gx.median() - mx.median(), germline_intermediate=bool(gv.intermediate.any()),
                       germline_antigen=';'.join(sorted(set(gv.antigen_name.astype(str)))[:2]), mature_antigen=';'.join(sorted(set(mv.antigen_name.astype(str)))[:2]), germline_partner=';'.join(sorted(set(gv.partner_class))), mature_partner=';'.join(sorted(set(mv.partner_class))),
                       mature_abs=','.join(sorted(mabs & set(mv.ab))), germline_abs=','.join(sorted(gabs & set(gv.ab))), confidence=','.join(sorted(set(g.confidence)))))
LN = pd.DataFrame(LN)
om = ok[(ok.role == 'validation') & ok.ab.isin(['11OU->11OO', '11OR->11OL'])].groupby('ab').H2win_ca.median()
if len(om) == 2:
    for metric, lab in (('H2win_ca', 'HCDR2'),):
        LN = pd.concat([LN, pd.DataFrame([dict(lineage='Omi-32 (anchor, cryo-EM)', cdr=lab, n_germline_ab=1, n_mature_ab=1, germline_value=om['11OU->11OO'], mature_value=om['11OR->11OL'], delta=om['11OU->11OO'] - om['11OR->11OL'], confidence='anchor')])], ignore_index=True)
LN.to_csv(f'{OUT}/lineage_pairs.tsv', sep='\t', index=False)
LP = LN[(LN.cdr == 'HCDR2') & (LN.lineage != 'Omi-32 (anchor, cryo-EM)')]
wil = dict(n_lineages=len(LP), median_delta=LP.delta.median() if len(LP) else np.nan, n_delta_positive=int((LP.delta > 0).sum()), wilcoxon_p=wilcoxon(LP.delta).pvalue if len(LP) >= 6 else np.nan)
print('lineage Wilcoxon (HCDR2, excl. Omi-32):', wil)
# ---- per-residue profiles (HCDR2 region) germline vs background: median displacement by IMGT position, representative pairs only
rep = set(zip(Pa.ab, Pa.rep_entry)); pr['key'] = list(zip(pr.ab, pr.bound_entry)); prr = pr[pr.key.isin(rep)].copy()
prr = prr.merge(Pa[['ab', 'role', 'species', 'intermediate', 'cdrH2_len']], on='ab'); prr['grp'] = np.where(prr.role == 'germline', 'germline', np.where(prr.role == 'background', 'background', 'other'))
prof = prr[(prr.species == 'human') & (prr.cdrH2_len == 8) & prr.grp.isin(['germline', 'background']) & (prr.imgt_ins.fillna('') == '')].groupby(['grp', 'imgt_pos']).disp_ca.agg(['median', 'count']).reset_index()
prof.to_csv(f'{OUT}/per_residue_profiles.tsv', sep='\t', index=False)
pd.set_option('display.width', 250, 'display.max_rows', 300, 'display.max_columns', 30)
print(Pa.groupby(['role', 'species']).size().to_string()); print(Cm[Cm.cdr.str.startswith('HCDR2 window')][['group', 'background', 'n', 'median', 'q25', 'q75', 'frac_gt1p5', 'frac_gt2p59', 'bg_n', 'bg_median', 'MWU_p', 'cliffs_delta']].round(3).to_string(index=False))
print(m.excl_reason.value_counts().to_dict(), '| pairs', len(m), 'ok', len(ok))
