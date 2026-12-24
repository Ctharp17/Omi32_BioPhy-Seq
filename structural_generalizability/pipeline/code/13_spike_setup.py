# SPEC_spike_bound_pairs steps 2-3a: assemble unbound/bound pairs, number heavy chains (S3 logic, imported from 03_number.py), numbering QC (S3b checks),
# antigen contacts + epitope domain call. Writes ONLY new files under <RUN>/spike_pairs/ (parallel-safe: no shared ledger/config/numbering files are touched).
# Usage (env hcdr2-structure on PATH): python 13_spike_setup.py
import importlib.util
import os
import sys
import numpy as np
import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices
from scipy.spatial import cKDTree
sys.argv = ['03_number.py', 'S']
spec = importlib.util.spec_from_file_location('num03', os.path.join(os.path.dirname(os.path.abspath(__file__)), '03_number.py'))
num03 = importlib.util.module_from_spec(spec); spec.loader.exec_module(num03)
from hcdr2_common import RUN, SABDAB, STRUCT, CFG, REFERENCES, _model, imgt_in_ranges, aa1  # noqa: E402
SP = f'{RUN}/spike_pairs'; BSTRUCT = f'{SP}/structures'
SCAN = os.path.dirname(SABDAB)
ALL = f'{SCAN}/sabdab_summary_all_20261117T135601.csv'
# (unbound label, bound entry, role, note). role: primary | sensitivity. EM >3.5 A flagged below from resolution.
PAIRS = [('2G75_C', '2DD8', 'primary', ''), ('6NB8_H', '6NB6', 'primary', 'only 2 bound entries, both EM >=4.2'),
         ('6W7Y_A', '7LOP', 'primary', 'VH/VL N-terminal differences (see same_antibody_rule.tsv)'), ('6W7Y_A', '8FAH', 'sensitivity', 'identical sequence, EM 4.22'),
         ('6WS6_E', '7R6W', 'primary', 'Fab A/B of 7R6W (S309 side)'), ('7JXD_C', '7JVC', 'primary', '3.3 A preferred over 7JVA (3.6)'),
         ('7JXE_H', '7R6W', 'primary', 'Fab H/L of 7R6W'), ('7K8P_H', '7K8V', 'primary', ''), ('7K8Q_H', '7K8X', 'primary', '7K8X 3.9 preferred over 7K8Y 4.4'),
         ('7N3E_H', '7R8M', 'primary', ''), ('7SN1_H', '7SN3', 'primary', ''), ('7WC0_H', '7WCD', 'primary', ''),
         ('7WS1_K', '7WS2', 'primary', 'S1-only complex preferred over trimers'), ('7ZFF_H', '8CBF', 'primary', 'S1/RBD X-ray preferred over 7ZR7 trimer-fibritin EM'),
         ('9ECX_C', '9MI3', 'primary', '3.23 A preferred over 9ECZ (3.89); epitope checked'), ('9Z1G_K', '8SDF', 'primary', 'flagged: same antibody also in 8YUB (S2prime)'),
         ('9Z1G_K', '8YUB', 'primary', 'flagged: same antibody also in 8SDF (S1)')]
rule = pd.read_csv(f'{SP}/same_antibody_rule.tsv', sep='\t', dtype=str)
u = pd.read_csv(SABDAB, dtype=str).fillna(''); u['entry'] = u.PDB.str[-4:].str.upper()
s = pd.read_csv(ALL, dtype=str).fillna(''); s['entry'] = s.PDB.str[-4:].str.upper()
# ---- chains
chains = {}   # label -> dict
pair_rows = []
for ulab, be, role, note in PAIRS:
    e, c = ulab.split('_'); ur = u[(u.entry == e) & (u.Hchain == c)].iloc[0]
    ucopies = u[(u.entry == e) & (u.VH == ur.VH)]
    for r in ucopies.itertuples():
        chains[f'{e}_{r.Hchain}'] = dict(side='unbound', entry=e, Hchain=r.Hchain, Lchain=r.Lchain, VH=r.VH, cdr2=r._10, cdr3=r._11, path=f'{STRUCT}/{e}.cif', antigen='', res=r.resolution, method=r.method)
    ok = rule[(rule.unbound == ulab) & (rule.bound == be) & (rule.same_antibody == 'True')]
    for q in ok.itertuples():
        row = s[(s.entry == be) & (s.Hchain == q.bound_H)].iloc[0]
        lab = f'{be}_{q.bound_H}'
        chains[lab] = dict(side='bound', entry=be, Hchain=q.bound_H, Lchain=row.Lchain, VH=row.VH, cdr2=row['CDR-H2'], cdr3=row['CDR-H3'], path=f'{BSTRUCT}/{be}.cif',
                           antigen=row.antigen_chain, res=row.resolution, method=row.method, ag_species=row.antigen_species)
        pair_rows.append(dict(unbound_label=ulab, bound_entry=be, bound_label=lab, role=role, note=note, res=row.resolution, method=row.method, species=row.antigen_species))
pairs = pd.DataFrame(pair_rows)
# ---- numbering
rows_map, recs = [], []
for lab, ch in chains.items():
    rec = dict(label=lab, side=ch['side'], entry=ch['entry'], Hchain=ch['Hchain'])
    res = num03.read_chain(ch['path'], ch['Hchain'])
    if res is None:
        rec.update(status='excluded', reason='author chain not found'); recs.append(rec); continue
    st, why = num03.process('spike', lab, ch['entry'], ch['Hchain'], res, ch['VH'], ch['cdr2'], ch['cdr3'], rows_map, rec)
    rec.update(status=st, reason=why); recs.append(rec)
cs = pd.DataFrame(recs); nm = pd.DataFrame(rows_map)
cs.to_csv(f'{SP}/chain_selection.tsv', sep='\t', index=False); nm.to_csv(f'{SP}/numbering_map.tsv', sep='\t', index=False)
# ---- numbering QC (same checks as S3b)
wp = pd.read_csv(f'{RUN}/numbering/window_positions.tsv', sep='\t')
WIN = [int(p) for p in wp[(wp.seq >= 51) & (wp.seq <= 59)].imgt_pos]
FIT = CFG['fit']['framework_imgt']; ANCH = CFG['numbering_qc']['anchors']
nm['p'] = nm.imgt_pos.astype(int); nm['imgt_ins'] = nm.imgt_ins.fillna('').astype(str)
qc = []
for lab, g in nm.groupby('label', sort=False):
    r = dict(label=lab); fl = []; fa = []
    for pos, aa in ANCH.items():
        x = g[(g.p == int(pos)) & (g.imgt_ins == '')]; got = x.aa.iloc[0] if len(x) else '-'
        if got != aa: fl.append(f'anchor_{pos}_{got}')
    key = list(zip(g.p, g.imgt_ins)); low = [k for k in key if k[0] <= 104]
    if len(key) != len(set(key)): fa.append('duplicate_imgt')
    if sum(1 for a, b in zip(low, low[1:]) if not a < b): fa.append('nonmonotonic')
    fit = g[(g.imgt_ins == '') & g.p.map(lambda p: imgt_in_ranges(p, FIT))]; r['n_fit_positions'] = len(fit)
    if len(fit) < CFG['numbering_qc']['min_framework_positions']: fl.append(f'sparse_framework_{len(fit)}')
    miss = [p for p in WIN if p not in set(g[g.imgt_ins == ''].p)]; r['window_missing'] = ','.join(map(str, miss))
    if miss: fl.append('incomplete_loop')
    f = g[g.fullvh_imgt_pos.astype(str) != '']
    bad = f[(f.imgt_pos.astype(int) != f.fullvh_imgt_pos.astype(float).astype(int)) | (f.imgt_ins != f.fullvh_imgt_ins.fillna('').astype(str))]
    if len(bad[bad.p.map(lambda p: imgt_in_ranges(p, FIT) or p in WIN)]): fa.append('numbering_disagrees_fullVH_in_fit_or_window')
    r.update(flags=';'.join(fl), fails=';'.join(fa), numbering_status='fail' if fa else ('flag' if fl else 'pass')); qc.append(r)
qc = pd.DataFrame(qc); qc.to_csv(f'{SP}/numbering_qc.tsv', sep='\t', index=False)
# ---- contacts + epitope
al = Align.PairwiseAligner(); al.mode = 'local'; al.substitution_matrix = substitution_matrices.load('BLOSUM62'); al.open_gap_score = -10; al.extend_gap_score = -0.5
m11 = _model(REFERENCES['Omi32_BA4']); rbd = [r for r in m11['A'] if r.id[0] == ' ' and 'CA' in r]
RBD_SEQ = ''.join(aa1(r.get_resname()) for r in rbd); RBD_NUM = [r.id[1] for r in rbd]
def heavy(chain, pred=lambda r: True):
    return [(a.coord, r.id[1], r.id[2].strip(), r.get_resname(), chain.id) for r in chain if r.id[0] == ' ' and pred(r) for a in r if a.element not in ('H', 'D')]
cont, epi = [], []
cs_ok = cs[cs.status == 'accepted'].set_index('label')
for lab, ch in chains.items():
    if ch['side'] != 'bound' or lab not in cs_ok.index: continue
    mod = _model(ch['path']); ag = [c for c in ch['antigen'].split('|') if c in [x.id for x in mod]]
    nmg = nm[nm.label == lab]; h2 = {(int(r.auth_num), r.auth_ins if isinstance(r.auth_ins, str) else '') for r in nmg.itertuples() if 56 <= r.p <= 65 and r.imgt_ins == ''}
    hc = mod[ch['Hchain']] if ch['Hchain'] in [x.id for x in mod] else mod[cs_ok.loc[lab, 'resolved_chain']] if 'resolved_chain' in cs_ok.columns else None
    fv = heavy(hc) + (heavy(mod[ch['Lchain']]) if ch['Lchain'] in [x.id for x in mod] else [])
    h2a = heavy(hc, lambda r: (r.id[1], r.id[2].strip()) in h2)
    agat, aglab = [], []
    for c in ag:
        chn = mod[c]; seq = [r for r in chn if r.id[0] == ' ' and 'CA' in r]
        if len(seq) < 30: continue
        sq = ''.join(aa1(r.get_resname()) for r in seq); aln = al.align(RBD_SEQ, sq)[0]
        blocks = [(i, j, n) for (a0, a1), (b0, b1) in [zip(*aln.aligned)] for i, j, n in [(a0, b0, a1 - a0)]] if False else list(zip(*aln.aligned))
        mp = {}
        for (a0, a1), (b0, b1) in blocks:
            for k in range(a1 - a0): mp[b0 + k] = a0 + k          # antigen idx -> RBD idx
        ident = np.mean([RBD_SEQ[i] == sq[j] for j, i in mp.items()]) if mp else 0.0
        has_rbd = len(mp) >= 100 and ident >= 0.6
        for k, r in enumerate(seq):
            for a in r:
                if a.element in ('H', 'D'): continue
                agat.append((a.coord, r.id[1], r.id[2].strip(), c, (RBD_NUM[mp[k]] if (has_rbd and k in mp) else None)))
    if not agat: cont.append(dict(label=lab, note='no antigen chain found')); continue
    T = cKDTree(np.array([x[0] for x in agat]))
    def near(atoms):
        if not atoms: return set()
        hits = T.query_ball_point(np.array([a[0] for a in atoms]), 4.0); out = set()
        for h in hits:
            out.update(h)
        return out
    ih2, ifv = near(h2a), near(fv)
    mind = float(T.query(np.array([a[0] for a in h2a]))[0].min()) if h2a else float('nan')
    resi = {(agat[i][3], agat[i][1], agat[i][2], agat[i][4]) for i in ifv}
    in_rbd = sum(1 for x in resi if x[3] is not None); n = len(resi)
    cont.append(dict(label=lab, hcdr2_antigen_contact_4A=bool(ih2), hcdr2_min_dist_to_antigen=round(mind, 2), n_hcdr2_contacting_antigen_atoms=len(ih2), n_fv_epitope_residues=n,
                     n_epitope_in_RBD=in_rbd, frac_epitope_in_RBD=round(in_rbd / n, 2) if n else float('nan'), epitope_spike_numbers=';'.join(sorted({f'{x[0]}:{x[1]}' for x in resi}, key=lambda t: (t.split(':')[0], int(t.split(':')[1])))[:80]),
                     epitope_class=('RBD' if n and in_rbd / n >= 0.5 else 'non-RBD') if n else 'no_contact'))
ct = pd.DataFrame(cont); ct.to_csv(f'{SP}/bound_contacts_epitope.tsv', sep='\t', index=False)
pairs.to_csv(f'{SP}/pair_spec.tsv', sep='\t', index=False)
pd.set_option('display.width', 250, 'display.max_rows', 200, 'display.max_colwidth', 60)
print(cs[['label', 'side', 'status', 'reason', 'vh_identity', 'v_gene_modeled']].to_string(index=False))
print(qc[qc.numbering_status != 'pass'].to_string(index=False))
print(ct.drop(columns=['epitope_spike_numbers']).to_string(index=False))
