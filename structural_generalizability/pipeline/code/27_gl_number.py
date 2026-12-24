# Germline/UCA pairs, step 4: number every heavy AND light chain of every pair (ANARCI IMGT, any species), numbering QC, bound-side CDR-antigen contacts (heavy atoms <= 4 A to SAbDab-listed antigen chains,
# water excluded) and unbound-side partner-at-paratope screen (non-antibody polymer/ligand heavy atoms within 5 A of any CDR; water, monatomic ions, crystallization additives, glycans excluded).
# Run: PATH=/opt/anaconda3/envs/hcdr2-structure/bin:$PATH python 27_gl_number.py      Reads gl_pair_table.tsv (+ gl_validation_pairs.tsv if present).  Outputs in <RUN>/results/germline_pairs/
import os, re, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from anarci import anarci
from hcdr2_common import RUN, STRUCT, SABDAB, SENS, CFG, _model, imgt_in_ranges, read_chain, read_all_chains
OUT = f'{RUN}/results/germline_pairs'; SC = os.path.dirname(SABDAB)
def path_of(e):
    for d in (f'{os.path.dirname(RUN)}/../structure_dynamics/af3',) if False else ():
        pass
    for d in (f'{OUT}/structures', f'{RUN}/results/bound_pairs/structures', f'{RUN}/spike_pairs/structures', STRUCT):
        if os.path.exists(f'{d}/{e}.cif'): return f'{d}/{e}.cif'
P = pd.read_csv(f'{OUT}/gl_pair_table.tsv', sep='\t', dtype=str, keep_default_na=False)
if os.path.exists(f'{SENS}/germline_pairs/gl_validation_pairs.tsv'): P = pd.concat([P, pd.read_csv(f'{SENS}/germline_pairs/gl_validation_pairs.tsv', sep='\t', dtype=str, keep_default_na=False)], ignore_index=True)
s = pd.read_csv(f'{SC}/sabdab_summary_all_20261117T135601.csv', dtype=str, keep_default_na=False); s['entry'] = s.PDB.str[-4:].str.upper()
sk = s.drop_duplicates(['entry', 'Hchain', 'Lchain']).set_index(['entry', 'Hchain', 'Lchain'])
listed = {e: set(g.Hchain) | set(g.Lchain) for e, g in s.groupby('entry')}
FIT = CFG['fit']['framework_imgt']; ANCH = CFG['numbering_qc']['anchors']; MINFW = CFG['numbering_qc']['min_framework_positions']
CDR = {'1': (27, 38), '2': (56, 65), '3': (105, 117)}
AA = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}
WATER = {'HOH', 'DOD', 'WAT', 'H2O'}
ADDITIVE = set('GOL EDO PEG PGE PG4 1PE P6G PE4 PE3 2PE PGO PG6 MPD MRD DMS TRS MES EPE FMT ACT ACY SO4 PO4 CIT FLC TAR TLA BME NO3 IPA EOH MOH CAC IMD GBL BU3 15P P33 PGR SCN AZI NH4 MLI MLA DTT TFA BCT CO3 PEU 12P 7PE PE5 PE8 PG0 PG5 PG7 PGQ OCT BOG LDA DIO TBU MYR PLM OLA SPD SPM URE CAD TRT'.split())
GLYCAN = set('NAG NDG BMA MAN FUC FUL GAL GLA SIA NAN BGC GLC XYS A2G BDP RIP LGU KDO FCA FCB'.split())
cache = {}
def num_any(seq):
    if seq in cache: return cache[seq]
    n, h, _ = anarci([('q', seq)], scheme='imgt', allowed_species=None, assign_germline=False); out = []
    if n[0] is not None:
        for (numbering, st, en), d in zip(n[0], h[0]):
            out.append(dict(start=st, end=en, ct=d['chain_type'], num=[(p, i.strip(), a) for (p, i), a in numbering if a != '-']))
    cache[seq] = out; return out
from Bio import Align
al = Align.PairwiseAligner(); al.mode = 'global'; al.match_score, al.mismatch_score = 1, -1; al.open_gap_score, al.extend_gap_score = -2, -0.5; al.target_end_gap_score = al.query_end_gap_score = 0
def pmap(t, q):
    a = al.align(t, q)[0]; m = {}
    for (t0, t1), (q0, q1) in zip(*a.aligned):
        for k in range(t1 - t0): m[q0 + k] = t0 + k
    return m, (sum(t[x] == q[y] for y, x in m.items()) / len(m) if m else 0.0)
def number_chain(label, entry, chain, residues, ref_seq, side, rows, rec):
    seq = ''.join(r['aa'] for r in residues); doms = num_any(seq); want = {'H'} if side == 'H' else {'K', 'L'}
    d = [x for x in doms if x['ct'] in want]; rec['domain_types'] = ','.join(x['ct'] for x in doms)
    if len(d) != 1: return 'excluded', f'not exactly one {side} domain ({rec["domain_types"] or "none"})'
    d = d[0]; st, en = d['start'], d['end']; pm, idn = pmap(ref_seq, seq[st:en + 1]); rec['identity'] = round(idn, 4)
    if idn < 0.95: return 'excluded', f'numbered {side} vs SAbDab identity {idn:.3f} < 0.95'
    full = {}; fv = [x for x in num_any(ref_seq) if x['ct'] in want]
    if fv:
        idx = fv[0]['start']; fn = {}
        for p, i, a in fv[0]['num']: fn[idx] = (p, i); idx += 1
        full = {st + q: fn.get(t) for q, t in pm.items()}
    idx = st
    for p, i, a in d['num']:
        r = residues[idx]; f = full.get(idx)
        rows.append(dict(kind='gl', label=label, entry=entry, chain=chain, side=side, seq_idx=idx, resname=r['resname'], aa=r['aa'], auth_num=r['num'], auth_ins=r['ins'], imgt_pos=p, imgt_ins=i,
                         fullvh_imgt_pos=f[0] if f else '', fullvh_imgt_ins=f[1] if f else '')); idx += 1
    return 'accepted', ''
def resolve(entry, cid, side, row):
    path = path_of(entry); res = read_chain(path, cid); route = 'author_id'
    if res is None:
        c1, c2 = (row['CDR-H2'], row['CDR-H3']) if side == 'H' else (row['CDR-L1'], row['CDR-L3'])
        own = {c for c in listed.get(entry, set()) if c != cid}
        for c, rr in read_all_chains(path).items():
            if c in own: continue
            sq = ''.join(x['aa'] for x in rr)
            if c1 and c2 and c1 in sq and c2 in sq and c not in used.setdefault((entry, side), set()): res, cid, route = rr, c, 'fallback_sequence'; break
    return res, cid, route
used = {}; rows_map, recs = [], []
chains = {}
for r in P.itertuples():
    for side_u in ('unbound', 'bound'):
        e, h, l = getattr(r, f'{side_u}_entry'), getattr(r, f'{side_u}_H'), getattr(r, f'{side_u}_L')
        chains[(e, h, l)] = side_u
for (e, h, l), role in sorted(chains.items()):
    if path_of(e) is None: recs.append(dict(entry=e, H=h, L=l, role=role, status='excluded', reason='structure not available')); continue
    row = sk.loc[(e, h, l)]; rec = dict(entry=e, H=h, L=l, role=role, antigen_chain=row.antigen_chain, resolution=row.resolution, method=row.method)
    try:
        for side, cid, ref in (('H', h, row.VH), ('L', l, row.VL)):
            if side == 'L' and (cid == '' or ref == ''): rec['L_status'] = 'none'; continue
            res, c2, route = resolve(e, cid, side, row)
            if res is None: rec[f'{side}_status'], rec[f'{side}_reason'] = 'excluded', 'chain not found'; continue
            used.setdefault((e, side), set()).add(c2)
            r2 = {}; st, why = number_chain(f'{e}_{c2}_{side}', e, c2, res, ref, side, rows_map, r2)
            rec.update({f'{side}_chain': c2, f'{side}_route': route, f'{side}_status': st, f'{side}_reason': why, f'{side}_identity': r2.get('identity')})
    except Exception as ex:  # noqa: BLE001
        rec['H_status'] = 'excluded'; rec['H_reason'] = f'error {type(ex).__name__}: {str(ex)[:80]}'
    recs.append(rec)
cs = pd.DataFrame(recs); nm = pd.DataFrame(rows_map)
# ---- numbering QC per label
qc = []
nm['p'] = nm.imgt_pos.astype(int); nm['imgt_ins'] = nm.imgt_ins.fillna('').astype(str)
for lab, g in nm.groupby('label', sort=False):
    fl, fa = [], []
    for pos, aa in ANCH.items():
        x = g[(g.p == int(pos)) & (g.imgt_ins == '')]; got = x.aa.iloc[0] if len(x) else '-'
        if got != aa: fl.append(f'anchor_{pos}_{got}')
    key = list(zip(g.p, g.imgt_ins)); low = [k for k in key if k[0] <= 104]
    if len(key) != len(set(key)): fa.append('duplicate_imgt')
    if sum(1 for a, b in zip(low, low[1:]) if not a < b): fa.append('nonmonotonic')
    nfit = len(g[(g.imgt_ins == '') & g.p.map(lambda p: imgt_in_ranges(p, FIT))])
    if nfit < MINFW: fl.append(f'sparse_framework_{nfit}')
    f = g[g.fullvh_imgt_pos.astype(str) != '']
    if len(f):
        bad = f[(f.imgt_pos.astype(int) != f.fullvh_imgt_pos.astype(float).astype(int)) | (f.imgt_ins != f.fullvh_imgt_ins.fillna('').astype(str))]
        if len(bad[bad.p.map(lambda p: imgt_in_ranges(p, FIT))]): fa.append('numbering_disagrees_fullref_in_fit')
    cdr_missing = {c: sum(1 for p in range(a, b + 1) if p not in set(g[g.imgt_ins == ''].p)) for c, (a, b) in CDR.items()}
    qc.append(dict(label=lab, n_fit_positions=nfit, flags=';'.join(fl), fails=';'.join(fa), status='fail' if fa else ('flag' if fl else 'pass')))
qc = pd.DataFrame(qc).set_index('label')
cs['H_label'] = [f'{r.entry}_{r.H_chain}_H' if isinstance(getattr(r, 'H_chain', None), str) else '' for r in cs.itertuples()]
cs['L_label'] = [f'{r.entry}_{r.L_chain}_L' if isinstance(getattr(r, 'L_chain', None), str) else '' for r in cs.itertuples()]
cs['H_qc'] = cs.H_label.map(lambda l: qc.status.get(l, '')); cs['L_qc'] = cs.L_label.map(lambda l: qc.status.get(l, ''))
cs['usable_H'] = (cs.H_status == 'accepted') & (cs.H_qc != 'fail')
cs['usable_L'] = (cs.L_status == 'accepted') & (cs.L_qc != 'fail')
# ---- contacts (bound) and partner screen (unbound), using the numbered CDR residues
mapH = {lab: g for lab, g in nm.groupby('label')}
def cdr_res(lab):
    g = mapH.get(lab); out = {}
    if g is None: return out
    for c, (a, b) in CDR.items():
        out[c] = {(int(x.auth_num), (x.auth_ins if isinstance(x.auth_ins, str) else '').strip()) for x in g.itertuples() if a <= x.p <= b}
    return out
contacts, partner = [], []
for r in cs.itertuples():
    if not (r.usable_H): continue
    mod = _model(path_of(r.entry)); ids = {c.id for c in mod}
    labs = [(r.H_label, r.H_chain, 'H')] + ([(r.L_label, r.L_chain, 'L')] if r.usable_L else [])
    ab_chains = {r.H_chain} | ({r.L_chain} if r.usable_L else set())
    if r.role == 'bound':
        ag = [c for c in str(r.antigen_chain).split('|') if c in ids and c not in ab_chains and c not in listed.get(r.entry, set()) - {''} | set()]
        ag = [c for c in str(r.antigen_chain).split('|') if c in ids and c not in ab_chains]
        b = np.array([at.coord for c in ag for rr in mod[c] if rr.id[0] != 'W' and rr.get_resname() not in WATER for at in rr if at.element not in ('H', 'D')])
        rec = dict(entry=r.entry, H=r.H, L=r.L, n_antigen_chains=len(ag), antigen_chains_used=','.join(ag))
        for lab, cid, side in labs:
            cr = cdr_res(lab)
            for c in '123':
                res_in = [rr for rr in mod[cid] if (rr.id[1], rr.id[2].strip()) in cr.get(c, set())]
                a = [(rr, at.coord) for rr in res_in for at in rr if at.element not in ('H', 'D')]
                if len(a) and len(b):
                    dd, _ = cKDTree(b).query(np.array([x[1] for x in a])); near = {id(a[i][0]) for i in np.where(dd <= 4.0)[0]}
                    rec[f'{side}{c}_contact'] = bool(len(near)); rec[f'{side}{c}_n_res'] = len(near); rec[f'{side}{c}_mindist'] = round(float(dd.min()), 2)
                else: rec[f'{side}{c}_contact'] = np.nan
        contacts.append(rec)
    else:
        cdr_at = []
        for lab, cid, side in labs:
            cr = cdr_res(lab)
            for c in '123': cdr_at += [at.coord for rr in mod[cid] if (rr.id[1], rr.id[2].strip()) in cr.get(c, set()) for at in rr if at.element not in ('H', 'D')]
        part, fabs = [], set()
        for ch in mod:
            if ch.id in ab_chains: continue
            for rr in ch:
                rn = rr.get_resname().strip()
                if rn in WATER or rn in ADDITIVE or rn in GLYCAN: continue
                het = rr.id[0] != ' ' and rn not in AA and rr.id[0] != 'H_MSE'
                if het and len([a for a in rr if a.element not in ('H', 'D')]) <= 1: continue    # monatomic ion
                for at in rr:
                    if at.element in ('H', 'D'): continue
                    part.append((at.coord, ch.id, 'abfab' if ch.id in listed.get(r.entry, set()) else 'partner'))
        near = set(); nearfab = set(); dmin = np.nan
        if part and cdr_at:
            pc = np.array([x[0] for x in part]); dd, ii = cKDTree(pc).query(np.array(cdr_at))
            for d_, i_ in zip(dd, ii):
                if d_ <= 5.0: (near if part[i_][2] == 'partner' else nearfab).add(part[i_][1])
            dmin = float(dd.min())
        partner.append(dict(entry=r.entry, H=r.H, L=r.L, partner_at_paratope=bool(near), partner_chains=','.join(sorted(near)), other_fab_at_paratope=bool(nearfab), n_partner_atoms=len(part)))
cs.to_csv(f'{OUT}/gl_chain_selection.tsv', sep='\t', index=False); nm.drop(columns='p').to_csv(f'{OUT}/gl_numbering_map.tsv', sep='\t', index=False)
qc.to_csv(f'{OUT}/gl_numbering_qc.tsv', sep='\t'); pd.DataFrame(contacts).to_csv(f'{OUT}/gl_bound_cdr_contacts.tsv', sep='\t', index=False); pd.DataFrame(partner).to_csv(f'{OUT}/gl_unbound_partner.tsv', sep='\t', index=False)
print('chains', len(cs), '| H accepted', int((cs.H_status == 'accepted').sum()), 'usable H', int(cs.usable_H.sum()), '| L accepted', int((cs.L_status == 'accepted').sum()), 'usable L', int(cs.usable_L.sum()))
print(cs[cs.H_status != 'accepted'].H_reason.value_counts().head(8).to_string()); print(cs[cs.L_status == 'excluded'].L_reason.value_counts().head(5).to_string())
print('QC', qc.status.value_counts().to_dict()); print('partner at paratope', pd.DataFrame(partner).partner_at_paratope.value_counts().to_dict())
