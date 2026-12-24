# Broader unbound->bound pairs, step 2: number bound heavy chains (03_number.process), numbering QC (S3b checks), HCDR2-antigen contacts (IMGT 56-65, heavy atoms <= 4 A to the
# antigen chains listed by SAbDab, water excluded), unbound copies (rep chain + same-entry same-VH copies, numbering reused read-only from setD), representative bound entry choice, pair table.
# Run with env hcdr2-structure on PATH: python 20_bp_number_contacts.py        New files only under <RUN>/results/bound_pairs/
import importlib.util, os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.argv = ['03_number.py', 'S']
spec = importlib.util.spec_from_file_location('num03', os.path.join(os.path.dirname(os.path.abspath(__file__)), '03_number.py'))
num03 = importlib.util.module_from_spec(spec); spec.loader.exec_module(num03)
from hcdr2_common import RUN, SABDAB, STRUCT, CFG, _model, imgt_in_ranges, read_all_chains  # noqa: E402
BP = f'{RUN}/results/bound_pairs'; SC = os.path.dirname(SABDAB); ALL = f'{SC}/sabdab_summary_all_20261117T135601.csv'
def bpath(e):
    for d in (f'{BP}/structures', f'{RUN}/spike_pairs/structures', STRUCT):
        if os.path.exists(f'{d}/{e}.cif'): return f'{d}/{e}.cif'
q = pd.read_csv(f'{BP}/scope_matches.tsv', sep='\t', dtype={'bound_H': str, 'bound_L': str}, keep_default_na=False, na_values=['']).fillna({'bound_L': ''}); S = pd.read_csv(f'{BP}/scope_vh.tsv', sep='\t')
s = pd.read_csv(ALL, dtype=str).fillna(''); s['entry'] = s.PDB.str[-4:].str.upper(); sk = s.drop_duplicates(['entry', 'Hchain', 'Lchain']).set_index(['entry', 'Hchain', 'Lchain'])
# ---- bound chains: number + QC
rows_map, recs, used = [], [], {}
for r in q.drop_duplicates(['bound_entry', 'bound_H', 'bound_L']).itertuples():
    row = sk.loc[(r.bound_entry, r.bound_H, r.bound_L)]; lab = f'{r.bound_entry}_{r.bound_H}'
    rec = dict(label=lab, entry=r.bound_entry, Hchain=r.bound_H, Lchain=r.bound_L, antigen_chain=row.antigen_chain)
    try:
        res = num03.read_chain(bpath(r.bound_entry), r.bound_H); cid = r.bound_H; rec['route'] = 'author_id'
        if res is None:   # same fallback as S3: chain whose sequence holds CDR-H2 + CDR-H3, not owned by another SAbDab H chain of the entry
            owned = set(s[s.entry == r.bound_entry].Hchain)
            for c, rr in read_all_chains(bpath(r.bound_entry)).items():
                sq = ''.join(x['aa'] for x in rr)
                if c in owned and c != r.bound_H: continue
                if row['CDR-H2'] in sq and row['CDR-H3'] in sq and c not in used.get(r.bound_entry, set()): res, cid, rec['route'] = rr, c, 'fallback_sequence'; break
        rec['resolved_chain'] = cid if res is not None else ''
        if res is None: rec.update(status='excluded', reason='author chain not found; no sequence match')
        else:
            used.setdefault(r.bound_entry, set()).add(cid)
            st, why = num03.process('bp', lab, r.bound_entry, cid, res, row.VH, row['CDR-H2'], row['CDR-H3'], rows_map, rec); rec.update(status=st, reason=why)
    except Exception as e:  # noqa: BLE001
        rec.update(status='excluded', reason=f'error {type(e).__name__}: {str(e)[:80]}')
    recs.append(rec)
cs = pd.DataFrame(recs); nmb = pd.DataFrame(rows_map)
wp = pd.read_csv(f'{RUN}/numbering/window_positions.tsv', sep='\t'); WIN = [int(p) for p in wp[(wp.seq >= 51) & (wp.seq <= 59)].imgt_pos]
FIT = CFG['fit']['framework_imgt']; ANCH = CFG['numbering_qc']['anchors']
nmb['p'] = nmb.imgt_pos.astype(int); nmb['imgt_ins'] = nmb.imgt_ins.fillna('').astype(str); qc = []
for lab, g in nmb.groupby('label', sort=False):
    fl, fa = [], []
    for pos, aa in ANCH.items():
        x = g[(g.p == int(pos)) & (g.imgt_ins == '')]; got = x.aa.iloc[0] if len(x) else '-'
        if got != aa: fl.append(f'anchor_{pos}_{got}')
    key = list(zip(g.p, g.imgt_ins)); low = [k for k in key if k[0] <= 104]
    if len(key) != len(set(key)): fa.append('duplicate_imgt')
    if sum(1 for a, b in zip(low, low[1:]) if not a < b): fa.append('nonmonotonic')
    nfit = len(g[(g.imgt_ins == '') & g.p.map(lambda p: imgt_in_ranges(p, FIT))])
    if nfit < CFG['numbering_qc']['min_framework_positions']: fl.append(f'sparse_framework_{nfit}')
    miss = [p for p in WIN if p not in set(g[g.imgt_ins == ''].p)]
    if miss: fl.append('incomplete_loop')
    f = g[g.fullvh_imgt_pos.astype(str) != '']
    bad = f[(f.imgt_pos.astype(int) != f.fullvh_imgt_pos.astype(float).astype(int)) | (f.imgt_ins != f.fullvh_imgt_ins.fillna('').astype(str))]
    if len(bad[bad.p.map(lambda p: imgt_in_ranges(p, FIT) or p in WIN)]): fa.append('numbering_disagrees_fullVH_in_fit_or_window')
    qc.append(dict(label=lab, n_fit_positions=nfit, window_missing=','.join(map(str, miss)), flags=';'.join(fl), fails=';'.join(fa), numbering_status='fail' if fa else ('flag' if fl else 'pass')))
qc = pd.DataFrame(qc); cs = cs.merge(qc, on='label', how='left')
ok = set(cs[(cs.status == 'accepted') & (cs.numbering_status != 'fail')].label)
# ---- contacts (HCDR2 vs antigen)
cont = {}
for r in cs[cs.label.isin(ok)].itertuples():
    mod = _model(bpath(r.entry)); ids = {c.id for c in mod}
    g = nmb[(nmb.label == r.label)]
    h2 = {(int(x.auth_num), (x.auth_ins if isinstance(x.auth_ins, str) else '').strip()) for x in g.itertuples() if 56 <= x.p <= 65 and x.imgt_ins == ''}
    a = np.array([at.coord for rr in mod[r.resolved_chain] if (rr.id[1], rr.id[2].strip()) in h2 for at in rr if at.element not in ('H', 'D')])
    ag = [c for c in str(r.antigen_chain).split('|') if c in ids and c not in (r.resolved_chain, r.Lchain)]
    b = np.array([at.coord for c in ag for rr in mod[c] if rr.id[0] != 'W' for at in rr if at.element not in ('H', 'D')])
    if len(a) and len(b):
        d = float(cKDTree(b).query(a)[0].min()); cont[r.label] = (d <= 4.0, round(d, 2), len(ag))
    else: cont[r.label] = (np.nan, np.nan, len(ag))
cs['hcdr2_contact_4A'] = cs.label.map(lambda l: cont.get(l, (np.nan,))[0]); cs['hcdr2_min_dist'] = cs.label.map(lambda l: cont.get(l, (0, np.nan))[1]); cs['n_antigen_chains'] = cs.label.map(lambda l: cont.get(l, (0, 0, 0))[2])
cs.to_csv(f'{BP}/bound_chain_selection.tsv', sep='\t', index=False); nmb.drop(columns='p').to_csv(f'{BP}/numbering_map_bound.tsv', sep='\t', index=False)
# ---- per (VH, entry) entry table + representatives
q['bound_label'] = q.bound_entry + '_' + q.bound_H; q = q[q.bound_label.isin(ok)]
q['contact'] = q.bound_label.map(lambda l: cont[l][0]); q['min_dist'] = q.bound_label.map(lambda l: cont[l][1])
E = q.groupby(['VH', 'bound_entry']).agg(res=('res', 'first'), method=('method', 'first'), ag_class=('ag_class', 'first'), antigen_name=('antigen_name', 'first'), n_bound_copies=('bound_label', 'nunique'),
        contact_any=('contact', lambda x: bool(x.fillna(False).astype(bool).any())), contact_all=('contact', lambda x: bool(x.fillna(False).astype(bool).all()))).reset_index()
def pick(g, contact_first):
    g = g.sort_values(['res', 'bound_entry'])
    if contact_first and g.contact_any.any(): g = g[g.contact_any]
    return g.iloc[0].bound_entry
rep = {vh: (pick(g, True), pick(g, False)) for vh, g in E.groupby('VH')}
E['rep_primary'] = [rep[v][0] == e for v, e in zip(E.VH, E.bound_entry)]; E['rep_resfirst'] = [rep[v][1] == e for v, e in zip(E.VH, E.bound_entry)]
E.to_csv(f'{BP}/entry_table.tsv', sep='\t', index=False)
# ---- unbound copies and pair table
sd = pd.read_csv(f'{RUN}/sets/setD_per_chain.tsv', sep='\t', dtype=str); sel = pd.read_csv(f'{RUN}/numbering/chain_selection_setD.tsv', sep='\t', dtype=str)
acc = set((sel[sel.status == 'accepted'].entry + '_' + sel[sel.status == 'accepted'].Hchain)); sd['label'] = sd.entry + '_' + sd.Hchain
prs = []
for r in S.itertuples():
    ul0 = r.rep_label; e0 = ul0.split('_')[0]
    cop = sd[(sd.entry == e0) & (sd.VH == r.VH) & sd.label.isin(acc)].label.tolist()
    if ul0 not in cop: cop.append(ul0)
    for b in E[E.VH == r.VH].itertuples():
        for bl in q[(q.VH == r.VH) & (q.bound_entry == b.bound_entry)].bound_label.unique():
            for ul in cop:
                prs.append(dict(VH=r.VH, unbound_label=ul, unbound_entry=e0, unbound_path=f'{STRUCT}/{e0}.cif', primary_unbound=(ul == ul0), bound_label=bl, bound_entry=b.bound_entry, bound_path=bpath(b.bound_entry),
                                rep_primary=b.rep_primary, rep_resfirst=b.rep_resfirst))
pt = pd.DataFrame(prs); pt.to_csv(f'{BP}/pair_table.tsv', sep='\t', index=False)
nmD = pd.read_csv(f'{RUN}/numbering/numbering_map_setD.tsv', sep='\t', dtype=str, low_memory=False)
nmD = nmD[(nmD.kind == 'chain') & nmD.label.isin(set(pt.unbound_label))]; nmD['kind'] = 'bp'
pd.concat([nmD, nmb.drop(columns='p').astype(str)]).to_csv(f'{BP}/numbering_map_pairs.tsv', sep='\t', index=False)
print('bound chains', len(cs), 'accepted', (cs.status == 'accepted').sum(), 'numbering fail', (cs.numbering_status == 'fail').sum(), 'flag', (cs.numbering_status == 'flag').sum(), 'excluded', (cs.status == 'excluded').sum())
print(cs[cs.status == 'excluded'].reason.value_counts().head().to_string()); print(cs[cs.numbering_status == 'fail'].fails.value_counts().to_string())
print('VH with entries', E.VH.nunique(), 'entries', len(E), '| pairs', len(pt), '| rep_primary pairs', int(pt.rep_primary.sum()), '| VH where primary rep != resfirst rep', sum(a != b for a, b in rep.values()))
print('contact_any entries', int(E.contact_any.sum()), 'of', len(E))
