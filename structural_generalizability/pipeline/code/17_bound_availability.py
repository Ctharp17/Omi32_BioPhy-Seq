# SEARCH ONLY (no fetch, no measurement): antigen-bound structures of the same antibody for every distinct VH in the broad set D.
# Same-antibody rule (Cole): identical IMGT CDR-H3 (105-117) AND identical HCDR2 window (Omi-32 seq 48-62 as IMGT positions) AND VH identity >= 0.95 on the remaining
# IMGT positions AND VL identity >= 0.95 (VHH: both VL empty counts as a match). Bound = antigen_chain present in the full SAbDab summary (any antigen type, incl. ion/hapten; reported separately).
# A bound chain that matches more than one distinct unbound VH is FLAGGED (ambiguous), not resolved.
# Run with env hcdr2-structure on PATH: python 17_bound_availability.py     Output: <RUN>/spike_pairs/bound_availability/
import os, re
import numpy as np, pandas as pd
from anarci import anarci
from hcdr2_common import RUN, SABDAB, PUB, SENS
OUT = f'{RUN}/spike_pairs/bound_availability'; os.makedirs(OUT, exist_ok=True)
SCAN = os.path.dirname(SABDAB); AN = f'{RUN}/results/setD/analysis'
ALL = f'{SCAN}/sabdab_summary_all_20261117T135601.csv'; LABELS = f'{SCAN}/../structure_analysis/landscape_colored/spike_labels.tsv'
u = pd.read_csv(SABDAB, dtype=str).fillna(''); u['entry'] = u.PDB.str[-4:].str.upper()
s = pd.read_csv(ALL, dtype=str).fillna(''); s['entry'] = s.PDB.str[-4:].str.upper()
wp = pd.read_csv(f'{RUN}/numbering/window_positions.tsv', sep='\t', dtype={'imgt_ins': str}).fillna('')
WINDOW = {(int(r.imgt_pos), r.imgt_ins) for r in wp.itertuples() if 48 <= r.seq <= 62}
master = pd.read_csv(f'{SENS}/setD_analysis/distinct_vh_master.tsv', sep='\t'); main = pd.read_csv(f'{PUB}/distinct_vh_master_i+ii+pap.tsv', sep='\t'); i2 = pd.read_csv(f'{SENS}/setD_analysis/distinct_vh_master_i+ii.tsv', sep='\t')
cl = pd.read_csv(f'{AN}/window_clusters_11OL_i+ii+pap_cut1.5.tsv', sep='\t'); cl = cl[cl.kind == 'VH'].set_index('label').cluster
cl2 = pd.read_csv(f'{AN}/window_clusters_11OL_i+ii_cut1.5.tsv', sep='\t'); cl2 = cl2[cl2.kind == 'VH'].set_index('label').cluster
V = master[['VH', 'in_set_A', 'in_set_B', 'in_set_C', 'rep_label', 'n_chains', 'entries']].copy()
V['in_main'] = V.VH.isin(main.VH); V['in_i+ii'] = V.VH.isin(i2.VH)
M = pd.concat([main, i2]).drop_duplicates('VH').set_index('VH')
V['gene'] = V.VH.map(M.v_gene_allele.str.split('*').str[0]); V['unmutated_loop'] = V.VH.map(M.unmutated_loop)
V['germline_like'] = V.VH.map(M.U_germline_unbound <= 1.5)
nonG = ['L_I51Y_unbound', 'L_triple_unbound', 'L_Omi32_unbound', 'L_germline_BA4', 'L_Omi32_BA4']
V['near_hit'] = V.VH.map((M[nonG].min(axis=1) <= 2.0))
lab = V.VH.map(M.label)
V['cluster'] = [cl.get(l, cl2.get(l, np.nan)) if isinstance(l, str) else np.nan for l in lab]
spike = set(); 
for l in open(LABELS).read().split():
    e, c = l.split('_'); spike |= set(u[(u.entry == e) & (u.Hchain == c)].VH)
V['spike_binder'] = V.VH.isin(spike)
# ---- numbering cache
cache = {}
def num(seq):
    if seq not in cache:
        n, h, _ = anarci([('x', seq)], scheme='imgt', allowed_species=None); d = {}
        if n[0] is not None:
            for (p, i), a in n[0][0][0]:
                if a != '-': d[(p, i.strip())] = a
        cache[seq] = d
    return cache[seq]
H3 = lambda k: 105 <= k[0] <= 117  # noqa: E731
def ident(a, b, skip):
    ks = [k for k in set(a) | set(b) if not skip(k)]
    return sum(a.get(k, '-') == b.get(k, '-') for k in ks) / len(ks) if ks else float('nan')
def same(uh, ul, bh, bl):
    a, b = num(uh), num(bh)
    keys3 = [k for k in set(a) | set(b) if H3(k)]; keyw = [k for k in set(a) | set(b) if k in WINDOW]
    if not all(a.get(k, '-') == b.get(k, '-') for k in keys3 + keyw): return False, np.nan, np.nan
    vh = ident(a, b, lambda k: H3(k) or k in WINDOW)
    if ul == '' and bl == '': vl = 1.0
    elif ul == '' or bl == '': return False, vh, np.nan
    else: vl = ident(num(ul), num(bl), lambda k: False)
    return bool(vh >= 0.95 and vl >= 0.95), vh, vl
# ---- candidates
bound = s[(s.antigen_chain != '') & (s.VH != '')].copy()
ub = u[u.VH.isin(V.VH)].drop_duplicates(['VH', 'VL'])
h3_by = bound.groupby('CDR-H3').indices
rows = []
for r in ub.itertuples():
    for idx in h3_by.get(r._11, []):   # _11 = CDR-H3
        q = bound.iloc[idx]
        if (q.entry, q.Hchain) in set(zip(u.entry, u.Hchain)): continue
        ok, vh, vl = same(r.VH, r.VL, q.VH, q.VL)
        if ok: rows.append(dict(VH=r.VH, unbound_VL=r.VL, bound_entry=q.entry, bound_H=q.Hchain, bound_L=q.Lchain, vh_id=round(vh, 3), vl_id=round(vl, 3), method=q.method, resolution=q.resolution,
                                antigen_type=q.antigen_type, antigen_name=q.antigen_name, antigen_species=q.antigen_species))
mt = pd.DataFrame(rows).drop_duplicates(['VH', 'bound_entry', 'bound_H', 'bound_L'])
mt['res'] = pd.to_numeric(mt.resolution, errors='coerce')
amb = mt.groupby(['bound_entry', 'bound_H']).VH.nunique(); amb = set(amb[amb > 1].index)
mt['ambiguous'] = [(e, h) in amb for e, h in zip(mt.bound_entry, mt.bound_H)]
mt.to_csv(f'{OUT}/bound_availability_matches.tsv', sep='\t', index=False)
# ---- per VH
CAT = {'PROTEIN': 'protein', 'PEPTIDE': 'peptide', 'HAPTEN': 'hapten', 'SUGAR': 'carbohydrate', 'DNA': 'nucleic_acid', 'RNA': 'nucleic_acid', 'NUCLEOTIDE': 'nucleic_acid', 'ION': 'ion'}
NOTAG = re.compile(r'\bion\b|glycerol|sulfate|chloride|acetamido|pyranos|furanos|ethylene|dimethyl|malonate|imidazole|glycine|water|\bpeg\b|phosphate|acetate|citrate', re.I)
def agg(g):
    if g is None or not len(g): return dict(n_bound_entries=0, n_bound_chains=0)
    t = {CAT[x] for a in g.antigen_type for x in a.split('|') if x in CAT}
    best = g.sort_values('res').iloc[0]
    names = {x.strip().lower() for a in g.antigen_name for x in a.split('|') if x.strip() and not NOTAG.search(x)}
    nonamb = g[~g.ambiguous]
    return dict(n_bound_entries=g.bound_entry.nunique(), n_bound_chains=len(g), best_bound_resolution=best.res, best_bound_method=best.method, best_bound_entry=best.bound_entry, best_bound_antigen=best.antigen_name[:60],
                antigen_categories=';'.join(sorted(t)), antigen_names=' ; '.join(sorted(names))[:300], n_distinct_antigens=len(names),
                n_bound_entries_leq3p5=g[g.res <= 3.5].bound_entry.nunique(), n_ambiguous_chains=int(g.ambiguous.sum()), n_bound_entries_unambiguous=nonamb.bound_entry.nunique(),
                n_bound_entries_nonion=g[g.antigen_type != 'ION'].bound_entry.nunique(), n_unbound_vl_variants=g.unbound_VL.nunique())
G = {k: v for k, v in mt.groupby('VH')}
P = pd.concat([V.reset_index(drop=True), pd.DataFrame([agg(G.get(vh)) for vh in V.VH])], axis=1)
P['has_bound'] = P.n_bound_entries > 0; P['has_bound_leq3p5'] = P.n_bound_entries_leq3p5.fillna(0) > 0
P.to_csv(f'{OUT}/bound_availability_per_vh.tsv', sep='\t', index=False)
# ---- summary
def row(name, m, d):
    n = int(m.sum()); sub = d[m]; return dict(group=name, n_vh=n, n_bound=int(sub.has_bound.sum()), pct_bound=round(100 * sub.has_bound.mean(), 1) if n else np.nan, n_bound_leq3p5=int(sub.has_bound_leq3p5.sum()),
                                           pct_leq3p5=round(100 * sub.has_bound_leq3p5.mean(), 1) if n else np.nan, n_bound_nonion=int((sub.n_bound_entries_nonion.fillna(0) > 0).sum()), n_with_ambiguous=int((sub.n_ambiguous_chains.fillna(0) > 0).sum()))
out = []
for layer, col in (('main (i+ii+e)', 'in_main'), ('i+ii', 'in_i+ii')):
    d = P[P[col]]; T = lambda m: m.reindex(d.index).fillna(False).astype(bool)  # noqa: E731
    out.append(row(f'[{layer}] ALL', pd.Series(True, index=d.index), d))
    for nme, c in (('set B', 'in_set_B'), ('set A', 'in_set_A'), ('set C', 'in_set_C')): out.append(row(f'[{layer}] {nme}', T(d[c]), d))
    out.append(row(f'[{layer}] set D (all)', pd.Series(True, index=d.index), d))
    out.append(row(f'[{layer}] germline-like (<=1.5 A of 11OU)', T(d.germline_like), d))
    out.append(row(f'[{layer}] cluster 1', d.cluster == 1, d)); out.append(row(f'[{layer}] cluster 2', d.cluster == 2, d))
    out.append(row(f'[{layer}] other clusters/singletons/none', ~d.cluster.isin([1, 2]), d))
    out.append(row(f'[{layer}] near-hit (<=2.0 A of non-germline-unbound ref, 11OL frame)', T(d.near_hit), d))
    out.append(row(f'[{layer}] unmutated loop', T(d.unmutated_loop), d)); out.append(row(f'[{layer}] mutated loop', ~T(d.unmutated_loop), d))
    out.append(row(f'[{layer}] spike binders (19 labels\' VH)', T(d.spike_binder), d)); out.append(row(f'[{layer}] non-spike', ~T(d.spike_binder), d))
    for cat in ('protein', 'peptide', 'hapten', 'carbohydrate', 'nucleic_acid', 'ion'):
        mm = d.antigen_categories.fillna('').str.split(';').map(lambda x: cat in x); out.append(row(f'[{layer}] bound antigen includes {cat}', mm, d))
S = pd.DataFrame(out); S.to_csv(f'{OUT}/bound_availability_summary.tsv', sep='\t', index=False)
pd.set_option('display.width', 250, 'display.max_rows', 200, 'display.max_colwidth', 70)
print(S.to_string(index=False))
d = P[P['in_main']]
print('\nmain layer: distinct antigens across all bound VH (approx, names):', len({x for a in d.antigen_names.fillna('') for x in a.split(' ; ') if x}), '| n_distinct_antigens per bound VH median',
      d[d.has_bound].n_distinct_antigens.median(), 'max', d.n_distinct_antigens.max())
print('bound entries per VH (main, bound only):', d[d.has_bound].n_bound_entries.describe().round(1).to_dict())
print('matches', len(mt), 'ambiguous chains', len(amb), 'VH involved', mt[mt.ambiguous].VH.nunique())
