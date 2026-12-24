# Germline/UCA pairs, step 3 (scope; reads only tables, no structures): cluster EVERY antibody in the full SAbDab summary with the same-antibody rule (identical IMGT CDR-H3, identical window
# seq 48-62 as IMGT positions, VH>=0.95 and VL>=0.95 elsewhere), classify entries unbound / unbound_ion_only / bound, then define the measurement scope:
#   role germline        = a|b germline/UCA antibody (25_) with >=1 unbound and >=1 bound entry (any resolution; <=3.5 A flagged)
#   role mature_lineage  = high/medium-confidence lineage members of those germline antibodies (any resolution) -- also measured
#   role background      = human, paired (VL present), non-germline antibody (all CDR-H2 lengths), unbound <=3.5 A and bound <=3.5 A (non-ion antigen)
# Outputs <RUN>/results/germline_pairs/: gl_antibodies.tsv, gl_pair_table.tsv, lineages.tsv (final, cluster ids), lineage_name_check.tsv, ids_to_fetch.txt, scope_counts.txt
# Run: PATH=/opt/anaconda3/envs/hcdr2-structure/bin:$PATH python 26_gl_scope.py
import os, re, pickle
import numpy as np, pandas as pd
from hcdr2_common import RUN, STRUCT, SABDAB, SENS
OUT = f'{RUN}/results/germline_pairs'
s = pd.read_csv(f'{os.path.dirname(SABDAB)}/sabdab_summary_all_20261117T135601.csv', dtype=str, keep_default_na=False)
s['entry'] = s.PDB.str[-4:].str.upper(); s['res'] = pd.to_numeric(s.resolution, errors='coerce'); s = s[s.VH != ''].copy()
ann = pickle.load(open(f'{OUT}/seq_annot.pkl', 'rb'))
s = s[s.VH.map(lambda q: ann['VH'].get(q) is not None)].copy(); s['key'] = s.VH + '|' + s.VL
wp = pd.read_csv(f'{RUN}/numbering/window_positions.tsv', sep='\t', dtype={'imgt_ins': str}).fillna('')
WINDOW = {(int(r.imgt_pos), r.imgt_ins) for r in wp.itertuples() if 48 <= r.seq <= 62}
H3 = lambda k: 105 <= k[0] <= 117  # noqa: E731
def ident(a, b, skip):
    ks = [k for k in set(a) | set(b) if not skip(k)]
    return sum(a.get(k, '-') == b.get(k, '-') for k in ks) / len(ks) if ks else np.nan
def same(uh, ul, bh, bl):
    a, b = ann['VH'][uh]['num'], ann['VH'][bh]['num']
    if not all(a.get(k, '-') == b.get(k, '-') for k in set(a) | set(b) if H3(k) or k in WINDOW): return False
    if ident(a, b, lambda k: H3(k) or k in WINDOW) < 0.95: return False
    if ul == '' and bl == '': return True
    if ul == '' or bl == '': return False
    if ann['VL'].get(ul) is None or ann['VL'].get(bl) is None: return ul == bl
    return ident(ann['VL'][ul]['num'], ann['VL'][bl]['num'], lambda k: False) >= 0.95
h3seq = lambda q: ''.join(ann['VH'][q]['num'].get(k, '') for k in sorted(k for k in ann['VH'][q]['num'] if H3(k)))  # noqa: E731
keys = s.drop_duplicates('key')[['key', 'VH', 'VL']].copy(); keys['h3'] = keys.VH.map(h3seq)
parent = {k: k for k in keys.key}
def find(x):
    while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
    return x
for h3, g in keys.groupby('h3'):
    L = list(g.itertuples())
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            if find(L[i].key) != find(L[j].key) and same(L[i].VH, L[i].VL, L[j].VH, L[j].VL): parent[find(L[j].key)] = find(L[i].key)
roots = {r: f'G{n:05d}' for n, r in enumerate(sorted({find(k) for k in keys.key}))}
s['ab'] = s.key.map(lambda k: roots[find(k)])
print('keys', len(keys), 'antibodies', len(roots))
# ---- row-level fields
s['vh_id'] = s.VH.map(lambda q: ann['VH'][q]['v_id']); s['vl_id'] = s.VL.map(lambda q: ann['VL'][q]['v_id'] if ann['VL'].get(q) else np.nan)
def _sp(r):
    a = ann['VH'][r.VH]['species']
    if r.vh_id >= 0.9: return {'rhesus': 'macaque'}.get(a, a)
    x = r.heavy_species
    return 'human' if x == 'homo sapiens' else ('mouse' if x == 'mus musculus' else ('macaque' if x == 'macaca mulatta' else ('chimeric' if ',' in x else (x or 'unknown'))))
s['sp'] = [_sp(r) for r in s.itertuples()]
ION = {'ION'}
# crystallization additives / glycan monosaccharides that SAbDab lists as 'antigen' (HAPTEN/SUGAR type) do not make an entry 'bound' (e.g. 5I16: glycerol)
ADD = re.compile(r'glycerol|ethanediol|ethylene|ethane|sulfate|chloride|acetate|\bpeg\b|polyethylene|propanediol|pentanediol|hexanediol|butanediol|citrate|phosphate|imidazole|\bmes\b|tris|dimethyl sulfoxide|formic|formate|sodium|zinc|cadmium|\bion\b|nitrate|thiocyanate|cacodylate|morpholino|hydroxyethyl|triethylene|tetraethylene|water', re.I)
GLY = re.compile(r'acetamido-2-deoxy|mannopyranose|fucopyranose|galactopyranose|glucopyranose|neuraminic|xylopyranose', re.I)
def real_antigen(r):
    # real antigen = a non-ion type AND at least one named component that is not a crystallization additive / glycan monosaccharide (type and name lists can differ in length, so test names directly)
    ty = [x for x in r.antigen_type.split('|') if x]; nm = [n for n in r.antigen_name.split('|') if n.strip()]
    if not any(x not in ION for x in ty): return False
    if not nm: return True
    return any(not ADD.search(n) and not GLY.search(n) for n in nm)
def cls(r):
    if r.antigen_chain == '': return 'unbound'
    return 'bound' if real_antigen(r) else 'unbound_ion_only'
s['state'] = [cls(r) for r in s.itertuples()]
GT = re.compile(r'germline-targeting|\beOD|GT\d|-GT|\bGT\b|epitope scaffold|scaffold|ApexGT|MD39|engineered|SOSIP.*GT|426c|core', re.I)
def pclass(r):
    if r.state != 'bound': return ''
    t = set(r.antigen_type.split('|')); txt = r.compound + ' ' + r.antigen_name
    if re.search(r'heavy chain|light chain|\bfab\b|scfv', r.antigen_name, re.I) and not re.search(r'spike|envelope|hemagglutinin|glycoprotein', r.antigen_name, re.I): return 'anti_idiotype_or_antibody'
    if GT.search(txt) and t & {'PROTEIN', 'PEPTIDE'}: return 'engineered_GT'
    if t & {'PROTEIN', 'PEPTIDE'}: return 'native_protein_peptide'
    if 'HAPTEN' in t: return 'hapten'
    if 'SUGAR' in t: return 'carbohydrate'
    return 'other'
s['partner_class'] = [pclass(r) for r in s.itertuples()]
s['cdrH2_len'] = s['CDR-H2'].str.len()
# ---- germline flags from 25_ (chain-level in_a / in_b)
g25 = pd.read_csv(f'{OUT}/antibody_entries.tsv', sep='\t', dtype=str, keep_default_na=False)
fl = g25[(g25.in_a == 'True') | (g25.in_b == 'True')].drop_duplicates(['entry', 'Hchain', 'Lchain'])
fl_idx = {(r.entry, r.Hchain, r.Lchain): (r.in_a == 'True', r.in_b == 'True') for r in fl.itertuples()}
s['in_a'] = [fl_idx.get((e, h, l), (False, False))[0] for e, h, l in zip(s.entry, s.Hchain, s.Lchain)]
s['in_b'] = [fl_idx.get((e, h, l), (False, False))[1] for e, h, l in zip(s.entry, s.Hchain, s.Lchain)]
rows = []
for a, g in s.groupby('ab'):
    gf = g[g.in_a | g.in_b]; u = g[g.state.isin(['unbound', 'unbound_ion_only'])]; b = g[g.state == 'bound']
    sp = g.sp.value_counts().index[0]
    rows.append(dict(ab=a, species=sp, vh_gene=g.vh_gene.iloc[0] if 'vh_gene' in g else ann['VH'][g.VH.iloc[0]]['v_gene'].split('*')[0], vl_gene=(ann['VL'][g.VL.iloc[0]]['v_gene'].split('*')[0] if ann['VL'].get(g.VL.iloc[0]) else ''),
                     def_a=bool(gf.in_a.any()), def_b=bool(gf.in_b.any()), germline=bool(len(gf)), intermediate=bool(len(gf) and (gf.vh_id.max() < 0.95 or (gf.vl_id.max() < 0.95))),
                     omi32_anchor=bool(g.compound.str.contains('Omi32|Omi-32').any()), vhh=bool((g.VL == '').all()), cdrH2_len=int(g.cdrH2_len.iloc[0]), cdrH3_len=len(g['CDR-H3'].iloc[0]),
                     n_unbound=u.entry.nunique(), n_bound=b.entry.nunique(), n_bound_le3p5=b[b.res <= 3.5].entry.nunique(), n_unbound_le3p5=u[u.res <= 3.5].entry.nunique(), title=g.compound.iloc[0][:100]))
A = pd.DataFrame(rows).set_index('ab')
# ---- lineages (cluster level): mature = non-germline antibody clusters with an unbound AND a bound entry (the two may carry different sequence keys of the same antibody);
# basis: lineage name in the entry titles (LIN list, as 25_) and/or same VH+VL V gene + same-length CDR-H3 with >= 60% identity.  Confidence: both = high, name only = medium, gene+H3 only = low_unverified.
LIN = [('CH103', r'CH103'), ('CAP256-VRC26', r'CAP256|VRC26'), ('DH270', r'DH270'), ('PGT121', r'PGT121|PGT-121|putative precursor of the PGT121'), ('VRC01-class', r'VRC01|NIH45|3BNC|VRC-?CH31|HuGL|VRC-PG|12A21|VRC03|VRC07|02-C|426c.*germline'),
       ('4E10', r'4E10'), ('CR6261', r'CR6261'), ('CR9114', r'CR9114'), ('PCT64', r'PCT64'), ('652', r'lineage 652'), ('6515', r'6515'), ('6649', r'6649'), ('CH65-CH67', r'CH65|CH67|CH66'), ('CH58/CH59', r'CH58|CH59'),
       ('10E8', r'10E8'), ('BG24', r'BG24'), ('BG18', r'BG18'), ('IOMA', r'IOMA'), ('48G7', r'48G7'), ('28B4', r'28B4'), ('7G12', r'7G12'), ('36-65', r'36-65'), ('BBE6.12H3', r'BBE6'), ('8F9/MJ5', r'8f9|MJ5'),
       ('K03.12', r'K03\.12'), ('PG9', r'PG9|PGV20'), ('Z004', r'Z004'), ('860', r'lineage 860'), ('2544', r'2544'), ('PC39-1', r'PC39'), ('DH501', r'DH501'), ('PGZL1', r'PGZL1'), ('TRL345', r'TRL345|I8 Fab'),
       ('HEPC/HCV', r'HEPC|AR3|HCV1|E2 core.*[Gg]erm'), ('CIS43', r'CIS43'), ('Omi32', r'Omi32|Omi-32'), ('AF9C/Z1A11', r'AF9C|Z1A11')]
def lineage_of(txt):
    return [n for n, pat in LIN if re.search(pat, txt, re.I)]
A['has_pair'] = (A.n_unbound > 0) & (A.n_bound > 0)
# lineage-name tags come only from single-antibody entries (a multi-antibody title also names the companion antibodies, e.g. 10-1074 / 35O22 in the BG24 / PGT121 entries)
_nab = s.groupby('entry').ab.nunique(); _single = s[s.entry.map(_nab) == 1]
tags = _single.groupby('ab').compound.agg(lambda x: sorted({n for c in set(x) for n in lineage_of(c)})); A['lineage_tags'] = tags.reindex(A.index).map(lambda x: ','.join(x) if isinstance(x, list) else '')
_f = s.drop_duplicates('ab').set_index('ab'); A['vhseq'] = _f.VH.reindex(A.index); A['vlseq'] = _f.VL.reindex(A.index)
A['h3'] = s.drop_duplicates('ab').set_index('ab').VH.reindex(A.index).map(lambda q: h3seq(q))
def h3id(a, b): return sum(x == y for x, y in zip(a, b)) / len(a) if len(a) == len(b) and len(a) else 0.0
gl0 = A[A.germline & A.has_pair & ~A.omi32_anchor]; pool = A[~A.germline & A.has_pair & ~A.vhh]
lr = []
for g_, ga in gl0.iterrows():
    gt = set(filter(None, ga.lineage_tags.split(',')))
    for c_, ca in pool.iterrows():
        nm_ = bool(gt & set(filter(None, ca.lineage_tags.split(','))))
        # clonal-lineage members share framework: VH identity (all IMGT positions except CDR-H3) >= 0.85 and VL identity >= 0.85 (V-gene calls alone drift with maturation, e.g. IGHV4-59 vs IGHV4-4)
        vhi = ident(ann['VH'][ga.vhseq]['num'], ann['VH'][ca.vhseq]['num'], H3)
        vli = ident(ann['VL'][ga.vlseq]['num'], ann['VL'][ca.vlseq]['num'], lambda k: False) if (ga.vlseq and ca.vlseq and ann['VL'].get(ga.vlseq) and ann['VL'].get(ca.vlseq)) else np.nan
        gm = bool(vhi >= 0.70 and vli >= 0.70 and ca.species == ga.species)      # matured bnAbs keep ~0.7-0.9 framework identity to their UCA; unrelated companions are < 0.7
        gh = bool(vhi >= 0.85 and vli >= 0.85 and ca.species == ga.species and h3id(ga.h3, ca.h3) >= 0.6)
        if not (nm_ or gh): continue
        # name tags come from ALL entry titles, so a companion antibody in a titled entry (e.g. 10-1074 in the BG24 entries) carries the tag: a name-only match without the same V genes is NOT a lineage member
        conf = 'high' if nm_ and gh else ('medium' if nm_ and gm else 'low_unverified')   # name + framework + H3 / name + framework / otherwise unverified
        shared = sorted(gt & set(filter(None, ca.lineage_tags.split(','))))
        lr.append(dict(germline_ab=g_, germline_lineage_name=(','.join(shared) if shared else ga.lineage_tags), mature_ab=c_, mature_lineage_tags=ca.lineage_tags, mature_vh_gene=ca.vh_gene, mature_vl_gene=ca.vl_gene, h3_identity=round(h3id(ga.h3, ca.h3), 2), vh_fw_identity=round(vhi, 3), vl_identity=round(vli, 3) if vli == vli else np.nan,
                       h3_same_length=len(ga.h3) == len(ca.h3), basis=('name+framework' + ('+H3' if gh else '')) if nm_ and gm else ('name_only' if nm_ else 'framework+H3'), confidence=conf, mature_title=ca.title))
lin = pd.DataFrame(lr); lin.to_csv(f'{OUT}/lineages.tsv', sep='\t', index=False)
# name check for CH65-CH67 / DH270 / CH103 / CAP256 / CH58 / PGT121
chk = []
for nm_, pat in (('CH65-CH67', r'CH65|CH66|CH67'), ('DH270', r'DH270|CH848'), ('CH103', r'CH103|CH106'), ('CAP256', r'CAP256|VRC26'), ('PGT121', r'PGT121|PGT-121|PGT122|PGT123|PGT124')):
    m = s[s.compound.str.contains(pat, case=False)]
    for ab, g in m.groupby('ab'):
        chk.append(dict(lineage=nm_, ab=ab, entries=','.join(sorted(set(g.entry))), n_unbound=A.loc[ab].n_unbound, n_bound=A.loc[ab].n_bound, germline=A.loc[ab].germline, vh_gene=A.loc[ab].vh_gene, vl_gene=A.loc[ab].vl_gene, cdrH3_len=A.loc[ab].cdrH3_len, title=g.compound.iloc[0][:90]))
pd.DataFrame(chk).sort_values(['lineage', 'ab']).to_csv(f'{SENS}/germline_pairs/lineage_name_check.tsv', sep='\t', index=False)
# ---- scope
A['has_pair'] = (A.n_unbound > 0) & (A.n_bound > 0)
gl = A[A.germline & A.has_pair]
lin_ok = lin[lin.confidence.isin(['high', 'medium']) & lin.germline_ab.isin(set(gl.index))]
mat = set(lin_ok.mature_ab)
A['role'] = ''
A.loc[A.index.isin(set(gl.index)), 'role'] = 'germline'
A.loc[A.index.isin(mat) & (A.role == ''), 'role'] = 'mature_lineage'
bgm = (A.species == 'human') & ~A.germline & ~A.vhh & (A.n_unbound_le3p5 > 0) & (A.n_bound_le3p5 > 0) & (A.role == '')
A.loc[bgm, 'role'] = 'background'
# keep a copy of lineage-mature that are also background-eligible (flag only)
A['also_background_eligible'] = (A.species == 'human') & ~A.germline & ~A.vhh & (A.n_unbound_le3p5 > 0) & (A.n_bound_le3p5 > 0)
A.to_csv(f'{OUT}/gl_antibodies.tsv', sep='\t')
s[['ab', 'entry', 'Hchain', 'Lchain', 'VH', 'VL', 'state', 'res', 'method', 'sp', 'antigen_type', 'antigen_name', 'compound']].to_csv(f'{OUT}/ab_rows.tsv', sep='\t', index=False)
# ---- pair table
P = []
for ab, a in A[A.role != ''].iterrows():
    g = s[s.ab == ab]; u = g[g.state.isin(['unbound', 'unbound_ion_only'])]; b = g[g.state == 'bound']
    lim = a.role == 'background'
    if lim: u = u[u.res <= 3.5]; b = b[b.res <= 3.5]
    u = u.sort_values(['res', 'entry', 'Hchain']); ur = u.iloc[0]
    for r in b.itertuples():
        P.append(dict(ab=ab, role=a.role, species=a.species, germline_def='a&b' if a.def_a and a.def_b else ('a' if a.def_a else ('b' if a.def_b else '')), intermediate=a.intermediate,
                      unbound_entry=ur.entry, unbound_H=ur.Hchain, unbound_L=ur.Lchain, unbound_state=ur.state, unbound_res=ur.res, unbound_method=ur.method, unbound_title=ur.compound[:80], n_unbound_entries=u.entry.nunique(),
                      bound_entry=r.entry, bound_H=r.Hchain, bound_L=r.Lchain, bound_res=r.res, bound_method=r.method, antigen_chain=r.antigen_chain, antigen_type=r.antigen_type, antigen_name=r.antigen_name[:80], partner_class=r.partner_class,
                      bound_title=r.compound[:80], cdrH2_len=a.cdrH2_len, vh_gene=a.vh_gene, same_entry=(ur.entry == r.entry),
                      VH_u=ur.VH, VL_u=ur.VL, VH_b=r.VH, VL_b=r.VL, cdr_u_H1=ur['CDR-H1'], cdr_u_H2=ur['CDR-H2'], cdr_u_H3=ur['CDR-H3']))
P = pd.DataFrame(P); P.to_csv(f'{OUT}/gl_pair_table.tsv', sep='\t', index=False)
have = {f[:4].upper() for d in (f'{OUT}/structures', f'{RUN}/results/bound_pairs/structures', f'{RUN}/spike_pairs/structures', STRUCT) if os.path.isdir(d) for f in os.listdir(d) if f.endswith('.cif')}
ents = sorted(set(P.unbound_entry) | set(P.bound_entry)); miss = [e for e in ents if e not in have]
open(f'{OUT}/ids_to_fetch.txt', 'w').write('\n'.join(miss) + '\n')
msg = [f'antibodies {len(A)}', *(f'role {k}: antibodies {int((A.role == k).sum())}, pair rows {int((P.role == k).sum())}' for k in ('germline', 'mature_lineage', 'background')),
       f'entries {len(ents)}, to fetch {len(miss)}', f'background by CDR-H2 length: {A[A.role == "background"].cdrH2_len.value_counts().sort_index().to_dict()}',
       f'germline by species: {A[A.role == "germline"].species.value_counts().to_dict()}, intermediates {int(A[A.role == "germline"].intermediate.sum())}, lineage mature members {len(mat)}']
open(f'{OUT}/scope_counts.txt', 'w').write('\n'.join(msg)); print('\n'.join(msg))
