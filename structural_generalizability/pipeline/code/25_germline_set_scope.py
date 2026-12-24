# Germline/UCA step 2 (checkpoint 1, search only, nothing fetched): germline/UCA set (defs a, b, a|b), antibody clusters (same-antibody rule), unbound/bound entries,
# lineages. Reads seq_annot.pkl from 24_. Run: PATH=/opt/anaconda3/envs/hcdr2-structure/bin:$PATH python 25_germline_set_scope.py
# Outputs (<RUN>/results/germline_pairs/): hits_title_handcheck.tsv, germline_set.tsv, antibody_entries.tsv, lineages.tsv, funnel_counts.tsv
import os, re, pickle
import numpy as np, pandas as pd
from hcdr2_common import RUN, SABDAB
OUT = f'{RUN}/results/germline_pairs'
s = pd.read_csv(f'{os.path.dirname(SABDAB)}/sabdab_summary_all_20261117T135601.csv', dtype=str, keep_default_na=False)
s['entry'] = s.PDB.str[-4:].str.upper(); s['res'] = pd.to_numeric(s.resolution, errors='coerce')
ann = pickle.load(open(f'{OUT}/seq_annot.pkl', 'rb'))
wp = pd.read_csv(f'{RUN}/numbering/window_positions.tsv', sep='\t', dtype={'imgt_ins': str}).fillna('')
WINDOW = {(int(r.imgt_pos), r.imgt_ins) for r in wp.itertuples() if 48 <= r.seq <= 62}
H3 = lambda k: 105 <= k[0] <= 117  # noqa: E731
s = s[s.VH != ''].copy()
# ---------------- (a) annotated germline: title regex + hand-check verdicts
PAT = re.compile(r'germ-?\s?line|\bUCA\b|unmutated|inferred (?:precursor|ancestor|germline)|least mutated|\bLMCA\b|revert|\biGL\b|(?-i:[-_. ]GL\b)|\bgl-|(?-i:\bgl[A-Z][A-Z0-9]+)|precursor|ancestor|naive|\bLUCA\b|common ancestor|\bpre166', re.I)
FP = {  # hand-check: false positives (mature antibody / non-antibody 'precursor' / immunogen named germline-targeting)
 '1EGJ': 'antigen name contains "precursor" (cytokine receptor), mature antibody', '2H9G': 'phage-derived Fab BdF1; no germline claim (matched antigen field)', '2IBZ': 'cytochrome bc1 complex; not an antibody germline',
 '3F12': 'paper title "Germline V-genes sculpt..."; structure is mature 8F9 Fab', '4RWY': '"VH1-46 germline-derived" = mature bnAb 8ANC131', '4RX4': '"germline-derived" = mature 8ANC134', '4YFL': '"germline-derived" = mature 1B2530',
 '5F96': '"germline-derived" = mature CH235.12', '5F9O': '"germline-derived" = mature CH235.09', '5F9W': '"germline-derived" = mature CH235', '7KFV': '"germline-biased" response; mature C1A-B12', '7KFW': 'mature C1A-B3', '7KFX': 'mature C1A-C2', '7KFY': 'mature C1A-F10',
 '7MWW': 'antigen "Core protein precursor"', '7MWX': 'antigen "Core protein precursor"', '7OW1': 'antigen "Amyloid-beta precursor protein"', '7OXN': 'antigen "Amyloid-beta precursor protein"', '7YP1': 'mAb 10E4 (matched antigen/other field), mature',
 '9CF6': 'germline-targeting immunogen eODgt8 with vaccine-elicited mature Fab', '9CF7': 'same (eOD-PL01.1)', '9CFA': 'same (eOD-CL04.1)', '9OAO': 'germline-targeting immunogen with trial-elicited mature Fab', '9OAP': 'same', '9OAQ': 'same', '9OAR': 'same', '9OAS': 'same',
 '8F9M': 'polyclonal Fab from immunized mice (germline-targeting immunogen)', '8BS8': 'bovine "naive" ultralong antibody, not germline/UCA', '8CIF': 'bovine naive ultralong', '8P2T': 'bovine naive ultralong', '8P6H': 'bovine naive ultralong',
 '1XFP': 'cAb-Lys3 CDR2 germline-reversion MUTANT of a mature VHH (single-loop reversion, not a germline antibody)', '4EVN': 'CR6261 somatic heavy + germline-reverted light only (partial)'}
UNC = {'6D2P': 'naive-donor IOMA-class Fab (sequence decides)', '6V4Q': 'MR78-like naive-donor Fab (sequence decides)', '5IES': 'VRC01c-HuGL2 naive-donor (sequence decides)', '5IF0': 'same', '5IFA': 'same',
       '6NF5': 'BG18-like precursor HMP1 (vaccine/lineage precursor; sequence decides)', '6NFC': 'BG18-like precursor HMP42 (macaque; sequence decides)'}
FLAG = {'5WL2': 'germline VH1-69 with mature CR9114 CDR-H3 (germline V, mature H3)', '7SSC': 'lineage ancestor I8 (intermediate, not UCA)', '8U03': '10E8 NGS-derived precursor (natural precursor, not inferred UCA)',
        '7UGO': 'BG24 iGL with mature CDR3', '7UGP': 'BG24 mature heavy with iGL light', '7UGQ': 'BG24 mature with iGL CDRL1 only', '8SAW': 'DH270.UCA with G57R mutation', '5I15': 'synthetic germline V-pair (fixed CDR-H3)',
        '11OO': 'Omi-32 germline (anchor; reference row)', '11OQ': 'Omi-32 germline (anchor)', '11OU': 'Omi-32 germline (anchor)', '9DHW': 'CH01 iGL + 35O22'}
e1 = s.drop_duplicates('entry'); hit = []
for r in e1.itertuples():
    m = PAT.search(r.compound) or PAT.search(r.antigen_name)
    if not m: continue
    v = 'false_positive' if r.entry in FP else ('uncertain' if r.entry in UNC else 'accept')
    hit.append(dict(entry=r.entry, method=r.method, res=r.resolution, species=r.heavy_species, token=m.group(0), verdict=v,
                    note=FP.get(r.entry, UNC.get(r.entry, FLAG.get(r.entry, ''))), title=r.compound))
hit = pd.DataFrame(hit); hit.to_csv(f'{OUT}/hits_title_handcheck.tsv', sep='\t', index=False)
ent_a = set(hit[hit.verdict == 'accept'].entry)
# ---------------- (b) sequence germline
def ann_of(kind, q): return ann[kind].get(q) if q else None
rows = []
for r in s.itertuples():
    a, b = ann_of('VH', r.VH), ann_of('VL', r.VL)
    rows.append(dict(vh_species=a['species'] if a else '', vh_gene=a['v_gene'].split('*')[0] if a else '', vh_id=a['v_id'] if a else np.nan, vh_cdr2_germ=a['cdr2_germline'] if a else False,
                     vl_gene=b['v_gene'].split('*')[0] if b else '', vl_id=b['v_id'] if b else np.nan))
s = pd.concat([s.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
s['seq_germline'] = (s.vh_id >= 0.98) & s.vh_cdr2_germ & (s.vl_id >= 0.98)
s['seq_germline_vhh'] = (s.vh_id >= 0.98) & s.vh_cdr2_germ & (s.VL == '')    # VH-only (nanobody/VHH): recorded, not in (b)
s['key'] = s.VH + '|' + s.VL
# entry-level title verdict -> chain-level: in a multi-antibody entry (e.g. germline Fab + mature 10-1074 / anti-idiotype / companion Fab) only keys with VH germline identity >= 0.95 are
# the titled germline antibody; the others are companions and are logged (not germline).
nkeys = s.groupby('entry').key.nunique()
s['entry_in_a'] = s.entry.isin(ent_a)
s['in_a'] = s.entry_in_a & ((s.entry.map(nkeys) == 1) | (s.vh_id >= 0.95))
s['in_b'] = s.seq_germline
def _sp(r):
    a = ann['VH'][r.VH]['species'] if ann['VH'].get(r.VH) else ''
    if a and r.vh_id >= 0.9: return {'rhesus': 'macaque'}.get(a, a)       # sequence evidence (SAbDab species labels are wrong for several chimeric/germline entries)
    x = r.heavy_species
    return 'human' if x == 'homo sapiens' else ('mouse' if x == 'mus musculus' else ('macaque' if x == 'macaca mulatta' else ('chimeric' if ',' in x else (x or 'unknown'))))
s['sp'] = [_sp(r) for r in s.itertuples()]
comp_log = s[s.entry_in_a & ~s.in_a].drop_duplicates(['entry', 'key'])[['entry', 'Hchain', 'Lchain', 'sp', 'vh_gene', 'vh_id', 'compound']]
comp_log.assign(reason='companion antibody in a title-flagged entry (VH germline identity < 0.95, entry has >1 antibody)').to_csv(f'{OUT}/ledger_companions.tsv', sep='\t', index=False)
# ---------------- antibody clusters (same-antibody rule) around germline candidate keys
def ident(a, b, skip):
    ks = [k for k in set(a) | set(b) if not skip(k)]
    return sum(a.get(k, '-') == b.get(k, '-') for k in ks) / len(ks) if ks else np.nan
def same(uh, ul, bh, bl):
    a, b = ann['VH'][uh]['num'], ann['VH'][bh]['num']
    if not all(a.get(k, '-') == b.get(k, '-') for k in set(a) | set(b) if H3(k) or k in WINDOW): return False
    if ident(a, b, lambda k: H3(k) or k in WINDOW) < 0.95: return False
    if ul == '' and bl == '': return True
    if ul == '' or bl == '': return False
    return ident(ann['VL'][ul]['num'], ann['VL'][bl]['num'], lambda k: False) >= 0.95
h3seq = lambda q: ''.join(ann['VH'][q]['num'].get(k, '') for k in sorted(k for k in ann['VH'][q]['num'] if H3(k)))  # noqa: E731
s = s[s.VH.map(lambda q: ann['VH'].get(q) is not None)].copy()
s['h3'] = s.VH.map(h3seq)
keys = s.drop_duplicates('key')[['key', 'VH', 'VL', 'h3']]
by_h3 = keys.groupby('h3').indices
cand = s[(s.in_a | s.in_b) & ~s.entry.isin(set(hit[hit.verdict.isin(['false_positive', 'uncertain'])].entry) - set(s[s.in_b].entry))].drop_duplicates('key')
parent = {}
def find(x):
    while parent.setdefault(x, x) != x: parent[x] = parent[parent[x]]; x = parent[x]
    return x
members = {}
for r in cand.itertuples():
    for i in by_h3.get(r.h3, []):
        q = keys.iloc[i]
        if same(r.VH, r.VL, q.VH, q.VL):
            members.setdefault(r.key, set()).add(q.key); parent[find(q.key)] = find(r.key)
comp = {}
for k in members:
    for m in members[k]: comp.setdefault(find(k), set()).add(m)
    comp.setdefault(find(k), set()).add(k)
key2ab = {m: f'AB{n:03d}' for n, (root, ms) in enumerate(sorted(comp.items(), key=lambda t: t[0])) for m in ms}
s['antibody'] = s.key.map(key2ab)
ab = s[s.antibody.notna()].copy()
# unbound / bound entry classification (ion-only antigen counts as unbound; flagged)
ION = {'ION'}
def cls(r):
    t = set(filter(None, r.antigen_type.split('|')))
    if r.antigen_chain == '': return 'unbound'
    if t and t <= ION: return 'unbound_ion_only'
    return 'bound'
ab['state'] = [cls(r) for r in ab.itertuples()]
GT = re.compile(r'germline-targeting|\beOD|GT\d|-GT|\bGT\b|epitope scaffold|scaffold|ApexGT|MD39|engineered|SOSIP.*GT|426c|core', re.I)
def pclass(r):
    if r.state != 'bound': return ''
    txt = r.compound + ' ' + r.antigen_name
    if GT.search(txt): return 'engineered_GT'
    return 'native' if set(r.antigen_type.split('|')) & {'PROTEIN', 'PEPTIDE'} else 'other'
ab['partner_class'] = [pclass(r) for r in ab.itertuples()]
ab['title'] = ab.compound
cols = ['antibody', 'sp', 'entry', 'Hchain', 'Lchain', 'state', 'method', 'res', 'antigen_type', 'antigen_name', 'partner_class', 'heavy_species', 'vh_gene', 'vl_gene', 'vh_id', 'vl_id', 'in_a', 'in_b', 'title', 'CDR-H1', 'CDR-H2', 'CDR-H3', 'CDR-L1', 'CDR-L2', 'CDR-L3']
ab[cols].sort_values(['antibody', 'entry']).to_csv(f'{OUT}/antibody_entries.tsv', sep='\t', index=False)
# ---------------- per-antibody germline-set table
def species_grp(sp): return sp
rows = []
for a, g in ab.groupby('antibody'):
    ga = g[g.in_a | g.in_b]
    pr = lambda st: g[g.state == st]  # noqa: E731
    bnd = pr('bound'); unb = g[g.state.isin(['unbound', 'unbound_ion_only'])]
    r0 = g.iloc[0]
    rows.append(dict(antibody=a, species=species_grp(r0.sp), intermediate=bool((g[g.in_a | g.in_b].vh_id.max() < 0.95) or (g[g.in_a | g.in_b].vl_id.max() < 0.95)), vh_gene=r0.vh_gene, vl_gene=r0.vl_gene, vh_id_max=g.vh_id.max(), vl_id_max=g.vl_id.max(),
                     def_a=bool(g.in_a.any()), def_b=bool(g.in_b.any()), def_ab='a&b' if g.in_a.any() and g.in_b.any() else ('a_only' if g.in_a.any() else 'b_only'),
                     vhh=bool((g.VL == '').all()), cdrH1_len=len(r0['CDR-H1']), cdrH2_len=len(r0['CDR-H2']), cdrH3_len=len(r0['CDR-H3']), cdrL3_len=len(r0['CDR-L3']),
                     entries_title=';'.join(sorted(set(ga[ga.in_a].entry))) if g.in_a.any() else '',
                     n_entries=g.entry.nunique(), n_unbound=unb.entry.nunique(), n_bound=bnd.entry.nunique(), n_bound_le3p5=bnd[bnd.res <= 3.5].entry.nunique(),
                     best_unbound_res=unb.res.min(), best_bound_res=bnd.res.min(), bound_partner_classes=','.join(sorted(set(bnd.partner_class))),
                     bound_antigen_types=','.join(sorted({x for v in bnd.antigen_type for x in v.split('|') if x})), unbound_entries=','.join(sorted(set(unb.entry))), bound_entries=','.join(sorted(set(bnd.entry))),
                     example_title=g.title.iloc[0][:110]))
gs = pd.DataFrame(rows)
def _distinct(r):
    u = set(filter(None, r.unbound_entries.split(','))) if isinstance(r.unbound_entries, str) else set(); b = set(filter(None, r.bound_entries.split(','))) if isinstance(r.bound_entries, str) else set()
    return len(u) > 0 and len(b) > 0 and (len(u | b) > 1 or False) and any(x != y for x in u for y in b)
gs['pair_distinct_entries'] = [_distinct(r) for r in gs.itertuples()]
gs['has_pair'] = (gs.n_unbound > 0) & (gs.n_bound > 0); gs['has_pair_le3p5'] = (gs.n_unbound > 0) & (gs.n_bound_le3p5 > 0)
gs.to_csv(f'{OUT}/germline_set.tsv', sep='\t', index=False)
# ---------------- lineages
LIN = [('CH103', r'CH103'), ('CAP256-VRC26', r'CAP256|VRC26'), ('DH270', r'DH270'), ('PGT121', r'PGT121|PGT-121|putative precursor of the PGT121'), ('VRC01-class', r'VRC01|NIH45|3BNC|VRC-?CH31|HuGL|VRC-PG|12A21|VRC03|VRC07|02-C|426c.*germline'),
       ('4E10', r'4E10'), ('CR6261', r'CR6261'), ('CR9114', r'CR9114'), ('PCT64', r'PCT64'), ('652', r'lineage 652'), ('6515', r'6515'), ('6649', r'6649'), ('CH65-CH67', r'CH65|CH67|CH66'), ('CH58/CH59', r'CH58|CH59'),
       ('10E8', r'10E8'), ('BG24', r'BG24'), ('BG18', r'BG18'), ('IOMA', r'IOMA'), ('48G7', r'48G7'), ('28B4', r'28B4'), ('7G12', r'7G12'), ('36-65', r'36-65'), ('BBE6.12H3', r'BBE6'), ('8F9/MJ5', r'8f9|MJ5'),
       ('K03.12', r'K03\.12'), ('PG9', r'PG9|PGV20'), ('Z004', r'Z004'), ('860', r'lineage 860'), ('2544', r'2544'), ('PC39-1', r'PC39'), ('DH501', r'DH501'), ('PGZL1', r'PGZL1'), ('TRL345', r'TRL345|I8 Fab'),
       ('HEPC/HCV', r'HEPC|AR3|HCV1|E2 core.*[Gg]erm'), ('CIS43', r'CIS43'), ('Omi32', r'Omi32|Omi-32'), ('AF9C/Z1A11', r'AF9C|Z1A11')]
def lineage_of(txt):
    for n, p in LIN:
        if re.search(p, txt, re.I): return n
    return ''
ab['lineage_name'] = ab.title.map(lineage_of)
gl_ab = gs[gs.def_a | gs.def_b]
gl_ab = gl_ab.merge(ab.groupby('antibody').lineage_name.agg(lambda x: ','.join(sorted({v for v in x if v}))), left_on='antibody', right_index=True, how='left')
# mature candidates: any (VH,VL) key not belonging to a germline antibody, with unbound+bound entries (no restriction on entry count here)
allk = s[s.antibody.isna() | ~s.antibody.isin(set(gl_ab.antibody))].copy()
allk['lineage_name'] = allk.compound.map(lineage_of)
allk['state'] = [cls(r) for r in allk.itertuples()]
allk['h3'] = allk.VH.map(h3seq)
def h3id(a, b): return sum(x == y for x, y in zip(a, b)) / len(a) if len(a) == len(b) and len(a) else 0.0
lin_rows = []
gk = s[s.antibody.isin(set(gl_ab.antibody))].drop_duplicates('antibody')
for r in gk.itertuples():
    nm = gl_ab[gl_ab.antibody == r.antibody].lineage_name.iloc[0]
    c = allk[((allk.vh_gene == r.vh_gene) & (allk.vl_gene == r.vl_gene) & (allk.sp == r.sp))
             | ((allk.lineage_name != '') & allk.lineage_name.isin(set(filter(None, nm.split(',')))) )].copy()
    c['h3_id'] = c.h3.map(lambda x: h3id(r.h3, x)); c['same_len'] = c.h3.map(lambda x: len(x) == len(r.h3))
    c['basis_gene_h3'] = (c.vh_gene == r.vh_gene) & (c.vl_gene == r.vl_gene) & (c.h3_id >= 0.6)
    c['basis_name'] = c.lineage_name.isin(set(filter(None, nm.split(','))))
    c = c[c.basis_gene_h3 | c.basis_name]
    for key, g in c.groupby('key'):
        st = set(g.state)
        lin_rows.append(dict(germline_antibody=r.antibody, germline_lineage_name=nm, mature_key_H3=g.h3.iloc[0], mature_vh_gene=g.vh_gene.iloc[0], mature_vl_gene=g.vl_gene.iloc[0], h3_identity=round(g.h3_id.iloc[0], 2), h3_same_length=bool(g.same_len.iloc[0]),
                             basis='both' if g.basis_gene_h3.iloc[0] and g.basis_name.iloc[0] else ('name' if g.basis_name.iloc[0] else 'gene+H3'),
                             mature_name=lineage_of(g.compound.iloc[0]), has_unbound='unbound' in st or 'unbound_ion_only' in st, has_bound='bound' in st,
                             unbound_entries=','.join(sorted(set(g[g.state.str.startswith('unbound')].entry))), bound_entries=','.join(sorted(set(g[g.state == 'bound'].entry))),
                             example_title=g.compound.iloc[0][:100], confidence='high' if g.basis_name.iloc[0] and g.basis_gene_h3.iloc[0] else ('medium' if g.basis_name.iloc[0] else 'low_unverified')))
lin = pd.DataFrame(lin_rows)
lin = lin[lin.has_unbound & lin.has_bound] if len(lin) else lin
lin.to_csv(f'{OUT}/lineages.tsv', sep='\t', index=False)
# ---------------- counts
def cnt(df, tag): return dict(group=tag, antibodies=len(df), with_unbound=int((df.n_unbound > 0).sum()), with_bound=int((df.n_bound > 0).sum()), pair_any_res=int(df.has_pair.sum()), pair_bound_le3p5=int(df.has_pair_le3p5.sum()))
F = []
for sp_name, sub in (('human', gs[gs.species == 'human']), ('non-human', gs[gs.species != 'human'])):
    for tag, m in (('a', sub.def_a), ('b', sub.def_b), ('a|b', sub.def_a | sub.def_b), ('a&b', sub.def_a & sub.def_b), ('a_only', sub.def_a & ~sub.def_b), ('b_only', sub.def_b & ~sub.def_a)):
        F.append(dict(species=sp_name, **cnt(sub[m], tag)))
fc = pd.DataFrame(F); fc.to_csv(f'{OUT}/funnel_counts.tsv', sep='\t', index=False)
print(fc.to_string())
print('title hits', hit.verdict.value_counts().to_dict(), '| (b) antibody-chains', int(s.in_b.sum()), 'entries', s[s.in_b].entry.nunique(), '| VHH germline-like (not in b):', s[s.seq_germline_vhh].key.nunique())
print('lineage rows', len(lin), 'germline antibodies with >=1 mature candidate pair:', lin.germline_antibody.nunique() if len(lin) else 0)
