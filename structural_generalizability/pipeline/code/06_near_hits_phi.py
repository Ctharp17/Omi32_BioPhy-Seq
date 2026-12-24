# Set C/D follow-up tables with filter layers (decisions 7a-7e, docs/01). MAIN LAYER = (i)+(ii)+(e) (7a, 7b, 7e adopted); (iii) and (iv) are applied on top of it
# only where stated; (i)+(ii) and the unfiltered tables are kept as sensitivity columns:
#   (i)   paired antibodies only: SAbDab type not SD-H/SD-L and a VL partner chain exists
#   (ii)  resolution <= 3.5 A for X-ray / EM entries
#   (iii) exclude divergent_framework chains (applied to gene-level summaries)
#   (iv)  exclude chains whose HCDR2 length differs from their germline's (applied to germline-vs-somatic comparisons)
#   (e)   exclude chains with a partner (non-antibody polymer / specific ligand) within 5 A of a CDR (partner_at_paratope, 11_partner_screen.py)
# Distinct-VH values are recomputed from the chains that pass a layer (mean over passing chains; representative chain =
# best framework fit among them), so each layer is a self-consistent table.
# Usage: python 06_near_hits_phi.py     Outputs: <RUN>/results/setD/analysis/*.tsv; markdown-ish tables to stdout
import os
import numpy as np
import pandas as pd
from anarci.germlines import all_germlines
from hcdr2_common import RUN, SABDAB, PUB, SENS

OUT = f'{RUN}/results/setD/analysis'
AS = f'{SENS}/setD_analysis'   # sensitivity tables moved out of OUT
os.makedirs(OUT, exist_ok=True)
GERM = all_germlines['V']['H']['human']
REFS = ['I51Y_unbound', 'triple_unbound', 'germline_BA4', 'Omi32_unbound', 'Omi32_BA4']
CUT = 2.0
CDR2_POS = list(range(56, 66))
NEED = CDR2_POS + [42, 49, 50, 52, 66]
NUM = [f'ca_w1_{r}' for r in REFS + ['germline_unbound']]

pc_l = pd.read_csv(f'{RUN}/results/setD/11OL/per_chain.tsv', sep='\t')
pc_u = pd.read_csv(f'{RUN}/results/setD/11OU/per_chain.tsv', sep='\t')
ch = pc_l[pc_l.kind == 'chain'].copy()
if 'measure_error' in ch:
    ch = ch[ch.measure_error.isna()]
ch = ch.merge(pc_u[pc_u.kind == 'chain'][['label'] + NUM].rename(columns={c: 'U_' + c[6:] for c in NUM}), on='label', how='left')
ch = ch.rename(columns={c: 'L_' + c[6:] for c in NUM})

sets = pd.read_csv(f'{RUN}/sets/setD_per_chain.tsv', sep='\t')
sets['label'] = sets.entry + '_' + sets.Hchain
sab = pd.read_csv(SABDAB, dtype=str)
sab['entry'] = sab.PDB.str.replace('pdb_0000', '').str.upper()
sets = sets.merge(sab[['entry', 'Hchain', 'type']].rename(columns={'type': 'sabdab_type'}), on=['entry', 'Hchain'], how='left')
ch = ch.merge(sets[['label', 'v_gene_allele', 'v_identity', 'Lchain', 'sabdab_type']], on='label', how='left')

nm = pd.read_csv(f'{RUN}/numbering/numbering_map_setD.tsv', sep='\t', low_memory=False)
nm = nm[(nm.kind == 'chain') & (nm.imgt_ins.isna()) & (nm.imgt_pos.isin(NEED))]
resmap = {l: dict(zip(g.imgt_pos, g.aa)) for l, g in nm.groupby('label')}
ph = pd.read_csv(f'{RUN}/results/setD/11OL/phi_psi.tsv', sep='\t')
ph = ph[(ph.kind == 'chain') & (ph.imgt_pos == 63)]
phmap = dict(zip(ph.label, pd.to_numeric(ph.phi, errors='coerce')))


def germ_info(allele):
    g = GERM.get(allele)
    if g is None:
        return None
    return {p: g[p - 1] for p in range(1, 129)}


def chain_cdr2(label, allele):
    gm, ob = germ_info(allele), resmap.get(label, {})
    if gm is None:
        return '', '', 'NA', np.nan, np.nan
    gs = ''.join(gm[p] for p in CDR2_POS if gm[p] != '-')
    os_ = ''.join(ob.get(p, '') for p in CDR2_POS)
    diffs = [f'{p}:{gm[p]}>{ob[p]}' for p in CDR2_POS if p in ob and gm[p] != '-' and gm[p] != ob[p]]
    gaps = [p for p in CDR2_POS if (gm[p] == '-') != (p not in ob)]
    return gs, os_, ';'.join(diffs) + (f' [gap-pattern differs at {gaps}]' if gaps else ''), len(diffs) + len(gaps), len(gs)


tmp = [chain_cdr2(l, a) for l, a in zip(ch.label, ch.v_gene_allele)]
ch['cdr2_germline'], ch['cdr2_obs'], ch['cdr2_diffs'], ch['n_cdr2_diffs'], ch['germ_cdr2_len'] = zip(*tmp)
ch['obs_cdr2_len'] = [len(s) for s in ch.cdr2_obs]
ch['res56'], ch['res63'], ch['res66'] = [[resmap.get(l, {}).get(p, '') for l in ch.label] for p in (56, 63, 66)]
ch['germ63'] = [(GERM.get(a) or ' ' * 128)[62] for a in ch.v_gene_allele]
ch['phi63'] = ch.label.map(phmap)
hall = {42: 'FY', 49: 'EQ', 50: 'RC', 52: 'GFL'}
ch['vhh_hallmarks'] = [sum(resmap.get(l, {}).get(p, '-') in aa for p, aa in hall.items()) for l in ch.label]
ch['vhh_like'] = ch.vhh_hallmarks >= 3
ch['gene_allele'] = ch.v_gene_allele.str.replace(r'\*.*', '', regex=True)
ch['res_num'] = pd.to_numeric(ch.resolution, errors='coerce')
# filters (True = passes)
ch['f_i'] = ~ch.sabdab_type.isin(['SD-H', 'SD-L']) & ch.Lchain.notna()
ch['f_ii'] = ~ch.method.isin(['XRAY', 'ELECTRON_MICROSCOPY']) | (ch.res_num <= 3.5)
ch['f_iii'] = ch.divergent_framework.astype(str) != 'True'
ch['f_iv'] = ch.obs_cdr2_len == ch.germ_cdr2_len
# partner-at-paratope screen (11_partner_screen.py): sensitivity layer 'pap' (not applied in the main analysis)
pap = pd.read_csv(f'{AS}/partner_screen_chains.tsv', sep='\t')[['label', 'partner_at_paratope', 'polymer_at_paratope', 'ligand_at_paratope', 'partner_min_dist', 'partner_within5']]
ch = ch.merge(pap, on='label', how='left')
ch['f_pap'] = ch.partner_at_paratope.fillna(0).astype(int) == 0
ch.to_csv(f'{OUT}/chain_table_filters.tsv', sep='\t', index=False)
print('methods:', ch.method.value_counts().to_dict(), '| resolution missing for X-ray/EM:', int((~ch.method.isin(['NMR']) & ch.res_num.isna()).sum()))
print('chains', len(ch), '| removed by (i):', int((~ch.f_i).sum()), 'of which SD-H:', int((ch.sabdab_type == 'SD-H').sum()),
      '| (ii):', int((~ch.f_ii).sum()), '| (iii):', int((~ch.f_iii).sum()), '| (iv):', int((~ch.f_iv).sum()))
print('VHH-hallmark-like chains (>=3 of IMGT 42 F/Y, 49 E/Q, 50 R/C, 52 G/F/L): total', int(ch.vhh_like.sum()), '| SD-H', int((ch.vhh_like & (ch.sabdab_type == 'SD-H')).sum()),
      '| remaining after (i)', int((ch.vhh_like & ch.f_i).sum()), '| SD-H without hallmarks', int(((ch.sabdab_type == 'SD-H') & ~ch.vhh_like).sum()))

LAYERS = {'all': [], 'i': ['f_i'], 'ii': ['f_ii'], 'iii': ['f_iii'], 'i+ii': ['f_i', 'f_ii'], 'i+ii+iii': ['f_i', 'f_ii', 'f_iii'],
          'iv': ['f_iv'], 'i+ii+iv': ['f_i', 'f_ii', 'f_iv'], 'pap': ['f_pap'], 'i+ii+pap': ['f_i', 'f_ii', 'f_pap'], 'i+ii+pap+iii': ['f_i', 'f_ii', 'f_pap', 'f_iii'],
          'i+ii+pap+iv': ['f_i', 'f_ii', 'f_pap', 'f_iv']}
MAIN = 'i+ii+pap'


def build(layer):
    x = ch.copy()
    for f in LAYERS[layer]:
        x = x[x[f]]
    rep = x.sort_values('rmsd_pruned').groupby('VH').head(1).set_index('VH')
    mean = x.groupby('VH')[[c for c in x.columns if c[:2] in ('L_', 'U_') and c[2:] in [n[6:] for n in NUM]]].mean()
    m = mean.join(rep[['label', 'entry', 'gene_allele', 'v_gene_allele', 'v_identity', 'v_identity_fw', 'cdr2_germline', 'cdr2_obs', 'cdr2_diffs',
                       'n_cdr2_diffs', 'germ_cdr2_len', 'res56', 'res63', 'res66', 'germ63', 'phi63', 'resolution', 'sabdab_type',
                       'n_window_residues_contacting', 'window_bb_contact', 'min_dist', 'copy_spread_ca_w1', 'n_copies_same_vh',
                       'divergent_framework', 'vhh_like', 'vhh_hallmarks', 'method', 'partner_at_paratope']])
    m['entries'] = x.groupby('VH').entry.agg(lambda v: ','.join(sorted(set(v))))
    m['n_chains'] = x.groupby('VH').size()
    m['in_set_A'] = rep.in_set_A.astype(str) == 'True'
    m['in_set_C'] = rep.in_set_C.astype(str) == 'True'
    m['unmutated_loop'] = m.n_cdr2_diffs == 0
    m['near_L'] = m[[f'L_{r}' for r in REFS]].min(axis=1)
    m['near_U'] = m[[f'U_{r}' for r in REFS]].min(axis=1)
    m['nearest_ref_L'] = m[[f'L_{r}' for r in REFS]].idxmin(axis=1).str[2:]
    m['hit'] = (m.near_L <= CUT) | (m.near_U <= CUT)
    m['phi_sign'] = np.where(m.phi63.isna(), 'NA', np.where(m.phi63 > 0, 'phi>0', 'phi<=0'))
    m['origin63'] = np.where(m.germ63 == ' ', 'NA', np.where(m.res63 == m.germ63, 'germline', 'somatic'))
    m.index.name = 'VH'
    m.to_csv(f'{PUB if layer == MAIN else AS}/distinct_vh_master_{layer}.tsv', sep='\t')
    return m


M = {k: build(k) for k in LAYERS}
base = M[MAIN]
pd.set_option('display.width', 260)
pd.set_option('display.max_colwidth', 60)

# ---- (2) hits: main-layer list; sensitivity columns for (i)+(ii) and unfiltered
hcols = ['entries', 'v_gene_allele', 'v_identity_fw', 'v_identity', 'cdr2_germline', 'cdr2_obs', 'cdr2_diffs', 'res56', 'res63', 'res66', 'resolution',
         'n_window_residues_contacting', 'window_bb_contact', 'min_dist', 'copy_spread_ca_w1', 'n_chains', 'nearest_ref_L', 'near_L', 'near_U',
         'sabdab_type', 'vhh_like', 'divergent_framework'] + [f'L_{r}' for r in REFS]
hits = base[base.hit].sort_values('near_L').copy()
hits['hit_in_i+ii'] = hits.index.isin(M['i+ii'].index[M['i+ii'].hit])
hits['hit_in_all'] = hits.index.isin(M['all'].index[M['all'].hit])
hits['stays_with_iii'] = hits.index.isin(M['i+ii+pap+iii'].index[M['i+ii+pap+iii'].hit])
hits['len_match_iv'] = hits.germ_cdr2_len == 8
hits[hcols + ['hit_in_i+ii', 'hit_in_all', 'stays_with_iii', 'len_match_iv']].to_csv(f'{OUT}/near_hits_main.tsv', sep='\t')
lost = [(k, M[k][M[k].hit].index.difference(base[base.hit].index)) for k in ('i+ii', 'all')]      # hits present only in the less-filtered layers
rows = []
for k in [MAIN, 'i+ii', 'all', 'i+ii+pap+iii', 'i+ii+pap+iv', 'i', 'ii', 'pap']:
    m = M[k]
    h = m[m.hit]
    c = m.L_Omi32_BA4.idxmin()
    rows.append({'layer': k + (' (MAIN)' if k == MAIN else ''), 'n_VH': len(m), 'n_hits_2.0A': len(h), 'n_within_1.5A_any_nonGLU': int((m[['L_' + r for r in REFS]].min(axis=1) <= 1.5).sum()),
                 'hits_unmutated_loop': int(h.unmutated_loop.sum()), 'hits_len_mismatch(iv)': int((h.germ_cdr2_len != 8).sum()), 'hits_VHH_like': int(h.vhh_like.sum()),
                 'hits_divergent': int((h.divergent_framework.astype(str) == 'True').sum()), 'closest_to_11OL': f"{m.loc[c, 'entries'][:10]} {m.L_Omi32_BA4.min():.2f}",
                 **{f'nearest={r}': int((h.nearest_ref_L == r).sum()) for r in REFS}})
layer_hits = pd.DataFrame(rows)
layer_hits.to_csv(f'{AS}/near_hits_layers_main.tsv', sep='\t', index=False)
print('### hits by layer (distinct VH within 2.0 A of I51Y/triple/germline_BA4/Omi32_unbound/Omi32_BA4, either frame); MAIN = i+ii+pap\n'); print(layer_hits.to_string(index=False))
print('\n### main-layer hits (sensitivity columns: present in (i)+(ii)? unfiltered? still hit with (iii)? HCDR2 length = germline? )\n')
print(hits[['entries', 'v_gene_allele', 'near_L', 'nearest_ref_L', 'resolution', 'sabdab_type', 'divergent_framework', 'hit_in_i+ii', 'hit_in_all', 'stays_with_iii', 'len_match_iv']].round(2).to_string())
for k, d in lost:
    print(f'hits in layer {k} but not in MAIN: {[M[k].loc[i, "entries"] for i in d]}')

# same-gene context
genes = sorted(base[base.hit].gene_allele.unique())
LS = [(MAIN, 'main'), ('i+ii', '(i)+(ii)'), ('all', 'all'), ('i+ii+pap+iii', 'main+(iii)')]
rows = []
for g in genes:
    for lab, sel in [('unmutated', lambda d: d.unmutated_loop), ('mutated', lambda d: ~d.unmutated_loop)]:
        r = {'gene': g, 'group': lab}
        for k, nm_ in LS:
            d = M[k][(M[k].gene_allele == g)]
            d = d[sel(d)]
            r[f'{nm_}: n/hits'] = f'{len(d)}/{int(d.hit.sum())}' if len(d) else '-'
            r[f'{nm_}: med nearest'] = round(d.near_L.median(), 2) if len(d) else np.nan
        rows.append(r)
ctx = pd.DataFrame(rows)
ctx.to_csv(f'{OUT}/same_gene_context_main.tsv', sep='\t', index=False)
print('\n### same-gene context (n VH / n hits; median nearest-reference Ca RMSD, 11OL); main vs sensitivity layers\n'); print(ctx.to_string(index=False))

# ---- (3) phi63
def x_res(m):
    t = pd.crosstab(m.res63, m.phi_sign)
    for c in ['phi>0', 'phi<=0', 'NA']:
        if c not in t:
            t[c] = 0
    return t


side = {}
for k, nm_ in [(MAIN, 'main'), ('i+ii', '(i)+(ii)'), ('all', 'all')]:
    t = x_res(M[k])
    side[nm_] = t['phi>0'].astype(str) + '/' + (t['phi>0'] + t['phi<=0']).astype(str)
res_tab = pd.DataFrame(side).fillna('0/0')
res_tab = res_tab.loc[sorted(res_tab.index, key=lambda r: -int(res_tab.loc[r, 'main'].split('/')[1]))]
res_tab.to_csv(f'{OUT}/phi63_by_residue_main.tsv', sep='\t')
print('\n### phi>0 / n at IMGT 63 by residue (distinct VH); main vs sensitivity\n'); print(res_tab.to_string())

topg = base.gene_allele.value_counts().head(12).index
LG = [(MAIN, 'main'), ('i+ii', '(i)+(ii)'), ('i+ii+pap+iii', 'main+(iii)')]
rows = []
for g in topg:
    for res_ in sorted(set(base[base.gene_allele == g].res63)):
        r = {'gene': g, 'res63': res_}
        for k, nm_ in LG:
            d = M[k][(M[k].gene_allele == g) & (M[k].res63 == res_)]
            r[nm_] = f'{int((d.phi_sign == "phi>0").sum())}/{int((d.phi_sign != "NA").sum())}' if len(d) else '-'
        rows.append(r)
gr = pd.DataFrame(rows)
gr = gr[gr['main'].map(lambda s: s != '-' and int(s.split('/')[1]) >= 3)]
gr.to_csv(f'{OUT}/phi63_by_gene_residue_main.tsv', sep='\t', index=False)
print('\n### phi>0 / n by V gene x residue at 63 (>=3 VH in main); main vs sensitivity\n'); print(gr.to_string(index=False))
rows = []
for g in topg:
    r = {'gene': g}
    for k, nm_ in LG + [('all', 'all')]:
        d = M[k][M[k].gene_allele == g]
        r[f'{nm_}: n'] = len(d)
        r[f'{nm_}: phi>0 %'] = round(100 * (d.phi_sign == 'phi>0').sum() / max(1, (d.phi_sign != 'NA').sum())) if len(d) else np.nan
    rows.append(r)
print('\n### phi>0 % at 63 by V gene, all residues; main vs sensitivity\n'); print(pd.DataFrame(rows).to_string(index=False))

rows = []
for k, nm_ in [(MAIN, 'main'), ('i+ii+pap+iv', 'main+(iv) [7d]'), ('i+ii', '(i)+(ii)'), ('all', 'all')]:
    m = M[k]
    for o in ['germline', 'somatic']:
        for res_ in ['G', 'S', 'other']:
            d = m[(m.origin63 == o)]
            d = d[(d.res63 == res_)] if res_ != 'other' else d[~d.res63.isin(['G', 'S'])]
            rows.append({'layer': nm_, 'origin': o, 'res63': res_, 'phi>0': int((d.phi_sign == 'phi>0').sum()), 'phi<=0': int((d.phi_sign == 'phi<=0').sum())})
o = pd.DataFrame(rows)
o['n'] = o['phi>0'] + o['phi<=0']
o['pct_pos'] = (100 * o['phi>0'] / o.n.replace(0, np.nan)).round(0)
o.to_csv(f'{OUT}/phi63_germline_vs_somatic_main.tsv', sep='\t', index=False)
print('\n### phi at 63: germline-encoded vs somatic residue (7d = HCDR2 length equals germline\'s)\n'); print(o[o.n > 0].to_string(index=False))

# ---- headline table (main layer): per nested set, distinct VH within 1.5 A of each reference (window C-alpha), closest to 11OL
ALLREFS = ['germline_unbound', 'I51Y_unbound', 'triple_unbound', 'Omi32_unbound', 'germline_BA4', 'Omi32_BA4']
inB = ch.groupby('VH').in_set_B.apply(lambda v: (v.astype(str) == 'True').any())
rows = []
for k, nm_ in [(MAIN, 'main'), ('i+ii', 'sensitivity (i)+(ii)')]:
    m = M[k].copy()
    m['in_B'] = m.index.map(inB).fillna(False).astype(bool)
    for setname, sel_ in [('B', m.in_B), ('A', m.in_set_A), ('C', m.in_set_C), ('D', m.in_set_A | ~m.in_set_A)]:
        x = m[sel_]
        c = x.L_Omi32_BA4.idxmin()
        r = {'layer': nm_, 'set': setname, 'n_distinct_VH': len(x)}
        for ref in ALLREFS:
            r[f'<=1.5A {ref}'] = int((x[f'L_{ref}'] <= 1.5).sum())
        r['closest to 11OL'] = f"{x.loc[c, 'entries'].split(',')[0]} {x.loc[c, 'gene_allele']} {x.L_Omi32_BA4.min():.2f} A"
        r['frame 11OU: <=1.5A of 11OL'] = int((x['U_Omi32_BA4'] <= 1.5).sum())
        rows.append(r)
head = pd.DataFrame(rows)
head.to_csv(f'{AS}/headline_main.tsv', sep='\t', index=False)
print('\n### HEADLINE (11OL frame; window C-alpha RMSD, distinct VH, one row per nested set B < A < C < D)\n'); print(head.to_string(index=False))
