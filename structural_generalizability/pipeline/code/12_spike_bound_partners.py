# Step 1 of SPEC_spike_bound_pairs: find bound partners of the 19 unbound spike VH.
# Inputs: SAbDab unbound + full summary exports, spike_labels.tsv. Output: <RUN>/spike_pairs/bound_partners_all.tsv
import pandas as pd, re
from Bio import Align
from hcdr2_common import RUN, SG
SCAN = f'{SG}/data/'
UNB = SCAN + 'sabdab_exports/sabdab_unbound_all_20261116T221943.csv'
ALL = SCAN + 'sabdab_exports/sabdab_summary_all_20261117T135601.csv'
LABELS = SCAN + 'structure_analysis/landscape_colored/spike_labels.tsv'
OUT = f'{RUN}/spike_pairs/bound_partners_all.tsv'
ID_MIN = 0.95
u = pd.read_csv(UNB, dtype=str).fillna(''); s = pd.read_csv(ALL, dtype=str).fillna('')
al = Align.PairwiseAligner(); al.mode = 'global'; al.open_gap_score = -5; al.extend_gap_score = -1
def ident(a, b):
    # identity over the aligned (non-gap) columns of a global alignment of the two VH strings (ungapped numbering not used; ANARCI-numbered check follows at S2/S3b)
    x = al.align(a, b)[0]; m = n = 0
    for (a0, a1), (b0, b1) in zip(*x.aligned):
        for i, j in zip(range(a0, a1), range(b0, b1)):
            n += 1; m += a[i] == b[j]
    return m / max(len(a), len(b))
kw = re.compile(r'spike|rbd|receptor.binding|\bs1\b|\bs2\b|\bntd\b|sars|coronavirus|covid|surface glycoprotein', re.I)
rows = []
for l in open(LABELS).read().split():
    p, c = l.split('_'); r = u[u.PDB.str.endswith(p.lower()) & (u.Hchain == c)].iloc[0]
    # candidates share CDR-H3 exactly
    cand = s[(s['CDR-H3'] == r['CDR-H3']) & (s.VH != '')]
    for _, q in cand.iterrows():
        if q.PDB == r.PDB: continue
        txt = ' '.join([q.antigen_name, q.antigen_species, q.compound, q.short_header])
        if q.antigen_chain == '' or not kw.search(txt): continue
        vi = ident(r.VH, q.VH); li = ident(r.VL, q.VL) if r.VL and q.VL else float('nan')
        if vi < ID_MIN: continue
        rows.append(dict(unbound=l, unbound_pdb=r.PDB[-4:].upper(), bound_pdb=q.PDB[-4:].upper(), Hchain=q.Hchain, Lchain=q.Lchain,
            vh_id=round(vi, 3), vl_id=round(li, 3), method=q.method, resolution=q.resolution, antigen_name=q.antigen_name,
            antigen_species=q.antigen_species, antigen_chain=q.antigen_chain, type=q.type, header=q.short_header[:70], compound=q.compound[:70]))
d = pd.DataFrame(rows); d.to_csv(OUT, sep='\t', index=False)
pd.set_option('display.width', 250, 'display.max_rows', 500, 'display.max_colwidth', 45)
print(d.drop(columns=['header','compound']).to_string(index=False))
print('\nNo bound match:', sorted(set(open(LABELS).read().split()) - set(d.unbound)))
