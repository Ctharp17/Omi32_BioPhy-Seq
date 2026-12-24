# Germline/UCA step 1 (checkpoint 1): ANARCI-number + germline-annotate every distinct VH and VL in the FULL SAbDab summary (bound + unbound).
# Per sequence: species, V-gene allele, V identity (ANARCI), CDR2 identity to the germline allele (IMGT 56-65), IMGT numbering dict (pickled). No structures fetched.
# Run: PATH=/opt/anaconda3/envs/hcdr2-structure/bin:$PATH python 24_germline_seq_annotate.py     Output: <RUN>/results/germline_pairs/seq_annot.pkl, seq_annot.tsv
import os, pickle
import pandas as pd
from anarci import anarci
from anarci.germlines import all_germlines
from hcdr2_common import RUN, SABDAB
OUT = f'{RUN}/results/germline_pairs'; os.makedirs(OUT, exist_ok=True)
s = pd.read_csv(f'{os.path.dirname(SABDAB)}/sabdab_summary_all_20261117T135601.csv', dtype=str, keep_default_na=False)
CDR2 = list(range(56, 66))
def germ_cdr2(chain_type, species, gene):
    seq = all_germlines['V'][chain_type][species][gene]
    return ''.join(seq[p - 1] for p in CDR2 if seq[p - 1] != '-')
def run(seqs):
    out = {}
    names = [(str(i), q) for i, q in enumerate(seqs)]
    numbering, hits, _ = anarci(names, scheme='imgt', assign_germline=True, ncpu=6, allowed_species=None)
    for (i, q), n, h in zip(names, numbering, hits):
        if n is None: out[q] = None; continue
        d = {(p, ins.strip()): a for (p, ins), a in n[0][0] if a != '-'}
        hh = h[0]; sp, gene = hh['germlines']['v_gene'][0]; ident = hh['germlines']['v_gene'][1]
        ct = hh['chain_type']
        q_cdr2 = ''.join(d.get((p, ''), '') for p in CDR2)
        try: g2 = germ_cdr2(ct, sp, gene)
        except Exception: g2 = ''
        out[q] = dict(num=d, species=sp, v_gene=gene, v_id=ident, chain_type=ct, cdr2=q_cdr2, germ_cdr2=g2, cdr2_germline=(q_cdr2 == g2 and g2 != ''))
    return out
vh = sorted({x for x in s.VH if x}); vl = sorted({x for x in s.VL if x})
print(len(vh), len(vl))
res = {'VH': run(vh), 'VL': run(vl)}
pickle.dump(res, open(f'{OUT}/seq_annot.pkl', 'wb'))
rows = []
for k, d in res.items():
    for q, r in d.items():
        if r: rows.append(dict(kind=k, seq=q, **{c: r[c] for c in ('species', 'v_gene', 'v_id', 'chain_type', 'cdr2', 'germ_cdr2', 'cdr2_germline')}))
pd.DataFrame(rows).to_csv(f'{OUT}/seq_annot.tsv', sep='\t', index=False)
print(pd.DataFrame(rows).groupby('kind').v_id.describe())
