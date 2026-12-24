# Germline/UCA lineages, cross-structure distances, step 1 (no fetch): build the comparison list for the 10 verified lineages + Omi-32 anchor (11OU/11OO/11OR/11OL), same representatives as lineage_pairs.tsv.
#   d1 germline_unbound vs mature_unbound; d2 germline_unbound vs mature_bound; d3 mature_unbound vs mature_bound; d4 germline_bound vs mature_bound  (all bound copies; reference = first structure, mobile = second)
# Output <RUN>/results/germline_pairs/cross/cross_pairs_in.tsv (+ cross_structs.tsv)      Run: PATH=/opt/anaconda3/envs/hcdr2-structure/bin:$PATH python 35a_gl_cross_prep.py
import os
import pandas as pd
from hcdr2_common import RUN, SABDAB, PUB
OUT = f'{RUN}/results/germline_pairs'; X = f'{OUT}/cross'; os.makedirs(X, exist_ok=True)
rd = lambda p: pd.read_csv(p, sep='\t', low_memory=False, keep_default_na=False, na_values=[''])  # noqa: E731
L = rd(f'{OUT}/lineage_pairs.tsv'); L = L[L.cdr == 'HCDR2']; Pa = rd(f'{PUB}/per_antibody.tsv').set_index('ab'); pin = rd(f'{OUT}/gl_pairs_in.tsv')
s = pd.read_csv(f'{os.path.dirname(SABDAB)}/sabdab_summary_all_20261117T135601.csv', dtype=str, keep_default_na=False); s['entry'] = s.PDB.str[-4:].str.upper(); sk = s.drop_duplicates(['entry', 'Hchain', 'Lchain']).set_index(['entry', 'Hchain', 'Lchain'])
def lens(e, h, l):
    r = sk.loc[(e, h, l)]; return {k: len(r[c]) for k, c in (('H1', 'CDR-H1'), ('H2', 'CDR-H2'), ('H3', 'CDR-H3'), ('L1', 'CDR-L1'), ('L2', 'CDR-L2'), ('L3', 'CDR-L3'))}
def structs(ab):
    a = Pa.loc[ab]; rows = pin[(pin.ab == ab) & (pin.role != 'validation')] if ab not in ('G05156', 'G02163') else pin[pin.ab == ab]
    ue, be = a.unbound_entry, a.rep_entry
    u = rows[rows.unbound_entry == ue].iloc[0]; bs = rows[rows.bound_entry == be].drop_duplicates(['bound_H', 'bound_L'])
    U = dict(kind='unbound', ab=ab, entry=ue, path=u.unbound_path, H=u.uH_label, L=u.uL_label, lens=lens(ue, u.unbound_H, u.unbound_L), partner='', res=u.unbound_res)
    B = [dict(kind='bound', ab=ab, entry=be, copy=f'{r.bound_H}/{r.bound_L}', path=r.bound_path, H=r.bH_label, L=r.bL_label, lens=lens(be, r.bound_H, r.bound_L), partner=f'{a.partner_class}: {str(a.antigen_name)[:40]}', res=r.bound_res) for r in bs.itertuples()]
    return U, B
rows = []
def add(lin, g, m, comp, A, B, ga, ma):
    rows.append(dict(lineage=lin, germline_ab=g, mature_ab=m, comp=comp, A_kind=A['kind'], A_ab=A['ab'], A_entry=A['entry'], A_copy=A.get('copy', ''), A_path=A['path'], A_H=A['H'], A_L=A['L'], B_kind=B['kind'], B_ab=B['ab'], B_entry=B['entry'], B_copy=B.get('copy', ''),
                     B_path=B['path'], B_H=B['H'], B_L=B['L'], **{f'lenA_{k}': v for k, v in A['lens'].items()}, **{f'lenB_{k}': v for k, v in B['lens'].items()},
                     partner_germline_bound=ga, partner_mature_bound=ma, partner_differs=(ga.split(':')[0] != ma.split(':')[0]) or (ga.split(':')[-1].strip() != ma.split(':')[-1].strip())))
LINS = [(r.lineage, [x for x in str(r.germline_abs).split(',') if x], [x for x in str(r.mature_abs).split(',') if x]) for r in L.itertuples() if not r.lineage.startswith('Omi-32')]
LINS.append(('Omi-32 (anchor)', ['G05156'], ['G02163']))
for lin, gabs, mabs in LINS:
    for g in gabs:
        Gu, Gb = structs(g)
        for m in mabs:
            Mu, Mb = structs(m)
            if lin.startswith('Omi-32'):
                Gb = [b for b in Gb if b['entry'] == '11OO']; Mb = [b for b in Mb if b['entry'] == '11OL']; ga, ma = 'native: Omicron BA.4 RBD', 'native: Omicron BA.4 RBD'
            else: ga, ma = Gb[0]['partner'], Mb[0]['partner']
            add(lin, g, m, 'd1', Gu, Mu, ga, ma)
            for b in Mb:
                add(lin, g, m, 'd2', Gu, b, ga, ma); add(lin, g, m, 'd3', Mu, b, ga, ma)
                for gb in Gb: add(lin, g, m, 'd4', gb, b, ga, ma)
D = pd.DataFrame(rows); D.to_csv(f'{X}/cross_pairs_in.tsv', sep='\t', index=False)
print(len(D), 'comparisons;', D.groupby('lineage').size().to_dict()); print(D.groupby('comp').size().to_dict())
