# Broader unbound->bound HCDR2 pairs, step 1: scope + fetch list. No structure is read here.
# Scope (Cole 2026-11-17): main-layer set-D VH (367) with >=1 bound entry <=3.5 A (non-ion antigen), minus the VH with ambiguous bound-chain matches (32), minus ion-only.
# Inputs: spike_pairs/bound_availability/{bound_availability_per_vh,bound_availability_matches}.tsv.  Outputs (new): <RUN>/results/bound_pairs/{scope_vh.tsv,scope_matches.tsv,ids_to_fetch.txt}
import os
import pandas as pd
from hcdr2_common import RUN, STRUCT
BP = f'{RUN}/results/bound_pairs'; os.makedirs(f'{BP}/structures', exist_ok=True); os.makedirs(f'{BP}/logs', exist_ok=True)
B = f'{RUN}/spike_pairs/bound_availability'
P = pd.read_csv(f'{B}/bound_availability_per_vh.tsv', sep='\t'); M = pd.read_csv(f'{B}/bound_availability_matches.tsv', sep='\t')
main = P[P.in_main]; amb = set(main[main.n_ambiguous_chains.fillna(0) > 0].VH)
M['nonion'] = M.antigen_type.str.split('|').map(lambda c: any(x != 'ION' for x in c))
q = M[M.VH.isin(main.VH) & (M.res <= 3.5) & M.nonion & ~M.VH.isin(amb)].copy()
q['ag_class'] = q.antigen_type.map(lambda a: 'protein/peptide' if {'PROTEIN', 'PEPTIDE'} & set(a.split('|')) else 'hapten' if 'HAPTEN' in a.split('|') else 'carbohydrate' if 'SUGAR' in a.split('|') else 'other')
q.to_csv(f'{BP}/scope_matches.tsv', sep='\t', index=False)
S = main[main.VH.isin(q.VH)].copy(); S.to_csv(f'{BP}/scope_vh.tsv', sep='\t', index=False)
have = {f[:4].upper() for d in (f'{BP}/structures', f'{RUN}/spike_pairs/structures', STRUCT) for f in os.listdir(d) if f.endswith('.cif')}
ents = sorted(set(q.bound_entry)); miss = [e for e in ents if e not in have]
open(f'{BP}/ids_to_fetch.txt', 'w').write('\n'.join(miss) + '\n')
print('VH in scope', S.VH.nunique(), '| candidate entries', len(ents), '| chains', len(q), '| to fetch', len(miss))
