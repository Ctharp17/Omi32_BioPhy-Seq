# SPEC_spike_bound_pairs step 1 (revised, Cole 2026-11-17): "same antibody" rule applied to every bound candidate from 12_spike_bound_partners.py.
# Rule: identical IMGT CDR-H3 (105-117) AND identical HCDR2 window (IMGT positions of Omi-32 seq 48-62) AND VL identity >= 0.95 AND VH identity >= 0.95
# over the remaining (non-CDR-H3, non-window) IMGT positions. Identity = matches / IMGT positions occupied in either sequence. All VH/VL differences listed.
# Output: <RUN>/spike_pairs/same_antibody_rule.tsv  (one row per unbound x bound entry x H/L chain pair)
import os
import pandas as pd
from anarci import anarci
from hcdr2_common import RUN, SABDAB
OUT = f'{RUN}/spike_pairs'; os.makedirs(OUT, exist_ok=True)
SCAN = os.path.dirname(SABDAB)
ALL = f'{SCAN}/sabdab_summary_all_20261117T135601.csv'
CAND = f'{RUN}/spike_pairs/bound_partners_all.tsv'
LABELS = f'{SCAN}/../structure_analysis/landscape_colored/spike_labels.tsv'
VH_MIN = VL_MIN = 0.95
wp = pd.read_csv(f'{RUN}/numbering/window_positions.tsv', sep='\t', dtype={'imgt_ins': str}).fillna('')
WINDOW = {(int(r.imgt_pos), r.imgt_ins) for r in wp.itertuples() if 48 <= r.seq <= 62}
_c = {}
def num(seq, chain):
    k = (seq, chain)
    if k not in _c:
        n, h, _ = anarci([('x', seq)], scheme='imgt', allowed_species=None)
        d = {}
        if n[0] is not None:
            for (p, i), a in n[0][0][0]:
                if a != '-': d[(p, i.strip())] = a
        _c[k] = d
    return _c[k]
def cmp(a, b, skip=lambda p: False):
    keys = [k for k in sorted(set(a) | set(b)) if not skip(k)]
    diff = [f'{k[0]}{k[1]}:{a.get(k, "-")}>{b.get(k, "-")}' for k in keys if a.get(k, '-') != b.get(k, '-')]
    return (1 - len(diff) / len(keys) if keys else float('nan')), diff
H3 = lambda k: 105 <= k[0] <= 117
def region(a, b, pred):
    ks = [k for k in set(a) | set(b) if pred(k)]
    return all(a.get(k, '-') == b.get(k, '-') for k in ks)
u = pd.read_csv(SABDAB, dtype=str).fillna(''); s = pd.read_csv(ALL, dtype=str).fillna('')
s['entry'] = s.PDB.str[-4:].str.upper(); u['entry'] = u.PDB.str[-4:].str.upper()
cand = pd.read_csv(CAND, sep='\t', dtype=str)
rows = []
for lab in open(LABELS).read().split():
    e, c = lab.split('_'); ur = u[(u.entry == e) & (u.Hchain == c)].iloc[0]
    uh, ul = num(ur.VH, 'H'), num(ur.VL, 'L')
    for bp in sorted(cand[cand.unbound == lab].bound_pdb.unique()):
        for q in s[(s.entry == bp) & (s['CDR-H3'] == ur['CDR-H3']) & (s.VH != '')].itertuples():
            bh, bl = num(q.VH, 'H'), num(q.VL, 'L') if q.VL else {}
            rest = lambda k: not (H3(k) or k in WINDOW)
            vh_id, vh_diff = cmp(uh, bh, lambda k: not rest(k)); vl_id, vl_diff = cmp(ul, bl)
            h3ok, winok = region(uh, bh, H3), region(uh, bh, lambda k: k in WINDOW)
            ok = h3ok and winok and vh_id >= VH_MIN and vl_id >= VL_MIN
            rows.append(dict(unbound=lab, bound=bp, bound_H=q.Hchain, bound_L=q.Lchain, method=q.method, resolution=q.resolution, antigen_species=q.antigen_species[:30],
                             cdrh3_identical=h3ok, window_identical=winok, vh_id_rest=round(vh_id, 3), vl_id=round(vl_id, 3), combined=round(vh_id + vl_id, 3), same_antibody=ok,
                             vh_diffs=';'.join(cmp(uh, bh)[1]), vl_diffs=';'.join(vl_diff)))
d = pd.DataFrame(rows).drop_duplicates(['unbound', 'bound', 'bound_H', 'bound_L'])
d.to_csv(f'{OUT}/same_antibody_rule.tsv', sep='\t', index=False)
pd.set_option('display.width', 250, 'display.max_rows', 600)
print(d.groupby('unbound').agg(n=('bound', 'size'), n_pass=('same_antibody', 'sum')).T.to_string())
print(d[~d.same_antibody].groupby('unbound').size().to_string())
