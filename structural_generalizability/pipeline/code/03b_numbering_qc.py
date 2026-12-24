# S3b: numbering QC (SPEC S3b). Fail => excluded + logged; flags kept. Reads S3 outputs.
# Usage: python 03b_numbering_qc.py A
# Outputs (RUN/numbering/): numbering_qc_set<S>.tsv, window_positions.tsv ; ledger rows.
import sys
import pandas as pd
from hcdr2_common import CFG, RUN, Ledger, imgt_in_ranges
from batching import numbering_qc_path

SETNAME = sys.argv[1] if len(sys.argv) > 1 else 'A'
ledger = Ledger(f'{RUN}/logs/ledger.tsv')
cs = pd.read_csv(f'{RUN}/numbering/chain_selection_set{SETNAME}.tsv', sep='\t', dtype=str)
nm = pd.read_csv(f'{RUN}/numbering/numbering_map_set{SETNAME}.tsv', sep='\t', dtype={'imgt_ins': str, 'auth_ins': str,
                 'fullvh_imgt_ins': str, 'aho_ins': str}, keep_default_na=False)
FIT = CFG['fit']['framework_imgt']
ANCH = CFG['numbering_qc']['anchors']
MINFW = CFG['numbering_qc']['min_framework_positions']
W1, W2 = CFG['fit']['window_main'], CFG['fit']['window_secondary']
SEQR = CFG['fit']['perres_seq_range']

# window / per-residue IMGT positions are defined by the Omi-32 germline reference (11OU chain H) numbering;
# seq numbering == author numbering for the references
ref = nm[(nm.kind == 'reference') & (nm.label == 'germline_unbound')].copy()
ref['auth_num'] = ref.auth_num.astype(int)
ref['imgt_pos'] = ref.imgt_pos.astype(int)
seq2imgt = {r.auth_num: (r.imgt_pos, r.imgt_ins) for r in ref.itertuples()}
WIN_POS = [seq2imgt[k][0] for k in range(51, 60)]            # seq 51-59
WIN2_POS = [seq2imgt[k][0] for k in range(51, 59)]           # seq 51-58
PERRES = [(k, seq2imgt[k][0], seq2imgt[k][1]) for k in range(SEQR[0], SEQR[1] + 1)]
pd.DataFrame(PERRES, columns=['seq', 'imgt_pos', 'imgt_ins']).to_csv(f'{RUN}/numbering/window_positions.tsv',
                                                                   sep='\t', index=False)
print('window IMGT (seq 51-59):', WIN_POS, '| secondary (51-58):', WIN2_POS)
assert (seq2imgt[51], seq2imgt[56], seq2imgt[59]) == ((56, ''), (63, ''), (66, '')), 'crosswalk mismatch'

out = []
for (kind, label), g in nm.groupby(['kind', 'label'], sort=False):
    g = g.copy()
    g['p'] = g.imgt_pos.astype(int)
    r = {'kind': kind, 'label': label, 'n_numbered': len(g)}
    flags, fails = [], []
    # anchors
    for pos, aa in ANCH.items():
        x = g[(g.p == int(pos)) & (g.imgt_ins == '')]
        got = x.aa.iloc[0] if len(x) else '-'
        r[f'aa_{pos}'] = got
        if got != aa:
            flags.append(f'anchor_{pos}_{got}_expected_{aa}')
    # monotonic (positions <=104) and duplicates
    key = list(zip(g.p, g.imgt_ins))
    dup = len(key) - len(set(key))
    low = [k for k in key if k[0] <= 104]
    nonmono = sum(1 for a, b in zip(low, low[1:]) if not (a < b))
    r['n_duplicate_positions'], r['n_nonmonotonic'] = dup, nonmono
    if dup:
        fails.append(f'duplicate_imgt_positions={dup}')
    if nonmono:
        fails.append(f'nonmonotonic_pairs={nonmono}')
    # framework fit positions modeled
    fit = g[(g.imgt_ins == '') & g.p.map(lambda p: imgt_in_ranges(p, FIT))]
    r['n_fit_positions'] = len(fit)
    if len(fit) < MINFW:
        flags.append(f'sparse_framework_{len(fit)}')
    # window mapped
    have = set(g[g.imgt_ins == ''].p)
    miss = [p for p in WIN_POS if p not in have]
    r['window_missing'] = ','.join(map(str, miss))
    if miss:
        flags.append('incomplete_loop')
    # numbering vs full-VH numbering (chains only)
    if kind == 'chain':
        f = g[g.fullvh_imgt_pos != '']
        bad = f[(f.imgt_pos.astype(int) != f.fullvh_imgt_pos.astype(int)) | (f.imgt_ins != f.fullvh_imgt_ins)]
        r['n_vs_fullvh_compared'] = len(f)
        r['n_vs_fullvh_disagree'] = len(bad)
        badfit = bad[bad.p.map(lambda p: imgt_in_ranges(p, FIT) or p in WIN_POS)]
        r['n_vs_fullvh_disagree_fit_or_window'] = len(badfit)
        if len(badfit):
            fails.append(f'numbering_disagrees_with_full_VH_numbering_in_fit_or_window={len(badfit)}')
        elif len(bad):
            flags.append(f'numbering_disagrees_with_full_VH_numbering_outside_fit={len(bad)}')
    else:
        # references: seq 51->56, 56->63, 59->66 exactly
        gg = g.assign(auth_num=g.auth_num.astype(int)).set_index('auth_num')
        ok = all((int(gg.loc[s, 'imgt_pos']), gg.loc[s, 'imgt_ins']) == (p, '') for s, p in ((51, 56), (56, 63), (59, 66)))
        r['crosswalk_ok'] = ok
        if not ok:
            fails.append('reference_crosswalk_mismatch')
    r['flags'] = ';'.join(flags)
    r['fails'] = ';'.join(fails)
    r['numbering_status'] = 'fail' if fails else ('flag' if flags else 'pass')
    out.append(r)
q = pd.DataFrame(out)
q.to_csv(numbering_qc_path(RUN, SETNAME), sep='\t', index=False)
for r in out:
    for kind_, items in (('fail', r['fails']), ('flag', r['flags'])):
        for it in filter(None, items.split(';')):
            ledger.add(stage='S3b', item=r['kind'], entry=r['label'], chain='', set=SETNAME, check=it,
                       outcome='excluded' if kind_ == 'fail' else 'flag')
ledger.write()
print(q.numbering_status.value_counts().to_string())
print(q[q.numbering_status != 'pass'][['label', 'fails', 'flags']].to_string())
print(q[['n_numbered', 'n_fit_positions', 'n_vs_fullvh_disagree']].describe().to_string())
