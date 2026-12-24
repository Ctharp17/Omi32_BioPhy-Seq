# S3: chain selection + IMGT/AHo numbering maps (SPEC section 5, S3). Run in env hcdr2-structure, bin on PATH.
# Usage: python 03_number.py A      (set A; set B is the in_set_B subset and is not run separately)
# Outputs (RUN/numbering/): chain_selection.tsv, numbering_map.tsv, ledger rows (RUN/logs/ledger.tsv)
import os
import sys
import pandas as pd
from Bio import Align
from anarci import anarci
from hcdr2_common import (CFG, RUN, STRUCT, SABDAB, REFERENCES, REF_CHAIN, Ledger, read_chain, read_all_chains)

SETNAME = sys.argv[1] if len(sys.argv) > 1 else 'A'
VH_ID_MIN = CFG['chain_selection']['vh_identity_min']
SET_GENES = set(CFG['sets']['set_a_genes'])
os.makedirs(f'{RUN}/numbering', exist_ok=True)
ledger = Ledger(f'{RUN}/logs/ledger.tsv')

aligner = Align.PairwiseAligner()
aligner.mode = 'global'
aligner.match_score, aligner.mismatch_score = 1, -1
aligner.open_gap_score, aligner.extend_gap_score = -2, -0.5
aligner.target_end_gap_score = aligner.query_end_gap_score = 0   # unmodeled termini are free


def number(seq, scheme, germ=False):
    nums, det, _ = anarci([('q', seq)], scheme=scheme, assign_germline=germ, allowed_species=['human'])
    if nums[0] is None:
        return []
    out = []
    for (numbering, s, e), d in zip(nums[0], det[0]):
        letters = [(p, i.strip(), a) for (p, i), a in numbering if a != '-']
        assert ''.join(a for _, _, a in letters) == seq[s:e + 1], 'ANARCI span/sequence mismatch'
        out.append({'start': s, 'end': e, 'chain_type': d['chain_type'], 'numbering': letters,
                    'v_gene': (d.get('germlines', {}).get('v_gene') or [[None, None], 0])[0][1]})
    return out


def pair_map(target, query):
    """query index -> target index for aligned pairs, and identity over aligned pairs."""
    aln = aligner.align(target, query)[0]
    m = {}
    for (t0, t1), (q0, q1) in zip(*aln.aligned):
        for k in range(t1 - t0):
            m[q0 + k] = t0 + k
    matches = sum(target[t] == query[q] for q, t in m.items())
    return m, (matches / len(m) if len(m) else 0.0)


def gene_ok(g, in_a, in_c):
    # germline call must be consistent with the narrowest set the chain was selected for
    if in_a:
        return g in SET_GENES
    if in_c:
        return g.startswith('IGHV3-')
    return g.startswith('IGHV')


def process(kind, label, entry, chain_req, residues, vh_ref, cdr2, cdr3, rows_map, rec, in_a=True, in_c=True):
    seq = ''.join(r['aa'] for r in residues)
    rec.update(n_modeled=len(residues))
    doms = number(seq, 'imgt', germ=True)
    types = [d['chain_type'] for d in doms]
    rec['domain_types'] = ','.join(types)
    h = [d for d in doms if d['chain_type'] == 'H']
    if len(h) != 1:
        return 'excluded', f'not exactly one H domain (domains: {types or "none"})'
    d = h[0]
    s, e = d['start'], d['end']
    rec['n_domain_residues'] = e - s + 1
    rec['v_gene_modeled'] = (d['v_gene'] or '').split('*')[0]
    aho = {}
    for a in number(seq, 'aho'):
        if a['chain_type'] == 'H':
            idx = a['start']
            for p, i, _ in a['numbering']:
                aho[idx] = (p, i)
                idx += 1
    full = {}
    if vh_ref is not None:
        # VH identity of the ANARCI-numbered region vs SAbDab VH, over aligned modeled positions
        pm, ident = pair_map(vh_ref, seq[s:e + 1])
        rec['vh_identity'] = round(ident, 4)
        rec['n_aligned_to_vh'] = len(pm)
        if ident < VH_ID_MIN:
            return 'excluded', f'ANARCI-numbered VH vs SAbDab VH identity {ident:.3f} < {VH_ID_MIN}'
        fv = [x for x in number(vh_ref, 'imgt') if x['chain_type'] == 'H']
        if fv:
            idx = fv[0]['start']
            fnum = {}
            for p, i, _ in fv[0]['numbering']:
                fnum[idx] = (p, i)
                idx += 1
            full = {s + q: fnum.get(t) for q, t in pm.items()}
    if kind == 'chain' and not gene_ok(rec['v_gene_modeled'], in_a, in_c):
        return 'excluded', f'germline call {rec["v_gene_modeled"] or "none"} not in set genes'
    idx = s
    for p, i, a in d['numbering']:
        r = residues[idx]
        f = full.get(idx)
        rows_map.append({'kind': kind, 'label': label, 'entry': entry, 'chain': chain_req,
                         'seq_idx': idx, 'resname': r['resname'], 'aa': r['aa'], 'auth_num': r['num'],
                         'auth_ins': r['ins'], 'imgt_pos': p, 'imgt_ins': i,
                         'aho_pos': aho.get(idx, ('', ''))[0], 'aho_ins': aho.get(idx, ('', ''))[1],
                         'fullvh_imgt_pos': f[0] if f else '', 'fullvh_imgt_ins': f[1] if f else ''})
        idx += 1
    return 'accepted', ''


if __name__ == '__main__':
    sab = pd.read_csv(SABDAB, dtype=str)
    sab['entry'] = sab.PDB.str[-4:].str.upper()
    sab = sab.drop_duplicates(['entry', 'Hchain'])[['entry', 'Hchain', 'CDR-H2', 'CDR-H3', 'VH']]
    tab = pd.read_csv(f'{RUN}/sets/set{SETNAME}_per_chain.tsv', sep='\t', dtype={'resolution': str})
    tab = tab.merge(sab[['entry', 'Hchain', 'CDR-H3']], on=['entry', 'Hchain'], how='left')
    rows_map, recs, used = [], [], {}
    for _, t in tab.iterrows():
        rec = {'entry': t.entry, 'Hchain': t.Hchain, 'in_set_A': bool(t.get('in_set_A', True)), 'in_set_B': bool(t.in_set_B), 'in_set_C': bool(t.get('in_set_C', True)), 'method': t.method,
               'resolution': t.resolution, 'v_gene_s1': t.v_gene, 'v_identity_fw': t.v_identity_fw,
               'divergent_framework': bool(t.divergent_framework)}
        path = f'{STRUCT}/{t.entry}.cif'
        route, cid, residues = 'author_id', t.Hchain, read_chain(path, t.Hchain)
        if residues is None:
            route = 'fallback_sequence'
            cid, residues = None, None
            owned = set(tab[tab.entry == t.entry].Hchain)          # IDs owned by other SAbDab rows (author route)
            for c, rr in read_all_chains(path).items():
                sq = ''.join(r['aa'] for r in rr)
                if c in owned and c != t.Hchain:
                    continue
                if t.cdr2 in sq and str(t['CDR-H3']) in sq:
                    cid, residues = c, rr
                    break
        rec.update(resolved_chain=cid, route=route)
        dup = used.get((t.entry, cid)) if (route == 'fallback_sequence' and residues is not None) else None
        if dup is not None:
            status, why = 'excluded', f'fallback resolved to chain {cid}, already assigned to SAbDab chain {dup}'
        elif residues is None:
            status, why = 'excluded', 'chain not found by author ID or by CDR-H2+H3 sequence'
        else:
            n_rows0 = len(rows_map)
            try:
                status, why = process('chain', f'{t.entry}_{t.Hchain}', t.entry, cid, residues, t.VH, t.cdr2,
                                      t['CDR-H3'], rows_map, rec,
                                      in_a=bool(t.get('in_set_A', True)), in_c=bool(t.get('in_set_C', True)))
            except Exception as e:  # noqa: BLE001  logged exclusion, never a crash
                del rows_map[n_rows0:]
                status, why = 'excluded', f'processing error: {type(e).__name__}: {str(e)[:100]}'
        rec.update(status=status, reason=why)
        if status == 'accepted':
            used[(t.entry, cid)] = t.Hchain
        if status == 'excluded':
            ledger.add(stage='S3', item='chain', entry=t.entry, chain=t.Hchain, set=SETNAME,
                       check='chain_selection', value=why, outcome='excluded', detail=f'route={route}')
        if route == 'fallback_sequence':
            ledger.add(stage='S3', item='chain', entry=t.entry, chain=t.Hchain, set=SETNAME,
                       check='chain_resolution_fallback', value=cid, outcome='note',
                       detail='SAbDab Hchain not an author chain ID; matched by CDR-H2+H3')
        recs.append(rec)
    for label, path in REFERENCES.items():
        residues = read_chain(path, REF_CHAIN)
        rec = {'entry': label, 'Hchain': REF_CHAIN, 'resolved_chain': REF_CHAIN, 'route': 'reference'}
        status, why = ('excluded', 'no chain H') if residues is None else process(
            'reference', label, label, REF_CHAIN, residues, None, None, None, rows_map, rec)
        rec.update(status=status, reason=why)
        recs.append(rec)
    cs = pd.DataFrame(recs)
    cs.to_csv(f'{RUN}/numbering/chain_selection_set{SETNAME}.tsv', sep='\t', index=False)
    pd.DataFrame(rows_map).to_csv(f'{RUN}/numbering/numbering_map_set{SETNAME}.tsv', sep='\t', index=False)
    ledger.write()
    print(cs.groupby(['route', 'status']).size())
    print(cs[cs.status == 'excluded'][['entry', 'Hchain', 'reason']].to_string())
