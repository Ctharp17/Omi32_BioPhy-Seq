# Germline/UCA lineages, cross-structure distances, step 2 (ChimeraX): fit B (mobile) onto A (reference) on the VH-framework CA (IMGT 1-26/39-53/68-104, 2 A pruning; light CDRs: VL framework), then CA RMSD per CDR.
# CDRs are compared only where the SAbDab CDR lengths of the two chains are equal (length mismatches are logged, never aligned). HCDR2 window = IMGT 56-66 residues without insertion code present in both.
# Usage: ChimeraX --nogui --exit --script "35_gl_cross_measure.py <OUT dir> <cfg.json>"     Reads cross/cross_pairs_in.tsv + gl_numbering_map.tsv; writes <SG>/published/cross_raw.tsv
import csv, json, math, os, sys
import numpy as np
from chimerax.core.commands import run
from chimerax.atomic import Atoms
from chimerax.std_commands.align import align
from chimerax.geometry import Place
OUT0, CFGJ = sys.argv[1], sys.argv[2]; session = session  # noqa: F821
PUB = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'published'))   # <SG>/published/ (this file lives in pipeline/code/)
CFG = json.load(open(CFGJ)); FIT = [tuple(x) for x in CFG['fit']['framework_imgt']]; PRUNE = CFG['fit']['prune_cutoff']
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))  # noqa: E731
pairs = rd(f'{OUT0}/cross/cross_pairs_in.tsv'); groups = {}
for r in rd(f'{OUT0}/gl_numbering_map.tsv'): groups.setdefault(r['label'], []).append(r)
CDRS = {'H1': (27, 38), 'H2': (56, 65), 'H3': (105, 117), 'L1': (27, 38), 'L2': (56, 65), 'L3': (105, 117)}
models, cache = {}, {}
def model_for(p):
    if p not in models: models[p] = run(session, f'open {p}')[0]
    return models[p]
def rec_map(rows, model):
    chain = rows[0]['chain']; byk = {(res.number, res.insertion_code.strip()): res for res in model.residues if res.chain_id == chain and res.find_atom('CA') is not None}; out = {}
    for r in rows:
        res = byk.get((int(r['auth_num']), (r['auth_ins'] or '').strip()))
        if res is not None and res.name == r['resname']: out[(int(r['imgt_pos']), r['imgt_ins'] or '')] = res
    return out
def prep(label, path):
    if label not in cache: cache[label] = rec_map(groups[label], model_for(path))
    return cache[label]
def do_fit(mob, ref):
    pos = sorted(k for k in mob if k in ref and k[1] == '' and any(lo <= k[0] <= hi for lo, hi in FIT))
    A, B = Atoms([mob[k].find_atom('CA') for k in pos]), Atoms([ref[k].find_atom('CA') for k in pos])
    m, mt, rmsd, full, tf = align(session, A, B, move='nothing', cutoff_distance=PRUNE, log_info=False)
    return dict(tf=tf, rmsd=rmsd, n=len(pos), nk=int(np.isin(A.pointers, m.pointers).sum()))
def xyz(cm, keys, tf):
    out = {}
    for k in keys:
        r = cm.get(k); a = r.find_atom('CA') if r is not None else None
        if a is not None: out[k] = np.array(tf * a.scene_coord)
    return out
def rmsd(X, Y, keys):
    ks = [k for k in keys if k in X and k in Y]
    return (float(math.sqrt(sum(((X[k] - Y[k]) ** 2).sum() for k in ks) / len(ks))), len(ks)) if ks else (float('nan'), 0)
I = Place(); rows = []
for p in pairs:
    base = {k: p[k] for k in ('lineage', 'germline_ab', 'mature_ab', 'comp', 'A_entry', 'A_copy', 'B_entry', 'B_copy', 'partner_differs')}
    try:
        hA, hB = prep(p['A_H'], p['A_path']), prep(p['B_H'], p['B_path']); fH = do_fit(hB, hA); fits = {'H': (hA, hB, fH)}
        base.update(H_fit_rmsd=fH['rmsd'], H_n_fit=fH['n'], H_n_kept=fH['nk'])
        if p['A_L'] and p['B_L'] and p['A_L'] != '' and p['B_L'] != '':
            lA, lB = prep(p['A_L'], p['A_path']), prep(p['B_L'], p['B_path']); fL = do_fit(lB, lA); fits['L'] = (lA, lB, fL); base.update(L_fit_rmsd=fL['rmsd'], L_n_fit=fL['n'], L_n_kept=fL['nk'])
        for c, (lo, hi) in CDRS.items():
            r = dict(base, cdr=c, lenA=p[f'lenA_{c}'], lenB=p[f'lenB_{c}'])
            if c[0] not in fits: r['status'] = 'no_light_chain_fit'
            elif p[f'lenA_{c}'] != p[f'lenB_{c}']: r['status'] = 'length_mismatch'
            else:
                um, bm, f = fits[c[0]]; ks = sorted(k for k in set(um) & set(bm) if lo <= k[0] <= hi); r['ca'], r['n_res'] = rmsd(xyz(bm, ks, f['tf']), xyz(um, ks, I), ks); r['status'] = 'ok'
                if c == 'H2':
                    kw = [(q, '') for q in range(56, 67) if (q, '') in um and (q, '') in bm]; w, nw = rmsd(xyz(bm, kw, f['tf']), xyz(um, kw, I), kw)
                    rows.append(dict(base, cdr='H2win', lenA=p['lenA_H2'], lenB=p['lenB_H2'], ca=w, n_res=nw, status='ok'))
            rows.append(r)
    except Exception as e:  # noqa: BLE001
        rows.append(dict(base, cdr='ALL', status='error: ' + str(e)[:100]))
cols = []
for r in rows:
    for c in r:
        if c not in cols: cols.append(c)
with open(f'{PUB}/cross_raw.tsv', 'w') as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', extrasaction='ignore'); w.writeheader()
    for r in rows: w.writerow({c: (round(v, 3) if isinstance(v, float) else v) for c, v in r.items()})
print('done', len(rows), 'rows;', sum('error' in str(r.get('status')) for r in rows), 'errors')
