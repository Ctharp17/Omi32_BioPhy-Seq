# S4: ChimeraX measurements (run headless via 04_run.py). Fit = ChimeraX `align` (iterative 2.0 A pruning),
# cross-check = ChimeraX `matchmaker`. Loop RMSDs are computed from ChimeraX-fitted coordinates (numpy).
# Usage (inside ChimeraX): 04_measure_chimerax.py <frame 11OU|11OL> <set> <run_dir> <config.json> <structures_dir> <batch_idx> <batch_size> <out_root>
# Batched: one fresh process per batch of ~<batch_size> chains (entry-aligned); references are opened once per batch,
# entry models are closed after their last chain. Output: <out_root>/<frame>/batch_<idx>/*.tsv (merged by 04_merge_batches.py).
import csv
import json
import math
import os
import sys
import time
import numpy as np
from chimerax.core.commands import run
from chimerax.atomic import Atoms, Residues
from chimerax.std_commands.align import align
from chimerax.geometry import Place

frame, SET, RUN, CFGJ, STRUCT = sys.argv[1:6]
BATCH, BSIZE, OUTROOT = int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
sys.path.insert(0, os.path.dirname(os.path.abspath(sys.argv[0])) if sys.argv[0] else '.')
CFG = json.load(open(CFGJ))
FIT = [tuple(x) for x in CFG['fit']['framework_imgt']]
PRUNE = CFG['fit']['prune_cutoff']
ANCH = [int(k) for k in CFG['numbering_qc']['anchors']]
REFS = json.load(open(f'{RUN}/numbering/references.json'))   # label -> file
FRAME_LABEL = {'11OU': 'germline_unbound', '11OL': 'Omi32_BA4'}[frame]
session = session  # noqa: F821
OUT = f'{OUTROOT}/{frame}/batch_{BATCH:03d}'
os.makedirs(OUT, exist_ok=True)
open(f'{OUT}/_started', 'w').write(str(time.time()))


def read_tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter='\t'))


nm = read_tsv(f'{RUN}/numbering/numbering_map_set{SET}.tsv')
sel = {(r['entry'], r['Hchain']): r for r in read_tsv(f'{RUN}/numbering/chain_selection_set{SET}.tsv')}
from batching import numbering_qc_path  # noqa: E402
nqc = {r['label']: r for r in read_tsv(numbering_qc_path(RUN, SET))}
tab = {(r['entry'], r['Hchain']): r for r in read_tsv(f'{RUN}/sets/set{SET}_per_chain.tsv')}
wp = read_tsv(f'{RUN}/numbering/window_positions.tsv')
PERRES = [(int(r['seq']), int(r['imgt_pos']), r['imgt_ins'] or '') for r in wp]
w1lo, w1hi = CFG['fit']['window_main']
w2lo, w2hi = CFG['fit']['window_secondary']
seq2pos = {s: p for s, p, i in PERRES}
WIN1 = [seq2pos[k] for k in range(51, 60)]
WIN2 = [seq2pos[k] for k in range(51, 59)]
WINRES = [(p, '') for p in WIN1]

# group numbering rows per (kind, label)
groups = {}
for r in nm:
    groups.setdefault((r['kind'], r['label']), []).append(r)


def keep_chain(kind, label):
    if nqc.get(label, {}).get('numbering_status') == 'fail':
        return False
    return True


models = {}


def model_for(path):
    if path not in models:
        models[path] = run(session, f'open {path}')[0]
    return models[path]


def rec_map(rows, model):
    """(imgt_pos, imgt_ins) -> residue (CA present) for a chain's numbered rows."""
    chain = rows[0]['chain']
    byk = {}
    for res in model.residues:
        if res.chain_id == chain and res.find_atom('CA') is not None:
            byk[(res.number, res.insertion_code.strip())] = res
    out = {}
    for r in rows:
        res = byk.get((int(r['auth_num']), r['auth_ins']))
        if res is not None and res.name == r['resname']:
            out[(int(r['imgt_pos']), r['imgt_ins'])] = res
    return out


def in_fit(p):
    return any(lo <= p <= hi for lo, hi in FIT)


def fit_atoms(mob, ref):
    pos = sorted(k for k in mob if k in ref and k[1] == '' and in_fit(k[0]))
    A = Atoms([mob[k].find_atom('CA') for k in pos])
    B = Atoms([ref[k].find_atom('CA') for k in pos])
    return pos, A, B


def do_fit(mob, ref):
    pos, A, B = fit_atoms(mob, ref)
    m, mt, rmsd, full, tf = align(session, A, B, move='nothing', cutoff_distance=PRUNE, log_info=False)
    m0, mt0, rmsd0, full0, tf0 = align(session, A, B, move='nothing', log_info=False)
    kept = np.isin(A.pointers, m.pointers)
    d = np.linalg.norm(tf * A.scene_coords - B.scene_coords, axis=1)
    return {'pos': pos, 'tf': tf, 'tf0': tf0, 'rmsd': rmsd, 'rmsd_all': full, 'rmsd_unpruned': rmsd0,
            'kept': kept, 'dist': d, 'n': len(pos), 'n_kept': int(kept.sum())}


def xyz(res_map, keys, atoms, tf):
    out = {}
    for k in keys:
        r = res_map.get(k)
        if r is None:
            continue
        a = [r.find_atom(n) for n in atoms]
        if any(x is None for x in a):
            continue
        out[k] = np.array([tf * x.scene_coord for x in a])   # (natoms, 3)
    return out


def rmsd_between(X, Y, keys):
    ks = [k for k in keys if k in X and k in Y]
    if not ks:
        return float('nan'), 0
    d = np.concatenate([(X[k] - Y[k]) for k in ks])
    return float(math.sqrt((d ** 2).sum(axis=1).mean())), len(ks)


CA, BB = ['CA'], ['N', 'CA', 'C', 'O']
K1 = [(p, '') for p in WIN1]
K2 = [(p, '') for p in WIN2]
KPER = [(p, i) for s, p, i in PERRES]

# ---- references: fit all six into the frame
ref_info = {}
for label, path in REFS.items():
    rows = groups[('reference', label)]
    mod = model_for(path)
    ref_info[label] = {'rows': rows, 'map': rec_map(rows, mod), 'model': mod}
fr = ref_info[FRAME_LABEL]
t0 = time.time()
for label, ri in ref_info.items():
    ri['fit'] = do_fit(ri['map'], fr['map'])
    ri['ca1'] = xyz(ri['map'], K1, CA, ri['fit']['tf'])
    ri['ca1_u'] = xyz(ri['map'], K1, CA, ri['fit']['tf0'])
    ri['ca2'] = xyz(ri['map'], K2, CA, ri['fit']['tf'])
    ri['bb1'] = xyz(ri['map'], K1, BB, ri['fit']['tf'])
assert fr['fit']['rmsd'] < 1e-6, 'frame self-fit RMSD != 0'


def vh_trim(model, rows, tag):
    """Copy of the model holding only the numbered H-domain residues of the chain (for matchmaker)."""
    mid = 900 + tag
    run(session, f'combine #{model.id_string} modelId {mid} name vhcopy')
    cp = [m for m in session.models.list() if m.id_string == str(mid)][0]
    keep = {(r['chain'], int(r['auth_num']), r['auth_ins']) for r in rows}
    for res in list(cp.residues):
        if (res.chain_id, res.number, res.insertion_code.strip()) not in keep:
            cp.delete_residue(res)
    return cp


def mm_check(model, rows, cmap, tag):
    """matchmaker VH-domain cross-check; returns dict. The copy is moved into the frame by matchmaker."""
    out = {}
    try:
        cp = vh_trim(model, rows, tag)
        chain = rows[0]['chain']
        run(session, f'matchmaker #{cp.id_string} to #{REFTRIM.id_string} cutoffDistance {PRUNE} pairing bb')
        # parse matchmaker's own report from the copy's moved coordinates
        byk = {(r.number, r.insertion_code.strip()): r for r in cp.residues}
        cm = {}
        for r in rows:
            res = byk.get((int(r['auth_num']), r['auth_ins']))
            if res is not None:
                cm[(int(r['imgt_pos']), r['imgt_ins'])] = res
        X = xyz(cm, K1, CA, Place())
        out['mm_ca_w1_to_frame'] = rmsd_between(X, fr['ca1'], K1)[0]
        run(session, f'close #{cp.id_string}')
    except Exception as e:  # noqa: BLE001
        out['mm_error'] = str(e).replace('\n', ' ')[:150]
        try:
            run(session, f'close #{900 + tag}')
        except Exception:  # noqa: BLE001
            pass
    return out


# trimmed frame reference for matchmaker
REFTRIM = vh_trim(fr['model'], fr['rows'], 0)

# ---- measure
percol, fitpos, perres, phipsi = [], [], [], []
wincoords = {}


def measure(kind, label, entry, chain, rows, model, tag):
    cmap = rec_map(rows, model)
    f = do_fit(cmap, fr['map'])
    r = {'frame': frame, 'kind': kind, 'label': label, 'entry': entry, 'chain': chain,
         'n_pairs': f['n'], 'n_kept': f['n_kept'], 'rmsd_pruned': f['rmsd'], 'rmsd_allpairs_pruned_fit': f['rmsd_all'],
         'rmsd_unpruned_fit': f['rmsd_unpruned']}
    pos_index = {k: i for i, k in enumerate(f['pos'])}
    for a in ANCH:
        i = pos_index.get((a, ''))
        r[f'anchor_{a}_dist'] = float(f['dist'][i]) if i is not None else float('nan')
    for k, kept, d in zip(f['pos'], f['kept'], f['dist']):
        fitpos.append({'frame': frame, 'label': label, 'imgt_pos': k[0], 'kept': int(kept), 'dist_after_fit': round(float(d), 3)})
    ca1 = xyz(cmap, K1, CA, f['tf'])
    ca1u = xyz(cmap, K1, CA, f['tf0'])
    ca2 = xyz(cmap, K2, CA, f['tf'])
    bb1 = xyz(cmap, K1, BB, f['tf'])
    r['n_window_present'] = len(ca1)
    r['window_missing'] = ','.join(str(k[0]) for k in K1 if k not in cmap)
    for rl, ri in ref_info.items():
        r[f'ca_w1_{rl}'], _ = rmsd_between(ca1, ri['ca1'], K1)
        r[f'ca_w2_{rl}'], _ = rmsd_between(ca2, ri['ca2'], K2)
        r[f'bb_w1_{rl}'], _ = rmsd_between(bb1, ri['bb1'], K1)
        r[f'ca_w1_unpruned_{rl}'], _ = rmsd_between(ca1u, ri['ca1_u'], K1)
    wincoords[(label, frame)] = ca1
    fca = xyz(cmap, KPER, CA, f['tf'])
    for (s, p, i), k in zip(PERRES, KPER):
        d = float(np.linalg.norm(fca[k][0] - fr['perca'][k][0])) if (k in fca and k in fr['perca']) else float('nan')
        perres.append({'frame': frame, 'kind': kind, 'label': label, 'entry': entry, 'chain': chain, 'seq': s,
                       'imgt_pos': p, 'aa': (cmap[k].name if k in cmap else ''), 'disp_ca_to_frame_ref': d})
    for k in K1:
        res = cmap.get(k)
        phipsi.append({'frame': frame, 'kind': kind, 'label': label, 'entry': entry, 'chain': chain, 'imgt_pos': k[0],
                       'resname': res.name if res else '', 'phi': '' if res is None or res.phi is None else round(res.phi, 1),
                       'psi': '' if res is None or res.psi is None else round(res.psi, 1)})
    if kind == 'chain':
        r.update(mm_check(model, rows, cmap, tag))
    return r


fr['perca'] = xyz(fr['map'], KPER, CA, fr['fit']['tf'])
tag = 1
t0 = time.time()
if BATCH == 0:
    for label, ri in ref_info.items():
        percol.append(measure('reference', label, label, 'H', ri['rows'], ri['model'], tag))
        tag += 1
from batching import batches  # noqa: E402
my = batches(RUN, SET, BSIZE)[BATCH]
for i, (entry, label) in enumerate(my):
    rows = groups[('chain', label)]
    chain = rows[0]['chain']
    hc = [h for (e, h), s_ in sel.items() if e == entry and s_['resolved_chain'] == chain]
    tc = time.time()
    try:
        mod = model_for(f'{STRUCT}/{entry}.cif')
        row = measure('chain', label, entry, chain, rows, mod, tag)
    except Exception as e:  # noqa: BLE001  one bad chain must not kill the batch
        row = {'frame': frame, 'kind': 'chain', 'label': label, 'entry': entry, 'chain': chain,
               'measure_error': str(e).replace('\n', ' ')[:150]}
    row['sabdab_hchain'] = hc[0] if hc else ''
    row['VH'] = tab[(entry, row['sabdab_hchain'])]['VH'] if hc else ''
    row['seconds'] = round(time.time() - tc, 2)
    row['batch'] = BATCH
    row['batch_pos'] = i
    percol.append(row)
    tag = tag % 50 + 1
    if i + 1 == len(my) or my[i + 1][0] != entry:      # last chain of this entry in the batch: free its model
        for pth in [f'{STRUCT}/{entry}.cif']:
            if pth in models:
                try:
                    run(session, f'close #{models[pth].id_string}')
                except Exception:  # noqa: BLE001
                    pass
                del models[pth]
    if (i + 1) % 10 == 0:
        print(f'[{frame} b{BATCH}] {i + 1}/{len(my)} chains, {time.time() - t0:.0f}s', flush=True)

# copy-to-copy spread: max pairwise window CA RMSD among accepted chains of the same entry with identical VH
by = {}
for r in percol:
    if r['kind'] == 'chain' and 'measure_error' not in r:
        by.setdefault((r['entry'], r['VH']), []).append(r['label'])
spread = {}
for (e, vh), labs in by.items():
    for l in labs:
        m = 0.0
        for o in labs:
            if o != l:
                v, _ = rmsd_between(wincoords[(l, frame)], wincoords[(o, frame)], K1)
                if not math.isnan(v):
                    m = max(m, v)
        spread[l] = (len(labs), m if len(labs) > 1 else float('nan'))
for r in percol:
    if r['kind'] == 'chain' and 'measure_error' not in r:
        r['n_copies_same_vh'], r['copy_spread_ca_w1'] = spread[r['label']]


def dump(name, rows):
    cols = []
    for r in rows:
        for c in r:
            if c not in cols:
                cols.append(c)
    with open(f'{OUT}/{name}', 'w') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({c: (round(v, 4) if isinstance(v, float) else v) for c, v in r.items()})


dump('per_chain_raw.tsv', percol)
dump('fit_positions.tsv', fitpos)
dump('per_residue.tsv', perres)
dump('phi_psi.tsv', phipsi)
# window C-alpha coordinates in the frame (for pairwise loop RMSD / clustering)
dump('window_ca.tsv', [{'frame': fm, 'label': lb, 'imgt_pos': k[0], 'x': float(v[0][0]), 'y': float(v[0][1]), 'z': float(v[0][2])}
                       for (lb, fm), d_ in wincoords.items() for k, v in d_.items()])
open(f'{OUT}/_done', 'w').write(str(time.time()))
print(f'done {frame} batch {BATCH}: {len(percol)} rows, {time.time() - t0:.0f}s')
