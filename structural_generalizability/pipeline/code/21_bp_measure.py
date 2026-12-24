# Broader unbound->bound pairs, step 3 (ChimeraX): one batch of pairs. Same fit as S4/14_spike_pairs_measure (align, IMGT framework CA, 2 A pruning; mobile = bound, ref = unbound).
# Usage: ChimeraX --nogui --exit --script "21_bp_measure.py <BP dir> <RUN dir> <cfg.json> <batch idx> <batch size>"      Writes <BP>/measure/batch_NNN/ only; models closed after last use.
import csv, math, json, os, sys, time
import numpy as np
from chimerax.core.commands import run
from chimerax.atomic import Atoms
from chimerax.std_commands.align import align
from chimerax.geometry import Place
BP, RUN, CFGJ, BI, BS = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
session = session  # noqa: F821
CFG = json.load(open(CFGJ)); FIT = [tuple(x) for x in CFG['fit']['framework_imgt']]; PRUNE = CFG['fit']['prune_cutoff']
OUT = f'{BP}/measure/batch_{BI:03d}'; os.makedirs(OUT, exist_ok=True); open(f'{OUT}/_started', 'w').write(str(time.time()))
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))  # noqa: E731
pairs = rd(f'{BP}/pair_table.tsv'); pairs.sort(key=lambda r: (r['bound_entry'], r['unbound_entry'], r['bound_label'], r['unbound_label'])); pairs = pairs[BI * BS:(BI + 1) * BS]
need = {r['unbound_label'] for r in pairs} | {r['bound_label'] for r in pairs}
groups = {}
for r in rd(f'{BP}/numbering_map_pairs.tsv'):
    if r['label'] in need: groups.setdefault(r['label'], []).append(r)
wp = rd(f'{RUN}/numbering/window_positions.tsv'); PERRES = [(int(r['seq']), int(r['imgt_pos']), r['imgt_ins'] or '') for r in wp]
s2p = {s: p for s, p, i in PERRES}; K1 = [(s2p[k], '') for k in range(51, 60)]; K2 = [(s2p[k], '') for k in range(51, 59)]; KPER = [(p, i) for s, p, i in PERRES]; ISEQ = {(p, i): s for s, p, i in PERRES}
paths = {}
for r in pairs: paths[r['unbound_path']] = None; paths[r['bound_path']] = None
last = {}
for i, r in enumerate(pairs): last[r['unbound_path']] = i; last[r['bound_path']] = i
models = {}
def model_for(p):
    if p not in models: models[p] = run(session, f'open {p}')[0]
    return models[p]
def rec_map(rows, model):
    chain = rows[0]['chain']; byk = {}
    for res in model.residues:
        if res.chain_id == chain and res.find_atom('CA') is not None: byk[(res.number, res.insertion_code.strip())] = res
    out = {}
    for r in rows:
        res = byk.get((int(r['auth_num']), (r['auth_ins'] or '').strip()))
        if res is not None and res.name == r['resname']: out[(int(r['imgt_pos']), r['imgt_ins'] or '')] = res
    return out
def do_fit(mob, ref):
    pos = sorted(k for k in mob if k in ref and k[1] == '' and any(lo <= k[0] <= hi for lo, hi in FIT))
    A, B = Atoms([mob[k].find_atom('CA') for k in pos]), Atoms([ref[k].find_atom('CA') for k in pos])
    m, mt, rmsd, full, tf = align(session, A, B, move='nothing', cutoff_distance=PRUNE, log_info=False)
    m0, mt0, rmsd0, full0, tf0 = align(session, A, B, move='nothing', log_info=False)
    return dict(tf=tf, tf0=tf0, rmsd=rmsd, rmsd0=rmsd0, n=len(pos), nk=int(np.isin(A.pointers, m.pointers).sum()))
def xyz(cm, keys, atoms, tf):
    out = {}
    for k in keys:
        r = cm.get(k)
        if r is None: continue
        a = [r.find_atom(n) for n in atoms]
        if any(x is None for x in a): continue
        out[k] = np.array([tf * x.scene_coord for x in a])
    return out
def rmsd(X, Y, keys):
    ks = [k for k in keys if k in X and k in Y]
    if not ks: return float('nan')
    d = np.concatenate([X[k] - Y[k] for k in ks]); return float(math.sqrt((d ** 2).sum(axis=1).mean()))
I = Place(); cache = {}; rows, perres, phis = [], [], []
def prep(label, path):
    if label not in cache: cache[label] = rec_map(groups[label], model_for(path))
    return cache[label]
t0 = time.time()
for n, p in enumerate(pairs):
    try:
        um, bm = prep(p['unbound_label'], p['unbound_path']), prep(p['bound_label'], p['bound_path']); f = do_fit(bm, um)
        c1u, c1b = xyz(um, K1, ['CA'], I), xyz(bm, K1, ['CA'], f['tf']); c1b0 = xyz(bm, K1, ['CA'], f['tf0']); c2u, c2b = xyz(um, K2, ['CA'], I), xyz(bm, K2, ['CA'], f['tf'])
        bbu, bbb = xyz(um, K1, ['N', 'CA', 'C', 'O'], I), xyz(bm, K1, ['N', 'CA', 'C', 'O'], f['tf'])
        r = dict(p, n_pairs=f['n'], n_kept=f['nk'], fit_rmsd_pruned=f['rmsd'], fit_rmsd_unpruned=f['rmsd0'], ca_w1=rmsd(c1b, c1u, K1), ca_w1_unpruned_fit=rmsd(c1b0, c1u, K1), ca_w2=rmsd(c2b, c2u, K2), bb_w1=rmsd(bbb, bbu, K1), n_window_u=len(c1u), n_window_b=len(c1b))
        fu, fb = xyz(um, KPER, ['CA'], I), xyz(bm, KPER, ['CA'], f['tf'])
        for k in KPER:
            perres.append(dict(unbound_label=p['unbound_label'], bound_label=p['bound_label'], seq=ISEQ[k], imgt_pos=k[0], aa_u=um[k].name if k in um else '', aa_b=bm[k].name if k in bm else '',
                               disp_ca=float(np.linalg.norm(fu[k][0] - fb[k][0])) if (k in fu and k in fb) else float('nan')))
        for pos in (56, 63, 66):
            k = (pos, ''); ru, rb = um.get(k), bm.get(k); g = lambda x, a: (round(getattr(x, a), 1) if x is not None and getattr(x, a) is not None else float('nan'))  # noqa: E731
            phis.append(dict(unbound_label=p['unbound_label'], bound_label=p['bound_label'], imgt_pos=pos, res_u=ru.name if ru else '', res_b=rb.name if rb else '', phi_u=g(ru, 'phi'), psi_u=g(ru, 'psi'), phi_b=g(rb, 'phi'), psi_b=g(rb, 'psi')))
    except Exception as e:  # noqa: BLE001
        r = dict(p, error=str(e).replace('\n', ' ')[:150])
    rows.append(r)
    for pth in (p['unbound_path'], p['bound_path']):
        if last[pth] == n and pth in models:
            run(session, f'close #{models[pth].id_string}'); del models[pth]
            for l in [l for l in cache if True]: pass
def dump(name, rr):
    cols = []
    for r in rr:
        for c in r:
            if c not in cols: cols.append(c)
    with open(f'{OUT}/{name}', 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', extrasaction='ignore'); w.writeheader()
        for r in rr: w.writerow({c: (round(v, 3) if isinstance(v, float) else v) for c, v in r.items()})
dump('pairs_raw.tsv', rows); dump('per_residue.tsv', perres); dump('phi_psi.tsv', phis); open(f'{OUT}/_done', 'w').write(str(time.time()))
print(f'done batch {BI}: {len(rows)} pairs, errors {sum("error" in r for r in rows)}, {time.time() - t0:.0f}s')
