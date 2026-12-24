# SPEC_spike_bound_pairs step 3: unbound -> bound HCDR2 comparison per (unbound copy x bound copy). Same fit as S4 (ChimeraX `align`, IMGT framework CA, 2 A pruning;
# mobile = bound, reference = unbound, nothing moved by the fit). Includes the two Omi-32 reference pairs (11OU->11OO germline, 11OR->11OL Omi-32).
# Usage: ChimeraX --nogui --exit --script "14_spike_pairs_measure.py <SP dir> <RUN dir> <cfg.json> <STRUCT dir>"   Writes new files in <SP>/measure/ only.
import csv, json, math, os, sys
import numpy as np
from chimerax.core.commands import run
from chimerax.atomic import Atoms
from chimerax.std_commands.align import align
SP, RUN, CFGJ, STRUCT = sys.argv[1:5]
session = session  # noqa: F821
CFG = json.load(open(CFGJ)); FIT = [tuple(x) for x in CFG['fit']['framework_imgt']]; PRUNE = CFG['fit']['prune_cutoff']
OUT = f'{SP}/measure'; os.makedirs(OUT, exist_ok=True)
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))  # noqa: E731
nm = rd(f'{SP}/numbering_map.tsv') + [r for r in rd(f'{RUN}/numbering/numbering_map_setD.tsv') if r['kind'] == 'reference']
groups = {}
for r in nm: groups.setdefault(r['label'], []).append(r)
cs = {r['label']: r for r in rd(f'{SP}/chain_selection.tsv')}
wp = rd(f'{RUN}/numbering/window_positions.tsv'); PERRES = [(int(r['seq']), int(r['imgt_pos']), r['imgt_ins'] or '') for r in wp]
s2p = {s: p for s, p, i in PERRES}; WIN1 = [s2p[k] for k in range(51, 60)]; WIN2 = [s2p[k] for k in range(51, 58 + 1 - 1 + 1)][:8]
K1, K2, KPER = [(p, '') for p in WIN1], [(p, '') for p in WIN2], [(p, i) for s, p, i in PERRES]
ISEQ = {k: s for (s, p, i), k in zip(PERRES, KPER)}
REFS = json.load(open(f'{RUN}/numbering/references.json'))
paths = {}
def path_of(label, entry, side):
    if label in REFS: return REFS[label]
    return f'{STRUCT}/{entry}.cif' if side == 'unbound' else f'{SP}/structures/{entry}.cif'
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
    A = Atoms([mob[k].find_atom('CA') for k in pos]); B = Atoms([ref[k].find_atom('CA') for k in pos])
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
from chimerax.geometry import Place  # noqa: E402
I = Place()
pairs = rd(f'{SP}/pair_table_for_measure.tsv')   # unbound_label, unbound_entry, bound_label, bound_entry, role, group
rows, perres, phis = [], [], []
cache = {}
def prep(label, entry, side):
    if label not in cache:
        mod = model_for(path_of(label, entry, side)); cache[label] = (rec_map(groups[label], mod), mod)
    return cache[label]
for p in pairs:
    try:
        um, _ = prep(p['unbound_label'], p['unbound_entry'], 'unbound'); bm, _ = prep(p['bound_label'], p['bound_entry'], 'bound')
        f = do_fit(bm, um)
        c1u, c1b = xyz(um, K1, ['CA'], I), xyz(bm, K1, ['CA'], f['tf'])
        c1b0 = xyz(bm, K1, ['CA'], f['tf0']); c2u, c2b = xyz(um, K2, ['CA'], I), xyz(bm, K2, ['CA'], f['tf'])
        bbu, bbb = xyz(um, K1, ['N', 'CA', 'C', 'O'], I), xyz(bm, K1, ['N', 'CA', 'C', 'O'], f['tf'])
        r = dict(p, n_pairs=f['n'], n_kept=f['nk'], fit_rmsd_pruned=f['rmsd'], fit_rmsd_unpruned=f['rmsd0'], ca_w1=rmsd(c1b, c1u, K1), ca_w1_unpruned_fit=rmsd(c1b0, c1u, K1),
                 ca_w2=rmsd(c2b, c2u, K2), bb_w1=rmsd(bbb, bbu, K1), n_window_u=len(c1u), n_window_b=len(c1b))
        fu, fb = xyz(um, KPER, ['CA'], I), xyz(bm, KPER, ['CA'], f['tf'])
        for k in KPER:
            perres.append(dict(unbound_label=p['unbound_label'], bound_label=p['bound_label'], seq=ISEQ[k], imgt_pos=k[0], aa_u=um[k].name if k in um else '', aa_b=bm[k].name if k in bm else '',
                               disp_ca=float(np.linalg.norm(fu[k][0] - fb[k][0])) if (k in fu and k in fb) else float('nan')))
        for pos in (56, 63, 66):
            k = (pos, ''); ru, rb = um.get(k), bm.get(k)
            g = lambda x, a: (round(getattr(x, a), 1) if x is not None and getattr(x, a) is not None else float('nan'))  # noqa: E731
            phis.append(dict(unbound_label=p['unbound_label'], bound_label=p['bound_label'], imgt_pos=pos, res_u=ru.name if ru else '', res_b=rb.name if rb else '',
                             phi_u=g(ru, 'phi'), psi_u=g(ru, 'psi'), phi_b=g(rb, 'phi'), psi_b=g(rb, 'psi')))
    except Exception as e:  # noqa: BLE001
        r = dict(p, error=str(e).replace('\n', ' ')[:150])
    rows.append(r)
def dump(name, rr):
    cols = []
    for r in rr:
        for c in r:
            if c not in cols: cols.append(c)
    with open(f'{OUT}/{name}', 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', extrasaction='ignore'); w.writeheader()
        for r in rr: w.writerow({c: (round(v, 3) if isinstance(v, float) else v) for c, v in r.items()})
dump('pairs_raw.tsv', rows); dump('per_residue.tsv', perres); dump('phi_psi.tsv', phis)
print('done', len(rows), 'pairs')
