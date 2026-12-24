# Germline/UCA pairs, step 5 (ChimeraX): unbound -> bound for EVERY CDR. One batch of pairs. Fit exactly as 21_bp_measure / S4 (align, IMGT framework Calpha, 2 A pruning, mobile = bound, ref = unbound):
#  heavy CDRs (H1 IMGT 27-38, H2 56-65, H3 105-117, and the HCDR2 window = IMGT 56-66 positions without insertion code present in both) under the VH-framework fit;
#  light CDRs (L1, L2, L3) under the VL-framework fit; VH-VL orientation change = rotation angle / VL-framework RMSD of the bound VL after the VH fit vs the unbound VL.
# Usage: ChimeraX --nogui --exit --script "28_gl_measure.py <OUT dir> <cfg.json> <batch idx> <batch size>"   Writes <OUT>/measure/batch_NNN/ only.
import csv, math, json, os, sys, time
import numpy as np
from chimerax.core.commands import run
from chimerax.atomic import Atoms
from chimerax.std_commands.align import align
from chimerax.geometry import Place
OUT0, CFGJ, BI, BS = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
session = session  # noqa: F821
CFG = json.load(open(CFGJ)); FIT = [tuple(x) for x in CFG['fit']['framework_imgt']]; PRUNE = CFG['fit']['prune_cutoff']
OUT = f'{OUT0}/measure/batch_{BI:03d}'; os.makedirs(OUT, exist_ok=True); open(f'{OUT}/_started', 'w').write(str(time.time()))
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))  # noqa: E731
pairs = rd(f'{OUT0}/gl_pairs_in.tsv'); pairs.sort(key=lambda r: (r['bound_path'], r['unbound_path'], r['bound_H'], r['unbound_H'])); pairs = pairs[BI * BS:(BI + 1) * BS]
need = set()
for r in pairs:
    for k in ('uH_label', 'uL_label', 'bH_label', 'bL_label'):
        if r[k]: need.add(r[k])
groups = {}
for r in rd(f'{OUT0}/gl_numbering_map.tsv'):
    if r['label'] in need: groups.setdefault(r['label'], []).append(r)
CDRS = {'H1': (27, 38), 'H2': (56, 65), 'H3': (105, 117), 'L1': (27, 38), 'L2': (56, 65), 'L3': (105, 117)}
PERRES = [(24, 40), (50, 68), (103, 119)]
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
    return dict(tf=tf, rmsd=rmsd, n=len(pos), nk=int(np.isin(A.pointers, m.pointers).sum()), pos=pos)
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
    if not ks: return float('nan'), 0
    d = np.concatenate([X[k] - Y[k] for k in ks]); return float(math.sqrt((d ** 2).sum(axis=1).mean())), len(ks)
I = Place(); cache = {}
def prep(label, path):
    if label not in cache: cache[label] = rec_map(groups[label], model_for(path))
    return cache[label]
def keys_in(um, bm, lo, hi, ins_ok=True):
    return sorted(k for k in set(um) & set(bm) if lo <= k[0] <= hi and (ins_ok or k[1] == ''))
rows, cdrs, perres, phis = [], [], [], []
t0 = time.time()
for n, p in enumerate(pairs):
    try:
        uH, bH = prep(p['uH_label'], p['unbound_path']), prep(p['bH_label'], p['bound_path']); fH = do_fit(bH, uH)
        r = dict(p, H_n_fit=fH['n'], H_n_kept=fH['nk'], H_fit_rmsd=fH['rmsd'])
        # HCDR2 window (IMGT 56-66, no insertion codes, present in both) = the 'seq 51-59' window of the main pipeline
        kw = [(q, '') for q in range(56, 67) if (q, '') in uH and (q, '') in bH]
        ca_w, nw = rmsd(xyz(bH, kw, ['CA'], fH['tf']), xyz(uH, kw, ['CA'], I), kw); bb_w, _ = rmsd(xyz(bH, kw, ['N', 'CA', 'C', 'O'], fH['tf']), xyz(uH, kw, ['N', 'CA', 'C', 'O'], I), kw)
        k2 = [(q, '') for q in range(56, 66) if (q, '') in uH and (q, '') in bH]; ca_2, n2 = rmsd(xyz(bH, k2, ['CA'], fH['tf']), xyz(uH, k2, ['CA'], I), k2)
        r.update(H2win_ca=ca_w, H2win_bb=bb_w, H2win_n=nw, H2cdr_ca=ca_2, H2cdr_n=n2)
        fits = {'H': (uH, bH, fH)}
        if p['uL_label'] and p['bL_label']:
            uL, bL = prep(p['uL_label'], p['unbound_path']), prep(p['bL_label'], p['bound_path']); fL = do_fit(bL, uL); fits['L'] = (uL, bL, fL)
            r.update(L_n_fit=fL['n'], L_n_kept=fL['nk'], L_fit_rmsd=fL['rmsd'])
            # VH-VL orientation change: VL framework (bound) after the VH fit vs unbound VL framework; rotation angle between the two fits
            kk = fL['pos']; X, Y = xyz(bL, kk, ['CA'], fH['tf']), xyz(uL, kk, ['CA'], I); r['VL_rmsd_after_VH_fit'], _ = rmsd(X, Y, kk)
            delta = fH['tf'].inverse() * fL['tf']; r['VHVL_rot_deg'] = float(delta.rotation_angle()) if hasattr(delta, 'rotation_angle') else float('nan')
        for c, (lo, hi) in CDRS.items():
            side = c[0]
            if side not in fits: continue
            um, bm, f = fits[side]; ks = keys_in(um, bm, lo, hi)
            ca, nk = rmsd(xyz(bm, ks, ['CA'], f['tf']), xyz(um, ks, ['CA'], I), ks); bb, _ = rmsd(xyz(bm, ks, ['N', 'CA', 'C', 'O'], f['tf']), xyz(um, ks, ['N', 'CA', 'C', 'O'], I), ks)
            cdrs.append(dict(ab=p['ab'], unbound_entry=p['unbound_entry'], bound_entry=p['bound_entry'], bound_H=p['bound_H'], cdr=c, n_res=nk, n_in_u=sum(1 for k in um if lo <= k[0] <= hi), n_in_b=sum(1 for k in bm if lo <= k[0] <= hi), ca=ca, bb=bb))
        for lo, hi in PERRES:
            ks = keys_in(uH, bH, lo, hi); fu, fb = xyz(uH, ks, ['CA'], I), xyz(bH, ks, ['CA'], fH['tf'])
            for k in ks: perres.append(dict(ab=p['ab'], unbound_entry=p['unbound_entry'], bound_entry=p['bound_entry'], bound_H=p['bound_H'], chain='H', imgt_pos=k[0], imgt_ins=k[1], aa_u=uH[k].name, aa_b=bH[k].name, disp_ca=float(np.linalg.norm(fu[k][0] - fb[k][0]))))
        for pos in range(56, 67):
            k = (pos, ''); ru, rb = uH.get(k), bH.get(k); g = lambda x, a: (round(getattr(x, a), 1) if x is not None and getattr(x, a) is not None else float('nan'))  # noqa: E731
            phis.append(dict(ab=p['ab'], unbound_entry=p['unbound_entry'], bound_entry=p['bound_entry'], bound_H=p['bound_H'], imgt_pos=pos, res_u=ru.name if ru else '', res_b=rb.name if rb else '', phi_u=g(ru, 'phi'), psi_u=g(ru, 'psi'), phi_b=g(rb, 'phi'), psi_b=g(rb, 'psi')))
    except Exception as e:  # noqa: BLE001
        r = dict(p, error=str(e).replace('\n', ' ')[:150])
    rows.append(r)
    for pth in (p['unbound_path'], p['bound_path']):
        if last[pth] == n and pth in models:
            run(session, f'close #{models[pth].id_string}'); del models[pth]
def dump(name, rr):
    cols = []
    for r in rr:
        for c in r:
            if c not in cols: cols.append(c)
    with open(f'{OUT}/{name}', 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', extrasaction='ignore'); w.writeheader()
        for r in rr: w.writerow({c: (round(v, 3) if isinstance(v, float) else v) for c, v in r.items()})
dump('pairs_raw.tsv', rows); dump('cdr_raw.tsv', cdrs); dump('per_residue.tsv', perres); dump('phi_psi.tsv', phis); open(f'{OUT}/_done', 'w').write(str(time.time()))
print(f'done batch {BI}: {len(rows)} pairs, errors {sum("error" in r for r in rows)}, {time.time() - t0:.0f}s')
