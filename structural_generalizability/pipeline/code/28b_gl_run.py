# Germline/UCA pairs, step 5 launcher: builds gl_pairs_in.tsv from gl_pair_table (+ validation pairs) and the numbered chains of 27_, then runs 28_gl_measure.py in parallel ChimeraX batches
# (resumable, _done markers). Usage: python 28b_gl_run.py [--size 60] [--procs 4] [--prep-only]
import argparse, json, os, subprocess, time, yaml
import pandas as pd
from hcdr2_common import RUN, HERE, STRUCT, SENS
ap = argparse.ArgumentParser(); ap.add_argument('--size', type=int, default=60); ap.add_argument('--procs', type=int, default=4); ap.add_argument('--prep-only', action='store_true'); a = ap.parse_args()
OUT = f'{RUN}/results/germline_pairs'; CX = '/Applications/ChimeraX-1.12.app/Contents/bin/ChimeraX'
def path_of(e):
    for d in (f'{OUT}/structures', f'{RUN}/results/bound_pairs/structures', f'{RUN}/spike_pairs/structures', STRUCT):
        if os.path.exists(f'{d}/{e}.cif'): return f'{d}/{e}.cif'
P = pd.read_csv(f'{OUT}/gl_pair_table.tsv', sep='\t', dtype=str, keep_default_na=False)
if os.path.exists(f'{SENS}/germline_pairs/gl_validation_pairs.tsv'): P = pd.concat([P, pd.read_csv(f'{SENS}/germline_pairs/gl_validation_pairs.tsv', sep='\t', dtype=str, keep_default_na=False)], ignore_index=True)
cs = pd.read_csv(f'{OUT}/gl_chain_selection.tsv', sep='\t', dtype=str, keep_default_na=False).set_index(['entry', 'H', 'L'])
rows = []
for r in P.to_dict('records'):
    try: u, b = cs.loc[(r['unbound_entry'], r['unbound_H'], r['unbound_L'])], cs.loc[(r['bound_entry'], r['bound_H'], r['bound_L'])]
    except KeyError: continue
    if u.usable_H != 'True' or b.usable_H != 'True': continue
    both_l = u.usable_L == 'True' and b.usable_L == 'True'
    rows.append(dict(r, uH_label=u.H_label, bH_label=b.H_label, uL_label=u.L_label if both_l else '', bL_label=b.L_label if both_l else '', unbound_path=path_of(r['unbound_entry']), bound_path=path_of(r['bound_entry'])))
pd.DataFrame(rows).to_csv(f'{OUT}/gl_pairs_in.tsv', sep='\t', index=False)
json.dump(yaml.safe_load(open(f'{HERE}/qc_config.yaml')), open(f'{OUT}/qc_config_gl.json', 'w'))
n = len(rows); print(f'{n} of {len(P)} pairs measurable', flush=True)
if a.prep_only: raise SystemExit
nb = (n + a.size - 1) // a.size; todo = [i for i in range(nb) if not os.path.exists(f'{OUT}/measure/batch_{i:03d}/_done')]; os.makedirs(f'{OUT}/logs', exist_ok=True)
print(f'{nb} batches, {len(todo)} to run', flush=True); run = {}; t0 = time.time(); failed = []
while todo or run:
    for i, p in list(run.items()):
        if p.poll() is not None:
            ok = os.path.exists(f'{OUT}/measure/batch_{i:03d}/_done'); print(f'{time.strftime("%H:%M:%S")} batch {i} rc={p.returncode} done={ok}', flush=True)
            if not ok: failed.append(i)
            del run[i]
    while todo and len(run) < a.procs:
        i = todo.pop(0); os.makedirs(f'{OUT}/measure/batch_{i:03d}', exist_ok=True)
        run[i] = subprocess.Popen([CX, '--nogui', '--exit', '--script', f'{HERE}/28_gl_measure.py {OUT} {OUT}/qc_config_gl.json {i} {a.size}'], stdout=open(f'{OUT}/logs/s28_b{i:03d}.log', 'w'), stderr=subprocess.STDOUT)
    time.sleep(3)
print(f'finished {time.time() - t0:.0f}s failed {failed}')
