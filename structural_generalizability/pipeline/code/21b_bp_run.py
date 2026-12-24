# Launcher for 21_bp_measure.py: independent ChimeraX processes (default 4 parallel), resumable (_done markers), own logs. Usage: python 21b_bp_run.py [--size 60] [--procs 4]
import argparse, json, os, subprocess, time, yaml
import pandas as pd
from hcdr2_common import RUN, HERE
ap = argparse.ArgumentParser(); ap.add_argument('--size', type=int, default=60); ap.add_argument('--procs', type=int, default=4); a = ap.parse_args()
BP = f'{RUN}/results/bound_pairs'; CX = '/Applications/ChimeraX-1.12.app/Contents/bin/ChimeraX'
json.dump(yaml.safe_load(open(f'{HERE}/qc_config.yaml')), open(f'{BP}/qc_config_bp.json', 'w'))
n = len(pd.read_csv(f'{BP}/pair_table.tsv', sep='\t')); nb = (n + a.size - 1) // a.size; todo = [i for i in range(nb) if not os.path.exists(f'{BP}/measure/batch_{i:03d}/_done')]
print(f'{n} pairs, {nb} batches, {len(todo)} to run, {a.procs} parallel', flush=True); run = {}; t0 = time.time(); failed = []
while todo or run:
    for i, p in list(run.items()):
        if p.poll() is not None:
            ok = os.path.exists(f'{BP}/measure/batch_{i:03d}/_done'); print(f'{time.strftime("%H:%M:%S")} batch {i} rc={p.returncode} done={ok}', flush=True)
            if not ok: failed.append(i)
            del run[i]
    while todo and len(run) < a.procs:
        i = todo.pop(0); os.makedirs(f'{BP}/measure/batch_{i:03d}', exist_ok=True)
        run[i] = subprocess.Popen([CX, '--nogui', '--exit', '--script', f'{HERE}/21_bp_measure.py {BP} {RUN} {BP}/qc_config_bp.json {i} {a.size}'], stdout=open(f'{BP}/logs/s21_b{i:03d}.log', 'w'), stderr=subprocess.STDOUT)
    time.sleep(3)
print(f'finished {time.time() - t0:.0f}s failed {failed}')
