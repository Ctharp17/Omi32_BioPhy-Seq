# Batched launcher for S4: one fresh ChimeraX process per batch (entry-aligned, ~S4_BATCH_SIZE chains), frames in
# parallel, resumable (batches with a _done marker are skipped). Usage:
#   python 04_run.py <set> [--size N] [--out ROOT] [--max-batches K] [--frames 11OU 11OL]
import argparse
import json
import subprocess
import sys
import time
from hcdr2_common import CFG, RUN, STRUCT, HERE, REFERENCES, resdir
from batching import batches

ap = argparse.ArgumentParser()
ap.add_argument('set')
ap.add_argument('--size', type=int, default=50)
ap.add_argument('--out', default=None)
ap.add_argument('--max-batches', type=int, default=None)
ap.add_argument('--frames', nargs='+', default=['11OU', '11OL'])
a = ap.parse_args()
OUT = a.out or resdir(a.set)
CX = '/Applications/ChimeraX-1.12.app/Contents/bin/ChimeraX'
json.dump(CFG, open(f'{RUN}/qc_config.json', 'w'), indent=1)
json.dump(REFERENCES, open(f'{RUN}/numbering/references.json', 'w'), indent=1)
nb = len(batches(RUN, a.set, a.size))
todo = list(range(nb if a.max_batches is None else min(nb, a.max_batches)))
print(f'set {a.set}: {nb} batches of ~{a.size}; running {len(todo)} per frame; frames {a.frames}', flush=True)
import os  # noqa: E402
state = {fr: {'i': 0, 'p': None, 't': None} for fr in a.frames}
t_start = time.time()


def launch(fr, i):
    d = f'{OUT}/{fr}/batch_{i:03d}'
    os.makedirs(d, exist_ok=True)
    cmd = [CX, '--nogui', '--exit', '--script',
           f'{HERE}/04_measure_chimerax.py {fr} {a.set} {RUN} {RUN}/qc_config.json {STRUCT} {i} {a.size} {OUT}']
    return subprocess.Popen(cmd, stdout=open(f'{RUN}/logs/s4_{a.set}_{fr}_b{i:03d}.log', 'w'), stderr=subprocess.STDOUT)


failed = []
while any(state[f]['i'] < len(todo) or state[f]['p'] for f in a.frames):
    for fr in a.frames:
        st = state[fr]
        if st['p'] is not None and st['p'].poll() is not None:
            i = todo[st['i'] - 1]
            ok = os.path.exists(f'{OUT}/{fr}/batch_{i:03d}/_done')
            print(f'{time.strftime("%H:%M:%S")} {fr} batch {i} rc={st["p"].returncode} done={ok} {time.time() - st["t"]:.0f}s', flush=True)
            if not ok:
                failed.append((fr, i))
            st['p'] = None
        if st['p'] is None and st['i'] < len(todo):
            i = todo[st['i']]
            st['i'] += 1
            if os.path.exists(f'{OUT}/{fr}/batch_{i:03d}/_done'):
                st['p'] = None
                continue
            st['p'], st['t'] = launch(fr, i), time.time()
    time.sleep(5)
print(f'finished in {time.time() - t_start:.0f}s; failed batches: {failed}', flush=True)
sys.exit(1 if failed else 0)
