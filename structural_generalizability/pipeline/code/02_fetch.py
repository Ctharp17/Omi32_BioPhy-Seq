# S2: fetch set-D structures into data/structures/ with ChimeraX (headless).
# Usage: ChimeraX --nogui --exit --script "02_fetch.py <ids.txt> <out_dir> <log.tsv>"
# Skips entries already present; logs failures and continues.
import os
import sys
import time
from chimerax.core.commands import run

ids_file, out_dir, log_file = sys.argv[1:4]
session = session  # noqa: F821  (provided by ChimeraX)
ids = [l.strip().upper() for l in open(ids_file) if l.strip()]
os.makedirs(out_dir, exist_ok=True)
rows = []
t00 = time.time()
for k, i in enumerate(ids):
    out = f'{out_dir}/{i}.cif'
    if os.path.exists(out):
        rows.append((i, 'skipped_exists', 0.0, ''))
        continue
    t0 = time.time()
    try:
        run(session, f'open {i.lower()} fromDatabase pdb format mmcif')
        run(session, f'save {out} models #1')
        status, msg = 'fetched', ''
    except Exception as e:  # noqa: BLE001
        status, msg = 'failed', str(e).replace('\n', ' ')[:200]
    run(session, 'close')
    rows.append((i, status, round(time.time() - t0, 1), msg))
    if k % 25 == 0:
        print(f'[{k}/{len(ids)}] {i} {status} elapsed {time.time() - t00:.0f}s', flush=True)
with open(log_file, 'w') as f:
    f.write('entry\tstatus\tseconds\tmessage\n')
    for r in rows:
        f.write('\t'.join(map(str, r)) + '\n')
print(f'done {len(ids)} ids in {time.time() - t00:.0f}s')
