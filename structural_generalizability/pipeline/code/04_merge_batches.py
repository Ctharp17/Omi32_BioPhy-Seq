# Merge S4 batch outputs into results/<frame>/ (set A) or results/set<S>/<frame>/. Usage: python 04_merge_batches.py <set> [out_root]
import glob
import os
import sys
import pandas as pd
from hcdr2_common import RUN, FRAMES, resdir
from batching import batches

SETNAME = sys.argv[1]
OUTROOT = sys.argv[2] if len(sys.argv) > 2 else resdir(SETNAME)
size = int(os.environ.get('S4_BATCH_SIZE', 50))
nb = len(batches(RUN, SETNAME, size))
for fr in FRAMES:
    dirs = [f'{OUTROOT}/{fr}/batch_{i:03d}' for i in range(nb)]
    missing = [d for d in dirs if not os.path.exists(f'{d}/_done')]
    if missing:
        sys.exit(f'{fr}: {len(missing)} batches not done, e.g. {missing[:3]}')
    for name in ('per_chain_raw', 'fit_positions', 'per_residue', 'phi_psi'):
        parts = [pd.read_csv(f'{d}/{name}.tsv', sep='\t', dtype=str) for d in dirs]
        pd.concat(parts, ignore_index=True).to_csv(f'{OUTROOT}/{fr}/{name}.tsv', sep='\t', index=False)
    print(fr, 'merged', nb, 'batches')
