# S5b: check that the numpy window RMSD in 04 agrees with the ChimeraX `rmsd` command, using the six references
# (sequential author numbering, no insertion codes). Run in ChimeraX: 05b_check_rmsd_helper.py <run_dir>
import csv
import json
import sys
from chimerax.core.commands import run
RUN = sys.argv[1]
session = session  # noqa: F821
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))  # noqa: E731
CFG = json.load(open(f'{RUN}/qc_config.json'))
REFS = json.load(open(f'{RUN}/numbering/references.json'))
nm = [r for r in rd(f'{RUN}/numbering/numbering_map_setA.tsv') if r['kind'] == 'reference']
FIT = [tuple(x) for x in CFG['fit']['framework_imgt']]
maps = {}
for r in nm:
    maps.setdefault(r['label'], {})[(int(r['imgt_pos']), r['imgt_ins'])] = int(r['auth_num'])
tab = {r['label']: r for r in rd(f'{RUN}/results/11OU/per_chain_raw.tsv') if r['kind'] == 'reference'}
ref = 'germline_unbound'
fit_pos = lambda a, b: sorted(k for k in maps[a] if k in maps[b] and k[1] == '' and any(lo <= k[0] <= hi for lo, hi in FIT))  # noqa: E731
win = [p for p in sorted({k[0] for k in maps[ref]}) if True]
seq2 = {v: k for k, v in maps[ref].items()}
WIN = [seq2[s] for s in range(51, 60)]
for lab in REFS:
    if lab == ref:
        continue
    run(session, 'close')
    run(session, f'open {REFS[ref]}')
    run(session, f'open {REFS[lab]}')
    pos = fit_pos(lab, ref)
    spec = lambda l, m: '/H:' + ','.join(str(maps[l][k]) for k in pos) + '@CA'  # noqa: E731
    run(session, f'align #2{spec(lab, 2)} toAtoms #1{spec(ref, 1)} cutoffDistance 2.0')
    w = lambda l: '/H:' + ','.join(str(maps[l][k]) for k in WIN) + '@CA'  # noqa: E731
    run(session, f'rmsd #2{w(lab)} to #1{w(ref)}')
    print(f'TABLE {lab} numpy_ca_w1={float(tab[lab]["ca_w1_germline_unbound"]):.3f}')
