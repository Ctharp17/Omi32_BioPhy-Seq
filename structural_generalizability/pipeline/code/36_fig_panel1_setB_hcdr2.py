# Final structural figure, panel 1: HCDR2 loop of unbound Omi-32 (11OR) and its unbound germline (11OU) with every
# unbound PDB antibody from Omi-32's germline gene class (IGHV3-33-like: IGHV3-30/-30-5/-33 with Trp at IMGT 57;
# main layer, one chain per distinct VH = set B, n=9).
# Fit = identical to the analysis (S4/04e): ChimeraX `align` on IMGT VH-framework Ca (qc_config.json), 2 A pruning,
# frame = germline unbound 11OU. Only the HCDR2 region (IMGT 50-72; window 56-66) is kept/shown.
# Colours: Omi-32 #800000, germline #1F2171, PDB loops grey.
# Usage (ChimeraX GUI, so the PNG renders):
#   runscript 36_fig_panel1_setB_hcdr2.py
# Writes <run>/results/final_figure/panel1_setB_hcdr2.cxs and panel1_setB_hcdr2_fitcheck.tsv, and the published PNG <structural_generalizability>/../Figures/Figure_7-S_Figure_17/Figure_7e_loops.png (paths anchor on this file; any working directory).
import csv
import json
import os
from chimerax.core.commands import run
from chimerax.atomic import Atoms
from chimerax.std_commands.align import align
from chimerax.core.colors import Color

SG = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))   # structural_generalizability/ (this file lives in pipeline/code/)
RUN = f'{SG}/pipeline/intermediates'
STRUCT = f'{SG}/data/structures'
OMI, GERM, PDB = '#800000', '#1F2171', '#B3B3B3'
KEEP = (50, 72)                       # IMGT range drawn (HCDR2 + short flanks)
CFG = json.load(open(f'{RUN}/qc_config.json'))
PRUNE = CFG['fit']['prune_cutoff']
FIT = [tuple(x) for x in CFG['fit']['framework_imgt']]
REFS = json.load(open(f'{RUN}/numbering/references.json'))
session = session  # noqa: F821
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))  # noqa: E731
OUT = f'{RUN}/results/final_figure'
PANEL_PNG = f'{SG}/../Figures/Figure_7-S_Figure_17/Figure_7e_loops.png'   # published panel Figure 7e (loop render)
os.makedirs(OUT, exist_ok=True)

# set B (main layer, distinct VH): set A + Trp at IMGT 57 (2nd residue of the IMGT CDR2 string)
master = rd(f'{SG}/published/distinct_vh_master_i+ii+pap.tsv')
SETB = [r['label'] for r in master if r['in_set_A'] == 'True' and r['cdr2_obs'][1:2] == 'W']
print('set B chains:', len(SETB), SETB)
groups = {}
for r in rd(f'{RUN}/numbering/numbering_map_setA.tsv'):
    groups.setdefault((r['kind'], r['label']), []).append(r)
missing = [l for l in SETB if ('chain', l) not in groups]
assert not missing, f'not in numbering map: {missing}'


def rmap(rows, model):
    by = {(x.number, x.insertion_code.strip()): x for x in model.residues if x.chain_id == rows[0]['chain']}
    return {(int(r['imgt_pos']), r['imgt_ins']): by[(int(r['auth_num']), r['auth_ins'])]
            for r in rows if (int(r['auth_num']), r['auth_ins']) in by}


def fit(cm, ref):
    pos = sorted(k for k in cm if k in ref and k[1] == '' and any(lo <= k[0] <= hi for lo, hi in FIT))
    o = align(session, Atoms([cm[k].find_atom('CA') for k in pos]), Atoms([ref[k].find_atom('CA') for k in pos]),
              move='nothing', cutoff_distance=PRUNE, log_info=False)
    return o[4], o[2]


def loop_copy(model, rows, mid, name):
    run(session, f'combine #{model.id_string} modelId {mid} name {name}')
    cp = [m for m in session.models.list() if m.id_string == str(mid)][0]
    keep = {(r['chain'], int(r['auth_num']), r['auth_ins']) for r in rows if KEEP[0] <= int(r['imgt_pos']) <= KEEP[1]}
    for x in list(cp.residues):
        if (x.chain_id, x.number, x.insertion_code.strip()) not in keep:
            cp.delete_residue(x)
    return cp


def place(src, rows, ref, mid, name, colr, checks):
    tf, rms = fit(rmap(rows, src), ref)
    cp = loop_copy(src, rows, mid, name)
    cp.position = tf * cp.position
    run(session, f'hide #{cp.id_string} atoms; cartoon #{cp.id_string}')
    rgba = Color(colr).uint8x4()
    for x in cp.residues:
        x.ribbon_color = rgba
    checks.append((name, rms))
    return cp


run(session, 'close')
checks = []
frame = run(session, f'open {REFS["germline_unbound"]}')[0]
ref = rmap(groups[('reference', 'germline_unbound')], frame)
mid = 900
opened = {}
for lab in SETB:                                     # grey PDB loops first (drawn underneath)
    rows = groups[('chain', lab)]
    e = rows[0]['entry']
    if e not in opened:
        opened[e] = run(session, f'open {STRUCT}/{e}.cif')[0]
    place(opened[e], rows, ref, mid, lab, PDB, checks)
    mid += 1
for m in opened.values():
    run(session, f'close #{m.id_string}')
g = place(frame, groups[('reference', 'germline_unbound')], ref, 801, 'germline_11OU', GERM, checks)
o_src = run(session, f'open {REFS["Omi32_unbound"]}')[0]
o = place(o_src, groups[('reference', 'Omi32_unbound')], ref, 802, 'Omi32_11OR', OMI, checks)
run(session, f'close #{o_src.id_string} #{frame.id_string}')

with open(f'{OUT}/panel1_setB_hcdr2_fitcheck.tsv', 'w') as f:
    f.write('label\tframework_rmsd_pruned\n')
    for lab, r in checks:
        f.write(f'{lab}\t{r:.4f}\n')
print('framework fits:', ', '.join(f'{l} {r:.2f}' for l, r in checks))

run(session, 'set bgColor white; lighting soft; graphics silhouettes true width 1.5; '
             'cartoon style width 1.2 thickness 0.6')
run(session, f'view #{g.id_string}')
run(session, 'clip off')
run(session, f'save {OUT}/panel1_setB_hcdr2.cxs')
try:
    run(session, f'save {PANEL_PNG} width 3000 height 3000 supersample 4 transparentBackground true')
except Exception as e:  # noqa: BLE001
    print('PNG not saved (run in the ChimeraX GUI):', str(e)[:80])
print('Rotate to taste, then: save ' + PANEL_PNG + ' width 3000 height 3000 supersample 4 '
      'transparentBackground true')
