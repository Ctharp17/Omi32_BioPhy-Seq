# S4 item 5: crystal contacts (frame independent, unmoved coordinates). ChimeraX `crystalcontacts` + `contacts`.
# Usage (inside ChimeraX): 04a_crystal_contacts.py <set> <run_dir> <config.json> <structures_dir> [allatom]
# DEFAULT (since 2026-11-17, Cole): heavy atoms only (hydrogens excluded on both sides) -> results/crystal_contacts_set<S>.tsv.
# `allatom`: the original behaviour (hydrogens counted) -> results/crystal_contacts_set<S>_allatom.tsv (archived in results/archive_allatom_contacts/).
import csv
import json
import os
import re
import sys
from chimerax.core.commands import run

SET, RUN, CFGJ, STRUCT = sys.argv[1:5]
HEAVY = not (len(sys.argv) > 5 and sys.argv[5] == 'allatom')
HSEL = '&~H' if HEAVY else ''
CFG = json.load(open(CFGJ))
DIST = CFG['crystal_contacts']['distance']
BB = {'N', 'CA', 'C', 'O'}
AA3 = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())   # partner atoms count as backbone only in amino-acid residues (not water O, ligand N/C/O)
session = session  # noqa: F821
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))  # noqa: E731
nm = rd(f'{RUN}/numbering/numbering_map_set{SET}.tsv')
sel = [r for r in rd(f'{RUN}/numbering/chain_selection_set{SET}.tsv') if r['status'] == 'accepted' and r['route'] != 'reference']
wp = {int(r['seq']): int(r['imgt_pos']) for r in rd(f'{RUN}/numbering/window_positions.tsv')}
WIN = {wp[k] for k in range(51, 60)}
LINE = re.compile(r'#1/(\S+)\s+(\w+)\s+(-?\d+[A-Za-z]?)\s+(\S+)\s+.*?#(\d+(?:\.\d+)*)/(\S+)\s+(\w+)\s+(-?\d+[A-Za-z]?)\s+(\S+)\s+([\d.]+)\s*$')
# window residues (chain, "num+ins") per chain label
winres = {}
for r in nm:
    if r['kind'] == 'chain' and int(r['imgt_pos']) in WIN and r['imgt_ins'] == '':
        winres.setdefault((r['entry'], r['chain']), set()).add(f"{r['auth_num']}{r['auth_ins']}")
out, tmp = [], f'{RUN}/logs/_cc_tmp.txt'
import time  # noqa: E402
entries = sorted({r['entry'] for r in sel})
t00 = time.time()
for ei, entry in enumerate(entries):
    if ei % 25 == 0:
        print(f'[cc] {ei}/{len(entries)} {time.time() - t00:.0f}s', flush=True)
    chains = [r for r in sel if r['entry'] == entry]
    if chains[0]['method'] != 'XRAY':
        for r in chains:
            out.append({'entry': entry, 'chain': r['resolved_chain'], 'status': 'not_xray'})
        continue
    try:
        run(session, 'close')
        m = run(session, f'open {STRUCT}/{entry}.cif')[0]
        before = {x.id_string for x in session.models.list()}
        run(session, f'crystalcontacts #{m.id_string} distance {DIST} copies true')
        grp = [x for x in session.models.list() if x.id_string not in before and '.' not in x.id_string]
        if not grp:
            for r in chains:
                out.append({'entry': entry, 'chain': r['resolved_chain'], 'status': 'no_crystal_contacts_or_no_cell'})
            continue
        if os.path.exists(tmp):
            os.remove(tmp)
        run(session, f'contacts #{m.id_string}{HSEL} restrict #{grp[0].id_string}{HSEL} distanceOnly {DIST} interModel true '
                     f'intraModel false reveal false log false makePseudobonds false saveFile {tmp}')
        hits = {}
        for line in open(tmp):
            g = LINE.match(line.strip().replace(f'{entry}.cif ', '', 1)) or LINE.search(line.strip())
            if g:
                ch, rn, num, an, _, pch, prn, pnum, pan, d = g.groups()
                hits.setdefault(ch, []).append((num, an, pch, prn, pnum, float(d), pan))
        for r in chains:
            ch = r['resolved_chain']
            w = winres.get((entry, ch), set())
            h = [x for x in hits.get(ch, []) if x[0] in w]
            out.append({'entry': entry, 'chain': ch, 'status': 'ok', 'window_contact': int(bool(h)), 'n_window_atom_contacts': len(h),
                        'n_window_residues_contacting': len({x[0] for x in h}),
                        'partner_chains': ','.join(sorted({x[2] for x in h})), 'min_dist': min([x[5] for x in h], default=''),
                        'window_bb_contact': int(any(x[1] in BB for x in h)),       # window-side atom is N/CA/C/O
                        'partner_bb_contact': int(any(x[6] in BB and x[3] in AA3 for x in h)),      # symmetry-copy atom is N/CA/C/O of an amino-acid residue
                        'any_bb_contact': int(any(x[1] in BB or (x[6] in BB and x[3] in AA3) for x in h)),
                        'any_vh_contact': int(bool(hits.get(ch)))})
    except Exception as e:  # noqa: BLE001
        for r in chains:
            out.append({'entry': entry, 'chain': r['resolved_chain'], 'status': 'error: ' + str(e).replace('\n', ' ')[:120]})
cols = ['entry', 'chain', 'status', 'window_contact', 'n_window_atom_contacts', 'n_window_residues_contacting',
        'partner_chains', 'min_dist', 'window_bb_contact', 'partner_bb_contact', 'any_bb_contact', 'any_vh_contact']
with open(f"{RUN}/results/crystal_contacts_set{SET}{'' if HEAVY else '_allatom'}.tsv", 'w') as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter='\t')
    w.writeheader()
    w.writerows(out)
print('done', len(out))
