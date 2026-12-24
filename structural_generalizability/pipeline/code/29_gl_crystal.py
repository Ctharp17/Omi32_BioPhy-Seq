# Germline/UCA pairs, step 6 (ChimeraX): unbound-side crystal contacts per CDR (heavy atoms, <= 4 A to crystal-symmetry copies), X-ray unbound entries only. Same approach as 04a_crystal_contacts.
# Usage: ChimeraX --nogui --exit --script "29_gl_crystal.py <OUT dir>"      Output: <OUT>/gl_unbound_crystal_contacts.tsv
import csv, os, re, sys
from chimerax.core.commands import run
OUT = sys.argv[1]; session = session  # noqa: F821
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))  # noqa: E731
pairs = rd(f'{OUT}/gl_pairs_in.tsv'); nm = rd(f'{OUT}/gl_numbering_map.tsv')
CDR = {'1': (27, 38), '2': (56, 65), '3': (105, 117)}
res_of = {}   # (label) -> {cdr: set(num+ins)}
for r in nm:
    for c, (a, b) in CDR.items():
        if a <= int(r['imgt_pos']) <= b: res_of.setdefault(r['label'], {}).setdefault(r['side'] + c, set()).add(f"{r['auth_num']}{r['auth_ins']}")
meth = {p['unbound_path']: p['unbound_method'] for p in pairs}
unb = {}
for p in pairs: unb.setdefault(p['unbound_path'], set()).update(x for x in (p['uH_label'], p['uL_label']) if x)
LINE = re.compile(r'#1/(\S+)\s+(\w+)\s+(-?\d+[A-Za-z]?)\s+(\S+)\s+.*?#(\d+(?:\.\d+)*)/(\S+)\s+(\w+)\s+(-?\d+[A-Za-z]?)\s+(\S+)\s+([\d.]+)\s*$')
out, tmp = [], f'{OUT}/logs/_cc_tmp.txt'
import json
PART = f'{OUT}/logs/_cc_partial.jsonl'
done_paths = set()
if os.path.exists(PART):
    for line in open(PART):
        d = json.loads(line); out.append(d); done_paths.add(d.get('_path'))
def keep(rows, path):
    with open(PART, 'a') as fh:
        for r in rows: r['_path'] = path; fh.write(json.dumps(r) + '\n')
for k, (path, labs) in enumerate(sorted(unb.items())):
    if path in done_paths: continue
    n0 = len(out); print('CCPROGRESS', k, len(unb), path, flush=True)
    entry = os.path.basename(path)[:4]
    try:
        run(session, 'close'); m = run(session, f'open {path}')[0]
        if meth.get(path, 'XRAY') != 'XRAY':
            for l in labs: out.append(dict(label=l, status='not_xray'))
            keep(out[n0:], path); continue
        before = {x.id_string for x in session.models.list()}
        run(session, f'crystalcontacts #{m.id_string} distance 4 copies true')
        grp = [x for x in session.models.list() if x.id_string not in before and '.' not in x.id_string]
        if not grp:
            for l in labs: out.append(dict(label=l, status='no_crystal_contacts_or_no_cell'))
            keep(out[n0:], path); continue
        if os.path.exists(tmp): os.remove(tmp)
        run(session, f'contacts #{m.id_string}&~H restrict #{grp[0].id_string}&~H distanceOnly 4 interModel true intraModel false reveal false log false makePseudobonds false saveFile {tmp}')
        hits = {}
        for line in open(tmp):
            g = LINE.match(line.strip().replace(f'{entry}.cif ', '', 1)) or LINE.search(line.strip())
            if g: ch, rn, num, an, _, pch, prn, pnum, pan, d = g.groups(); hits.setdefault((ch, num), []).append(float(d))
        for l in labs:
            ch = l.split('_')[1]; row = dict(label=l, status='ok')
            for c, rs in res_of.get(l, {}).items():
                h = [x for r_ in rs for x in hits.get((ch, r_), [])]
                row[f'{c}_crystal'] = int(bool(h)); row[f'{c}_crystal_n_res'] = len({r_ for r_ in rs if hits.get((ch, r_))})
            out.append(row)
    except Exception as e:  # noqa: BLE001
        for l in labs: out.append(dict(label=l, status='error: ' + str(e).replace('\n', ' ')[:100]))
    keep(out[n0:], path)
cols = []
for r in out:
    r.pop('_path', None)
    for c in r:
        if c not in cols: cols.append(c)
with open(f'{OUT}/gl_unbound_crystal_contacts.tsv', 'w') as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter='\t'); w.writeheader(); w.writerows(out)
print('done', len(out))
