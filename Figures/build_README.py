#!/usr/bin/env python3
"""Writes Figures/README.md (figure -> panel -> file -> producing notebook) from the panel records, so the index cannot drift.

Sources (all in this repository):
  Figures/PANEL_MAP.tsv            one row per shipped panel file (final_path, md5)
  Figures/panel_records.tsv        one row per shipped panel file: figure, panel letter, producing notebook (current path)
Usage:  python Figures/build_README.py            rewrite Figures/README.md
        python Figures/build_README.py --check    exit 1 if Figures/README.md is out of date or a listed file / notebook is missing
Run it from anywhere; paths resolve from this file. Standard library only.
"""
import csv, collections, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def rd(p):
    with open(os.path.join(ROOT, p), newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def label(fig):            # 'Fig2' -> 'Figure 2', 'SFig16' -> 'Supplementary Figure 16'
    m = re.fullmatch(r'(S?)Fig\s*(\d+)', fig)
    return ('Supplementary Figure ' if m.group(1) else 'Figure ') + m.group(2) if m else fig


def sortkey(fig):
    m = re.fullmatch(r'(S?)Fig\s*(\d+)', fig)
    return (1 if m.group(1) else 0, int(m.group(2))) if m else (2, 0)


def build():
    pm = rd('Figures/PANEL_MAP.tsv')
    records = {r['final_path']: r for r in rd('Figures/panel_records.tsv')}
    problems = []

    def producer(final_path):
        r = records.get(final_path)
        if r is None:
            problems.append(f'no panel_records row for {final_path}'); return ''
        cur = r['producing_notebook'].strip()
        if cur and not os.path.exists(os.path.join(ROOT, cur)):
            problems.append(f'producer not found for {final_path}: {cur}')
        return cur

    figs = collections.defaultdict(lambda: collections.OrderedDict())
    for r in pm:
        fp = r['final_path']
        if not os.path.exists(os.path.join(ROOT, fp)):
            problems.append(f'missing file {fp}')
        stem, ext = os.path.splitext(os.path.basename(fp))
        key = (r['panel_letter'], os.path.dirname(fp))
        d = figs[r['figure']].setdefault((r['panel_role'], os.path.dirname(fp), stem), {'exts': [], 'prod': producer(fp), 'letter': r['panel_letter']})
        d['exts'].append(ext.lstrip('.'))
        for e in ('png', 'pdf'):   # formats actually shipped next to each other
            if ext.lstrip('.') in ('png', 'pdf') and os.path.exists(os.path.join(ROOT, os.path.dirname(fp), stem + '.' + e)):
                d['exts'].append(e)
    out = ['# Figures',
           '',
           'Index of every published panel: figure, panel, file, and the notebook that draws it. **This file is generated** by',
           '`python Figures/build_README.py` from `PANEL_MAP.tsv` and `panel_records.tsv`; do not edit it by hand',
           '(`python Figures/build_README.py --check` fails if it has drifted).',
           '',
           'Each notebook sits in the folder of its figure, runs with that folder as the working directory and writes the published',
           'panel under its published name (`Figure_<n><letter>[_<variant>].png|pdf`, `S_Figure_<n><letter>...`). Each notebook starts',
           'with a markdown cell that states what it does and which inputs it reads; that cell is the documentation of the analysis.',
           'Renders that are not published are off by default (`MAKE_FIGURES = False`; set it to `True` and they are written to an',
           '`unpublished_renders/` folder next to the notebook). Environment: `tharp2026-p4` (root `environment.yml`) unless the',
           'notebook header says otherwise. Panels that are not listed here are assembled by hand and are not regenerated (root `README.md`, "Reproducing the panels").',
           '',
           f'{len(pm)} panel files in {len(figs)} figures. A notebook name in the last column is relative to the repository root.',
           '']
    for fig in sorted(figs, key=sortkey):
        out += [f'## {label(fig)}', '', '| panel | file | formats | producing notebook / script |', '|---|---|---|---|']
        items = sorted(figs[fig].items(), key=lambda kv: (kv[1]['letter'].rjust(4), kv[0][1], kv[0][2]))
        for (role, d, stem), v in items:
            fmt = '/'.join(sorted(set(v['exts'])))
            out.append(f"| {v['letter'] or role} | `{d}/{stem}` | {fmt} | `{v['prod']}` |" if v['prod'] else f"| {v['letter'] or role} | `{d}/{stem}` | {fmt} | (assembled by hand: see root `README.md`, \"Reproducing the panels\") |")
        out.append('')
    return '\n'.join(out), problems


if __name__ == '__main__':
    text, problems = build()
    p = os.path.join(HERE, 'README.md')
    if '--check' in sys.argv:
        cur = open(p).read() if os.path.exists(p) else ''
        for x in problems:
            print('PROBLEM', x)
        if cur != text or problems:
            print('Figures/README.md is out of date' if cur != text else 'README is current but problems were found')
            sys.exit(1)
        print('Figures/README.md is current:', text.count('\n| ') , 'rows')
    else:
        open(p, 'w').write(text)
        for x in problems:
            print('PROBLEM', x)
        print('wrote', p, '-', len(text.splitlines()), 'lines;', len(problems), 'problems')
