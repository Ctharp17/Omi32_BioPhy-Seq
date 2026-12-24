# Shared helpers for the HCDR2 generalizability pipeline (config, paths, structure reading, ledger).
import os
import yaml
import pandas as pd
from Bio.PDB import MMCIFParser, PDBParser
from Bio.Data.IUPACData import protein_letters_3to1_extended as _3to1

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = yaml.safe_load(open(os.path.join(HERE, 'qc_config.yaml')))
SG = os.path.abspath(os.path.join(HERE, '..', '..'))   # structural_generalizability/ (this file lives in pipeline/code/)
DATA = os.path.join(SG, 'data')
PUB = os.path.join(SG, 'published')   # the five tables the Figure 7e-g notebooks read
SENS = os.path.join(SG, 'sensitivity', 'tables')   # the 34 tables the sensitivity notebooks read, in 7 groups
RUN = os.path.join(SG, 'pipeline', 'intermediates')   # run outputs: sets, numbering, measurements, per-set tables
STRUCT = f'{DATA}/structures'
AF3 = os.path.abspath(os.path.join(SG, '..', 'structure_dynamics', 'af3'))
SABDAB = f'{DATA}/sabdab_exports/sabdab_unbound_all_20261116T221943.csv'

# six reference states (label -> file); all chain H, Omi-32 sequential author numbering
REFERENCES = {
    'germline_unbound': f'{AF3}/11OU.cif',
    'I51Y_unbound': f'{STRUCT}/Fab100_real_space_refined_215-GS.pdb',
    'triple_unbound': f'{STRUCT}/Fab111_real_space_refined_218_GS.pdb',
    'Omi32_unbound': f'{AF3}/11OR.cif',
    'germline_BA4': f'{AF3}/11OO.cif',
    'Omi32_BA4': f'{AF3}/11OL.cif',
}
def resdir(setname, frame=None):
    """Results dir: set A keeps the original layout (results/<frame>); other sets use results/set<S>/<frame>."""
    base = f'{RUN}/results' if setname == 'A' else f'{RUN}/results/set{setname}'
    return base if frame is None else f'{base}/{frame}'


FRAMES = {'11OU': 'germline_unbound', '11OL': 'Omi32_BA4'}
REF_CHAIN = 'H'

LEDGER_COLS = ['stage', 'item', 'entry', 'chain', 'set', 'check', 'value', 'threshold', 'outcome', 'detail']


def imgt_in_ranges(pos, ranges):
    return any(lo <= pos <= hi for lo, hi in ranges)


def aa1(resname):
    r = resname.strip().title()
    return 'M' if r == 'Mse' else _3to1.get(r, 'X')


_MODELS = {}


def _model(path):
    # small parse cache: S3 reads every chain of an entry in turn
    if path not in _MODELS:
        if len(_MODELS) > 3:
            _MODELS.clear()
        p = MMCIFParser(QUIET=True) if path.lower().endswith('.cif') else PDBParser(QUIET=True)
        _MODELS[path] = p.get_structure('s', path)[0]
    return _MODELS[path]


def read_chain(path, chain_id):
    """Modeled polymer residues of one author chain: list of dict(resname, aa, num, ins). None if no such chain."""
    model = _model(path)
    if chain_id not in [c.id for c in model]:
        return None
    return _residues(model[chain_id])


def read_all_chains(path):
    model = _model(path)
    return {c.id: _residues(c) for c in model}


def _residues(chain):
    out = []
    for r in chain:
        het, num, ins = r.id
        if het.strip() not in ('', 'H_MSE') and r.get_resname() != 'MSE':
            continue
        if 'CA' not in r:
            continue
        out.append({'resname': r.get_resname(), 'aa': aa1(r.get_resname()), 'num': int(num), 'ins': ins.strip()})
    return out


class Ledger:
    """Append-only ledger of exclusions/flags: entry, chain, check, measured value, threshold."""

    def __init__(self, path):
        self.path = path
        self.rows = []

    def add(self, **kw):
        self.rows.append({c: kw.get(c, '') for c in LEDGER_COLS})

    def write(self, mode='a'):
        df = pd.DataFrame(self.rows, columns=LEDGER_COLS)
        header = not (os.path.exists(self.path) and mode == 'a')
        df.to_csv(self.path, sep='\t', index=False, mode=mode, header=header)
        self.rows = []
