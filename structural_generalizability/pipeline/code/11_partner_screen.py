# Screen every set-D entry for non-antibody polymer chains and non-solvent ligands, and record, for each measured Fab copy, whether any
# such partner atom is within 5 A of any CDR residue (IMGT CDR1 27-38, CDR2 56-65, CDR3 105-117 of the measured heavy chain; CDR-L1/L2/L3 of its
# paired light chain, located by the SAbDab CDR-L strings) in the asymmetric unit. SAbDab's "unbound" label is inferred and not reliable.
# Definitions (all heavy atoms; water and monatomic ions never count):
#   antibody chain  = listed as an H/L chain for the entry in the SAbDab export, or ANARCI-numbered (V domain), or a description that names an antibody
#   partner polymer = any other polymer chain (>= 3 standard residues); partner ligand = hetero residue that is not water, a monatomic ion,
#   a crystallization additive/buffer (list below) or a glycan covalently attached to an antibody chain (glycan within 2.1 A of an antibody atom)
#   partner_at_paratope = a partner polymer or partner ligand atom within 5 A of a CDR atom.   Additives/attached glycans are recorded separately.
# Usage: python 11_partner_screen.py        Outputs: <RUN>/results/setD/analysis/partner_screen_{entries,chains}.tsv
import re
import numpy as np
import pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree
from anarci import anarci
from hcdr2_common import RUN, SABDAB, STRUCT, SENS

OUT = f'{RUN}/results/setD/analysis'
AA = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M',
      'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}
MOD = {'PCA': 'Q', 'TYS': 'Y', 'PTR': 'Y', 'MSE': 'M', 'SEP': 'S', 'TPO': 'T', 'M3L': 'K', 'MLY': 'K', 'CSO': 'C', 'CME': 'C', 'HYP': 'P', 'KCX': 'K', 'LLP': 'K', 'ALY': 'K', 'SNC': 'C', 'FME': 'M', 'CSD': 'C', 'OCS': 'C', 'MHO': 'M', 'YHL': 'X'}
NA = {'A', 'C', 'G', 'U', 'T', 'DA', 'DC', 'DG', 'DT', 'DU', 'N', 'I'}
WATER = {'HOH', 'DOD', 'WAT', 'H2O'}
ADDITIVE = set('GOL EDO PEG PGE PG4 1PE P6G PE4 PE3 2PE PGO PG6 MPD MRD DMS TRS MES EPE FMT ACT ACY SO4 PO4 CIT FLC TAR TLA BME NO3 IPA EOH MOH CAC IMD GBL BU3 15P P33 PGR SCN AZI NH4 '
               'MLI MLA DTT TFA BCT CO3 PEU 12P 7PE PE5 PE8 PG0 PG5 PG7 PGQ OCT BOG LDA DIO TBU MYR PLM OLA SPD SPM URE CAD TRT'.split())
GLYCAN = set('NAG NDG BMA MAN FUC FUL GAL GLA SIA NAN BGC GLC XYS A2G BDP RIP LGU KDO FCA FCB'.split())
ANTIBODY_DESC = re.compile(r'antibod|\bfab\b|fab[ _-]|heavy chain|light chain|immunoglobulin|\big[gamd]|\bscfv|nanobod|\bvhh\b|\bfv\b|\bch1\b|kappa|lambda|monoclonal|\bmab\b', re.I)
H_CDR = [(27, 38), (56, 65), (105, 117)]

sab = pd.read_csv(SABDAB, dtype=str)
sab['entry'] = sab.PDB.str.replace('pdb_0000', '').str.upper()
listed = {e: set(g.Hchain.dropna()) | set(g.Lchain.dropna()) for e, g in sab.groupby('entry')}
sel = pd.read_csv(f'{RUN}/numbering/chain_selection_setD.tsv', sep='\t')
sel = sel[(sel.status == 'accepted') & (sel.route != 'reference')]
sel['label'] = sel.entry + '_' + sel.Hchain
nm = pd.read_csv(f'{RUN}/numbering/numbering_map_setD.tsv', sep='\t', low_memory=False)
nm = nm[nm.kind == 'chain']
nmg = {l: g for l, g in nm.groupby('label')}
sabrow = sab.drop_duplicates(['entry', 'Hchain']).set_index(['entry', 'Hchain'])
anarci_cache = {}


def is_vdomain(seq):
    if len(seq) < 60:
        return False
    if seq not in anarci_cache:
        try:
            num, hit, _ = anarci([('x', seq)], scheme='imgt', allowed_species=None, assign_germline=False)
            anarci_cache[seq] = num[0] is not None
        except Exception:  # noqa: BLE001
            anarci_cache[seq] = False
    return anarci_cache[seq]


def parse(entry):
    d = MMCIF2Dict(f'{STRUCT}/{entry}.cif')
    g = lambda k: np.array(d[k])  # noqa: E731
    model = g('_atom_site.pdbx_PDB_model_num')
    keep = model == model[0]
    alt = g('_atom_site.label_alt_id')
    keep &= (alt == '.') | (alt == 'A') | (alt == '?')
    df = pd.DataFrame({'chain': g('_atom_site.auth_asym_id')[keep], 'num': g('_atom_site.auth_seq_id')[keep], 'ins': np.where(g('_atom_site.pdbx_PDB_ins_code')[keep] == '?', '', g('_atom_site.pdbx_PDB_ins_code')[keep]),
                       'res': g('_atom_site.label_comp_id')[keep], 'atom': g('_atom_site.label_atom_id')[keep], 'el': g('_atom_site.type_symbol')[keep],
                       'ent': g('_atom_site.label_entity_id')[keep], 'seq': g('_atom_site.label_seq_id')[keep], 'x': g('_atom_site.Cartn_x')[keep].astype(float), 'y': g('_atom_site.Cartn_y')[keep].astype(float),
                       'z': g('_atom_site.Cartn_z')[keep].astype(float)})
    df = df[~df.el.isin(['H', 'D'])]
    desc = dict(zip(d.get('_entity.id', []), d.get('_entity.pdbx_description', [])))
    return df, desc


rows_e, rows_c = [], []
for entry in sorted(sel.entry.unique()):
    df, desc = parse(entry)
    df['rid'] = df.chain + ':' + df.num + df.ins
    # polymer chains: >= 3 standard amino-acid residues (or nucleic acid)
    chains = {}
    for c, g in df.groupby('chain'):
        res = g.drop_duplicates('rid')
        aa = res[res.res.isin(AA) | (res.res.isin(MOD) & res.seq.ne('.'))]
        na = res[res.res.isin(NA)]
        if len(aa) >= 3:
            chains[c] = {'kind': 'protein', 'seq': ''.join(AA.get(r, MOD.get(r, 'X')) for r in aa.res), 'n': len(aa), 'ent': g.ent.iloc[0]}
        elif len(na) >= 3:
            chains[c] = {'kind': 'nucleic', 'seq': '', 'n': len(na), 'ent': g.ent.iloc[0]}
    for c, info in chains.items():
        di = desc.get(info['ent'], '')
        ab = c in listed.get(entry, set()) or bool(ANTIBODY_DESC.search(di)) or (info['kind'] == 'protein' and is_vdomain(info['seq']))
        info['antibody'], info['desc'] = ab, di
    poly_res = {r for c in chains for r in df[df.chain == c].rid}
    het = df[(~df.res.isin(WATER)) & (df.seq == '.') & (~df.res.isin(AA)) & (~df.res.isin(NA))]      # label_seq_id '.' = not part of a polymer
    # ligand residues
    lig = {}
    for rid, g in het.groupby('rid'):
        nm_ = g.res.iloc[0]
        cls = 'ion' if len(g) == 1 else 'additive' if nm_ in ADDITIVE else 'glycan' if nm_ in GLYCAN else 'ligand'
        lig[rid] = {'res': nm_, 'cls': cls, 'n': len(g)}
    ab_atoms = df[df.chain.isin([c for c, i in chains.items() if i['antibody']]) & (df.seq != '.')]
    if len(ab_atoms):
        tree_ab = cKDTree(ab_atoms[['x', 'y', 'z']].values)
        for rid, info in lig.items():
            if info['cls'] == 'glycan':
                xyz = het[het.rid == rid][['x', 'y', 'z']].values
                if tree_ab.query(xyz, k=1)[0].min() < 2.1:
                    info['cls'] = 'glycan_attached'
    nonab = {c: i for c, i in chains.items() if not i['antibody']}
    ligs = {r: i for r, i in lig.items() if i['cls'] in ('ligand', 'glycan')}
    rows_e.append({'entry': entry, 'n_antibody_chains': sum(i['antibody'] for i in chains.values()), 'nonantibody_polymer_chains': ';'.join(f"{c}({i['kind']},{i['n']}):{i['desc'][:40]}" for c, i in nonab.items()),
                   'n_nonantibody_polymer': len(nonab), 'ligands_specific': ','.join(sorted({i['res'] for i in ligs.values()})), 'n_ligand_residues_specific': len(ligs),
                   'additives_ions_attached': ','.join(sorted({i['res'] for i in lig.values() if i['cls'] in ('additive', 'glycan_attached')}))[:80], 'n_ions': sum(i['cls'] == 'ion' for i in lig.values())})
    # partner atoms
    pa = []
    for c in nonab:
        g = df[df.chain == c]
        pa.append(g.assign(pkind='polymer', pname=c))
    for rid, i in ligs.items():
        g = het[het.rid == rid]
        pa.append(g.assign(pkind='ligand:' + i['res'], pname=rid))
    padd = []
    for rid, i in lig.items():
        if i['cls'] in ('additive', 'glycan_attached'):
            padd.append(het[het.rid == rid].assign(pkind=i['cls'] + ':' + i['res'], pname=rid))
    P = pd.concat(pa) if pa else pd.DataFrame(columns=df.columns.tolist() + ['pkind', 'pname'])
    PA = pd.concat(padd) if padd else pd.DataFrame(columns=df.columns.tolist() + ['pkind', 'pname'])
    for _, s in sel[sel.entry == entry].iterrows():
        label = s.label
        hc = s.resolved_chain
        g = nmg.get(label)
        hres = set()
        if g is not None:
            for r in g.itertuples():
                p = int(r.imgt_pos)
                if any(lo <= p <= hi for lo, hi in H_CDR):
                    hres.add(f'{hc}:{r.auth_num}{r.auth_ins if isinstance(r.auth_ins, str) else ""}')
        satoms = df[df.rid.isin(hres) & (df.chain == hc)]
        # light chain: chain containing CDR-L1 and CDR-L3 strings; prefer the SAbDab Lchain id, else the candidate closest to the heavy-chain CDRs
        sr = sabrow.loc[(entry, s.Hchain)] if (entry, s.Hchain) in sabrow.index else None
        lres, lchain = set(), ''
        if sr is not None and isinstance(sr.get('CDR-L3'), str):
            cand = []
            for c, info in chains.items():
                if info['kind'] == 'protein' and c != hc and sr['CDR-L3'] in info['seq'] and (not isinstance(sr.get('CDR-L1'), str) or sr['CDR-L1'] in info['seq']):
                    cand.append(c)
            if cand:
                lchain = sr['Lchain'] if sr['Lchain'] in cand else None
                if lchain is None:
                    dmin = {}
                    for c in cand:
                        gg = df[(df.chain == c)]
                        dmin[c] = cKDTree(gg[['x', 'y', 'z']].values).query(satoms[['x', 'y', 'z']].values)[0].min() if len(satoms) else 0
                    lchain = min(dmin, key=dmin.get)
                gl = df[(df.chain == lchain) & (df.seq != '.') & (df.res.isin(AA) | df.res.isin(MOD))].drop_duplicates('rid')
                lseq = ''.join(AA.get(r, MOD.get(r, 'X')) for r in gl.res)
                for key in ('CDR-L1', 'CDR-L2', 'CDR-L3'):
                    cdr = sr.get(key)
                    if isinstance(cdr, str) and cdr in lseq:
                        i0 = lseq.index(cdr)
                        lres |= set(gl.rid.iloc[i0:i0 + len(cdr)])
        latoms = df[df.rid.isin(lres) & (df.chain == lchain)] if lchain else df.iloc[0:0]
        cdr = pd.concat([satoms, latoms])
        out = {'label': label, 'entry': entry, 'H_cdr_residues': len(hres), 'L_chain': lchain or '', 'L_cdr_residues': len(lres), 'cdr_atoms': len(cdr)}
        for tag, PP in (('partner', P), ('addl', PA)):
            if len(PP) and len(cdr):
                t = cKDTree(PP[['x', 'y', 'z']].values)
                dist, idx = cKDTree(cdr[['x', 'y', 'z']].values).query(PP[['x', 'y', 'z']].values, k=1)
                near = PP[dist <= 5.0]
                out[f'{tag}_min_dist'] = round(float(dist.min()), 2)
                out[f'{tag}_within5'] = ';'.join(sorted(set(near.pkind + '@' + near.pname)))[:200]
                out[f'{tag}_n_atoms_within5'] = len(near)
            else:
                out[f'{tag}_min_dist'], out[f'{tag}_within5'], out[f'{tag}_n_atoms_within5'] = np.nan, '', 0
        out['polymer_at_paratope'] = int('polymer' in out['partner_within5'])
        out['ligand_at_paratope'] = int('ligand:' in out['partner_within5'])
        out['partner_at_paratope'] = int(out['partner_n_atoms_within5'] > 0)
        out['additive_or_attached_glycan_at_paratope'] = int(out['addl_n_atoms_within5'] > 0)
        rows_c.append(out)
E = pd.DataFrame(rows_e)
C = pd.DataFrame(rows_c)
E.to_csv(f'{SENS}/setD_analysis/partner_screen_entries.tsv', sep='\t', index=False)
C.to_csv(f'{SENS}/setD_analysis/partner_screen_chains.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
pd.set_option('display.max_colwidth', 90)
print(f'entries {len(E)}; with >=1 non-antibody polymer chain {int((E.n_nonantibody_polymer > 0).sum())}; with specific ligand/unattached glycan {int((E.n_ligand_residues_specific > 0).sum())}; with either {int(((E.n_nonantibody_polymer > 0) | (E.n_ligand_residues_specific > 0)).sum())}')
print(f'measured chains {len(C)}; no light chain found: {int((C.L_chain == "").sum())}; partner_at_paratope {int(C.partner_at_paratope.sum())} '
      f'(polymer {int(C.polymer_at_paratope.sum())}, ligand {int(C.ligand_at_paratope.sum())}); additive/attached glycan only near paratope {int(((C.additive_or_attached_glycan_at_paratope == 1) & (C.partner_at_paratope == 0)).sum())}')
print('\nentries with partners (non-antibody polymer / specific ligand):'); print(E[(E.n_nonantibody_polymer > 0) | (E.n_ligand_residues_specific > 0)][['entry', 'nonantibody_polymer_chains', 'ligands_specific']].to_string(index=False))
