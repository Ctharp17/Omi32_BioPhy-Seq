# S1: define structure sets A-D from the SAbDab unbound export (see SPEC section 5, S1).
# Inputs : SAbDab unbound export CSV
# Outputs: RUN/sets/*.tsv, RUN/logs/s1_*.tsv|txt
# Run in env hcdr2-structure with its bin dir on PATH (ANARCI shells out to hmmscan).
import os
import re
import pandas as pd
import yaml
from anarci import anarci
from anarci.germlines import all_germlines

# config
CFG = yaml.safe_load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'qc_config.yaml')))
FW_RANGES = CFG['germline_flag']['framework_imgt']
FW_ID_MIN = CFG['germline_flag']['fw_identity_min']
GERM_V = all_germlines['V']['H']['human']  # IMGT-column-aligned strings (128 columns)
SG = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))   # structural_generalizability/ (this file lives in pipeline/code/)
DATA = os.path.join(SG, 'data')
SENS = os.path.join(SG, 'sensitivity', 'tables')   # the 34 tables the sensitivity notebooks read, in 7 groups
SABDAB = f'{DATA}/sabdab_exports/sabdab_unbound_all_20261116T221943.csv'
RUN = f'{SG}/pipeline/intermediates'
REFERENCE_ENTRIES = {'11OU', '11OR'}
SET_A_GENES = {'IGHV3-30', 'IGHV3-30-3', 'IGHV3-30-5', 'IGHV3-33'}
METHODS = set(CFG['sets']['methods'])

os.makedirs(f'{RUN}/sets', exist_ok=True)
os.makedirs(f'{RUN}/logs', exist_ok=True)
log = open(f'{RUN}/logs/s1_define_sets.log', 'w')


def say(msg):
    print(msg)
    log.write(msg + '\n')


def short_id(x):
    return str(x)[-4:].upper()


df = pd.read_csv(SABDAB, dtype=str)
say(f'SAbDab rows: {len(df)}; entries: {df.PDB.nunique()}')
df['entry'] = df.PDB.map(short_id)
attr = {}
attr['n_rows_in'] = len(df)
m = df.heavy_species.eq('homo sapiens')
say(f'heavy_species == homo sapiens: {m.sum()} rows (drop {(~m).sum()})')
df = df[m]
m = df.method.isin(METHODS)
say(f'method in {sorted(METHODS)}: {m.sum()} rows; dropped by method: '
    f'{df[~m].method.value_counts().to_dict()}')
df = df[m]
m = df.VH.notna() & (df.VH.str.len() > 0)
say(f'VH non-null: {m.sum()} rows (drop {(~m).sum()})')
df = df[m].copy()
# one row per (entry, Hchain); the export has one row per H-L pairing
n0 = len(df)
df = df.drop_duplicates(['entry', 'Hchain']).copy()
say(f'distinct (entry, Hchain): {len(df)} (collapsed {n0 - len(df)} duplicate H-L pairings)')
before_ref = len(df)
df = df[~df.entry.isin(REFERENCE_ENTRIES)]
say(f'excluded reference entries {sorted(REFERENCE_ENTRIES)}: {before_ref - len(df)} chains')
n_stage_filter = (df.entry.nunique(), len(df), df.VH.nunique())

# ANARCI on unique VH
seqs = sorted(df.VH.unique())
say(f'running ANARCI (IMGT, human, assign_germline) on {len(seqs)} unique VH sequences')
nums, det, _ = anarci([(f's{i}', s) for i, s in enumerate(seqs)], scheme='imgt',
                      assign_germline=True, allowed_species=['human'])


def region(numbering, lo, hi):
    # residues (non-gap) with IMGT position in [lo, hi]; keeps insertion codes
    return ''.join(a for (p, i), a in numbering if lo <= p <= hi and a != '-')


rows = []
for s, n, d in zip(seqs, nums, det):
    r = {'VH': s}
    if n is None or d is None or len(n) != 1:
        r['anarci_status'] = 'no_domain' if n is None else f'{len(n)}_domains'
        rows.append(r)
        continue
    num = n[0][0]
    dd = d[0]
    r['anarci_status'] = 'ok'
    r['chain_type'] = dd['chain_type']
    r['species'] = dd['species']
    germ = dd.get('germlines', {}).get('v_gene')
    if germ:
        r['v_gene_allele'] = germ[0][1]
        r['v_gene'] = germ[0][1].split('*')[0]
        r['v_identity'] = germ[1]
        # framework-only identity to the assigned allele: IMGT framework positions (CDRs excluded) where
        # both query and germline have a residue; numbering columns 1..128 = germline string index + 1
        gs = GERM_V[germ[0][1]]
        qpos = {p: a for (p, i), a in num if i.strip() == '' and a != '-'}
        cmp_ = [(qpos[p], gs[p - 1]) for lo, hi in FW_RANGES for p in range(lo, hi + 1)
                if p in qpos and gs[p - 1] != '-']
        r['n_fw_compared'] = len(cmp_)
        r['v_identity_fw'] = sum(a == b for a, b in cmp_) / len(cmp_) if cmp_ else float('nan')
        r['divergent_framework'] = bool(r['v_identity_fw'] < FW_ID_MIN)
    d57 = {p: a for (p, i), a in num if i.strip() == ''}
    r['cdr1'] = region(num, 27, 38)
    r['cdr2'] = region(num, 56, 65)
    r['cdr3'] = region(num, 105, 117)
    r['cdr2_win56_66'] = region(num, 56, 66)
    r['aa_imgt56'] = d57.get(56, '-')
    r['aa_imgt57'] = d57.get(57, '-')
    r['aa_imgt63'] = d57.get(63, '-')
    r['aa_imgt66'] = d57.get(66, '-')
    r['cdr1_len'] = len(r['cdr1'])
    r['cdr2_len'] = len(r['cdr2'])
    r['cdr3_len'] = len(r['cdr3'])
    rows.append(r)
an = pd.DataFrame(rows)
say('ANARCI status: ' + str(an.anarci_status.value_counts().to_dict()))
an.to_csv(f'{RUN}/logs/s1_anarci_unique_vh.tsv', sep='\t', index=False)

d = df.merge(an, on='VH', how='left')
d['cdrh2_mismatch_sabdab'] = d['CDR-H2'].fillna('') != d['cdr2'].fillna('')

# attrition table (chains, with entries/distinct VH in parentheses via helper)
attr_rows = []


def snap(label, x):
    attr_rows.append({'step': label, 'entries': x.entry.nunique(), 'chains': len(x),
                      'distinct_VH': x.VH.nunique()})


snap('SAbDab export (all rows)', pd.read_csv(SABDAB, dtype=str).assign(
    entry=lambda t: t.PDB.map(short_id), VH=lambda t: t.VH))
snap('human heavy + XRAY/EM + VH + unique(entry,Hchain), refs 11OU/11OR removed', d)
x = d[d.anarci_status == 'ok']
snap('ANARCI: single domain', x)
excl = {'anarci_not_single_domain': d[d.anarci_status != 'ok']}
x2 = x[x.chain_type == 'H']
excl['anarci_chain_type_not_H'] = x[x.chain_type != 'H']
snap('chain type H', x2)
x3 = x2[x2.v_gene.notna() & x2.v_gene.fillna('').str.startswith('IGHV')]
excl['no_IGHV_germline_call'] = x2[~x2.index.isin(x3.index)]
snap('IGHV germline call', x3)
x4 = x3[x3.cdr2_len == 8]
excl['cdrh2_len_not_8'] = x3[x3.cdr2_len != 8]
snap('IMGT CDR-H2 (56-65) length 8  = set D', x4)
D = x4.copy()
C = D[D.v_gene.str.startswith('IGHV3-')]
A = D[D.v_gene.isin(SET_A_GENES)]
B = A[A.aa_imgt57 == 'W']
snap('set C (IGHV3 family)', C)
snap('set A (IGHV3-30/-30-3/-30-5/-33)', A)
snap('set B (A with Trp IMGT57)', B)
atab = pd.DataFrame(attr_rows)
say('\n=== ATTRITION TABLE ===\n' + atab.to_string(index=False))
atab.to_csv(f'{SENS}/logs/s1_attrition.tsv', sep='\t', index=False)

# exclusion reasons
ex = pd.concat([v.assign(reason=k) for k, v in excl.items()])
ex[['entry', 'Hchain', 'method', 'resolution', 'compound', 'VH', 'reason']].to_csv(
    f'{RUN}/logs/s1_exclusions.tsv', sep='\t', index=False)
say('\n=== EXCLUSION REASONS (chains) ===\n' + ex.reason.value_counts().to_string())
len_ex = excl['cdrh2_len_not_8']
say('\nCDR-H2 length distribution among IGHV-called human chains:\n' +
    x3.cdr2_len.value_counts().sort_index().to_string())
say('\nV-gene distribution of length-8 CDR-H2 chains (set D), top 15:\n' +
    D.v_gene.value_counts().head(15).to_string())

# SAbDab CDR-H2 mismatches (among set D)
mm = D[D.cdrh2_mismatch_sabdab]
say(f'\nSAbDab CDR-H2 string vs ANARCI IMGT 56-65: {len(mm)} mismatches of {len(D)} set-D chains')
mm_all = d[d.cdrh2_mismatch_sabdab & (d.anarci_status == 'ok')]
say(f'  (all ANARCI-ok chains: {len(mm_all)} mismatches of {(d.anarci_status == "ok").sum()})')
mm_all[['entry', 'Hchain', 'CDR-H2', 'cdr2', 'cdr2_len', 'v_gene']].to_csv(
    f'{RUN}/logs/s1_cdrh2_mismatch.tsv', sep='\t', index=False)

# set tables
cols = ['entry', 'Hchain', 'Lchain', 'v_gene', 'v_gene_allele', 'v_identity', 'v_identity_fw',
        'n_fw_compared', 'divergent_framework', 'cdr1', 'cdr2', 'cdr3',
        'cdr1_len', 'cdr2_len', 'cdr3_len', 'cdr2_win56_66', 'aa_imgt56', 'aa_imgt57', 'aa_imgt63',
        'aa_imgt66', 'method', 'resolution', 'compound', 'VH', 'chainsharing_construct',
        'cdrh2_mismatch_sabdab']
for name, S in zip('ABCD', [A, B, C, D]):
    S = S.copy()
    S['in_set_A'] = S.index.isin(A.index)
    S['in_set_B'] = S.index.isin(B.index)
    S['in_set_C'] = S.index.isin(C.index)
    S[cols + ['in_set_A', 'in_set_B', 'in_set_C']].sort_values(['entry', 'Hchain']).to_csv(
        f'{RUN}/sets/set{name}_per_chain.tsv', sep='\t', index=False)
    g = S.groupby('VH').agg(
        n_chains=('entry', 'size'), n_entries=('entry', 'nunique'),
        entries=('entry', lambda v: ','.join(sorted(set(v)))),
        v_gene=('v_gene', 'first'), v_identity=('v_identity', 'max'), v_identity_fw=('v_identity_fw', 'max'),
        divergent_framework=('divergent_framework', 'max'), cdr2=('cdr2', 'first'),
        cdr2_win56_66=('cdr2_win56_66', 'first'), aa_imgt56=('aa_imgt56', 'first'),
        aa_imgt63=('aa_imgt63', 'first'), aa_imgt66=('aa_imgt66', 'first'),
        method=('method', lambda v: ','.join(sorted(set(v)))),
        best_resolution=('resolution', lambda v: pd.to_numeric(v, errors='coerce').min()),
        compound=('compound', 'first')).reset_index()
    g.to_csv(f"{SENS + '/sets' if name == 'D' else RUN + '/sets'}/set{name}_per_distinct_vh.tsv", sep='\t', index=False)
    say(f'set {name}: {S.entry.nunique()} entries / {len(S)} chains / {S.VH.nunique()} distinct VH')

log.close()
