"""
Number the Omi-32 somatic mutations in standard antibody numbering schemes.

What it does
------------
1. Reads the Omi-32 germline and somatic VH / VL nucleotide sequences
   (RTF files in recurrence/sequences) and translates them.
2. Calls the somatic mutations by comparing germline and somatic protein
   sequences position by position (the pairs are equal length, no indels).
   This gives the sequential numbering used in the manuscript (residue 1 =
   first residue of the mature V domain), e.g. HC S56G.
3. Numbers both sequences with ANARCI in IMGT, Kabat, Chothia, Martin
   (enhanced Chothia) and AHo, and checks that germline and somatic get the
   same numbering at every residue.
4. Adds the framework / CDR region for each mutation under the CDR
   definition that goes with each scheme (see REGION_DEFINITIONS below).
5. Writes a CSV with one column per mutation and one row per numbering
   scheme, plus a per-residue numbering map for both chains.


  Sequential numbering has no CDR definition of its own. The sequential row
  carries the manuscript's region labels, which follow the Kabat definition,
  so it shows the Kabat region of the same residue.


How to run
----------
    conda activate hcdr2-structure    
    python number_omi32_mutations.py

Optional: --seq-dir PATH (default: recurrence/sequences)
          --out-dir PATH (default: the folder this script is in)

Region (CDR) definitions used
-----------------------------
Each scheme's row uses the CDR definition usually paired with it. Boundaries
are inclusive and given in that scheme's own numbers; an insertion (e.g.
Kabat 52A) belongs to the region of its integer position.

    IMGT     IMGT definition (Lefranc 2003), both chains:
             CDR1 27-38, CDR2 56-65, CDR3 105-117
    Kabat    Kabat definition (Kabat 1991):
             heavy CDR1 31-35, CDR2 50-65, CDR3 95-102
             light CDR1 24-34, CDR2 50-56, CDR3 89-97
    Chothia  Chothia definition (Chothia & Lesk 1987, as tabulated by
             Martin, bioinf.org.uk):
             heavy CDR1 26-32, CDR2 52-56, CDR3 95-102
             light CDR1 24-34, CDR2 50-56, CDR3 89-97
    Martin   Same Chothia definition, applied to Martin numbers (Martin
             renumbering moves framework insertions, not CDR boundaries).
    AHo      AHo has no widely used CDR definition of its own. The AHo row
             reports the IMGT region of the same residue (both schemes are
             structure-based). Change REGION_DEFINITIONS['AHo'] if you want
             something else.

FW1 = before CDR1, FW2 = CDR1..CDR2, FW3 = CDR2..CDR3, FW4 = after CDR3.

Note: Kabat and Chothia numbers match at most positions and differ only where
the CDR-H1 / CDR-L1 insertions are placed, so identical rows are expected.
"""

import argparse
import re
from pathlib import Path

import pandas as pd
from anarci import anarci
from Bio.Seq import Seq

# ----------------------------------------------------------------------------
# Config
# ----------------------------------------------------------------------------

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_SEQ_DIR = SCRIPT_DIR.parent / 'recurrence' / 'sequences'
DEFAULT_OUT_DIR = SCRIPT_DIR

# Input files (RTF, nucleotide), keyed by chain
SEQ_FILES = {
    'HC': {'germline': 'Omi32_germline_HC.rtf', 'somatic': 'Omi32_somatic_HC.rtf'},
    'LC': {'germline': 'Omi32_germline_LC.rtf', 'somatic': 'Omi32_somatic_LC.rtf'},
}

# Output row order: 'sequential' first, then the ANARCI schemes
SCHEMES = ['IMGT', 'Kabat', 'Chothia', 'Martin', 'AHo']
ANARCI_SCHEME_NAMES = {'IMGT': 'imgt', 'Kabat': 'kabat', 'Chothia': 'chothia',
                       'Martin': 'martin', 'AHo': 'aho'}

# CDR boundaries, inclusive, in each definition's own numbering.
# 'H' = heavy, 'L' = light (kappa or lambda)
CDR_BOUNDARIES = {
    'IMGT':    {'H': [(27, 38), (56, 65), (105, 117)],
                'L': [(27, 38), (56, 65), (105, 117)]},
    'Kabat':   {'H': [(31, 35), (50, 65), (95, 102)],
                'L': [(24, 34), (50, 56), (89, 97)]},
    'Chothia': {'H': [(26, 32), (52, 56), (95, 102)],
                'L': [(24, 34), (50, 56), (89, 97)]},
}

# For each output row: which CDR definition to use, and which scheme's
# numbers to apply its boundaries to.
REGION_DEFINITIONS = {
    'IMGT':    {'definition': 'IMGT',    'numbers_from': 'IMGT'},
    'Kabat':   {'definition': 'Kabat',   'numbers_from': 'Kabat'},
    'Chothia': {'definition': 'Chothia', 'numbers_from': 'Chothia'},
    'Martin':  {'definition': 'Chothia', 'numbers_from': 'Martin'},
    'AHo':     {'definition': 'IMGT',    'numbers_from': 'IMGT'},
    # manuscript labels: Kabat region of the same residue
    'sequential': {'definition': 'Kabat', 'numbers_from': 'Kabat'},
}

# The 13 Omi-32 substitutions in sequential numbering, as listed in the
# manuscript. The script calls the mutations from the sequences itself and
# stops if they do not match this list.
EXPECTED_MUTATIONS = {
    'HC': ['Q1E', 'S31N', 'I51Y', 'S56G', 'Y59F', 'A88V'],
    'LC': ['E1A', 'V3R', 'L4M', 'V29I', 'Y33F', 'S94T', 'E107D'],
}

OUT_MUTATION_CSV = 'omi32_mutation_numbering.csv'
OUT_RESIDUE_MAP_CSV = 'omi32_residue_numbering_map.csv'


# ----------------------------------------------------------------------------
# Functions
# ----------------------------------------------------------------------------

def read_rtf_nucleotides(path):
    """Return the nucleotide sequence stored in an RTF file (upper case).

    Strips RTF control words and braces, then takes the longest run of
    A/C/G/T characters, which is the sequence itself.
    """
    text = Path(path).read_text(errors='ignore')
    text = re.sub(r'\\[a-zA-Z]+-?\d* ?', ' ', text)   # control words like \fs24
    text = re.sub(r'[{}\\]', ' ', text)
    text = re.sub(r'\s+', '', text)                     # sequence may wrap lines
    runs = re.findall(r'[ACGTacgt]+', text)
    seq = max(runs, key=len).upper()
    if len(seq) < 200 or len(seq) % 3 != 0:
        raise ValueError(f'{path}: parsed sequence length {len(seq)} looks wrong')
    return seq


def translate(nt):
    aa = str(Seq(nt).translate())
    if '*' in aa:
        raise ValueError('stop codon in translated sequence')
    return aa


def call_mutations(germline_aa, somatic_aa):
    """List of (sequential position, germline aa, somatic aa), 1-based."""
    if len(germline_aa) != len(somatic_aa):
        raise ValueError('germline and somatic differ in length; '
                         'positional comparison needs an alignment')
    return [(i + 1, g, s) for i, (g, s) in enumerate(zip(germline_aa, somatic_aa)) if g != s]


def number_sequence(aa, scheme):
    """Number a protein sequence with ANARCI.

    Returns (dict: 0-based sequence index -> number string such as '52A',
             chain type 'H', 'K' or 'L').
    """
    numbered, alignment_details, _ = anarci([('seq', aa)], scheme=scheme,
                                            output=False, allowed_species=['human'])
    if numbered[0] is None:
        raise ValueError(f'ANARCI could not number the sequence ({scheme})')
    numbering, start, _end = numbered[0][0]
    chain_type = alignment_details[0][0]['chain_type']

    index_to_number = {}
    i = start
    for (pos, ins), residue in numbering:
        if residue == '-':
            continue
        if aa[i] != residue:
            raise ValueError(f'ANARCI residue mismatch at index {i} ({scheme})')
        index_to_number[i] = f'{pos}{ins.strip()}'
        i += 1
    return index_to_number, chain_type


def region_of(number, chain_letter, definition):
    """Return FW1-FW4 / CDR1-CDR3 for a number string like '52A'."""
    pos = int(re.match(r'\d+', number).group())
    cdrs = CDR_BOUNDARIES[definition][chain_letter]
    for k, (lo, hi) in enumerate(cdrs):
        if lo <= pos <= hi:
            return f'CDR{k + 1}'
    n_before = sum(pos > hi for lo, hi in cdrs)
    return f'FW{n_before + 1}'


def number_chain(chain, germline_aa, somatic_aa):
    """Per-residue numbering table for one chain, all schemes."""
    rows = {i: {'chain': chain, 'sequential': i + 1,
                'germline_aa': germline_aa[i], 'somatic_aa': somatic_aa[i]}
            for i in range(len(somatic_aa))}

    chain_letter = None
    for scheme in SCHEMES:
        gl_map, gl_type = number_sequence(germline_aa, ANARCI_SCHEME_NAMES[scheme])
        so_map, so_type = number_sequence(somatic_aa, ANARCI_SCHEME_NAMES[scheme])
        if gl_map != so_map or gl_type != so_type:
            raise ValueError(f'{chain} {scheme}: germline and somatic numbered differently')
        chain_letter = 'H' if so_type == 'H' else 'L'
        for i in rows:
            rows[i][scheme] = so_map.get(i, '')   # '' = outside the numbered V domain

    for scheme in ['sequential'] + SCHEMES:
        rule = REGION_DEFINITIONS[scheme]
        for i in rows:
            number = rows[i][rule['numbers_from']]
            rows[i][f'{scheme}_region'] = (region_of(number, chain_letter, rule['definition'])
                                           if number else '')

    return pd.DataFrame(rows.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--seq-dir', type=Path, default=DEFAULT_SEQ_DIR)
    parser.add_argument('--out-dir', type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args()

    residue_tables = []
    mutation_columns = {}

    for chain, files in SEQ_FILES.items():
        germline_aa = translate(read_rtf_nucleotides(args.seq_dir / files['germline']))
        somatic_aa = translate(read_rtf_nucleotides(args.seq_dir / files['somatic']))

        mutations = call_mutations(germline_aa, somatic_aa)
        called = [f'{g}{pos}{s}' for pos, g, s in mutations]
        if called != EXPECTED_MUTATIONS[chain]:
            raise ValueError(f'{chain}: called {called}, expected {EXPECTED_MUTATIONS[chain]}')

        table = number_chain(chain, germline_aa, somatic_aa)
        residue_tables.append(table)

        for pos, g, s in mutations:
            row = table.loc[table['sequential'] == pos].iloc[0]
            column = {'sequential': f'{g}{pos}{s}, {row["sequential_region"]}'}
            for scheme in SCHEMES:
                number = row[scheme]
                column[scheme] = (f'{g}{number}{s}, {row[f"{scheme}_region"]}'
                                  if number else 'not numbered')
            mutation_columns[f'{chain}_{g}{pos}{s}'] = column

    out = pd.DataFrame(mutation_columns)
    out.index.name = 'numbering_scheme'
    out = out.loc[['sequential'] + SCHEMES].reset_index()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out_dir / OUT_MUTATION_CSV, index=False)
    pd.concat(residue_tables).to_csv(args.out_dir / OUT_RESIDUE_MAP_CSV, index=False)

    print(out.to_string(index=False))
    print(f'\nWrote {args.out_dir / OUT_MUTATION_CSV}')
    print(f'Wrote {args.out_dir / OUT_RESIDUE_MAP_CSV}')


if __name__ == '__main__':
    main()
