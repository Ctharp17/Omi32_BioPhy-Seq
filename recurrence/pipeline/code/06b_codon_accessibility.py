"""
06b_codon_accessibility.py

Codon-level mutational distance for the 13 Omi-32 substitutions, and for
every substitution other antibodies make at the 11 Kabat-numbered Omi-32
positions.

Two questions, kept separate:
  - n_nt_changes_observed: how many nucleotide differences actually exist
    between the observed germline and somatic codons (a fact about the real
    sequence).
  - single_step_reachable / shortest_steps: whether the amino acid change is
    reachable from the germline codon by ANY single-nucleotide change (a
    property of the genetic code, independent of which codon was actually
    observed -- the interesting comparison is when these two disagree).

Per the QC review, the 4 observed I->F substitutions at position 51 elsewhere
in the dataset are checked against each carrying antibody's OWN germline
codon (pulled from the IMGT nucleotide reference, keyed on that antibody's
own V allele) -- never assumed to share Omi-32's codon.

Inputs:
    sequences/Omi32_{germline,somatic}_{HC,LC}.rtf   (OMI_SEQS)
    result/omi32_mutations.tsv                                        (from 01)
    result/shm_calls_full.tsv                                         (from 02)
    wu-lab_ab-analysis/imgt_database/human_nuc/IGV.fasta               (IMGT nt reference)
    wu-lab_ab-analysis/result/Human_IGV_gene_kabat_num_{H,KL}.csv      (Kabat<->sequential map)

Outputs:
    result/codon_accessibility.tsv       the 13 Omi-32 substitutions
    result/position51_neighbourhood.tsv  every observed substitution at each
                                         of the 11 framework Omi-32 positions,
                                         classified per-antibody germline codon
"""

import csv
import re

import pandas as pd

from config_import import cfg

# --------------------------------------------------------------- genetic code --

_BASES = "TCAG"
_AAS = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTT"
        "NNKKSSRRVVVVAAAADDEEGGGG")
CODON_TABLE = {
    b1 + b2 + b3: _AAS[i]
    for i, (b1, b2, b3) in enumerate(
        (a, b, c) for a in _BASES for b in _BASES for c in _BASES)
}


def translate(nt):
    return "".join(CODON_TABLE.get(nt[i:i + 3].upper(), 'X')
                   for i in range(0, len(nt) - 2, 3))


def single_step_codons(codon):
    """Every codon exactly one nucleotide away from `codon`, excluding stops."""
    out = []
    for i in range(3):
        for b in 'ACGT':
            if b != codon[i]:
                cand = codon[:i] + b + codon[i + 1:]
                if CODON_TABLE[cand] != '*':
                    out.append(cand)
    return out


def shortest_stop_free_path(germline_codon, target_aa):
    """Fewest single-nucleotide changes from germline_codon to ANY codon
    translating to target_aa, never passing through a stop codon.

    Returns (n_steps, intermediate_aas): intermediate_aas is the sorted set
    of amino acids that lie on some shortest path (empty if n_steps <= 1).
    Exhaustive enumeration at each depth -- the codon graph is 61 nodes, so
    this is cheap and easy to audit. Capped at 3 steps; not expected to be
    hit (any two residues' codons are much closer than that), but explicit
    rather than assumed.
    """
    if CODON_TABLE[germline_codon] == target_aa:
        return 0, []
    step1 = single_step_codons(germline_codon)
    if any(CODON_TABLE[c] == target_aa for c in step1):
        return 1, []
    step1_on_path = sorted({CODON_TABLE[c1] for c1 in step1
                             if any(CODON_TABLE[c2] == target_aa
                                    for c2 in single_step_codons(c1))})
    if step1_on_path:
        return 2, step1_on_path
    path_pairs = sorted({f"{CODON_TABLE[c1]}->{CODON_TABLE[c2]}"
                          for c1 in step1 for c2 in single_step_codons(c1)
                          if any(CODON_TABLE[c3] == target_aa
                                 for c3 in single_step_codons(c2))})
    if path_pairs:
        return 3, path_pairs
    return None, []


def n_nt_changes(codon1, codon2):
    return sum(a != b for a, b in zip(codon1, codon2))


# ----------------------------------------------------------- sequence loading --

def read_rtf_sequence(path):
    """Same crude-but-loud RTF parser as 01_derive_omi32_mutations.py,
    redeclared here since 01 is a standalone script, not a library.
    """
    raw = path.read_text(encoding="utf-8", errors="replace")
    body = raw.split(r"\cf0")[-1]
    body = re.sub(r"\\[a-zA-Z]+-?\d*\s?", "", body)
    body = body.replace("{", "").replace("}", "").replace("\\", "")
    seq = "".join(c for c in body if c.upper() in "ACGTN").upper()
    return seq


def load_omi32_nt_sequences():
    return {
        ('HC', 'germline'): read_rtf_sequence(cfg.OMI_SEQS / 'Omi32_germline_HC.rtf'),
        ('HC', 'somatic'): read_rtf_sequence(cfg.OMI_SEQS / 'Omi32_somatic_HC.rtf'),
        ('LC', 'germline'): read_rtf_sequence(cfg.OMI_SEQS / 'Omi32_germline_LC.rtf'),
        ('LC', 'somatic'): read_rtf_sequence(cfg.OMI_SEQS / 'Omi32_somatic_LC.rtf'),
    }


def read_fasta(path):
    """Minimal FASTA reader -- IGV.fasta headers are bare allele names
    ('>IGHV3-33*01'), one sequence per record, so nothing fancier is needed.
    """
    seqs = {}
    name = None
    buf = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith('>'):
                if name:
                    seqs[name] = ''.join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if name:
            seqs[name] = ''.join(buf)
    return seqs


def is_kabat_position_column(col):
    return '-' not in col and '_' not in col and col not in ('score', 'Id')


def load_kabat_to_seqpos(path):
    """{allele: {kabat_label_lower: seq_pos}} -- the sequential (frame-1,
    1-indexed) amino acid position for every non-gap Kabat column, per
    allele. Matches 01_derive_omi32_mutations.py's load_numbered_germlines
    exactly (same non-gap filtering), just inverted to key on Kabat label.
    """
    out = {}
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh)
        pos_cols = [c for c in reader.fieldnames if is_kabat_position_column(c)]
        for row in reader:
            pairs = [(c, row[c]) for c in pos_cols if row[c] not in ('-', '')]
            out[row['Id']] = {label.lower(): i + 1 for i, (label, _) in enumerate(pairs)}
    return out


MUTATION_RE = re.compile(r'^([A-Z])(\d+[a-z]?)([A-Z])$')


def parse_mutation(mut):
    m = MUTATION_RE.match(mut)
    if not m:
        return None
    return m.group(1), m.group(2), m.group(3)  # germline_aa, kabat_label, mutant_aa


# ------------------------------------------------------ Part A: Omi-32 itself --

def build_omi32_codon_table(omi32_mutations, omi32_nt):
    rows = []
    for _, m in omi32_mutations.iterrows():
        chain = m['chain']
        seq_pos = int(m['seq_pos'])
        g_nt = omi32_nt[(chain, 'germline')]
        s_nt = omi32_nt[(chain, 'somatic')]
        g_codon = g_nt[(seq_pos - 1) * 3: seq_pos * 3]
        s_codon = s_nt[(seq_pos - 1) * 3: seq_pos * 3]
        assert translate(g_codon) == m['germline_aa'], (
            f"{chain} seq_pos {seq_pos}: codon {g_codon} translates to "
            f"{translate(g_codon)}, expected {m['germline_aa']}")
        assert translate(s_codon) == m['mutant_aa'], (
            f"{chain} seq_pos {seq_pos}: codon {s_codon} translates to "
            f"{translate(s_codon)}, expected {m['mutant_aa']}")
        steps, intermediates = shortest_stop_free_path(g_codon, m['mutant_aa'])
        rows.append({
            'chain': chain, 'kabat_pos': m['kabat_pos'], 'seq_pos': seq_pos,
            'region': m['region'], 'germline_aa': m['germline_aa'],
            'mutant_aa': m['mutant_aa'], 'germline_codon': g_codon,
            'somatic_codon': s_codon,
            'n_nt_changes_observed': n_nt_changes(g_codon, s_codon),
            'single_step_reachable': steps == 1,
            'shortest_steps': steps,
            'intermediate_aas': ','.join(intermediates),
        })
    return pd.DataFrame(rows)


# --------------------------------------------- Part B: other antibodies' subs --

# The 11 Kabat-numbered Omi-32 positions (chain, kabat_label). The 2
# off-framework mutations (LC S94T, E107D) have no Kabat label and are out
# of scope here -- shm_calls_full.tsv only records Kabat-numbered mutations,
# so there is no comparable "other antibodies at this position" population
# for them without separate alignment work (script 08).
OMI32_FRAMEWORK_POSITIONS = [(chain, pos) for chain, pos, *_ in cfg.OMI32_MUTATIONS]


def find_observed_substitutions(calls):
    """Every (antibody, chain, kabat_label) substitution that lands on one
    of the 11 Omi-32 framework positions, across the whole 8,048-antibody
    table. Restricted to analyzed (ok/no_allele_fallback), natural-somatic
    antibodies -- the primary population for this analysis.
    """
    position_set = set(OMI32_FRAMEWORK_POSITIONS)
    analyzed = calls[calls['status'].isin(['ok', 'no_allele_fallback']) &
                      calls['is_natural_somatic']]
    rows = []
    for _, ab in analyzed.iterrows():
        if not ab['mutations']:
            continue
        for mut in ab['mutations'].split(','):
            parsed = parse_mutation(mut)
            if parsed is None:
                continue
            g_aa, label, m_aa = parsed
            if (ab['chain'], label) not in position_set:
                continue
            rows.append({
                'chain': ab['chain'], 'omi32_kabat_pos': label,
                'ID': ab['ID'], 'donor': ab['donor'],
                'germline_allele': ab['germline_allele'],
                'antibody_germline_aa': g_aa, 'antibody_mutant_aa': m_aa,
            })
    return pd.DataFrame(rows)


def classify_observed_substitutions(observed, ab_kabat_to_seqpos, nt_seqs):
    """Per substitution, pull that SPECIFIC antibody's own germline codon
    (via its own germline_allele, not Omi-32's) and classify single-step vs.
    multi-step. This is the piece that gets the position-51 I->F cases right.
    """
    rows = []
    for _, obs in observed.iterrows():
        allele = obs['germline_allele']
        chain = obs['chain']
        label = obs['omi32_kabat_pos']
        seqpos_map = ab_kabat_to_seqpos[chain].get(allele)
        nt = nt_seqs[chain].get(allele)
        if seqpos_map is None or nt is None or label not in seqpos_map:
            rows.append({**obs.to_dict(), 'germline_codon': '', 'n_nt_changes_observed': '',
                         'single_step_reachable': '', 'shortest_steps': '',
                         'intermediate_aas': '', 'status': 'no_nt_reference'})
            continue
        seq_pos = seqpos_map[label]
        codon = nt[(seq_pos - 1) * 3: seq_pos * 3].upper()
        if len(codon) != 3 or translate(codon) != obs['antibody_germline_aa']:
            rows.append({**obs.to_dict(), 'germline_codon': codon, 'n_nt_changes_observed': '',
                         'single_step_reachable': '', 'shortest_steps': '',
                         'intermediate_aas': '', 'status': 'codon_aa_mismatch'})
            continue
        steps, intermediates = shortest_stop_free_path(codon, obs['antibody_mutant_aa'])
        rows.append({**obs.to_dict(), 'germline_codon': codon,
                     'n_nt_changes_observed': '',  # somatic codon of OTHER antibodies not extracted (nt not needed beyond germline for this classification)
                     'single_step_reachable': steps == 1, 'shortest_steps': steps,
                     'intermediate_aas': ','.join(intermediates), 'status': 'ok'})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------ main --

def main():
    cfg.ensure_dirs()

    print("=== Part A: the 13 Omi-32 substitutions ===")
    omi32_mutations = pd.read_csv(cfg.RESULT / 'omi32_mutations.tsv', sep='\t', dtype=str)
    omi32_nt = load_omi32_nt_sequences()
    omi32_table = build_omi32_codon_table(omi32_mutations, omi32_nt)

    out_a = cfg.RESULT / 'codon_accessibility.tsv'
    omi32_table.to_csv(out_a, sep='\t', index=False)
    print(omi32_table.to_string(index=False))
    print(f"wrote: {out_a}")

    n_multi = (~omi32_table['single_step_reachable']).sum()
    print(f"\n{n_multi} / {len(omi32_table)} Omi-32 substitutions are NOT "
          f"single-step accessible from the germline codon:")
    if n_multi:
        print(omi32_table.loc[~omi32_table['single_step_reachable'],
              ['chain', 'kabat_pos', 'germline_aa', 'mutant_aa', 'germline_codon',
               'shortest_steps', 'intermediate_aas']].to_string(index=False))

    print("\n=== Part B: substitutions other antibodies make at the 11 "
          "Omi-32 framework positions ===")
    calls = pd.read_csv(cfg.RESULT / 'shm_calls_full.tsv', sep='\t',
                         dtype=str, keep_default_na=False)
    calls['is_natural_somatic'] = calls['is_natural_somatic'] == 'True'

    observed = find_observed_substitutions(calls)
    print(f"{len(observed)} observed substitutions at the 11 Omi-32 "
          f"framework positions (natural-somatic, analyzed antibodies).")

    print("loading IMGT nucleotide reference and Kabat<->sequential maps...")
    fasta = read_fasta(cfg.WULAB / 'imgt_database' / 'human_nuc' / 'IGV.fasta')
    ab_kabat_to_seqpos = {
        'HC': load_kabat_to_seqpos(cfg.ANARCI_REF_H),
        'LC': load_kabat_to_seqpos(cfg.ANARCI_REF_L),
    }
    nt_seqs = {'HC': fasta, 'LC': fasta}

    classified = classify_observed_substitutions(observed, ab_kabat_to_seqpos, nt_seqs)
    out_b = cfg.RESULT / 'position51_neighbourhood.tsv'
    classified.to_csv(out_b, sep='\t', index=False)
    print(f"wrote: {out_b}")

    usable = classified[classified['status'] == 'ok']
    n_bad = len(classified) - len(usable)
    if n_bad:
        print(f"{n_bad} substitutions could not be classified "
              f"({classified.loc[classified['status'] != 'ok', 'status'].value_counts().to_dict()})")

    print("\nfraction single-step accessible, by Omi-32 position:")
    for (chain, pos), grp in usable.groupby(['chain', 'omi32_kabat_pos']):
        n_single = grp['single_step_reachable'].sum()
        print(f"  {chain} {pos:>3s}: {n_single:3d} / {len(grp):3d} "
              f"({n_single/len(grp):.1%}) single-step")
    n_single_total = usable['single_step_reachable'].sum()
    print(f"\nHEADLINE: {n_single_total} / {len(usable)} "
          f"({n_single_total/len(usable):.1%}) of all observed substitutions "
          f"at Omi-32 positions are single-step accessible from that "
          f"antibody's own germline codon.")

    print("\n--- position 51 I->F gotcha check ---")
    itf = usable[(usable['chain'] == 'HC') & (usable['omi32_kabat_pos'] == '51') &
                 (usable['antibody_germline_aa'] == 'I') &
                 (usable['antibody_mutant_aa'] == 'F')]
    print(f"{len(itf)} observed I->F substitutions at position 51.")
    if len(itf):
        print(itf[['ID', 'donor', 'germline_allele', 'germline_codon',
                    'single_step_reachable', 'shortest_steps']].to_string(index=False))


if __name__ == "__main__":
    main()
