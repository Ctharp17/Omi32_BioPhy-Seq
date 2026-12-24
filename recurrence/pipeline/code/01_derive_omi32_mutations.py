"""
01_derive_omi32_mutations.py

Re-derive the Omi-32 mutation set from nucleotide sequences, from scratch.

Reads the four RTF files in Omi_ab_seqs/, translates germline and somatic
VH/VL, calls amino acid substitutions positionally, identifies the germline
allele by exact match against the ANARCI-numbered IMGT reference, and maps
every substitution from sequential onto Kabat numbering.

This script exists so the mutation set in 00_config.py can be independently
regenerated and checked rather than trusted. Its output should reproduce
OMI32_MUTATIONS exactly; script 02 asserts that it does.

Inputs : Omi_ab_seqs/Omi32_{germline,somatic}_{HC,LC}.rtf
         wu-lab_ab-analysis/result/Human_IGV_gene_kabat_num_{H,KL}.csv
Output : result/omi32_mutations.tsv
         qc/omi32_translation.txt
"""

import csv
import re
import sys
import textwrap

from config_import import cfg  # thin shim so this runs from any cwd

# --------------------------------------------------------------- helpers --

# Standard genetic code, built once rather than typed out.
_BASES = "TCAG"
_AAS = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTT"
        "NNKKSSRRVVVVAAAADDEEGGGG")
CODON_TABLE = {
    b1 + b2 + b3: _AAS[i]
    for i, (b1, b2, b3) in enumerate(
        (a, b, c) for a in _BASES for b in _BASES for c in _BASES)
}

# ANARCI CSV columns that are metadata, not Kabat positions.
META_COLS = {"Id", "domain_no", "hmm_species", "chain_type", "e-value",
             "score", "seqstart_index", "seqend_index", "identity_species",
             "v_gene", "v_identity", "j_gene", "j_identity"}


def read_rtf_sequence(path):
    """Pull the nucleotide sequence out of a TextEdit-style RTF file.

    RTF control words are stripped, then anything that is not ACGTN is
    discarded. Deliberately crude -- these files contain one sequence and
    nothing else, and a crude parser fails loudly rather than silently.
    """
    raw = path.read_text(encoding="utf-8", errors="replace")
    body = raw.split(r"\cf0")[-1]                       # after the last colour tag
    body = re.sub(r"\\[a-zA-Z]+-?\d*\s?", "", body)     # control words
    body = body.replace("{", "").replace("}", "").replace("\\", "")
    seq = "".join(c for c in body if c.upper() in "ACGTN").upper()
    if not seq:
        sys.exit(f"ERROR: no nucleotide sequence found in {path}")
    return seq


def translate(nt):
    """Translate in frame 1. Unknown codons (containing N) become X."""
    return "".join(CODON_TABLE.get(nt[i:i + 3], "X")
                   for i in range(0, len(nt) - 2, 3))


def load_numbered_germlines(path, gene_prefix):
    """Return {allele_id: [(kabat_label, residue), ...]} for one gene.

    Gap positions are dropped, so the concatenated residues reconstruct the
    germline V-region sequence and the list index gives sequential position.
    """
    out = {}
    with open(path) as fh:
        reader = csv.DictReader(fh)
        pos_cols = [c for c in reader.fieldnames
                    if c not in META_COLS and c.strip()]
        for row in reader:
            if not row["Id"].startswith(gene_prefix):
                continue
            out[row["Id"]] = [(c, row[c]) for c in pos_cols
                              if row[c] not in ("-", "")]
    return out


def identify_allele(germline_aa, candidates):
    """Find the allele whose numbered V region exactly prefixes our germline.

    Returns (allele_id, pairs, n_residues, n_mismatches). An exact match is
    required for the analysis to proceed; anything else is reported so the
    failure is visible rather than silently tolerated.
    """
    best = None
    for allele_id, pairs in sorted(candidates.items()):
        ref = "".join(aa for _, aa in pairs)
        n = len(ref)
        mismatches = sum(1 for i in range(min(n, len(germline_aa)))
                         if germline_aa[i] != ref[i])
        if mismatches == 0 and germline_aa[:n] == ref:
            return allele_id, pairs, n, 0
        if best is None or mismatches < best[3]:
            best = (allele_id, pairs, n, mismatches)
    return best


def classify_region(kabat_label, chain):
    """Kabat CDR definitions. Insertion codes (52A, 27A) strip to their number."""
    if kabat_label is None:
        return "outside V region"
    num = int(re.match(r"(\d+)", kabat_label).group(1))
    if chain == "HC":
        if 31 <= num <= 35:  return "CDR-H1"
        if 50 <= num <= 65:  return "CDR-H2"
        if 95 <= num <= 102: return "CDR-H3"
    else:
        if 24 <= num <= 34:  return "CDR-L1"
        if 50 <= num <= 56:  return "CDR-L2"
        if 89 <= num <= 97:  return "CDR-L3"
    return "framework"


# ------------------------------------------------------------------ main --

def main():
    cfg.ensure_dirs()
    chains = {
        "HC": ("Omi32_germline_HC.rtf", "Omi32_somatic_HC.rtf",
               cfg.ANARCI_REF_H, cfg.OMI32_HV),
        "LC": ("Omi32_germline_LC.rtf", "Omi32_somatic_LC.rtf",
               cfg.ANARCI_REF_L, cfg.OMI32_LV),
    }

    rows = []
    log = []
    for chain, (gfile, sfile, reffile, gene) in chains.items():
        g_nt = read_rtf_sequence(cfg.OMI_SEQS / gfile)
        s_nt = read_rtf_sequence(cfg.OMI_SEQS / sfile)

        # QC gates. Each is a hard stop -- a silent pass here would poison
        # everything downstream.
        if len(g_nt) % 3 or len(s_nt) % 3:
            sys.exit(f"ERROR: {chain} sequence length is not a multiple of 3")
        if len(g_nt) != len(s_nt):
            sys.exit(f"ERROR: {chain} germline and somatic differ in length "
                     f"({len(g_nt)} vs {len(s_nt)}); an indel is present and "
                     f"positional comparison is invalid -- align first")

        g_aa, s_aa = translate(g_nt), translate(s_nt)
        if "*" in g_aa or "*" in s_aa:
            sys.exit(f"ERROR: stop codon in translated {chain}")

        nt_diffs = [i for i in range(len(g_nt)) if g_nt[i] != s_nt[i]]
        codons = sorted({i // 3 for i in nt_diffs})
        silent = [c for c in codons if g_aa[c] == s_aa[c]]

        allele, pairs, n_ref, mism = identify_allele(
            g_aa, load_numbered_germlines(reffile, gene))
        if mism:
            sys.exit(f"ERROR: {chain} germline does not exactly match any "
                     f"{gene} allele (best {allele}, {mism} mismatches)")

        seq_to_kabat = {i + 1: pairs[i][0] for i in range(min(n_ref, len(g_aa)))}

        log.append(f"===== {chain} =====")
        log.append(f"germline allele      : {allele} (exact, {n_ref} residues)")
        log.append(f"nt length            : {len(g_nt)} (in frame, no indels)")
        log.append(f"nt differences       : {len(nt_diffs)}")
        log.append(f"codons changed       : {len(codons)} "
                   f"({len(codons) - len(silent)} replacement, {len(silent)} silent)")
        log.append(f"\ngermline aa:\n" + "\n".join(textwrap.wrap(g_aa, 60)))
        log.append(f"\nsomatic aa:\n" + "\n".join(textwrap.wrap(s_aa, 60)) + "\n")

        for i in range(len(g_aa)):
            if g_aa[i] == s_aa[i]:
                continue
            seq_pos = i + 1
            kabat = seq_to_kabat.get(seq_pos)
            rows.append({
                "chain": chain,
                "germline_allele": allele,
                "seq_pos": seq_pos,
                "kabat_pos": kabat if kabat else "NA",
                "germline_aa": g_aa[i],
                "mutant_aa": s_aa[i],
                "mutation": f"{g_aa[i]}{kabat}{s_aa[i]}" if kabat
                            else f"{g_aa[i]}{seq_pos}{s_aa[i]} (sequential)",
                "region": classify_region(kabat, chain),
                "in_framework": "yes" if kabat else "no",
            })

    out = cfg.RESULT / "omi32_mutations.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    (cfg.QC / "omi32_translation.txt").write_text("\n".join(log))

    n_fw = sum(1 for r in rows if r["in_framework"] == "yes")
    print("\n".join(log))
    print(f"{len(rows)} substitutions total "
          f"({n_fw} in V-region framework, {len(rows) - n_fw} outside)")
    print(f"wrote: {out}")
    print(f"wrote: {cfg.QC / 'omi32_translation.txt'}")

    # Cross-check against the hand-entered list in 00_config.py. If these
    # ever disagree, the config is stale and everything downstream is wrong.
    derived = {(r["chain"], r["kabat_pos"], r["germline_aa"], r["mutant_aa"])
               for r in rows if r["in_framework"] == "yes"}
    configured = {(c, p, g, m) for c, p, g, m, _, _ in cfg.OMI32_MUTATIONS}
    if derived != configured:
        print("\nWARNING: derived mutations disagree with 00_config.py")
        print(f"  only in derived : {sorted(derived - configured)}")
        print(f"  only in config  : {sorted(configured - derived)}")
        sys.exit(1)
    print("\nOK: derived mutation set matches 00_config.py exactly")


if __name__ == "__main__":
    main()
