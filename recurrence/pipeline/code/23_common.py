"""
23_common.py -- shared helpers for SPEC_23 scripts (import with seqproc._load_module).

Germline reference in IMGT numbering, built from 23a's cached ANARCI-imgt run on the
reconstructed Wu-lab germline aa (qc/full_depth/_work_23a/germline_imgt_{H,KL}.csv) and
the IMGT nt reference (wu-lab_ab-analysis/imgt_database/human_nuc/IGV.fasta).
Codon index i of an allele's nt <-> IMGT label labels[i] (None = residue ANARCI left
unnumbered).
"""
import re
import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

W23A = cfg.FULL_DEPTH_QC / "_work_23a"
NT_REF = cfg.WULAB / "imgt_database" / "human_nuc" / "IGV.fasta"
CODON = seqproc._load_module("m01c", "01_derive_omi32_mutations.py").CODON_TABLE

# IMGT loop definitions (integer positions, inclusive)
LOOPS = {"H1": (27, 38), "H2": (56, 65), "L1": (27, 38)}
# which loop each analysis position (Kabat name) lives in
POS_LOOP = {("HC", "31"): "H1", ("HC", "51"): "H2", ("HC", "55"): "H2", ("HC", "58"): "H2",
            ("LC", "28"): "L1", ("LC", "32"): "L1"}   # HC 84 / others: no loop


def imgt_int(label):
    return int(re.match(r"\d+", label).group(0))


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:], []
        else:
            buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


@lru_cache(maxsize=1)
def germline_imgt():
    """{(chain, allele): {'labels': [label|None per codon], 'aa': str, 'nt': str,
    'by_label': {label: codon_index}}} for every allele numbered by ANARCI-imgt."""
    nt = {k.split("|")[0] if "|" in k else k: v for k, v in read_fasta(NT_REF).items()}
    out = {}
    for ck, pre, f in (("HC", "H", "germline_imgt_H.csv"), ("LC", "L", "germline_imgt_KL.csv")):
        tbl, cols = seqproc.load_kabat_csv(W23A / f)
        for sid, row in tbl.items():
            if not sid.startswith(pre + "__"):
                continue
            allele = sid.split("__", 1)[1]
            res = [(c, row[c]) for c in cols if row.get(c) not in (None, "", "-")]
            start = int(row["seqstart_index"])
            n_codons = None
            seq = nt.get(allele, "").upper()
            if not seq:
                continue
            n_codons = len(seq) // 3
            labels = [None] * n_codons
            aa = ["X"] * n_codons
            ok = True
            for i, (lab, a) in enumerate(res):
                ci = start + i
                if ci >= n_codons:
                    ok = False
                    break
                labels[ci] = lab
                aa[ci] = a
            if not ok:
                continue
            out[(ck, allele)] = {"labels": labels, "aa": "".join(aa), "nt": seq,
                                 "by_label": {l: i for i, l in enumerate(labels) if l is not None}}
    return out


def loop_len_of_labels(labels, loop):
    lo, hi = LOOPS[loop]
    return sum(1 for l in labels if l is not None and lo <= imgt_int(l) <= hi)


# ---------------------------------------------------------------- conditional masking
def partner_residue_map():
    """{(chain, allele, imgt_pos): {partner_aa: [partner alleles]}} from
    qc/full_depth/confusable_alleles.tsv (aa_changes tokens are 'X<pos>Y' with X = allele_a's
    germline aa and Y = allele_b's). Gap-vs-residue differences ('-') carry no residue and are skipped."""
    import pandas as pd
    P = pd.read_csv(cfg.FULL_DEPTH_QC / "confusable_alleles.tsv", sep="\t", dtype=str, keep_default_na=False)
    out = {}
    for r in P.itertuples():
        if not r.aa_changes:
            continue
        for tok in r.aa_changes.split(","):
            m = re.fullmatch(r"(.)(\d+[A-Za-z]*)(.)", tok)
            if not m:
                continue
            x, pos, y = m.groups()
            if x != "-" and y != "-":
                out.setdefault((r.chain, r.allele_a, pos), {}).setdefault(y, []).append(r.allele_b)
                out.setdefault((r.chain, r.allele_b, pos), {}).setdefault(x, []).append(r.allele_a)
    return out


# ---------------------------------------------------------------- clone-level calls
AMAP = {"HC": {"31": "36", "51": "56", "55": "63", "58": "66", "84": "96"}, "LC": {"28": "29", "32": "38"}}
TARGET = {("HC", "31"): "N", ("HC", "51"): "Y", ("HC", "55"): "G", ("HC", "58"): "F", ("HC", "84"): "V",
          ("LC", "28"): "I", ("LC", "32"): "F"}
PAIRS = {"HC": [("31", "51"), ("31", "55"), ("31", "58"), ("31", "84"), ("51", "55"), ("51", "58"), ("51", "84"),
                ("55", "58"), ("55", "84"), ("58", "84")], "LC": [("28", "32")]}   # 10 + 1 = 11 intrachain pairs
FOCAL_PAIRS = [("HC", "51", "55"), ("HC", "51", "58"), ("HC", "55", "58"), ("LC", "28", "32")]


def scope_pred(chain):
    if chain == "HC":
        return {"germline": lambda g: g == cfg.OMI32_HV, "family": lambda g: g.startswith("IGHV3-"),
                "broad": lambda g: g.startswith("IGHV")}
    return {"germline": lambda g: g == cfg.OMI32_LV, "family": lambda g: g.startswith("IGKV3-"),
            "broad": lambda g: g.startswith(("IGKV", "IGLV"))}


def scope_members(df, chain):
    """{scope: boolean ndarray} from v_gene."""
    import numpy as np
    return {sc: df["v_gene"].map(f).to_numpy(dtype=bool) for sc, f in scope_pred(chain).items()}


def add_clone_calls(df, chain, pm=None, blanket=None, screen=None):
    """Adds, for each analysis position p = <chain><kabat>:
       p_cond_masked  consensus mutant aa equals a confusable partner's germline aa
       p_blank_masked assigned allele has any confusable partner differing at this IMGT position
       p_screen       (donor, allele, imgt_pos, aa) flagged by the undocumented-allele screen (23d)
       p_callable     not conditionally masked and not screen-flagged        (PRIMARY)
       p_callable_b   not blanket masked and not screen-flagged              (blanket-mask sensitivity)
       p_event        callable and a consensus substitution here;  p_spec = ... to the Omi-32 residue
       p_event_b / p_spec_b: the same under the blanket mask."""
    import numpy as np
    pm = pm if pm is not None else partner_residue_map()
    alleles = df["v_allele"].to_numpy()
    donors = df["donor_id"].to_numpy()
    for kn, ip in AMAP[chain].items():
        p = f"{chain}{kn}"
        cons = df[f"{p}_cons_mut_aa"].fillna("").to_numpy()
        cm = np.array([c != "" and c in pm.get((chain, a, ip), {}) for c, a in zip(cons, alleles)])
        bm = np.array([ip in blanket.get((chain, a), ()) for a in alleles]) if blanket else np.zeros(len(df), bool)
        sf = np.array([(d, a, ip, c) in screen for d, a, c in zip(donors, alleles, cons)]) if screen else np.zeros(len(df), bool)
        df[f"{p}_cond_masked"], df[f"{p}_blank_masked"], df[f"{p}_screen"] = cm, bm, sf
        df[f"{p}_callable"] = ~cm & ~sf
        df[f"{p}_callable_b"] = ~bm & ~sf
        has = cons != ""
        df[f"{p}_event"] = has & df[f"{p}_callable"].to_numpy()
        df[f"{p}_spec"] = (cons == TARGET[(chain, kn)]) & df[f"{p}_callable"].to_numpy()
        df[f"{p}_event_b"] = has & df[f"{p}_callable_b"].to_numpy()
        df[f"{p}_spec_b"] = (cons == TARGET[(chain, kn)]) & df[f"{p}_callable_b"].to_numpy()
    return df


def load_screen_flags():
    """set of (donor, allele, imgt_pos, aa) flagged by 23d (empty set if the file does not exist yet)."""
    import pandas as pd
    p = cfg.FULL_DEPTH_QC / "allele_screen_flags.tsv"
    if not p.exists():
        return set()
    F = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    return set(zip(F.donor_id, F.allele, F.imgt_pos, F.aa))


def load_blanket_masks():
    import pandas as pd
    M = pd.read_csv(cfg.FULL_DEPTH_QC / "confusable_allele_masks.tsv", sep="\t", dtype=str, keep_default_na=False)
    return {(r.chain, r.allele): set(r.masked_positions_imgt.split(",")) for r in M.itertuples()}
