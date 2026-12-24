"""
seqproc.py -- dataset-agnostic sequence-processing module.

Produces the 06d_coupling.py standardized input table (see 06d_coupling.py)
from RAW antibody sequences, for datasets that aren't pre-processed
like Wu (Cao, OAS). IgBLAST (V/J assignment) + ANARCI (Kabat numbering) +
SHM calling, using the SAME IMGT reference and comparison logic as the Wu
pipeline so Kabat positions 51/55/58/28/32 are comparable across datasets.

SHM-calling/classification logic (`classify_and_call`, `load_kabat_csv`,
`resolve_germline_key`, `compare_positions`) is imported directly from
02_build_shm_table.py, not re-implemented -- this is the guardrail the spec
calls out explicitly (same comparison logic across datasets). `has_any_at_
position` is imported from 06_cooccurrence.py for the same reason.

IgBLAST reference databases (built once from the Wu lab's own IMGT nt fastas,
via makeigblastdb) live in data/igblast_db/ in THIS repo, never written into
wu-lab_ab-analysis/ (read-only). Both igblastn and ANARCI run in the
`germline_reversion` conda env (igblast 1.22.0 + ANARCI + hmmer, installed
2026-10-12 -- neither existed anywhere on this machine before).

Cole Tharp / Phillips lab -- Tharp et al. 2026 revisions.
"""
import importlib.util
import subprocess
from pathlib import Path

import pandas as pd
from Bio.Seq import Seq

from config_import import cfg

# --------------------------------------------- reuse 02/06 logic verbatim --

def _load_module(name, relpath):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).resolve().parent / relpath)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

shm02 = _load_module("shm02", "02_build_shm_table.py")
cooc06 = _load_module("cooc06", "06_cooccurrence.py")

load_kabat_csv = shm02.load_kabat_csv
classify_and_call = shm02.classify_and_call
resolve_germline_key = shm02.resolve_germline_key
compare_positions = shm02.compare_positions
position_to_integer = shm02.position_to_integer
has_any_at_position = cooc06.has_any_at_position

# ------------------------------------------------------------------ setup --

CONDA_ENV = "germline_reversion"
IGBLAST_DB_DIR = cfg.ROOT / "data" / "igblast_db"
IGBLAST_V_DB = IGBLAST_DB_DIR / "IGV"
IGBLAST_J_DB = IGBLAST_DB_DIR / "IGJ"
IGBLAST_D_DB = IGBLAST_DB_DIR / "IGD"
IGBLAST_AUX = cfg.WULAB / "imgt_database" / "optional_file" / "human_gl.aux"

HC_POSITIONS = ("51", "55", "58")
LC_POSITIONS = ("28", "32")
# IGHV3-30 / IGHV3-30-3 confuser pair (allele-sensitivity QC).
CONFUSER_GENES = {"IGHV3-30", "IGHV3-30-3", "IGHV3-33"}


def _conda_run(args):
    cmd = ["conda", "run", "-n", CONDA_ENV] + args
    return subprocess.run(cmd, check=True, capture_output=True, text=True)


# -------------------------------------------------------------- IgBLAST step --

def run_igblast_airr(fasta_path, out_tsv):
    """AIRR tsv (outfmt 19): v_call/j_call/cdr3(_aa)/sequence_aa/etc."""
    _conda_run(["igblastn", "-query", str(fasta_path),
                "-germline_db_V", str(IGBLAST_V_DB),
                "-germline_db_J", str(IGBLAST_J_DB),
                "-germline_db_D", str(IGBLAST_D_DB),
                "-organism", "human", "-domain_system", "kabat",
                "-auxiliary_data", str(IGBLAST_AUX),
                "-outfmt", "19", "-out", str(out_tsv)])
    return pd.read_csv(out_tsv, sep="\t", dtype=str)


def run_igblast_hits(fasta_path, out_txt, num_v=5):
    """Ranked V-gene hit table (outfmt 7, -num_alignments_V) for the
    allele-sensitivity QC's 'next-best alternative V allele'.
    """
    _conda_run(["igblastn", "-query", str(fasta_path),
                "-germline_db_V", str(IGBLAST_V_DB),
                "-germline_db_J", str(IGBLAST_J_DB),
                "-germline_db_D", str(IGBLAST_D_DB),
                "-organism", "human", "-domain_system", "kabat",
                "-auxiliary_data", str(IGBLAST_AUX),
                "-num_alignments_V", str(num_v),
                "-outfmt", "7", "-out", str(out_txt)])
    return parse_igblast_hits(out_txt)


def parse_igblast_hits(path):
    """Parse igblastn outfmt 7 batch hit tables.
    Returns {query_id: [(allele, pct_identity, bitscore), ...]}, V hits only,
    in igblast's own bitscore-descending order.
    """
    hits = {}
    current_query = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("# Query:"):
                current_query = line.split("# Query:", 1)[1].strip()
                hits.setdefault(current_query, [])
            elif line.startswith("V\t") and current_query is not None:
                parts = line.split("\t")
                allele, pct_identity, bitscore = parts[2], float(parts[3]), float(parts[-1])
                hits[current_query].append((allele, pct_identity, bitscore))
    return hits


def next_best_distinct_gene(hits_list):
    """First hit whose GENE differs from the top hit's gene (ties at the
    same gene/different allele don't count -- they can't fabricate a
    different Kabat-reference row's worth of spurious coupling).
    None if no distinct-gene alternative appears in the hit list.
    """
    if not hits_list:
        return None
    top_gene = hits_list[0][0].split("*")[0]
    for allele, pct_identity, bitscore in hits_list[1:]:
        if allele.split("*")[0] != top_gene:
            return allele, pct_identity, bitscore
    return None


# --------------------------------------------------------------- ANARCI step --

def full_frame_translation(nt_seq, anchor_aa, rev_comp):
    """IgBLAST's own AIRR `sequence_aa` is clipped to its local-alignment
    boundary, which silently drops N-terminal residues whenever they carry a
    mutation (confirmed empirically: v_germline_start > 1 exactly in these
    cases -- a classic local-alignment edge-trimming artifact, NOT a frame
    bug). ANARCI's HMM domain search tolerates flanking junk fine, so the fix
    is to feed it a full, untrimmed, correctly-framed translation instead of
    IgBLAST's edge-clipped one. Frame/strand is found by brute force (3
    frames x forward/revcomp) and anchored against IgBLAST's own `sequence_aa`
    (a 30-aa prefix is enough and avoids trailing-partial-codon edge misses).
    Returns None if no frame reproduces the anchor (should not happen for a
    productive rearrangement).

    Some source sequences (observed in Cao) carry literal '-' gap runs --
    curated in-frame deletions relative to germline, not noise (confirmed:
    gap lengths are multiples of 3). Critically, the gap's phase is defined
    by the alignment to germline, NOT by this fragment's own raw-string
    frame-0 start, so a deletion that IS in-frame biologically can still
    straddle a mixed real-base+gap codon (e.g. 'AC-') when you naively
    translate the raw string positionally -- `gap='-'`-aware translation
    only handles a codon that is ENTIRELY gap characters, so a straddling
    codon still raises. The fix is to strip the dashes out before framing
    at all: they mark bases genuinely absent from the subject's actual
    sequence, not placeholders to be translated in place, so removing them
    and translating the resulting (shorter, contiguous) sequence gives the
    true protein directly, with no mixed codons possible.
    """
    anchor = anchor_aa[:30] if len(anchor_aa) >= 30 else anchor_aa
    nt_seq = nt_seq.replace("-", "")
    candidates = [nt_seq, str(Seq(nt_seq).reverse_complement())] if rev_comp == "T" else [nt_seq]
    for seq in candidates:
        for frame in range(3):
            trimmed = seq[frame:]
            trimmed = trimmed[:len(trimmed) - (len(trimmed) % 3)]
            try:
                aa = str(Seq(trimmed).translate())
            except Exception:
                continue
            if anchor and anchor in aa:
                return aa
    return None


def write_aa_fasta_from_airr(airr_df, nt_by_id, out_fasta, id_col="sequence_id", aa_col="sequence_aa"):
    n, n_failed = 0, []
    with open(out_fasta, "w") as fh:
        for _, row in airr_df.iterrows():
            anchor_aa = row.get(aa_col)
            if not (isinstance(anchor_aa, str) and anchor_aa):
                continue
            qid = row[id_col]
            full_aa = full_frame_translation(nt_by_id[qid], anchor_aa, row.get("rev_comp", "F"))
            if full_aa is None:
                n_failed.append(qid)
                continue
            fh.write(f">{qid}\n{full_aa}\n")
            n += 1
    if n_failed:
        raise RuntimeError(f"full_frame_translation failed to recover frame for: {n_failed}")
    return n


def truncated_translation(nt_seq, anchor_aa, fwr4_aa, rev_comp):
    """Generalized version of the fix proven in the OAS allele-sensitivity
    gate check (qc_oas_germline_restricted.py's write_aa_fasta_truncated_at_
    stop): full_frame_translation recovers the correctly-framed FULL
    translation (fixing IgBLAST's N-terminal edge-clipping -- see that
    function's docstring), but on read-through transcripts (observed on OAS
    Bulk reads) this full translation can carry a downstream constant-region
    tail that breaks ANARCI's HMM domain search (either an in-frame stop it
    can't parse past, or a raw C-region fragment with no stop that ANARCI
    tries to fit into the V-domain, producing "numbering was found to
    decrease along the sequence"). Truncating right after `fwr4_aa` (the
    actual biological end of the J segment) fixes both failure modes and can
    never remove real V(D)J sequence, since fwr4_aa IS the last V(D)J
    segment. `anchor_aa` and `fwr4_aa` can come from either a fresh IgBLAST
    AIRR run OR (for OAS) OAS's own shipped `sequence_alignment_aa`/`fwr4_aa`
    columns directly -- OAS already ran an IgBLAST-based pipeline itself, so
    reusing its own alignment fields skips needing to re-run IgBLAST at all
    for datasets that already ship this information (only V-GENE CALLS are
    separately validated/reused from OAS; frame/truncation anchors are a
    different, dataset-logistics-only use of OAS's own columns).

    Falls back to first-stop-codon truncation if fwr4_aa is missing/not
    found, and to the untrimmed translation if neither applies. Returns None
    if full_frame_translation itself can't recover the frame.
    """
    full_aa = full_frame_translation(nt_seq, anchor_aa, rev_comp)
    if full_aa is None:
        return None
    # bound the 5' recovery window: full_frame_translation anchors on
    # whether the 30-aa anchor prefix appears ANYWHERE in the frame, with no
    # bound on how far back real sequence may extend before it -- on a
    # chimeric/adapter-contaminated read this can pull in upstream junk.
    # Cap recovery to 20 aa before the anchor match.
    anchor30 = anchor_aa[:30] if len(anchor_aa) >= 30 else anchor_aa
    anchor_idx = full_aa.find(anchor30)
    start_idx = max(0, anchor_idx - 5) if anchor_idx >= 0 else 0
    full_aa = full_aa[start_idx:]
    if isinstance(fwr4_aa, str) and fwr4_aa and fwr4_aa in full_aa:
        end_idx = full_aa.index(fwr4_aa) + len(fwr4_aa)
        full_aa = full_aa[:end_idx]
    # belt-and-suspenders: never hand ANARCI a residual stop codon, whichever
    # truncation path applied (or didn't).
    return full_aa.split("*")[0]


def run_anarci_robust(aa_records, out_prefix, dropped_ids=None, scheme='kabat'):
    """seqproc.run_anarci, but fault-tolerant: ANARCI aborts the ENTIRE batch
    if even one sequence in the fasta confuses its HMM domain search. Rather
    than hand-pick the offending id(s), bisect the batch on failure to find
    and drop whichever sequence(s) are unparseable, merge the rest.
    aa_records: {id: aa_seq}. Appends dropped ids to `dropped_ids` (if given)
    so the caller can report them. Returns the same
    {'HC': (table, pos_cols), 'LC': (table, pos_cols)} shape as run_anarci.

    `scheme` (SPEC_12 A1): threaded through to run_anarci, default 'kabat'
    preserves every existing caller's behavior unchanged (verified by
    18_aho_scope_pilot.py's regression check against a pre-existing fixture).
    The pilot is the only caller that passes scheme='aho'.
    """
    if dropped_ids is None:
        dropped_ids = []
    if not aa_records:
        return {}
    fasta_path = out_prefix.parent / f"{out_prefix.name}_batch.fasta"
    with open(fasta_path, "w") as fh:
        for qid, seq in aa_records.items():
            fh.write(f">{qid}\n{seq}\n")
    try:
        return run_anarci(fasta_path, out_prefix, scheme=scheme)
    except Exception:
        if len(aa_records) == 1:
            dropped_ids.append(next(iter(aa_records)))
            return {}
        items = list(aa_records.items())
        mid = len(items) // 2
        left = dict(items[:mid])
        right = dict(items[mid:])
        left_out = run_anarci_robust(left, out_prefix.parent / f"{out_prefix.name}_L", dropped_ids, scheme=scheme)
        right_out = run_anarci_robust(right, out_prefix.parent / f"{out_prefix.name}_R", dropped_ids, scheme=scheme)
        merged = {}
        for key in ("HC", "LC"):
            tables = []
            pos_cols = None
            for part in (left_out, right_out):
                if key in part:
                    tables.append(part[key][0])
                    pos_cols = part[key][1] if pos_cols is None else pos_cols
            if tables:
                merged_table = {}
                for t in tables:
                    merged_table.update(t)
                merged[key] = (merged_table, pos_cols)
        return merged


def read_fasta(path):
    seqs, cur_id = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                cur_id = line[1:]
                seqs[cur_id] = ""
            elif cur_id is not None:
                seqs[cur_id] += line
    return seqs


def run_anarci(fasta_path, out_prefix, scheme='kabat'):
    """Returns {'HC': (table, pos_cols), 'LC': (table, pos_cols)} for
    whichever chain types ANARCI found (same --scheme kabat --csv invocation
    Wu used by default; _H.csv / _KL.csv parsed with 02's own load_kabat_csv
    -- that parser is scheme-agnostic: it just keeps non-metadata columns,
    which works identically for AHo's plain-integer column names).
    """
    _conda_run(["ANARCI", "--scheme", scheme, "--csv", "-i", str(fasta_path), "-o", str(out_prefix)])
    out = {}
    for suffix, chain_key in [("_H.csv", "HC"), ("_KL.csv", "LC")]:
        p = Path(f"{out_prefix}{suffix}")
        if p.exists():
            table, pos_cols = load_kabat_csv(p)
            out[chain_key] = (table, pos_cols)
    return out


# ------------------------------------------------------------- germline refs --

def load_germline_refs():
    ref_h, ref_h_pos_cols = load_kabat_csv(cfg.ANARCI_REF_H)
    ref_l, ref_l_pos_cols = load_kabat_csv(cfg.ANARCI_REF_L)
    return {"HC": ref_h, "HC_pos_cols": ref_h_pos_cols,
            "LC": ref_l, "LC_pos_cols": ref_l_pos_cols}


# ------------------------------------------------------------------ SHM calling --

def call_shm_for_chain(ids, raw_v_calls, ab_kabat_chain, ref_kabat, chain):
    """ids: antibody ids expected to key ab_kabat_chain (ANARCI Id column).
    raw_v_calls: {id: raw igblast v_call string}, comma-joined ties allowed
    (classify_and_call already takes split(',')[0], exactly as for Wu).
    Returns one dict per id, same schema as 02_build_shm_table's rows.
    """
    cutoff = cfg.POS_CUTOFF[chain]
    ref_pos_cols = ref_kabat[f"{chain}_pos_cols"]
    rows = []
    for ab_id in ids:
        raw_call = raw_v_calls.get(ab_id, "") or ""
        has_seq = ab_id in ab_kabat_chain
        result = classify_and_call(
            raw_call, has_seq, ab_id, ab_kabat_chain, ref_kabat[chain], ref_pos_cols, cutoff)
        rows.append({"ID": ab_id, "chain": chain, **result})
    return rows


def allele_sensitivity_row(ab_id, chain, primary_mutations, hits_list, ref_kabat, ab_kabat_chain):
    """One row of the allele-sensitivity QC: for the 5 coupling positions
    relevant to this chain, does the mutation call flip under the next-best
    DISTINCT-gene V allele? Returns None if there's no distinct alternative
    to test against (nothing to report).
    """
    alt = next_best_distinct_gene(hits_list)
    if alt is None:
        return None
    alt_allele, alt_pct_identity, alt_bitscore = alt
    alt_key, alt_fallback, alt_found = resolve_germline_key(alt_allele, ref_kabat[chain])
    if not alt_found:
        return None
    ref_pos_cols = ref_kabat[f"{chain}_pos_cols"]
    cutoff = cfg.POS_CUTOFF[chain]
    ab_row = ab_kabat_chain.get(ab_id, {})
    _, alt_mutations_list = compare_positions(ref_kabat[chain][alt_key], ab_row, ref_pos_cols, cutoff)
    alt_mutations = ",".join(alt_mutations_list)

    positions = HC_POSITIONS if chain == "HC" else LC_POSITIONS
    top_gene = hits_list[0][0].split("*")[0]
    alt_gene = alt_allele.split("*")[0]
    straddles_confuser = top_gene in CONFUSER_GENES and alt_gene in CONFUSER_GENES

    out = {"ID": ab_id, "chain": chain, "top_allele": hits_list[0][0],
           "alt_allele": alt_allele, "alt_pct_identity": alt_pct_identity,
           "straddles_3-30_3-33": straddles_confuser}
    for pos in positions:
        primary_call = has_any_at_position(primary_mutations, pos)
        alt_call = has_any_at_position(alt_mutations, pos)
        out[f"has_{pos}_primary"] = int(primary_call)
        out[f"has_{pos}_alt"] = int(alt_call)
        out[f"has_{pos}_flips"] = int(bool(primary_call) != bool(alt_call))
    return out


# --------------------------------------------------------- top-level pipeline --

def process_chain(fasta_nt_path, chain_hint, workdir, ref_kabat):
    """Run the full pipeline for one fasta of nt sequences (all one chain
    type, e.g. all heavy or all light). Returns (shm_rows, hits_by_id,
    ab_kabat_chain, primary_mutations_by_id).

    chain_hint is 'HC' or 'LC' -- used only to pick which ANARCI output
    file to read back (ANARCI itself infers chain type per-sequence; a
    fasta of mixed chain types would simply produce both _H.csv/_KL.csv
    and this function would need calling twice with the right hint,
    which is the expected per-dataset-adapter usage pattern).
    """
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)

    airr = run_igblast_airr(fasta_nt_path, workdir / "airr.tsv")
    hits_by_id = run_igblast_hits(fasta_nt_path, workdir / "hits.txt")

    nt_by_id = read_fasta(fasta_nt_path)
    aa_fasta = workdir / "aa.fasta"
    write_aa_fasta_from_airr(airr, nt_by_id, aa_fasta)
    anarci_out = run_anarci(aa_fasta, workdir / "anarci")

    if chain_hint not in anarci_out:
        raise RuntimeError(f"ANARCI found no {chain_hint} domains in {aa_fasta}")
    ab_kabat_chain, _ = anarci_out[chain_hint]

    raw_v_calls = dict(zip(airr["sequence_id"], airr["v_call"].fillna("")))
    ids = list(airr["sequence_id"])
    shm_rows = call_shm_for_chain(ids, raw_v_calls, ab_kabat_chain, ref_kabat, chain_hint)
    primary_mutations_by_id = {r["ID"]: r["mutations"] for r in shm_rows}

    return shm_rows, hits_by_id, ab_kabat_chain, primary_mutations_by_id


def build_allele_sensitivity_qc(shm_rows, hits_by_id, ab_kabat_chain, ref_kabat, chain):
    out = []
    for r in shm_rows:
        if r["status"] not in ("ok", "no_allele_fallback"):
            continue
        row = allele_sensitivity_row(
            r["ID"], chain, r["mutations"], hits_by_id.get(r["ID"], []), ref_kabat, ab_kabat_chain)
        if row is not None:
            out.append(row)
    return out
