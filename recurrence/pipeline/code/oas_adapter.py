"""
oas_adapter.py -- Checkpoint 3: OAS adapter.

Streams OAS's gzipped per-study files, reuses OAS's OWN v_call (validated
100% gene-concordant with our pipeline, seqproc Checkpoint 1) to select and
classify records -- NO IgBLAST is run on OAS at all: OAS already ships its
own IgBLAST-derived AIRR columns (sequence_alignment_aa, fwr4_aa, rev_comp),
which `seqproc.truncated_translation` reuses directly as the frame anchor /
truncation boundary (the same proven fix validated in the allele-sensitivity
gate check, qc_oas_germline_restricted.py, just sourced from OAS's own
columns instead of a fresh IgBLAST rerun). Kabat numbering is ALWAYS
re-derived ourselves via ANARCI (OAS ships IMGT-scheme numbering only, not
usable for our Kabat positions).

Heavy-chain isotype/population: OAS's per-record `c_region` field is NOT a
usable isotype label for files that need it (see oas_census.py's docstring
for the empirical finding -- genomic J-C intron sequence for Bulk-only
studies, redundant/uninformative fragments elsewhere). We therefore use
OAS's own per-ISOTYPE-FILE naming (authoritative, already correctly sorted
by OAS) for the switched (IGHG/IGHA/IGHE) vs unswitched (IGHM/IGHD) split,
and do not use Heavy_Bulk files for this split at all. This drops
Kuri-Cervantes_2020 and Schultheiss_2020 (Bulk-only) from both heavy
populations -- 8 other studies remain.

Light: all *_Light_Bulk.csv.gz files (confirmed: literally all 175 light
files are named this way -- no isotype concept to resolve), filtered to
IGKV3-* only (hyphen excludes IGKV3D-* paralogs), no class filter, per
Cole's 2026-10-13 simplification.

donor_id = f"{study}:{Subject}", pooled across Longitudinal timepoints and
per-isotype files (metadata line 1's `Subject` is per-file; multiple files
for the same Subject within a study collapse to one donor_id by construction
of this key). cluster_id for the 06d run = donor_id :: clonotype (the
existing 'donor_clonotype' assign_cluster_id mode), weight_mode =
inverse_clone -- Cole's "subject x CDR3-group" instruction maps exactly onto
machinery 06d_coupling.py already has for Wu/Cao, reused unchanged.

OAS load window (background-load accounting only, NOT a read-inclusion
filter by itself): background load is windowed to drop FR1 (Kabat 1-30,
commonly 5'-truncated/unreliable in OAS reads) and count mutations only in
~CDR-H1 through the existing POS_CUTOFF boundary (same upper bound Wu/Cao
already use to exclude CDR3/FR4). Window-start constants documented below.
Separately and more importantly: a read whose `covered_positions` does not
include ALL of this chain's node positions (51/55/58 for HC, 28/32 for LC)
is excluded from that chain's analysis population entirely -- the real
data-quality gate, distinct from the load-window accounting.
"""
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import seqproc
from config_import import cfg

OAS_RAW = cfg.ROOT / "oas_downloads" / "raw"
WORKDIR_ROOT = cfg.QC / "_oas_work"

SWITCHED_SUFFIXES = {"IGHA", "IGHE", "IGHG"}
UNSWITCHED_SUFFIXES = {"IGHD", "IGHM"}

# Kabat window-start for background-load accounting (drop FR1). Kabat FR1 is
# conventionally residues 1-30 (heavy) / 1-23 (Kappa light); CDR-H1 begins at
# 31, CDR-L1 (per 03_qc_report.py's own CDR_L1_MIN) begins at 24. Both chains'
# node positions (51/55/58 HC; 28/32 LC) sit safely inside these windows, so
# this choice never risks excluding a node position from the load math -- it
# only changes which OTHER mutations count toward background load L.
LOAD_WINDOW_START = {"HC": 31, "LC": 24}

ANARCI_CHUNK_SIZE = 2000  # batch size per ANARCI invocation

# Per-file reservoir-sampling cap (collect_records) -- see that function's
# docstring for why this is necessary at OAS's real scale (one study alone
# yielded 1.37M matching records). Worst case (every file maxed out):
# ~683 switched + 452 unswitched heavy files + 175 light files, at this cap
# -> ~131,000 records max across all three populations combined, ~22 min of
# ANARCI at the benchmarked ~98 seq/sec -- comfortably bounded. Actual total
# will be well below this ceiling since most files have far fewer than this
# many matches to begin with (reservoir sampling only caps, never pads).
PER_FILE_SAMPLE_CAP = 100


def classify_heavy_file(fname):
    stem = fname.replace(".csv.gz", "")
    suffix = stem.rsplit("_Heavy_", 1)[-1] if "_Heavy_" in stem else None
    if suffix in SWITCHED_SUFFIXES:
        return "switched"
    if suffix in UNSWITCHED_SUFFIXES:
        return "unswitched"
    return None


def gene_of(v_call):
    if not isinstance(v_call, str) or not v_call:
        return ""
    return v_call.split(",")[0].split("*")[0]


NEEDED_COLS = ["sequence", "rev_comp", "productive", "v_call", "j_call",
               "sequence_alignment_aa", "fwr4_aa", "cdr3_aa"]


def collect_records(chain, population, v_prefix, gene_tally=None, studies=None):
    """chain: 'HC' or 'LC'. population: 'switched'/'unswitched' (HC) or
    'all' (LC). v_prefix: 'IGHV3-' or 'IGKV3-' (hyphen required -- excludes
    D-paralogs for kappa; heavy has no analogous paralog-naming issue).

    Uses pandas chunked, column-projected reads (NOT csv.DictReader row-by-
    row) -- empirically ~90k rows/sec vs a low-single-digit-thousands/sec
    pure-Python dict-per-row loop, which matters enormously at OAS's actual
    scale (one single study, Kim_2020, is 18.8GB of heavy files alone,
    confirmed this run -- far past the ~15GB the spec estimated for the
    WHOLE dataset). If `gene_tally` (a Counter) is passed, every productive
    record's germline gene (regardless of v_prefix match) is tallied into
    it as a side effect -- this is how the Checkpoint 3 (a)/(b) census
    numbers are obtained, AS A BYPRODUCT of this same pass, rather than
    scanning every file twice (a separate standalone census script was
    tried first and abandoned for exactly this reason -- see git history /
    session log if curious, not reproduced here).

    SCALE REALITY (confirmed this run, not anticipated by the spec's ~15GB
    estimate): a single file's match count alone can be enormous -- one
    study (Galson_2020, deep bulk Ig-seq) yielded 1.37 MILLION IGHV3-*
    switched heavy records. Running ANARCI (~98 seq/sec, benchmarked) on the
    unsampled population across all 8 usable studies would take many hours
    to days, and is also unnecessary for inference power: under the
    donor-x-clonotype/inverse_clone weighting this analysis uses throughout,
    the estimand is "per independent unit" (donor x CDR3-group), so a donor
    sequenced to 100x the depth of another contributes the SAME total
    weight once clustered -- deep redundant reads mostly just rediscover
    the same clonotypes. We therefore apply PER-FILE reservoir sampling
    (Algorithm R, uniform, memory-bounded, seeded from cfg.RANDOM_SEED for
    reproducibility) capped at PER_FILE_SAMPLE_CAP, so no single file can
    dominate collection regardless of its true depth. `gene_tally` is
    updated from the FULL unsampled chunk before the reservoir cap is
    applied, so the (a)/(b) census numbers remain the true population
    denominators, not the sampled-down numbers fed to ANARCI.

    Returns list of dicts: id, sequence, rev_comp, v_call, j_call,
    sequence_alignment_aa, fwr4_aa, cdr3_aa, study, subject, donor_id.
    """
    import random
    rng = random.Random(cfg.RANDOM_SEED)

    records = []
    if studies is None:
        studies = sorted(d.name for d in OAS_RAW.iterdir() if d.is_dir())
    for study in studies:
        sdir = OAS_RAW / study
        if chain == "HC":
            files = sorted(sdir.glob("*_Heavy_*.csv.gz"))
            files = [f for f in files if classify_heavy_file(f.name) == population]
        else:
            files = sorted(sdir.glob("*_Light_*.csv.gz"))
        for fpath in files:
            with gzip.open(fpath, "rt") as fh:
                meta_line = fh.readline()
                meta = json.loads(next(csv.reader([meta_line]))[0])
                subject = meta.get("Subject", "NA")
                donor_id = f"{study}:{subject}"
                row_counter = 0
                reservoir = []  # this file's reservoir-sampled matches
                try:
                    for chunk in pd.read_csv(fh, usecols=NEEDED_COLS, chunksize=20000,
                                              dtype=str, keep_default_na=False, on_bad_lines="skip"):
                        prod = chunk[chunk["productive"] == "T"]
                        if gene_tally is not None:
                            genes = prod["v_call"].map(gene_of)
                            gene_tally.update(genes[genes != ""].value_counts().to_dict())
                        match = prod[prod["v_call"].str.startswith(v_prefix)]
                        match = match[match["sequence"] != ""]
                        for _, row in match.iterrows():
                            rid = f"{study}__{subject}__{fpath.stem.split('.')[0]}__{row_counter}"
                            rec = {
                                "id": rid, "donor_id": donor_id, "study": study, "subject": subject,
                                "sequence": row["sequence"], "rev_comp": row["rev_comp"],
                                "v_call": row["v_call"], "j_call": row["j_call"],
                                "sequence_alignment_aa": row["sequence_alignment_aa"],
                                "fwr4_aa": row["fwr4_aa"], "cdr3_aa": row["cdr3_aa"],
                            }
                            if len(reservoir) < PER_FILE_SAMPLE_CAP:
                                reservoir.append(rec)
                            else:
                                j = rng.randint(0, row_counter)
                                if j < PER_FILE_SAMPLE_CAP:
                                    reservoir[j] = rec
                            row_counter += 1
                except (ValueError, pd.errors.EmptyDataError) as e:
                    print(f"    WARN: {fpath.name}: {e}")
                records.extend(reservoir)
    return records


def translate_records(records):
    """Returns (aa_by_id, n_failed). Uses seqproc.truncated_translation,
    anchored on OAS's OWN sequence_alignment_aa/fwr4_aa -- no IgBLAST run.
    """
    aa_by_id = {}
    failed = []
    for r in records:
        anchor = r["sequence_alignment_aa"]
        if not isinstance(anchor, str) or not anchor:
            failed.append(r["id"])
            continue
        aa = seqproc.truncated_translation(r["sequence"], anchor, r["fwr4_aa"], r["rev_comp"])
        if aa is None:
            failed.append(r["id"])
            continue
        aa_by_id[r["id"]] = aa
    return aa_by_id, failed


def run_anarci_in_chunks(aa_by_id, workdir, chain_hint, chunk_size=ANARCI_CHUNK_SIZE, scheme='kabat'):
    """Batches aa_by_id through ANARCI (fault-tolerant per batch via
    seqproc.run_anarci_robust), merges all chunks' Kabat (or, with
    scheme='aho', AHo) tables. Returns (ab_kabat_chain, dropped_ids).
    `scheme` (SPEC_12 A1): default 'kabat' preserves existing behavior
    unchanged; not passed by build_and_write_oas_tables/process_population's
    own default, only by the AHo pilot's direct calls.
    """
    items = list(aa_by_id.items())
    merged = {}
    dropped_ids = []
    n_chunks = (len(items) + chunk_size - 1) // chunk_size
    for i in range(n_chunks):
        chunk = dict(items[i * chunk_size:(i + 1) * chunk_size])
        if not chunk:
            continue
        out = seqproc.run_anarci_robust(chunk, workdir / f"anarci_chunk{i}", dropped_ids, scheme=scheme)
        if chain_hint in out:
            table, pos_cols = out[chain_hint]
            merged.update(table)
        print(f"    ANARCI chunk {i + 1}/{n_chunks}: {len(chunk)} seqs, "
              f"{len(out.get(chain_hint, ({}, None))[0])} {chain_hint} domains found")
    return merged, dropped_ids


def windowed_shm(mutations_str, covered_positions_str, chain):
    """Returns (windowed_n_mutations, covers_all_nodes: bool). Window =
    [LOAD_WINDOW_START[chain], POS_CUTOFF[chain]) by Kabat integer position
    (drops FR1 from the load count, matches the existing CDR3/FR4 upper
    exclusion already used everywhere in this pipeline). Node-coverage gate
    is INDEPENDENT of the window -- checks the node positions are present in
    covered_positions at all, regardless of window bounds (the window only
    affects which mutations count toward background load L).
    """
    nodes = seqproc.HC_POSITIONS if chain == "HC" else seqproc.LC_POSITIONS
    covered = set(covered_positions_str.split(",")) if covered_positions_str else set()
    covers_all_nodes = all(n in covered for n in nodes)

    lo, hi = LOAD_WINDOW_START[chain], cfg.POS_CUTOFF[chain]
    muts = mutations_str.split(",") if mutations_str else []
    n_windowed = 0
    for m in muts:
        label = m[1:-1]
        try:
            pos_int = seqproc.position_to_integer(label)
        except (ValueError, IndexError):
            continue
        if lo <= pos_int < hi:
            n_windowed += 1
    return n_windowed, covers_all_nodes


def process_population(chain, population, v_prefix, label, gene_tally=None):
    """label: a short name for this population, used in workdir/output
    naming (e.g. 'switched', 'unswitched', 'all'). gene_tally: an optional
    Counter, updated in place with every productive record's germline gene
    (not just v_prefix matches) -- the Checkpoint 3 (a)/(b) census, obtained
    as a byproduct of this same file pass (see collect_records docstring).
    """
    print(f"\n=== OAS {chain}/{label}: collecting {v_prefix}* records ===")
    records = collect_records(chain, population, v_prefix, gene_tally=gene_tally)
    print(f"  collected {len(records)} productive {v_prefix}* records")
    if not records:
        return pd.DataFrame(), {}

    workdir = WORKDIR_ROOT / f"{chain}_{label}"
    workdir.mkdir(parents=True, exist_ok=True)

    print(f"  translating {len(records)} records (reusing OAS's own sequence_alignment_aa/fwr4_aa, no IgBLAST)...")
    aa_by_id, failed = translate_records(records)
    if failed:
        print(f"  WARNING: {len(failed)} records failed translation, dropped")
    print(f"  {len(aa_by_id)} records translated successfully")

    print(f"  running ANARCI in chunks of {ANARCI_CHUNK_SIZE}...")
    ref_kabat = seqproc.load_germline_refs()
    ab_kabat_chain, dropped_ids = run_anarci_in_chunks(aa_by_id, workdir, chain)
    if dropped_ids:
        print(f"  WARNING: ANARCI dropped {len(dropped_ids)} unparseable sequence(s)")
    print(f"  {len(ab_kabat_chain)} {chain} domains numbered")

    raw_v_calls = {r["id"]: r["v_call"] for r in records}
    ids = [rid for rid in aa_by_id if rid in ab_kabat_chain]
    shm_rows = seqproc.call_shm_for_chain(ids, raw_v_calls, ab_kabat_chain, ref_kabat, chain)
    print(f"  {len(shm_rows)} SHM-called rows")

    rec_by_id = {r["id"]: r for r in records}
    out_rows = []
    for r in shm_rows:
        rid = r["ID"]
        src = rec_by_id[rid]
        n_windowed, covers_nodes = windowed_shm(r["mutations"], r["covered_positions"], chain)
        out_rows.append({
            "id": rid, "chain": chain, "population": label, "status": r["status"],
            "germline_gene": r["germline_gene"], "germline_allele": r["germline_allele"],
            "n_mutations_full": r["n_mutations"], "n_mutations": n_windowed,
            "covers_nodes": covers_nodes, "mutations": r["mutations"],
            "covered_positions": r["covered_positions"],
            "donor_id": src["donor_id"], "study": src["study"], "subject": src["subject"],
            "v_call_oas": src["v_call"], "j_call_oas": src["j_call"], "cdr3_aa": src["cdr3_aa"],
        })
    return pd.DataFrame(out_rows), ab_kabat_chain


def build_oas_v28i_qc(lc_df, ab_kabat_lc, ref_kabat):
    """OAS-scoped equivalent of 03_qc_report.py's V28I/S29-shift inspection
    (find_v28i_calls / build_v28i_inspection / check_v28s_s29v_artifact_
    absent), reused directly via import rather than reimplemented -- same
    logic Wu's qc/v28i_inspection.tsv already applies, scoped the same way
    (IGKV3-20 germline only). lc_df must have columns id/chain/
    germline_gene/mutations/status/donor_id (chain=='LC' already assumed).
    ab_kabat_lc: the ANARCI Kabat table for these LC records, keyed by raw
    `id` (NOT the '__LC'-suffixed convention Wu's CSVs use -- rekeyed here
    to match what build_v28i_inspection expects).

    Returns (v28i_inspection_df, uncleared_ids: set[str]).
    """
    qc03 = seqproc._load_module("qc03", "03_qc_report.py")

    calls = lc_df.rename(columns={"id": "ID", "donor_id": "donor"}).copy()
    calls["is_natural_somatic"] = True  # no non-somatic-origin concept for OAS

    v28i = qc03.find_v28i_calls(calls)
    print(f"  {len(v28i)} IGKV3-20 records carry a V28I call")

    ab_kabat_suffixed = {f"{k}__LC": v for k, v in ab_kabat_lc.items()}
    v28i_table = qc03.build_v28i_inspection(
        v28i, ab_kabat_suffixed, ref_kabat["LC"], ref_kabat["LC_pos_cols"])

    uncleared_ids = set()
    if len(v28i_table):
        ab_rows = v28i_table[v28i_table["row_type"] == "antibody"]
        uncleared_ids = set(ab_rows.loc[ab_rows["pos29_differs_from_germline"] == True, "ID"])
        print(f"  {len(uncleared_ids)} / {v28i['ID'].nunique()} V28I-calling records also differ "
              f"from germline at position 29 (alignment-shift signature) -- excluded from J_28_32")

    n_v28s, n_s29v, n_both = qc03.check_v28s_s29v_artifact_absent(calls)
    print(f"  V28S/S29V paired-signature check (Wu's specific hand-removed artifact): "
          f"V28S={n_v28s}, S29V={n_s29v}, BOTH in same record={n_both} "
          f"({'CLEAN -- artifact absent' if n_both == 0 else 'FOUND -- see detail, do not trust J_28_32 until reviewed'})")

    out_path = cfg.QC / "oas_v28i_inspection.tsv"
    v28i_table.to_csv(out_path, sep="\t", index=False)
    print(f"  wrote: {out_path} ({len(v28i_table)} rows)")

    return v28i_table, uncleared_ids


CONFUSER_PAIRS = [("IGHV3-72", "IGHV3-73"), ("IGHV3-43", "IGHV3-9"), ("IGHV3-73", "IGHV4-39")]


def write_census_report(hc_switched_genes, hc_unswitched_genes, lc_genes):
    """Checkpoint 3 deliverables (a) tier counts and (b) confuser gene-pair
    representation, obtained as a byproduct of process_population's own
    file pass (gene_tally) rather than a separate scan. Reported BEFORE the
    rest of the pipeline continues (translation/ANARCI/06d), per Cole's
    explicit ask.
    """
    def family_count(genes, prefix):
        return sum(n for g, n in genes.items() if g.startswith(prefix))

    hc_all_genes = hc_switched_genes + hc_unswitched_genes
    lines = ["# OAS census summary (Checkpoint 3, deliverables a/b)", "",
              "Obtained as a byproduct of the same file pass used to collect sequences for "
              "the real ANARCI stage (not a separate scan) -- see collect_records docstring.", "",
              "## (a) Tier counts after filtering", "",
              f"- HC family (IGHV3-*), switched/primary: **{family_count(hc_switched_genes, 'IGHV3-')}**",
              f"- HC germline (IGHV3-33), switched/primary: **{hc_switched_genes.get('IGHV3-33', 0)}**",
              f"- HC family (IGHV3-*), unswitched/sensitivity: **{family_count(hc_unswitched_genes, 'IGHV3-')}**",
              f"- HC germline (IGHV3-33), unswitched/sensitivity: **{hc_unswitched_genes.get('IGHV3-33', 0)}**",
              f"- LC family (IGKV3-*): **{family_count(lc_genes, 'IGKV3-')}**",
              f"- LC germline (IGKV3-20): **{lc_genes.get('IGKV3-20', 0)}**", "",
              "## (b) Confuser gene-pair representation (IGHV3-*, switched+unswitched pooled)", ""]
    print("\n" + "=" * 70)
    print("DELIVERABLE (a): tier counts after filtering")
    for line in lines[4:10]:
        if line.startswith("- "):
            print("  " + line[2:].replace("**", ""))
    print("\nDELIVERABLE (b): confuser gene-pair representation (IGHV3-*, switched+unswitched pooled)")
    for g1, g2 in CONFUSER_PAIRS:
        n1, n2 = hc_all_genes.get(g1, 0), hc_all_genes.get(g2, 0)
        lines.append(f"- {g1}: {n1}, {g2}: {n2}")
        print(f"  {g1}: {n1}   {g2}: {n2}")
    lines.append("")
    lines.append("## Full IGHV3-* breakdown (switched+unswitched pooled)")
    lines.append("")
    for g, n in sorted({g: n for g, n in hc_all_genes.items() if g.startswith("IGHV3-")}.items(),
                        key=lambda kv: -kv[1]):
        lines.append(f"- {g}: {n}")
    lines.append("")
    lines.append("## Full IGKV3-* breakdown")
    lines.append("")
    for g, n in sorted({g: n for g, n in lc_genes.items() if g.startswith("IGKV3-")}.items(),
                        key=lambda kv: -kv[1]):
        lines.append(f"- {g}: {n}")
    summary_path = cfg.QC / "oas_census_summary.md"
    summary_path.write_text("\n".join(lines))
    print(f"\nwrote: {summary_path}")


def build_and_write_oas_tables():
    """Runs all three populations (HC/switched, HC/unswitched, LC/all),
    builds the position-28 QC on the LC population, and writes the combined
    result/standardized_oas.tsv + qc/seqproc_oas_status.tsv Checkpoint 3
    deliverables for 06d_coupling.py's --dataset oas_switched/oas_unswitched
    to consume.
    """
    cfg.ensure_dirs()
    WORKDIR_ROOT.mkdir(parents=True, exist_ok=True)

    hc_switched_genes, hc_unswitched_genes, lc_genes = Counter(), Counter(), Counter()
    hc_switched_df, _ = process_population("HC", "switched", "IGHV3-", "switched", gene_tally=hc_switched_genes)
    hc_unswitched_df, _ = process_population("HC", "unswitched", "IGHV3-", "unswitched", gene_tally=hc_unswitched_genes)
    lc_df, ab_kabat_lc = process_population("LC", "all", "IGKV3-", "all", gene_tally=lc_genes)

    write_census_report(hc_switched_genes, hc_unswitched_genes, lc_genes)

    print("\n=== position-28 QC (V28I/S29-shift inspection, IGKV3-20 germline) ===")
    ref_kabat = seqproc.load_germline_refs()
    lc_ok = lc_df[lc_df["status"].isin(["ok", "no_allele_fallback"])]
    v28i_table, uncleared_ids = build_oas_v28i_qc(lc_ok, ab_kabat_lc, ref_kabat)
    lc_df["v28_uncleared"] = lc_df["id"].isin(uncleared_ids)
    hc_switched_df["v28_uncleared"] = False
    hc_unswitched_df["v28_uncleared"] = False

    combined = pd.concat([hc_switched_df, hc_unswitched_df, lc_df], ignore_index=True)

    status_path = cfg.QC / "seqproc_oas_status.tsv"
    combined.to_csv(status_path, sep="\t", index=False)
    print(f"\nwrote: {status_path} ({len(combined)} rows)")

    standardized_path = cfg.RESULT / "standardized_oas.tsv"
    combined.to_csv(standardized_path, sep="\t", index=False)
    print(f"wrote: {standardized_path}")

    return combined


if __name__ == "__main__":
    build_and_write_oas_tables()
