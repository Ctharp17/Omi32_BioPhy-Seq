"""
cao_adapter.py -- thin Cao-dataset loader on top of seqproc.py.

Builds the standardized table (the 06d_coupling.py input) for the two Cao
input files (antibodies_with_seq_nt_20260618.csv = cao_main,
antibodies_with_seq_nt_batch1.xlsx = cao_batch1). No donor column --
cluster_id for Cao is computed by 06d_coupling.py itself (antibody id for
Cao-none, clonotype for Cao-clono), not here; this module only emits
id/chain/germline_gene/has_*/n_mutations/clonotype.

Dedup/overlap finding (2026-10-12): batch1 is a near-exact SUBSET of main --
2040/2040 unambiguous common AntibodyNames match byte-for-byte on both
seq_nt_H and seq_nt_L; 0 AntibodyNames are batch1-only. Both are still processed
and written per spec, but 06d's primary Cao run uses cao_main only (it is
a strict superset for inference purposes).

Within-file duplicate AntibodyName handling: a handful of names repeat
within a single file with genuinely different H and/or L sequences (not
data error -- same clone name reused across two distinct sequence
records). Never silently collapsed: exact full-row duplicates are
dropped (keep first), and remaining name collisions with differing
sequence are disambiguated as "{name}__dup1", "{name}__dup2", ... in
row order, flagged via the `id_disambiguated` column in the status file.
"""
import sys
import os
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

CAO_ROOT = Path(os.environ.get('CAO_SEQ_DIR', Path(__file__).resolve().parents[2] / 'data' / 'cao_sequences' / 'nucleotide_sequences'))   # fetch from the Cao 2023 supplement; see fetch_data.sh
CAO_MAIN_CSV = CAO_ROOT / "antibodies_with_seq_nt_20260618.csv"
CAO_BATCH1_XLSX = CAO_ROOT / "antibodies_with_seq_nt_batch1.xlsx"

WORKDIR_ROOT = cfg.QC / "_cao_work"


def _dedup_and_disambiguate(df):
    """Drop exact (AntibodyName, seq_nt_H, seq_nt_L) duplicate rows; for
    remaining AntibodyName collisions with differing sequence, suffix with
    __dup1/__dup2/... in row order. Returns (df_with_id_col, n_exact_dropped,
    n_disambiguated).
    """
    df = df.copy()
    n_before = len(df)
    df = df.drop_duplicates(subset=["AntibodyName", "seq_nt_H", "seq_nt_L"], keep="first")
    n_exact_dropped = n_before - len(df)

    df["id"] = df["AntibodyName"]
    df["id_disambiguated"] = False
    counts = df["AntibodyName"].value_counts()
    dup_names = counts[counts > 1].index
    n_disambiguated = 0
    for name in dup_names:
        idxs = df.index[df["AntibodyName"] == name].tolist()
        for i, idx in enumerate(idxs, start=1):
            df.loc[idx, "id"] = f"{name}__dup{i}"
            df.loc[idx, "id_disambiguated"] = True
            n_disambiguated += 1
    return df, n_exact_dropped, n_disambiguated


def load_cao_main():
    df = pd.read_csv(CAO_MAIN_CSV, dtype=str)
    return _dedup_and_disambiguate(df)


def load_cao_batch1():
    df = pd.read_excel(CAO_BATCH1_XLSX, dtype=str)
    return _dedup_and_disambiguate(df)


def write_fasta(df, id_col, seq_col, path):
    n = 0
    with open(path, "w") as fh:
        for _, row in df.iterrows():
            seq = row[seq_col]
            if not isinstance(seq, str) or not seq or pd.isna(seq):
                continue
            fh.write(f">{row[id_col]}\n{seq}\n")
            n += 1
    return n


def _row_to_standardized(shm_rows, chain):
    """shm_rows: list of dicts from seqproc.call_shm_for_chain (keys: ID,
    chain, status, used_allele_fallback, germline_allele, germline_gene,
    n_mutations, mutations, covered_positions). Returns list of dicts per
    SPEC_06d Sec 1 (id, chain, germline_gene, has_*, n_mutations), plus the
    raw status/mutations columns carried through for the QC status file.
    """
    positions = seqproc.HC_POSITIONS if chain == "HC" else seqproc.LC_POSITIONS
    out = []
    for r in shm_rows:
        row = {"id": r["ID"], "chain": chain, "germline_gene": r["germline_gene"],
               "germline_allele": r["germline_allele"], "status": r["status"],
               "used_allele_fallback": r["used_allele_fallback"],
               "n_mutations": r["n_mutations"], "mutations": r["mutations"],
               "covered_positions": r["covered_positions"]}
        for pos in positions:
            mutations = r["mutations"] if r["status"] in ("ok", "no_allele_fallback") else ""
            row[f"has_{pos}"] = int(seqproc.has_any_at_position(mutations, pos)) if row["status"] in ("ok", "no_allele_fallback") else None
        out.append(row)
    return out


def process_dataset(name, df, ref_kabat):
    """df must have columns: id, seq_nt_H, seq_nt_L (plus AntibodyName,
    id_disambiguated carried through). Writes result/standardized_cao_<name>.tsv,
    qc/seqproc_cao-<name>_status.tsv, qc/cao-<name>_allele_sensitivity.tsv.
    Returns the standardized dataframe.
    """
    workdir = WORKDIR_ROOT / name
    workdir.mkdir(parents=True, exist_ok=True)

    hc_fasta = workdir / "HC.fasta"
    lc_fasta = workdir / "LC.fasta"
    n_hc = write_fasta(df, "id", "seq_nt_H", hc_fasta)
    n_lc = write_fasta(df, "id", "seq_nt_L", lc_fasta)
    print(f"[{name}] wrote {n_hc} HC / {n_lc} LC nt sequences to fasta")

    all_rows = []
    allele_sens_rows = []
    cdr3_aa = {}  # (id, chain) -> cdr3_aa, for clonotype computation
    v_gene_for_clono = {}
    j_gene_for_clono = {}

    for chain, fasta_path, n_seqs in [("HC", hc_fasta, n_hc), ("LC", lc_fasta, n_lc)]:
        if n_seqs == 0:
            print(f"[{name}] no {chain} sequences, skipping")
            continue
        print(f"[{name}] running seqproc pipeline on {n_seqs} {chain} sequences...")
        shm_rows, hits_by_id, ab_kabat_chain, primary_mutations_by_id = seqproc.process_chain(
            fasta_path, chain, workdir / f"{chain}_work", ref_kabat)
        print(f"[{name}] {chain}: {len(shm_rows)} rows returned from IgBLAST+ANARCI")

        std_rows = _row_to_standardized(shm_rows, chain)
        all_rows.extend(std_rows)

        qc_rows = seqproc.build_allele_sensitivity_qc(shm_rows, hits_by_id, ab_kabat_chain, ref_kabat, chain)
        allele_sens_rows.extend(qc_rows)

        # CDR3 aa + V/J gene for the shared clonotype rule (Sec 7): pull
        # from the AIRR table we already ran inside process_chain -- re-read
        # it from workdir rather than re-running igblast.
        airr = pd.read_csv(workdir / f"{chain}_work" / "airr.tsv", sep="\t", dtype=str)
        for _, r in airr.iterrows():
            def _s(val):
                return val if isinstance(val, str) else ""
            key = (r["sequence_id"], chain)
            cdr3_aa[key] = _s(r.get("cdr3_aa"))
            v_gene_for_clono[key] = _s(r.get("v_call")).split(",")[0].split("*")[0]
            j_gene_for_clono[key] = _s(r.get("j_call")).split(",")[0].split("*")[0]

    std_df = pd.DataFrame(all_rows)
    # clonotype (Sec 7) is computed PER CHAIN (heavy clonotype from
    # CDR-H3/V_H/J_H, light clonotype from CDR-L3/V_L/J_L) -- same
    # convention 06d_coupling.py already uses for Wu (_recompute_clonotype_
    # fallback groups by (donor, chain, vgene)). Keying by (id, chain)
    # avoids the two chains' CDR3/V/J clobbering each other under the
    # shared antibody id.
    keys = list(zip(std_df["id"], std_df["chain"]))
    std_df["cdr3_aa"] = [cdr3_aa.get(k, "") for k in keys]
    std_df["v_gene_raw"] = [v_gene_for_clono.get(k, "") for k in keys]
    std_df["j_gene_raw"] = [j_gene_for_clono.get(k, "") for k in keys]

    status_path = cfg.QC / f"seqproc_cao-{name}_status.tsv"
    std_df.to_csv(status_path, sep="\t", index=False)
    print(f"[{name}] wrote status: {status_path} ({len(std_df)} rows)")

    standardized_path = cfg.RESULT / f"standardized_cao_{name}.tsv"
    keep_cols = ["id", "chain", "status", "germline_gene", "n_mutations", "cdr3_aa", "v_gene_raw", "j_gene_raw"]
    for pos in ("51", "55", "58", "28", "32"):
        col = f"has_{pos}"
        if col in std_df.columns:
            keep_cols.append(col)
    std_df[keep_cols].to_csv(standardized_path, sep="\t", index=False)
    print(f"[{name}] wrote standardized table: {standardized_path}")

    if allele_sens_rows:
        allele_path = cfg.QC / f"cao-{name}_allele_sensitivity.tsv"
        pd.DataFrame(allele_sens_rows).to_csv(allele_path, sep="\t", index=False)
        print(f"[{name}] wrote allele-sensitivity QC: {allele_path} ({len(allele_sens_rows)} rows)")

    return std_df


def main():
    cfg.ensure_dirs()
    ref_kabat = seqproc.load_germline_refs()

    main_df, n_exact_main, n_disambig_main = load_cao_main()
    print(f"cao_main: {len(main_df)} rows after dedup "
          f"(dropped {n_exact_main} exact dup rows, disambiguated {n_disambig_main} name collisions)")
    process_dataset("main", main_df, ref_kabat)

    batch1_df, n_exact_b1, n_disambig_b1 = load_cao_batch1()
    print(f"cao_batch1: {len(batch1_df)} rows after dedup "
          f"(dropped {n_exact_b1} exact dup rows, disambiguated {n_disambig_b1} name collisions)")
    process_dataset("batch1", batch1_df, ref_kabat)


if __name__ == "__main__":
    main()
