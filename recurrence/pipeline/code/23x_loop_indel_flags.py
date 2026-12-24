"""
23x_loop_indel_flags.py -- SPEC_25 item 4, stages 1-2 (flags A-01 / B-04): attach the per-read loop-length-mismatch flags (23b: indel_H1 / indel_H2 / indel_L1 = read loop length != its assigned
allele's) to the OAS clones WITHOUT re-extraction.  BioPhy-Seq env.

Method.  The 23c clone partition is deterministic (greedy leader clustering on win_covered reads in (file, row_idx) order within donor x chain x V gene x J gene x CDR3 length); this script re-runs
23c.cluster_rows on the stored per-read tables (result/full_depth/oas_seqs_{HC,LC}) with the SAME code, restricts to the 'primary' read set (win_covered, no V-region alignment indel) and writes, per
clone_id, n_distinct_seqs and the number of member reads with indel_{loop}.  Check: clone_id set and n_distinct_seqs must equal oas_clones_{chain}.parquet (variant primary) exactly.
Clone rule (consistent with the consensus rule, CLONE_CONSENSUS_FRAC): a clone has a loop mismatch in loop X if MORE THAN half of its distinct sequences have indel_X ('majority'); 'any' (>= 1 read) is written too.
Output: qc/full_depth/specfix/clone_loop_flags_{HC,LC}.parquet.  Nothing in the primary analysis reads these files (the rule is NOT applied to the primary tables).
"""
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

C23 = seqproc._load_module("c23x", "23c_clonotype_and_consensus.py")
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SF = QCD / "specfix"
LOOPS = {"HC": ("H1", "H2"), "LC": ("L1",)}


def job(args):
    path, donor, rgs, chain = args
    cols = ["donor_id", "file", "row_idx", "v_gene", "j_gene", "cdr3_aa", "win_covered", "v_indel"] + [f"indel_{l}" for l in LOOPS[chain]]
    df = pq.ParquetFile(path).read_row_groups(rgs, columns=cols).to_pandas()
    df = df[df.win_covered == 1].sort_values(["file", "row_idx"]).reset_index(drop=True)
    df["clone"] = C23.cluster_rows(df["donor_id"].to_numpy(), np.full(len(df), chain), df["v_gene"].to_numpy(), df["j_gene"].to_numpy(), df["cdr3_aa"].to_numpy())
    p = df[df.v_indel == 0]
    if not len(p):
        return pd.DataFrame()
    g = p.groupby("clone", sort=False)
    out = pd.DataFrame({"n_reads": g.size()})
    for l in LOOPS[chain]:
        out[f"n_indel_{l}"] = g[f"indel_{l}"].apply(lambda s: int((s == 1).sum()))
    return out.reset_index().rename(columns={"clone": "clone_id"})


def run(chain):
    t0 = time.time()
    jobs = C23.donor_jobs(chain)
    jobs.sort(key=lambda j: -Path(j[0]).stat().st_size)
    res = []
    with Pool(cfg.N_WORKERS) as pool:
        for k, r in enumerate(pool.imap_unordered(job, jobs), 1):
            if len(r):
                res.append(r)
            if k % 20 == 0 or k == len(jobs):
                print(f"  {chain} {k}/{len(jobs)} donor jobs {time.time() - t0:.0f}s", flush=True)
    F = pd.concat(res, ignore_index=True)
    # check against the stored clone table
    cl = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=["clone_id", "variant", "n_distinct_seqs"]).to_pandas()
    cl = cl[cl.variant == "primary"]
    m = cl.merge(F, on="clone_id", how="outer", indicator=True)
    both = m[m._merge == "both"]
    print(f"{chain}: primary clones in table {len(cl):,}; in flags {len(F):,}; only in table {(m._merge == 'left_only').sum()}; only in flags {(m._merge == 'right_only').sum()}; n_distinct_seqs mismatches {(both.n_distinct_seqs != both.n_reads).sum()}")
    assert (m._merge == "both").all() and (both.n_distinct_seqs == both.n_reads).all(), "partition reproduction failed"
    for l in LOOPS[chain]:
        F[f"majority_{l}"] = F[f"n_indel_{l}"] > cfg.CLONE_CONSENSUS_FRAC * F.n_reads
        F[f"any_{l}"] = F[f"n_indel_{l}"] > 0
        print(f"  {l}: clones with >= 1 mismatching read {int(F[f'any_{l}'].sum()):,}; majority {int(F[f'majority_{l}'].sum()):,}; mismatching reads {int(F[f'n_indel_{l}'].sum()):,}")
    pa_t = pa.Table.from_pandas(F, preserve_index=False)
    pq.write_table(pa_t, SF / f"clone_loop_flags_{chain}.parquet")
    print(f"{chain} done {time.time() - t0:.0f}s")


if __name__ == "__main__":
    for ck in (sys.argv[1:] or ["HC", "LC"]):
        run(ck)
