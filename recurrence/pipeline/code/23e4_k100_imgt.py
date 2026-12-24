"""
23e4_k100_imgt.py -- SPEC_23 revised E1 and the S55G attribution (Cole 2026-11-12).

STAGE 'extract' (germline_reversion env): re-reads the raw OAS rows of the k=100 table (result/standardized_oas.tsv:
HC switched + LC, the 'oas_switched' dataset of script 19), recomputes their IMGT calls with 23b's logic (germline
coordinates, load window, coverage, V-indel), clusters the kept reads into clones with 23c's rule and aggregates
consensus calls (23c.aggregate).  -> qc/full_depth/k100_imgt_reads.parquet, k100_imgt_clones.parquet
STAGE 'fit' (BioPhy-Seq env): see 23e4 --stage fit (revised E1 + attribution table).
"""
import argparse
import csv
import gzip
import json
import sys
import time
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

QCD, OUT = cfg.FULL_DEPTH_QC, cfg.FULL_DEPTH_RESULT
b23 = seqproc._load_module("b23k", "23b_oas_full_extract.py")
AMAP = {"HC": {"31": "36", "51": "56", "55": "63", "58": "66", "84": "96"}, "LC": {"28": "29", "32": "38"}}
COLS = b23.READ_COLS + ["sequence"]


def parse(rid):
    p = rid.split("__")
    stem, cnt = p[-2], int(p[-1])
    chain = "LC" if "_Light_" in stem else "HC"
    return p[0], stem, ("IGKV3-" if chain == "LC" else "IGHV3-"), cnt, chain


def scan(args):
    b23.init_globals()
    study, stem, prefix, wanted, chain = args
    path = cfg.OAS_RAW_DIR / study / f"{stem}.csv.gz"
    out = {}
    cutoff = cfg.IMGT_POS_CUTOFF[chain]
    with gzip.open(path, "rt") as fh:
        fh.readline()
        row_counter = 0
        for chunk in pd.read_csv(fh, usecols=COLS, chunksize=20000, dtype=str, keep_default_na=False, on_bad_lines="skip"):
            prod = chunk[chunk["productive"] == "T"]
            match = prod[prod["v_call"].str.startswith(prefix)]
            match = match[match["sequence"] != ""]
            n = len(match)
            for i in [i for i in range(n) if (row_counter + i) in wanted]:
                r = match.iloc[i]
                s, g = r["sequence_alignment"].upper(), r["germline_alignment"].upper()
                if not s or len(s) != len(g):
                    continue
                allele, in_ref = b23.resolve_allele(chain, r["v_call"])
                info = b23._G.get((chain, allele))
                if info is None:
                    continue
                w, j_end = b23.walk(s, g, int(float(r["v_germline_start"])), info)
                if not w:
                    continue
                lo = b23._WIN.get((chain, allele), 36 if chain == "HC" else 24)
                muts, by_lab, n_cov, cov_lo, cov_hi = [], {}, 0, -1, -1
                for li, lab, sc, gc in w:
                    by_lab[lab] = (sc, gc)
                    if lo <= li < cutoff and "-" not in sc:
                        n_cov += 1
                        cov_lo = li if cov_lo < 0 else cov_lo
                        cov_hi = li
                    if sc != gc and lo <= li < cutoff:
                        a, b = b23.tr(gc), b23.tr(sc)
                        if a and b and a != b and a != "*" and b != "*":
                            muts.append(f"{a}{lab}{b}")
                rec = {"row_counter": row_counter + i, "study": study, "file": stem, "chain": chain, "v_allele": allele,
                       "v_gene": allele.split("*")[0], "j_gene": r["j_call"].split(",")[0].split("*")[0],
                       "cdr3_aa": r["cdr3_aa"], "redundancy": int(r["Redundancy"] or 1), "mutations": ",".join(muts),
                       "n_mutations": len(muts), "win_covered": int(n_cov == b23._WINEXP[(chain, allele)]),
                       "v_indel": int(("-" in s[:j_end]) or ("-" in g[:j_end])), "cov_lo": cov_lo, "cov_hi": cov_hi}
                for kn, ip in AMAP[chain].items():
                    p = f"{chain}{kn}"
                    sg = by_lab.get(ip)
                    rec[f"{p}_gcod"], rec[f"{p}_ocod"] = (sg[1], sg[0]) if sg else ("", "")
                    rec[f"{p}_gaa"] = (b23.tr(sg[1]) or "") if sg else ""
                    rec[f"{p}_oaa"] = (b23.tr(sg[0]) or "") if sg else ""
                out[row_counter + i] = rec
            row_counter += n
    return study, stem, out


def extract():
    t0 = time.time()
    std = pd.read_csv(cfg.RESULT / "standardized_oas.tsv", sep="\t", dtype=str, keep_default_na=False)
    std = std[std.status.isin(["ok", "no_allele_fallback"]) & ((std.chain == "LC") | (std.population == "switched"))].copy()
    print(f"k=100 table: {len(std)} ok rows (HC switched + LC)", flush=True)
    by = defaultdict(set)
    meta = {}
    for rid in std["id"]:
        study, stem, prefix, cnt, chain = parse(rid)
        by[(study, stem, prefix, chain)].add(cnt)
        meta[rid] = (study, stem, cnt)
    jobs = [(s, st, pf, c, ch) for (s, st, pf, ch), c in by.items()]
    res = {}
    with Pool(cfg.N_WORKERS) as pool:
        for k, (study, stem, out) in enumerate(pool.imap_unordered(scan, jobs), 1):
            for cnt, rec in out.items():
                res[(study, stem, cnt)] = rec
            if k % 100 == 0:
                print(f"  {k}/{len(jobs)} files {time.time() - t0:.0f}s", flush=True)
    rows = []
    for r in std.itertuples():
        rec = res.get(meta[r.id])
        if rec is None:
            continue
        rec = dict(rec)
        rec["id"] = r.id
        rec["donor_id"] = r.donor_id
        rec["in_19_population"] = r.covers_nodes == "True"
        rec["old_kabat_mutations"] = r.mutations
        rows.append(rec)
    R = pd.DataFrame(rows)
    print(f"recovered {len(R)}/{len(std)} reads; in 19's population (covers_nodes) {int(R.in_19_population.sum())}", flush=True)
    R.to_parquet(QCD / "k100_imgt_reads.parquet", index=False)
    # ---- clones on the kept reads (coverage + no V-indel), same 23c rule ----
    c23 = seqproc._load_module("c23k", "23c_clonotype_and_consensus.py")
    parts, keymap = [], {}
    for chain in ("HC", "LC"):
        K = R[(R.chain == chain) & (R.win_covered == 1) & (R.v_indel == 0)].sort_values(["file", "row_counter"]).reset_index(drop=True)
        K["clone"] = c23.cluster_rows(K["donor_id"].to_numpy(), np.full(len(K), chain), K["v_gene"].to_numpy(),
                                      K["j_gene"].to_numpy(), K["cdr3_aa"].to_numpy())
        keymap.update(dict(zip(K["id"], K["clone"])))
        for donor, g in K.groupby("donor_id"):
            parts.append(c23.aggregate(g.copy(), chain, "primary"))
    C = pd.concat(parts, ignore_index=True)
    C.to_parquet(QCD / "k100_imgt_clones.parquet", index=False)
    R["clone_primary"] = R["id"].map(keymap)
    R.to_parquet(QCD / "k100_imgt_reads.parquet", index=False)
    print(f"k=100 IMGT clones: {C.groupby('chain').size().to_dict()}; wall {time.time() - t0:.0f}s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="extract")
    a = ap.parse_args()
    if a.stage == "extract":
        extract()
