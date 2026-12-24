"""
23b_oas_full_extract.py -- SPEC_23 Part A: full-depth OAS pass (no ANARCI, no IgBLAST).

Streams every switched-heavy file (oas_adapter.classify_heavy_file, reused) and every light
file in oas_downloads/raw, keeping ALL V genes and every productive row (no per-file cap).
Parallel by file (cfg.N_WORKERS).

IMGT positions WITHOUT ANARCI: OAS sequence_alignment / germline_alignment are NOT IMGT-gapped
(verified: CDR1 comes without dots), they start mid-V and carry '-' only for read indels.
So: first full codon is at frame f = (-(v_germline_start-1)) % 3, its germline residue index is
r0 = (v_germline_start-1+f)/3, and every codon whose GERMLINE triplet has no gap consumes the
next germline residue; the IMGT label of residue r comes from the allele's ANARCI-imgt
numbering (23_common.germline_imgt: labels aligned to codon index). Alleles absent from the
reference fall back to the lowest-numbered allele of the same gene, else the row is dropped
(counted). Mutations = aa replacements (both codons ACGT-only, aa differ) at labels with
window_start <= IMGT int < IMGT_POS_CUTOFF; window start = the IMGT position of the allele's
own Kabat 31 (HC) / 24 (LC), constant 36 / 24 for Kabat-defective alleles.

Per-row output (parquet, one file per study per chain, written incrementally):
 donor_id, study, file, row_idx, isotype, btype, chain, locus, v_allele, v_gene, j_gene, cdr3_aa,
 redundancy, v_identity, mutations (IMGT tokens), n_mutations, first_pos (IMGT int of first
 numbered aligned codon), has_gap, loop lengths (len_H1/len_H2/len_L1 from OAS cdr1_aa/cdr2_aa),
 germ_len_*, indel_* (read loop length != its allele's), and per analysis position P:
 P_gcod, P_ocod, P_gaa, P_oaa.

CHECK B1: a seeded reservoir (per-file, merged to B1_SAMPLE_PER_STUDY per study) is compared,
codon by codon at every IMGT position below the cutoff, against OAS's own ANARCI_numbering.
Disagreements are broken down by IMGT position, region, loop-indel flag, N-terminal offset and
gap presence (qc/full_depth/b1_*.tsv). CHECK B2: per-gene counts vs the OAS census (oas_census.py).

Usage: 23b_oas_full_extract.py [--study S] [--chain HC|LC] [--limit-files N]
       (no args = full pass). Run: germline_reversion env.
"""
import argparse
import ast
import csv
import gzip
import json
import random
import re
import sys
import time
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
import oas_adapter

common = seqproc._load_module("c23", "23_common.py")
CODON = common.CODON
QCD, OUT = cfg.FULL_DEPTH_QC, cfg.FULL_DEPTH_RESULT
AMAP = {"HC": {"31": "36", "51": "56", "55": "63", "58": "66", "84": "96"}, "LC": {"28": "29", "32": "38"}}
POSCOLS = [f"{ck}{kn}" for ck in ("HC", "LC") for kn in AMAP[ck]]
READ_COLS = ["productive", "locus", "v_call", "j_call", "sequence_alignment", "germline_alignment",
             "v_germline_start", "cdr3_aa", "cdr1_aa", "cdr2_aa", "v_identity", "Redundancy", "ANARCI_numbering"]
RESERVOIR_FILE_MULT = 3

_G = None
_LL = None
_WIN = None
_FALLBACK = None
_WINEXP = None


def init_globals():
    global _G, _LL, _WIN, _FALLBACK
    if _G is not None:
        return
    G = common.germline_imgt()
    _G = {}
    for (ck, a), g in G.items():
        labint = [None if l is None else common.imgt_int(l) for l in g["labels"]]
        _G[(ck, a)] = {"labels": g["labels"], "labint": labint, "by_label": g["by_label"], "n": len(g["labels"])}
    LL = pd.read_csv(QCD / "allele_loop_lengths.tsv", sep="\t")
    _LL = {(r.chain, r.allele): {"H1": r.H1_len, "H2": r.H2_len, "L1": r.L1_len} for r in LL.itertuples()}
    # window start per allele from its own crosswalk (Kabat 31 HC / 24 LC), constant for defective alleles
    cw = pd.read_csv(QCD / "allele_kabat_imgt_crosswalk.tsv", sep="\t", dtype=str)
    bad = set(pd.read_csv(QCD / "kabat_numbering_defects.tsv", sep="\t", dtype=str).allele)
    _WIN = {}
    for ck, kab, const in (("HC", "31", 36), ("LC", "24", 24)):
        s = cw[(cw.chain == ck) & (cw.kabat_pos == kab)]
        for r in s.itertuples():
            _WIN[(ck, r.allele)] = const if r.allele in bad else common.imgt_int(r.imgt_pos)
        for (c, a) in _G:
            if c == ck and (c, a) not in _WIN:
                _WIN[(c, a)] = const
    # expected load-window residues per allele: numbered codons with win_start <= IMGT int < cutoff
    global _WINEXP
    _WINEXP = {}
    for (c, a), info in _G.items():
        lo = _WIN[(c, a)]
        hi = cfg.IMGT_POS_CUTOFF[c]
        _WINEXP[(c, a)] = sum(1 for li in info["labint"] if li is not None and lo <= li < hi)
    _FALLBACK = {}
    for (c, a) in sorted(_G):
        _FALLBACK.setdefault((c, a.split("*")[0]), a)


def resolve_allele(chain, v_call):
    first = v_call.split(",")[0]
    if (chain, first) in _G:
        return first, True
    fb = _FALLBACK.get((chain, first.split("*")[0]))
    return (fb, False) if fb else (first, False)


def tr(c):
    return CODON.get(c)


def walk(s, g, vgs, info):
    """[(label_int, label, scod, gcod)] for every codon with a germline residue."""
    f = (-(vgs - 1)) % 3
    r = (vgs - 1 + f) // 3
    labels, labint, n = info["labels"], info["labint"], info["n"]
    out = []
    j_end = f
    for j in range(f, len(s) - 2, 3):
        gc = g[j:j + 3]
        if "-" in gc or "." in gc:
            continue
        if r >= n:
            break
        li = labint[r]
        lab = labels[r]
        r += 1
        j_end = j + 3
        if li is None:
            continue
        out.append((li, lab, s[j:j + 3], gc))
    return out, j_end


def anarci_map(s):
    try:
        d = ast.literal_eval(s)
    except Exception:
        return None
    m = {}
    for region, reg in d.items():
        for k, v in reg.items():
            m[k.strip()] = (v, region)
    return m


def process_file(args):
    study, fname, chain, seed, k_res = args
    init_globals()
    t0 = time.time()
    path = cfg.OAS_RAW_DIR / study / fname
    rng = random.Random(seed)
    stem = fname.replace(".csv.gz", "")
    isotype = stem.rsplit("_Heavy_", 1)[-1] if "_Heavy_" in stem else ""
    n_rows = n_prod = n_kept = n_noref = n_fb = 0
    recs = []
    reservoir, seen = [], 0
    cutoff = cfg.IMGT_POS_CUTOFF[chain]
    loops = ("H1", "H2") if chain == "HC" else ("L1",)
    with gzip.open(path, "rt") as fh:
        meta = json.loads(next(csv.reader([fh.readline()]))[0])
        subject = meta.get("Subject", "NA")
        btype = meta.get("BType", "")
        donor = f"{study}:{subject}"
        row_idx = -1
        for chunk in pd.read_csv(fh, usecols=READ_COLS, chunksize=50000, dtype=str,
                                 keep_default_na=False, on_bad_lines="skip"):
            n_rows += len(chunk)
            cols = {c: chunk[c].tolist() for c in READ_COLS}
            for i in range(len(chunk)):
                row_idx += 1
                if cols["productive"][i] != "T":
                    continue
                n_prod += 1
                v_call = cols["v_call"][i]
                if not v_call.startswith(("IGHV",) if chain == "HC" else ("IGKV", "IGLV")):
                    continue
                s, g = cols["sequence_alignment"][i], cols["germline_alignment"][i]
                if not s or len(s) != len(g):
                    continue
                try:
                    vgs = int(float(cols["v_germline_start"][i]))
                except ValueError:
                    continue
                allele, in_ref = resolve_allele(chain, v_call)
                info = _G.get((chain, allele))
                if info is None:
                    n_noref += 1
                    continue
                if not in_ref:
                    n_fb += 1
                s, g = s.upper(), g.upper()
                w, j_end = walk(s, g, vgs, info)
                if not w:
                    continue
                n_kept += 1
                lo = _WIN.get((chain, allele), 36 if chain == "HC" else 24)
                muts, by_lab = [], {}
                n_cov = 0
                cov_lo, cov_hi = -1, -1
                for li, lab, sc, gc in w:
                    by_lab[lab] = (sc, gc)
                    if lo <= li < cutoff and "-" not in sc:
                        n_cov += 1
                        if cov_lo < 0:
                            cov_lo = li
                        cov_hi = li
                    if sc != gc and lo <= li < cutoff:
                        a, b = tr(gc), tr(sc)
                        if a is not None and b is not None and a != b and a != "*" and b != "*":
                            muts.append(f"{a}{lab}{b}")
                rec = {"donor_id": donor, "study": study, "file": stem, "row_idx": row_idx, "isotype": isotype,
                       "btype": btype, "chain": chain, "locus": cols["locus"][i], "v_allele": allele,
                       "v_gene": allele.split("*")[0], "j_gene": cols["j_call"][i].split(",")[0].split("*")[0],
                       "cdr3_aa": cols["cdr3_aa"][i], "redundancy": int(cols["Redundancy"][i] or 1),
                       "v_identity": float(cols["v_identity"][i] or "nan"), "mutations": ",".join(muts),
                       "n_mutations": len(muts), "first_pos": w[0][0],
                       "has_gap": int(("-" in s) or ("-" in g)), "allele_exact": int(in_ref),
                       "win_n_cov": n_cov, "win_n_exp": _WINEXP[(chain, allele)],
                       "win_covered": int(n_cov == _WINEXP[(chain, allele)]),
                       "cov_lo": cov_lo, "cov_hi": cov_hi,
                       "v_indel": int(("-" in s[:j_end]) or ("-" in g[:j_end]))}
                gl = _LL.get((chain, allele), {})
                for lp in ("H1", "H2", "L1"):
                    if lp in loops:
                        ln = len(cols["cdr1_aa"][i]) if lp in ("H1", "L1") else len(cols["cdr2_aa"][i])
                        gln = gl.get(lp)
                        rec[f"len_{lp}"] = ln
                        rec[f"germ_len_{lp}"] = int(gln) if gln == gln and gln is not None else -1
                        rec[f"indel_{lp}"] = (int(ln != gln) if gln == gln and gln is not None else -1)
                    else:
                        rec[f"len_{lp}"] = rec[f"germ_len_{lp}"] = rec[f"indel_{lp}"] = -1
                for kn, ip in AMAP[chain].items():
                    p = f"{chain}{kn}"
                    sc_gc = by_lab.get(ip)
                    if sc_gc:
                        sc, gc = sc_gc
                        rec[f"{p}_gcod"], rec[f"{p}_ocod"] = gc, sc
                        rec[f"{p}_gaa"] = tr(gc) or ""
                        rec[f"{p}_oaa"] = tr(sc) or ""
                    else:
                        rec[f"{p}_gcod"] = rec[f"{p}_ocod"] = rec[f"{p}_gaa"] = rec[f"{p}_oaa"] = ""
                recs.append(rec)
                # ---- B1 reservoir (per file, Algorithm R) ----
                seen += 1
                item = (row_idx, allele, cols["ANARCI_numbering"][i], w, rec["indel_H1"], rec["indel_H2"],
                        rec["indel_L1"], rec["first_pos"], rec["has_gap"], rec["win_covered"], rec["v_indel"])
                if len(reservoir) < k_res:
                    reservoir.append(item)
                else:
                    j = rng.randint(0, seen - 1)
                    if j < k_res:
                        reservoir[j] = item
    # ---- B1 comparison for the sampled rows ----
    b1 = []
    for row_idx_, allele, anr, w, i1, i2, il, first_pos, has_gap, win_cov, v_ind in reservoir:
        am = anarci_map(anr)
        if am is None:
            continue
        for li, lab, sc, gc in w:
            if li >= cutoff:
                continue
            a_aa, region = am.get(lab, (None, None))
            m_aa = tr(sc)
            if a_aa is None or m_aa is None:
                continue
            b1.append((study, stem, row_idx_, chain, allele, lab, region, m_aa, a_aa, int(m_aa != a_aa),
                       i1, i2, il, first_pos, has_gap, win_cov, v_ind))
    df = pd.DataFrame(recs)
    return {"study": study, "file": stem, "chain": chain, "df": df, "b1": b1,
            "log": {"study": study, "chain": chain, "file": stem, "n_rows": n_rows, "n_productive": n_prod,
                    "n_kept": n_kept, "n_allele_not_in_ref": n_noref, "n_allele_fallback": n_fb,
                    "seconds": round(time.time() - t0, 2)}}


def list_jobs(study=None, chain=None, limit=None):
    jobs = []
    for sd in sorted(p for p in cfg.OAS_RAW_DIR.iterdir() if p.is_dir()):
        if study and sd.name != study:
            continue
        files = {"HC": [], "LC": []}
        for f in sorted(sd.glob("*.csv.gz")):
            if "_Heavy_" in f.name:
                if oas_adapter.classify_heavy_file(f.name) == "switched":
                    files["HC"].append(f.name)
            elif "_Light_" in f.name:
                files["LC"].append(f.name)
        for ck in ("HC", "LC"):
            if chain and ck != chain:
                continue
            fl = files[ck][:limit] if limit else files[ck]
            for k, fn in enumerate(fl):
                k_res = RESERVOIR_FILE_MULT * max(1, -(-cfg.B1_SAMPLE_PER_STUDY // max(1, len(files[ck]))))
                jobs.append((sd.name, fn, ck, cfg.RANDOM_SEED + k, k_res))
    return jobs


def header_rows(jobs):
    """Total row estimate from the per-file metadata line ('Unique sequences')."""
    tot = 0
    for study, fn, *_ in jobs:
        with gzip.open(cfg.OAS_RAW_DIR / study / fn, "rt") as fh:
            tot += int(json.loads(next(csv.reader([fh.readline()]))[0]).get("Unique sequences", 0))
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--study")
    ap.add_argument("--chain")
    ap.add_argument("--limit-files", type=int)
    ap.add_argument("--tag", default="")
    ap.add_argument("--count-only", action="store_true")
    a = ap.parse_args()
    cfg.ensure_dirs()
    for ck in ("HC", "LC"):
        (OUT / f"oas_seqs_{ck}").mkdir(parents=True, exist_ok=True)
    QCD.mkdir(parents=True, exist_ok=True)
    jobs = list_jobs(a.study, a.chain, a.limit_files)
    est_rows = header_rows(jobs)
    print(f"{len(jobs)} files, ~{est_rows:,} rows by header 'Unique sequences'; {cfg.N_WORKERS} workers", flush=True)
    if a.count_only:
        return
    t0 = time.time()
    writers, schemas = {}, {}
    logs, b1_all = [], []
    n_done_rows = 0
    by_key = defaultdict(list)
    with Pool(cfg.N_WORKERS, initializer=init_globals) as pool:
        for k, res in enumerate(pool.imap_unordered(process_file, jobs), 1):
            logs.append(res["log"])
            b1_all.extend(res["b1"])
            n_done_rows += res["log"]["n_rows"]
            df = res["df"]
            if len(df):
                key = (res["study"], res["chain"])
                tab = pa.Table.from_pandas(df, preserve_index=False)
                if key not in writers:
                    schemas[key] = tab.schema
                    writers[key] = pq.ParquetWriter(OUT / f"oas_seqs_{res['chain']}" / f"{res['study']}{a.tag}.parquet",
                                                    tab.schema)
                else:
                    tab = tab.cast(schemas[key], safe=False)
                writers[key].write_table(tab)
            if k % 25 == 0 or k == len(jobs):
                el = time.time() - t0
                print(f"  {k}/{len(jobs)} files, {n_done_rows:,} raw rows, {el:.0f}s, "
                      f"{n_done_rows / max(el, 1e-9):,.0f} rows/s", flush=True)
    for w in writers.values():
        w.close()
    el = time.time() - t0
    L = pd.DataFrame(logs).sort_values(["study", "chain", "file"])
    L.to_csv(QCD / f"extract_log{a.tag}.tsv", sep="\t", index=False)
    B = pd.DataFrame(b1_all, columns=["study", "file", "row_idx", "chain", "allele", "label", "region", "mine",
                                      "anarci", "mismatch", "indel_H1", "indel_H2", "indel_L1", "first_pos", "has_gap",
                                      "win_covered", "v_indel"])
    B.to_parquet(QCD / f"b1_raw_comparisons{a.tag}.parquet", index=False)
    print(f"\nDONE {len(jobs)} files in {el:.0f}s: raw rows {L.n_rows.sum():,}, productive {L.n_productive.sum():,}, "
          f"kept {L.n_kept.sum():,}, allele-not-in-ref {L.n_allele_not_in_ref.sum():,}, "
          f"fallback-allele {L.n_allele_fallback.sum():,}")
    print(f"THROUGHPUT: {L.n_rows.sum() / el:,.0f} raw rows/s ({L.n_kept.sum() / el:,.0f} kept rows/s)")
    print(f"BENCH-PROJECTION inputs: this run covers {est_rows:,} header-rows in {el:.0f}s")


if __name__ == "__main__":
    main()
