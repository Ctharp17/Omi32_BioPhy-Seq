"""
33_same_start_C1.py -- RUNLIST_33 item 7: estimates_same_start under C1 (BioPhy-Seq env; S5F_WINDOW_NORM=1).
Same design as 23l_same_start.py (specific enrichment restricted to clones whose GERMLINE residue equals Omi-32's: S31, S55, Y58, A84; V28, Y32; same eligible set as the specific metric;
23e2.process_group reused unchanged), built on the SPEC_32 clone tables through 31_focal_evidence (multi-destination-aware specific events), OAS evidence 'all', scopes germline / family / broad
(LC broad = IGKV only).  Wu / Cao calls are definition-independent and keep their rows in the existing estimates_same_start.tsv.
Usage:  33_same_start_C1.py check   C0 table, B = 50: point estimates vs the existing estimates_same_start.tsv (OAS, all, germline + family + HC broad): exact / GLMM <= 1e-9
        33_same_start_C1.py run     C1, production B -> result/full_depth/spec33/estimates_same_start_C1.tsv
"""
import sys, time
from multiprocessing import get_context
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
F31 = seqproc._load_module("f31_ss", "31_focal_evidence.py"); sys.modules["f31_ss"] = F31
E2, S, common = F31.E2, F31.S, F31.common
OUT, OUT33 = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_RESULT
XW = pd.read_csv(cfg.FULL_DEPTH_QC / "omi32_kabat_imgt_crosswalk.tsv", sep="\t", dtype=str)
SUBS = [("HC", "31"), ("HC", "55"), ("HC", "58"), ("HC", "84"), ("LC", "28"), ("LC", "32")]
GERM = {(c, k): XW[(XW.chain == c) & (XW.kabat_pos == k)].germline_aa.iloc[0] for c, k in SUBS}
_orig = common.scope_pred


def scope_pred(chain):
    d = dict(_orig(chain))
    if chain == "LC":
        d["broad"] = lambda g: g.startswith("IGKV")
    return d


def run_group(args):
    return E2.process_group(args)


def build(src, B, igkv_broad):
    common.scope_pred = scope_pred if igkv_broad else _orig
    E2.N_BOOT = B
    groups, meta = [], {}
    for chain in ("HC", "LC"):
        df = F31.load_def(chain, src)
        A = F31.arrays(df, chain)
        mem = common.scope_members(df, chain)
        for c, kn in [s for s in SUBS if s[0] == chain]:
            name = S.SPEC_NAMES[(c, kn)]
            for sc, sm in mem.items():
                base = S.donor_sums(A, sm, "specific", [kn])
                same = S.donor_sums(A, sm & (A[f"germ_{kn}"] == GERM[(c, kn)]), "specific", [kn])
                if len(same) == 0:
                    continue
                key = ("oas", c, sc, "all", "primary", "conditional", "main", "specific", name)
                groups.append((key, same["O"].to_numpy(float), same["E"].to_numpy(float), same["n"].to_numpy(float), same["nseq"].to_numpy(float)))
                meta[key] = (int(base["n"].sum()), int(same["n"].sum()), GERM[(c, kn)])
        print(f"  loaded oas {chain} ({src})", flush=True)
    rows = []
    with get_context("fork").Pool(cfg.N_WORKERS) as pool:
        for r, g in zip(pool.imap(run_group, groups, chunksize=1), groups):
            m = meta[g[0]]
            for x in r:
                x["start_residue_filter"] = f"germline_aa={m[2]}"; x["n_clones_any_start"], x["n_clones"] = m[0], m[1]
                x["same_start_fraction"] = m[1] / m[0] if m[0] else np.nan
            rows.extend(r)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    t0 = time.time()
    if sys.argv[1] == "check":
        T = build("C0", 50, igkv_broad=False)       # existing table used the main-table LC broad scope (IGKV + IGLV), so compare with the same scope function
        ex = pd.read_csv(OUT / "estimates_same_start.tsv", sep="\t", float_precision="round_trip")
        ex = ex[(ex.dataset == "oas") & (ex.evidence == "all")]
        key = ["chain", "scope", "pos_or_pair", "estimator", "metric"]
        m = T.merge(ex, on=key, suffixes=("_n", "_o"))
        d = (m.estimate_n - m.estimate_o).abs()
        rel = d / m.estimate_o.abs().clip(lower=1e-12)
        vb = m.estimator.str.endswith("_vb"); gl = m.estimator.str.startswith("glmm") & ~vb
        w = m.assign(rel=rel)[["chain", "scope", "pos_or_pair", "estimator", "estimate_n", "estimate_o", "rel"]].sort_values("rel", ascending=False).head(8)
        print(w.to_string(index=False), flush=True)
        print(f"SAME-START CHECK (C0): {len(m)} of {len(T)} rows matched ({m.n_clones_n.eq(m.n_clones_o).mean():.3f} share with equal n_clones); max rel diff non-GLMM {rel[~gl & ~vb].max():.2e}; GLMM (quadrature, marginal + conditional) {rel[gl].max():.2e}; VB comparison estimators (not gating; optimizer-sensitive) {rel[vb].max():.2e}; max clone-count diff {(m.n_clones_n - m.n_clones_o).abs().max()}", flush=True)
        ok = len(m) == len(T) and rel[~gl & ~vb].max() <= 1e-9 and rel[gl].max() <= 1e-9 and (m.n_clones_n - m.n_clones_o).abs().max() == 0
        print("SAME-START CHECK", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 3)
    T = build("C1", int(cfg.N_BOOTSTRAP), igkv_broad=True)
    T.insert(0, "calldef", "C1")
    T.to_csv(OUT33 / "estimates_same_start_C1.tsv.tmp", sep="\t", index=False); (OUT33 / "estimates_same_start_C1.tsv.tmp").replace(OUT33 / "estimates_same_start_C1.tsv")
    print(f"SAME-START C1 written: {len(T)} rows, {time.time() - t0:.0f}s")
