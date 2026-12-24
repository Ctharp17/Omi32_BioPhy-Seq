"""
33_silent_broad_2g.py -- RUNLIST_33 item 6b analysis: the 2g silent control at BROAD scope under C1 (BioPhy-Seq env; S5F_WINDOW_NORM=1).
Same logic as 30_phase5_2g.py (replacement = C1 positional + co-carriage rule, silent = the 23k silent calls restricted to n_distinct_seqs >= 2, D1 strata, paired donor bootstrap on shared resamples),
scope broad (HC all IGHV; LC IGKV only, via 30_fair_landscape.Scope), B = 1,000.  Pairs: HC 55-58, 51-55, 51-58 and LC 28-32.
Finding to report: the 23k silent calls (silent_calls_{HC,LC}.parquet; 7 codons) already cover every clone of the table (join coverage 1.0000 at the 2g rerun), i.e. broad scope too, so the 2g broad
analysis does not itself need the raw re-walk.  The approved 6b extract (33_silent_broad.py) is therefore used as an INDEPENDENT cross-check of the 23k silent calls at the 7 codons (stage xcheck).
Usage:  33_silent_broad_2g.py check    germline, B = 50: point estimates and doubles vs spec30/silent_control30_C1.tsv (exact)
        33_silent_broad_2g.py run      broad, B = 1000 -> result/full_depth/spec33/silent_control33_C1_broad.tsv
        33_silent_broad_2g.py xcheck   7-codon silent flags of 23k vs the broad 23t extract (spec33/silent_calls_allpos_{chain}_broad.parquet)
"""
import sys, time, zlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
F30 = seqproc._load_module("f30_6b", "30_fair_landscape.py"); sys.modules["f30_6b"] = F30
F31 = seqproc._load_module("f31_6b", "31_focal_evidence.py"); sys.modules["f31_6b"] = F31
P2G = seqproc._load_module("p2g_6b", "30_phase5_2g.py"); sys.modules["p2g_6b"] = P2G
SP30, OUT = F30.SP30, F30.OUT
OUT33 = OUT
PAIRS = P2G.PAIRS_2G


def run_scope(scope, B, tag):
    rows = []
    for chain in ("HC", "LC"):
        t0 = time.time()
        R = F30.load_clones(chain, "C1"); F30.load_Q(R)
        df = F31.load_def(chain, "C1")
        assert (df.clone_id.to_numpy() == R.df.clone_id.to_numpy()).all()
        A = F31.arrays(df, chain)
        sc = pd.read_parquet(OUT / f"silent_calls_{chain}.parquet").drop(columns=["donor_id"]).set_index("clone_id")
        j = df[["clone_id"]].join(sc, on="clone_id")
        assert float(j.n_distinct_seqs.notna().mean()) == 1.0 and int(j.n_distinct_seqs.min()) >= 2
        S = F30.Scope(R, scope, "C1")
        idx, cap, L = S.idx, S.cap, S.L.astype(np.int64)
        gcode = pd.factorize(pd.Series(S.donor).astype(str) + "|" + pd.Series(S.allele).astype(str) + "|" + pd.Series(S.size).astype(str))[0]
        for a, b in PAIRS[chain]:
            ia, ib = F30.AMAP[chain][a], F30.AMAP[chain][b]
            i, jj = sorted((R.pidx[ia], R.pidx[ib]))
            el = np.ones(len(idx), bool)
            oka, okb = A[f"ok_pos_{a}"][idx], A[f"ok_pos_{b}"][idx]
            ra, rb = (A[f"y_pos_{a}"][idx] > 0) & oka, (A[f"y_pos_{b}"][idx] > 0) & okb
            both0 = np.flatnonzero(el & ra & rb)
            kept = F30.cocarry(S, i, jj, both0)
            disc = np.setdiff1d(both0, kept)
            ok_rep = el.copy(); ok_rep[disc] = False
            sa = (j[f"silent_{a}"].to_numpy()[idx] > 0) & oka & ~ra
            sb = (j[f"silent_{b}"].to_numpy()[idx] > 0) & okb & ~rb
            Lbg = np.maximum(L - (A[f"cons_{a}"][idx] != "").astype(int) - (A[f"cons_{b}"][idx] != "").astype(int), 0)
            key = gcode * (cap + 1) + np.minimum(Lbg, cap)
            f = lambda x: x.astype(float)
            Rr, Sr, dbl_r, n_r = P2G.tables(key, S.donor, f(ra), f(rb), ok_rep, S.D)
            Rr0, Sr0, dbl_r0, n_r0 = P2G.tables(key, S.donor, f(ra), f(rb), el, S.D)
            Rs, Ss, dbl_s, n_s = P2G.tables(key, S.donor, f(sa), f(sb), el, S.D)
            rng = np.random.default_rng(cfg.RANDOM_SEED + zlib.crc32(f"oas|{chain}|{scope}|2g|{a}-{b}|C1".encode()) % 9999)
            cnt = np.stack([np.bincount(rng.integers(0, S.D, S.D), minlength=S.D) for _ in range(B)]).astype(float)
            one = np.ones(S.D)
            base = {"dataset": "oas", "chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "calldef": "C1", "n_boot": B, "n_donors": S.D, "L_cap": cap}
            for cls, (Rd, Sd, dbl, n) in (("replacement", (Rr, Sr, dbl_r, n_r)), ("replacement_no_cocarry_rule", (Rr0, Sr0, dbl_r0, n_r0)), ("silent", (Rs, Ss, dbl_s, n_s))):
                v = P2G.est(Rd, Sd, cnt)
                rows.append({**base, "class": cls, "mh_log_or": float(P2G.est(Rd, Sd, one)), "ci_low": float(np.percentile(v, 2.5)), "ci_high": float(np.percentile(v, 97.5)), "n_clones": n, "n_doubles": dbl, "sparse_flag": bool(dbl < 10)})
            dv = P2G.est(Rr, Sr, cnt) - P2G.est(Rs, Ss, cnt)
            rows.append({**base, "class": "replacement_minus_silent", "mh_log_or": float(P2G.est(Rr, Sr, one) - P2G.est(Rs, Ss, one)), "ci_low": float(np.percentile(dv, 2.5)), "ci_high": float(np.percentile(dv, 97.5)),
                         "n_clones": n_s, "n_doubles": dbl_s, "sparse_flag": bool(dbl_s < 10)})
            F30.log(f"  6b {tag} {chain} {scope} {a}-{b}: rep {rows[-4]['mh_log_or']:.3f} silent {rows[-2]['mh_log_or']:.3f} doubles {dbl_r:.0f}/{dbl_s:.0f}")
        del S
        F30.log(f"6b {tag} {chain}: {time.time() - t0:.0f}s")
    return pd.DataFrame(rows)


def xcheck():
    ok = True
    for chain in ("HC", "LC"):
        df = F31.load_def(chain, "C0")[["clone_id", "v_gene"]]          # all clones (n >= 1): the extract is not restricted to C1
        c1ids = set(F31.load_def(chain, "C1").clone_id)
        pref = "IGHV" if chain == "HC" else "IGKV"
        df = df[df.v_gene.str.startswith(pref)]
        sc = pd.read_parquet(OUT / f"silent_calls_{chain}.parquet").set_index("clone_id")
        br = pd.read_parquet(OUT33 / f"silent_calls_allpos_{chain}_broad.parquet")
        clb = pd.read_parquet(OUT33 / f"silent_clones_allpos_{chain}_broad.parquet")
        have = set(clb.clone_id)
        for kn, ip in F30.AMAP[chain].items():
            a23k = set(sc.index[(sc[f"silent_{kn}"] > 0)]) & set(df.clone_id)
            a23t = set(br[br.imgt_pos == int(ip)].clone_id)
            only_k, only_t = len(a23k - a23t), len(a23t - a23k)
            k1, t1 = a23k & c1ids, a23t & c1ids
            print(f"   C1 subset (n >= 2): 23k {len(k1):,} vs extract {len(t1):,}; differences {len(k1 ^ t1)}", flush=True)
            print(f"XCHECK {chain}{kn} (IMGT {ip}): 23k silent-called clones {len(a23k):,}; broad extract {len(a23t):,}; only in 23k {only_k}; only in extract {only_t}; clones of the C1 broad set missing from the extract's clone table {len(set(df.clone_id) - have):,}", flush=True)
            ok &= (only_k == 0 and only_t == 0)
    print("XCHECK (consistency of the 7-codon silent flags with the independent broad extract):", "AGREE" if ok else "DIFFERENCES (reported, see numbers)")


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "check":
        T = run_scope("germline", 50, "check")
        ex = pd.read_csv(SP30 / "silent_control30_C1.tsv", sep="\t", float_precision="round_trip"); ex = ex[ex.scope == "germline"]
        m = T.merge(ex, on=["chain", "pair", "class"], suffixes=("_n", "_o"))
        d = (m.mh_log_or_n - m.mh_log_or_o).abs().max(); dd = (m.n_doubles_n - m.n_doubles_o).abs().max()
        F30.log(f"6b CHECK germline vs spec30/silent_control30_C1: {len(m)} of {len(T)} rows; max |diff| log OR {d:.2e}; max |diff| doubles {dd}")
        ok = len(m) == len(T) and d < 1e-12 and dd == 0
        F30.log("6b CHECK " + ("PASS" if ok else "FAIL")); sys.exit(0 if ok else 3)
    elif st == "run":
        T = run_scope("broad", 1000, "broad")
        T.to_csv(OUT33 / "silent_control33_C1_broad.tsv.tmp", sep="\t", index=False); (OUT33 / "silent_control33_C1_broad.tsv.tmp").replace(OUT33 / "silent_control33_C1_broad.tsv")
        F30.log(f"6b broad written: {len(T)} rows")
    elif st == "xcheck":
        xcheck()
