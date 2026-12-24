"""
30_phase5_2g.py -- SPEC_30 2g rerun under C1 (G2 follow-up, Cole 2026-11-19).  BioPhy-Seq env.
Purpose.  Silent-mutation control for the coupling, rebuilt on the C1 clone table with the SPEC_30 D1 strata.
          C1 silent calls = the existing silent calls (silent_calls_{chain}.parquet, the 23k majority rule: silent change at the codon in > 0.5 of the clone's
          distinct sequences) restricted to clones with n_distinct_seqs >= 2.  The C1 table is C0 restricted to n >= 2, so the join is the clone set itself and the
          majority rule then implies >= 2 carrier sequences (same identity as C1 = C0 AND n >= 2).  Silent calls are not recomputed.
          Replacement side: C1 positional calls at both codons, C1 pair rule (>= 2 sequences co-carry; discordant clones leave the pair table), as the SPEC_30 landscape.
          Silent side: silent at both codons (codons that also carry a called replacement are not silent, as 23k).  The co-carriage rule is NOT applied to silent
          doubles: there are no per-sequence silent tokens (flagged in the output).  Both classes use the same clone set (every scope clone, SPEC_30 landscape rule: masked / screened codons are non-carriers) except the
          discordant replacement clones removed from the replacement table only.  (The 23k rule 'callable at both codons' is not used, so that the replacement class equals the focal landscape.)
          Strata = donor x V allele x size class x L_bg (L_bg = n_mutations minus consensus mutations at the two sites, top-coded at the scope's L cap).
          Paired replacement - silent difference uses the same donor resamples (B 2000 germline, 1000 family).
Check.    the replacement class reproduces focal30_C1_full.tsv (point estimate) for HC31/51/55/58-pairs and LC28-32.
Output.   result/full_depth/spec30/silent_control30_C1.tsv
"""
import sys, time, zlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
F30 = seqproc._load_module("f30_2g", "30_fair_landscape.py")
sys.modules["f30_2g"] = F30
F31 = seqproc._load_module("f31_2g", "31_focal_evidence.py")
SP30, OUT = F30.SP30, F30.OUT
BOOT = {"germline": 2000, "family": 1000}
PAIRS_2G = {"HC": [("55", "58"), ("51", "55"), ("51", "58")], "LC": [("28", "32")]}


def tables(key, don, xi, xj, ok, D):
    """per-donor MH sums (R, S) and E for strata key restricted to ok."""
    t = pd.DataFrame({"k": key[ok], "don": don[ok], "xi": xi[ok], "xj": xj[ok]})
    t["ab"] = t.xi * t.xj
    g = t.groupby("k").agg(don=("don", "first"), N=("xi", "size"), ni=("xi", "sum"), nj=("xj", "sum"), a=("ab", "sum")).reset_index()
    N = g.N.to_numpy(float)
    a, b, c = g.a.to_numpy(), (g.ni - g.a).to_numpy(), (g.nj - g.a).to_numpy()
    d = N - g.ni.to_numpy() - g.nj.to_numpy() + a
    Rt, St = a * d / N, b * c / N
    dn = g.don.to_numpy()
    return (np.bincount(dn, weights=Rt, minlength=D), np.bincount(dn, weights=St, minlength=D), float(a.sum()), int(ok.sum()))


def est(Rd, Sd, cnt):
    return np.log((cnt @ Rd + 0.5) / (cnt @ Sd + 0.5))


def main():
    rows = []
    for chain in ("HC", "LC"):
        t0 = time.time()
        R = F30.load_clones(chain, "C1")
        F30.load_Q(R)
        df = F31.load_def(chain, "C1")
        assert (df.clone_id.to_numpy() == R.df.clone_id.to_numpy()).all()
        A = F31.arrays(df, chain)
        sc = pd.read_parquet(OUT / f"silent_calls_{chain}.parquet").drop(columns=["donor_id"]).set_index("clone_id")
        j = df[["clone_id"]].join(sc, on="clone_id")
        cover = float(j.n_distinct_seqs.notna().mean())
        nmin = int(j.n_distinct_seqs.min())
        assert cover == 1.0 and nmin >= 2, (cover, nmin)
        F30.log(f"2g {chain}: silent-call join coverage {cover:.4f}, min n_distinct_seqs {nmin}")
        for scope in ("germline", "family"):
            S = F30.Scope(R, scope, "C1")
            idx, cap, L = S.idx, S.cap, S.L.astype(np.int64)
            gcode = pd.factorize(pd.Series(S.donor).astype(str) + "|" + pd.Series(S.allele).astype(str) + "|" + pd.Series(S.size).astype(str))[0]
            for a, b in PAIRS_2G[chain]:
                ia, ib = F30.AMAP[chain][a], F30.AMAP[chain][b]
                i, jj = sorted((R.pidx[ia], R.pidx[ib]))
                el = np.ones(len(idx), bool)          # landscape rule: every scope clone is in N; masked / screened codons are non-carriers (SPEC_30)
                oka, okb = A[f"ok_pos_{a}"][idx], A[f"ok_pos_{b}"][idx]
                ra, rb = (A[f"y_pos_{a}"][idx] > 0) & oka, (A[f"y_pos_{b}"][idx] > 0) & okb
                both0 = np.flatnonzero(el & ra & rb)
                kept = F30.cocarry(S, i, jj, both0)
                disc = np.setdiff1d(both0, kept)
                ok_rep = el.copy(); ok_rep[disc] = False
                sa = (j[f"silent_{a}"].to_numpy()[idx] > 0) & oka & ~ra
                sb = (j[f"silent_{b}"].to_numpy()[idx] > 0) & okb & ~rb
                ma = (A[f"cons_{a}"][idx] != "").astype(int)
                mb = (A[f"cons_{b}"][idx] != "").astype(int)
                Lbg = np.maximum(L - ma - mb, 0)
                key = gcode * (cap + 1) + np.minimum(Lbg, cap)
                f = lambda x: x.astype(float)
                Rr, Sr, dbl_r, n_r = tables(key, S.donor, f(ra), f(rb), ok_rep, S.D)
                Rr0, Sr0, dbl_r0, n_r0 = tables(key, S.donor, f(ra), f(rb), el, S.D)
                Rs, Ss, dbl_s, n_s = tables(key, S.donor, f(sa), f(sb), el, S.D)
                rng = np.random.default_rng(cfg.RANDOM_SEED + zlib.crc32(f"oas|{chain}|{scope}|2g|{a}-{b}|C1".encode()) % 9999)
                Bn = BOOT[scope]
                cnt = np.stack([np.bincount(rng.integers(0, S.D, S.D), minlength=S.D) for _ in range(Bn)]).astype(float)
                one = np.ones(S.D)
                base = {"dataset": "oas", "chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "calldef": "C1", "n_boot": Bn, "n_donors": S.D, "L_cap": cap}
                for cls, (Rd, Sd, dbl, n) in (("replacement", (Rr, Sr, dbl_r, n_r)), ("replacement_no_cocarry_rule", (Rr0, Sr0, dbl_r0, n_r0)), ("silent", (Rs, Ss, dbl_s, n_s))):
                    v = est(Rd, Sd, cnt)
                    rows.append({**base, "class": cls, "mh_log_or": float(est(Rd, Sd, one)), "ci_low": float(np.percentile(v, 2.5)), "ci_high": float(np.percentile(v, 97.5)),
                                 "n_clones": n, "n_doubles": dbl, "sparse_flag": bool(dbl < 10)})
                dv = est(Rr, Sr, cnt) - est(Rs, Ss, cnt)
                rows.append({**base, "class": "replacement_minus_silent", "mh_log_or": float(est(Rr, Sr, one) - est(Rs, Ss, one)), "ci_low": float(np.percentile(dv, 2.5)),
                             "ci_high": float(np.percentile(dv, 97.5)), "n_clones": n_s, "n_doubles": dbl_s, "sparse_flag": bool(dbl_s < 10)})
                F30.log(f"  2g {chain} {scope} {a}-{b}: rep {rows[-4]['mh_log_or']:.3f} silent {rows[-2]['mh_log_or']:.3f} doubles {dbl_r:.0f}/{dbl_s:.0f}")
            del S
        F30.log(f"2g {chain}: {time.time() - t0:.0f}s")
    T = pd.DataFrame(rows)
    T.to_csv(SP30 / "silent_control30_C1.tsv", sep="\t", index=False)
    fc = pd.read_csv(SP30 / "focal30_C1_full.tsv", sep="\t", float_precision="round_trip")
    fc = fc[(fc.kind == "positional")].set_index(["chain", "scope", "pair"]).mh_log_or
    ck = T[T["class"] == "replacement"].set_index(["chain", "scope", "pair"]).mh_log_or
    com = ck.index.intersection(fc.index)
    dif = (ck[com] - fc[com]).abs()
    F30.log(f"2g check: replacement class vs focal30_C1_full, {len(com)} cells, max |diff| {dif.max():.3e}")
    print(pd.DataFrame({"2g": ck[com], "focal30": fc[com]}).round(4).to_string())


if __name__ == "__main__":
    main()
