"""
30_phase5_specific.py -- SPEC_30 D8 (C1 only): specific coupling = D1/D2 estimator on specific-eligible clones.  BioPhy-Seq env.
Purpose.  Pairs HC 31/55/58/84 (6 pairs) + LC 28-32.  Eligible clones = Omi-32 residue single-step accessible at BOTH sites (ok_spec_i & ok_spec_j of
          23_stats.clone_arrays, applied to the C1 table); event = clone carries the Omi-32 residue as a called (C1) token (multi-destination aware, as 31_focal_evidence).
          Strata = donor x V allele x size class x L_bg (L_bg = n_mutations minus consensus mutations at the two sites; top-coded at the scope's L cap).
          C1 pair rule: a specific double must also pass the sequence-level co-carriage rule (>= 2 distinct sequences carry called tokens at i and j together,
          positional tokens; a specific double is a subset of the positional double); discordant clones leave the pair's table.  No landscape for specific pairs.
          I51Y pairs: not evaluable (never single-step accessible) -> reported as n.e.
Outputs.  result/full_depth/spec30/specific30_C1.tsv (point, donor-bootstrap CI: B 2000 germline / 1000 family, broad; seeds RANDOM_SEED + crc32(cell key)).
"""
import sys, time, zlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
F30 = seqproc._load_module("f30_spec", "30_fair_landscape.py")
sys.modules["f30_spec"] = F30
F31 = seqproc._load_module("f31_spec", "31_focal_evidence.py")
SP30 = F30.SP30
BOOT = {"germline": 2000, "family": 1000, "broad": 1000}
SPEC_PAIRS = {"HC": [("31", "55"), ("31", "58"), ("31", "84"), ("55", "58"), ("55", "84"), ("58", "84")], "LC": [("28", "32")]}


def mh_from_table(a, b, c, d, N):
    pos = N > 0
    Rt = np.where(pos, a * d / np.where(pos, N, 1), 0.0)
    St = np.where(pos, b * c / np.where(pos, N, 1), 0.0)
    return Rt, St


def main():
    rows = []
    for chain in ("HC", "LC"):
        R = F30.load_clones(chain, "C1")
        F30.load_Q(R)
        df = F31.load_def(chain, "C1")
        assert (df.clone_id.to_numpy() == R.df.clone_id.to_numpy()).all()
        A = F31.arrays(df, chain)
        for scope in ("germline", "family", "broad"):
            t0 = time.time()
            S = F30.Scope(R, scope, "C1")
            idx, cap = S.idx, S.cap
            L = S.L.astype(np.int64)
            gcode = pd.factorize(pd.Series(S.donor).astype(str) + "|" + pd.Series(S.allele).astype(str) + "|" + pd.Series(S.size).astype(str))[0]
            for a, b in SPEC_PAIRS[chain]:
                ia, ib = F30.AMAP[chain][a], F30.AMAP[chain][b]
                i, j = sorted((R.pidx[ia], R.pidx[ib]))
                el = A[f"ok_spec_{a}"][idx] & A[f"ok_spec_{b}"][idx]
                ya, yb = A[f"y_spec_{a}"][idx] > 0, A[f"y_spec_{b}"][idx] > 0
                both0 = np.flatnonzero(el & ya & yb)
                kept = F30.cocarry(S, i, j, both0)
                disc = np.setdiff1d(both0, kept)
                ok = el.copy()
                ok[disc] = False
                ya_, yb_ = ya & ok, yb & ok
                ma = (A[f"cons_{a}"][idx] != "").astype(int)
                mb = (A[f"cons_{b}"][idx] != "").astype(int)
                Lbg = np.maximum(L - ma - mb, 0)
                key = gcode[ok] * (cap + 1) + np.minimum(Lbg[ok], cap)
                t = pd.DataFrame({"k": key, "don": S.donor[ok], "ya": ya_[ok].astype(float), "yb": yb_[ok].astype(float)})
                t["ab"] = t.ya * t.yb
                g = t.groupby("k").agg(don=("don", "first"), N=("ya", "size"), ni=("ya", "sum"), nj=("yb", "sum"), a=("ab", "sum")).reset_index()
                bb, cc = g.ni - g.a, g.nj - g.a
                dd = g.N - g.ni - g.nj + g.a
                Rt, St = mh_from_table(g.a.to_numpy(), bb.to_numpy(), cc.to_numpy(), dd.to_numpy(), g.N.to_numpy())
                Et = np.where(g.N > 0, g.ni * g.nj / g.N.where(g.N > 0, 1), 0.0)
                Rd = np.bincount(g.don.to_numpy(), weights=Rt, minlength=S.D)
                Sd = np.bincount(g.don.to_numpy(), weights=St, minlength=S.D)
                pt = float(np.log((Rd.sum() + 0.5) / (Sd.sum() + 0.5)))
                rng = np.random.default_rng(cfg.RANDOM_SEED + zlib.crc32(f"oas|{chain}|{scope}|specific|{a}-{b}|C1".encode()) % 9999)
                Bn = BOOT[scope]
                cnt = np.stack([np.bincount(rng.integers(0, S.D, S.D), minlength=S.D) for _ in range(Bn)]).astype(float)
                v = np.log((cnt @ Rd + 0.5) / (cnt @ Sd + 0.5))
                rows.append({"dataset": "oas", "chain": chain, "scope": scope, "kind": "specific", "pair": f"{chain}{a}-{b}", "calldef": "C1", "mh_log_or": pt,
                             "ci_low": float(np.percentile(v, 2.5)), "ci_high": float(np.percentile(v, 97.5)), "n_boot": Bn,
                             "n_eligible": int(ok.sum()), "n_both": float(len(kept)), "n_discordant": float(len(disc)), "E_indep": float(Et.sum()),
                             "n_single_i": float(ya_.sum()), "n_single_j": float(yb_.sum()), "n_strata_used": int((g.ni + g.nj > 0).sum()),
                             "n_donors": S.D, "L_cap": cap, "note": ""})
            if chain == "HC":
                for a, b in (("51", "31"), ("51", "55"), ("51", "58"), ("51", "84")):
                    rows.append({"dataset": "oas", "chain": chain, "scope": scope, "kind": "specific", "pair": f"HC{a}-{b}", "calldef": "C1", "mh_log_or": np.nan,
                                 "note": "n.e. (I51Y never single-step accessible)"})
            F30.log(f"  D8 specific {chain} {scope}: {time.time() - t0:.0f}s")
            del S
    pd.DataFrame(rows).to_csv(SP30 / "specific30_C1.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
