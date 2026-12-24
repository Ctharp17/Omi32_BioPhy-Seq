"""
30_phase5_boot.py -- SPEC_30 D5 (after G2, C1 only): shared-resample donor bootstrap of the whole landscape.  BioPhy-Seq env.
Purpose.  One donor resample recomputes every pair's MH log OR and E_indep (per-donor sums of the exact-strata variant are additive over donors),
          the rank set (E >= 20), and the D4 percentile of each focal pair; 2.5-97.5% percentile intervals.  B = 200, shared resamples.
Inputs.   spec32 C1 tables via 30_fair_landscape (Scope, run_pairs); result/full_depth/spec30/landscape30_{chain}_{scope}_C1_full.tsv (codon_distance).
Outputs.  result/full_depth/spec30/pct_boot30_C1.tsv (per focal pair x scope: pct_short / pct_window2 / pct_short8 / pct_short12 / pct_all with intervals),
          boot_timing30.tsv.
Scopes.   germline, family, broad all run exactly; a landscape takes well under 5 min per chain (timing recorded), so the approximation is not needed.
"""
import sys, time, zlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
F30 = seqproc._load_module("f30_boot", "30_fair_landscape.py")
sys.modules["f30_boot"] = F30     # fork-pool pickles _task by module name
SP30, B = F30.SP30, 200


def main():
    rows, tim = [], []
    for chain in ("HC", "LC"):
        R = F30.load_clones(chain, "C1")
        F30.load_Q(R)
        for scope in ("germline", "family", "broad"):
            t0 = time.time()
            S = F30.Scope(R, scope, "C1")
            fidx = F30.focal_idx(S, chain)
            L = pd.read_csv(SP30 / f"landscape30_{chain}_{scope}_C1_full.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str}, float_precision="round_trip")
            pr = F30.run_pairs(S, "exact", per_donor=True)
            key = pr.pos_i + "|" + pr.pos_j
            Lk = L.set_index(L.pos_i + "|" + L.pos_j).loc[key]
            assert np.array_equal(Lk.mh_log_or.to_numpy(), pr.mh_log_or.to_numpy()), "landscape mismatch"
            dist = Lk.codon_distance.to_numpy()
            Rm, Sm, Em = (np.stack(pr[c].to_numpy()) for c in ("R_d", "S_d", "E_d"))          # pairs x donors
            rng = np.random.default_rng(cfg.RANDOM_SEED + zlib.crc32(f"{chain}|{scope}|C1|landscape_boot".encode()) % 9999)
            cnt = np.stack([np.bincount(rng.integers(0, S.D, S.D), minlength=S.D) for _ in range(B)]).astype(float)
            mh = np.log((Rm @ cnt.T + 0.5) / (Sm @ cnt.T + 0.5))                               # pairs x B
            E = Em @ cnt.T
            fp = {}
            for (i, j, name, foc) in fidx:
                a, b = S.R.labels[i], S.R.labels[j]
                k = int(np.flatnonzero(((pr.pos_i == a) & (pr.pos_j == b)).to_numpy())[0])
                fp[name] = (k, foc, abs(dist[k]))
            have = ~np.isnan(dist)
            out = {n: {m: [] for m in ("pct_short", "pct_window2", "pct_short8", "pct_short12", "pct_all")} for n in fp}
            for bi in range(B):
                rs = have & (E[:, bi] >= F30.E_MIN)
                v = mh[:, bi]
                for n, (k, foc, d) in fp.items():
                    x = v[k]
                    def pc(m):
                        return float((v[m & rs] < x).mean() * 100) if (m & rs).any() else np.nan
                    out[n]["pct_short"].append(pc(dist.__ge__(1) & dist.__le__(10)))
                    out[n]["pct_window2"].append(pc(np.abs(dist - d) <= 2))
                    out[n]["pct_short8"].append(pc((dist >= 1) & (dist <= 8)))
                    out[n]["pct_short12"].append(pc((dist >= 1) & (dist <= 12)))
                    out[n]["pct_all"].append(pc(np.ones(len(v), bool)))
            for n, (k, foc, d) in fp.items():
                rec = {"chain": chain, "scope": scope, "pair": n, "focal": foc, "n_boot": B, "n_donors": S.D, "method": "exact_shared_resamples"}
                for m, arr in out[n].items():
                    a_ = np.array(arr, float)
                    rec[f"{m}_ci_low"], rec[f"{m}_ci_high"] = float(np.nanpercentile(a_, 2.5)), float(np.nanpercentile(a_, 97.5))
                    rec[f"{m}_boot_median"] = float(np.nanmedian(a_))
                rec["mh_boot_ci_low"], rec["mh_boot_ci_high"] = float(np.percentile(mh[k], 2.5)), float(np.percentile(mh[k], 97.5))
                rows.append(rec)
            tim.append({"chain": chain, "scope": scope, "seconds": round(time.time() - t0, 1), "pairs": len(pr), "donors": S.D})
            F30.log(f"  D5 boot {chain} {scope}: {time.time() - t0:.0f}s, {len(pr)} pairs, {S.D} donors")
            del S
    pd.DataFrame(rows).to_csv(SP30 / "pct_boot30_C1.tsv", sep="\t", index=False)
    pd.DataFrame(tim).to_csv(SP30 / "boot_timing30.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
