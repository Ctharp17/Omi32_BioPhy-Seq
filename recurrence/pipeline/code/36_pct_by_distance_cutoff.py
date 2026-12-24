"""
36_pct_by_distance_cutoff.py -- focal percentile vs maximum codon distance of the comparison set (SI panel b of unpublished_analyses/sensitivity_figures/S_coupling_distance_sensitivity).  BioPhy-Seq env.
Purpose.  Same rank set (E_indep >= 20), same strict '<' percentile and the same D5 shared donor bootstrap (B = 200, same seeds as 30_phase5_boot.py) as the
          primary table, but with the comparison set = rank-set pairs with 1 <= codon distance <= cutoff, cutoff in 8 / 9 / 10 / 12 / 15 / 20 / 30 / all.
          Also the +-2-codon window percentile (reference row, cutoff = 'window2').  The chosen cutoff is 10 (fixed before analysis, not tuned here).
Inputs.   spec32 C1 tables via 30_fair_landscape; result/full_depth/spec30/landscape30_{chain}_{scope}_C1_full.tsv, focal30_C1_full.tsv, pct_boot30_C1.tsv.
Output.   result/full_depth/spec30/pct_by_distance_cutoff_C1.tsv  (4 focal pairs x 3 scopes x 9 cutoffs: pct, ci_low, ci_high, n_set)
Check.    cutoffs 8 / 10 / 12 / all must equal pct_short8 / pct_short / pct_short12 / pct_all (+ intervals) in focal30_C1_full.tsv and pct_boot30_C1.tsv, else exit 1.
No analysis table is modified.
"""
import sys, zlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
F30 = seqproc._load_module("f30_cut", "30_fair_landscape.py")
sys.modules["f30_cut"] = F30
SP30, B = F30.SP30, 200
CUTS = [8, 9, 10, 12, 15, 20, 30, "all"]
CHOSEN = 10


def sets(dist, d):
    m = {c: ((dist >= 1) & (dist <= c)) if c != "all" else np.ones(len(dist), bool) for c in CUTS}
    m["window2"] = np.abs(dist - d) <= 2
    return m


def main():
    rows = []
    for chain in ("HC", "LC"):
        R = F30.load_clones(chain, "C1")
        F30.load_Q(R)
        for scope in ("germline", "family", "broad"):
            S = F30.Scope(R, scope, "C1")
            fidx = [f for f in F30.focal_idx(S, chain) if f[3]]
            L = pd.read_csv(SP30 / f"landscape30_{chain}_{scope}_C1_full.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str}, float_precision="round_trip")
            pr = F30.run_pairs(S, "exact", per_donor=True)
            key = pr.pos_i + "|" + pr.pos_j
            Lk = L.set_index(L.pos_i + "|" + L.pos_j).loc[key]
            assert np.array_equal(Lk.mh_log_or.to_numpy(), pr.mh_log_or.to_numpy()), "landscape mismatch"
            dist = Lk.codon_distance.to_numpy(); have = ~np.isnan(dist)
            pt_v = Lk.mh_log_or.to_numpy(); pt_rs = Lk.in_rank_set.to_numpy().astype(bool)
            Rm, Sm, Em = (np.stack(pr[c].to_numpy()) for c in ("R_d", "S_d", "E_d"))
            rng = np.random.default_rng(cfg.RANDOM_SEED + zlib.crc32(f"{chain}|{scope}|C1|landscape_boot".encode()) % 9999)
            cnt = np.stack([np.bincount(rng.integers(0, S.D, S.D), minlength=S.D) for _ in range(B)]).astype(float)
            mh = np.log((Rm @ cnt.T + 0.5) / (Sm @ cnt.T + 0.5)); E = Em @ cnt.T
            for (i, j, name, foc) in fidx:
                a, b = S.R.labels[i], S.R.labels[j]
                k = int(np.flatnonzero(((pr.pos_i == a) & (pr.pos_j == b)).to_numpy())[0])
                d = abs(dist[k]); M = sets(dist, d)
                for c, m in M.items():
                    sel = m & pt_rs
                    pt = float((pt_v[sel] < pt_v[k]).mean() * 100) if sel.any() else np.nan
                    bs = []
                    for bi in range(B):
                        rs = have & (E[:, bi] >= F30.E_MIN); v = mh[:, bi]
                        mm = m & rs
                        bs.append(float((v[mm] < v[k]).mean() * 100) if mm.any() else np.nan)
                    bs = np.array(bs, float)
                    rows.append({"chain": chain, "scope": scope, "pair": name, "codon_distance": d, "cutoff": str(c), "chosen": c == CHOSEN, "n_set": int(sel.sum()),
                                 "pct": pt, "ci_low": float(np.nanpercentile(bs, 2.5)), "ci_high": float(np.nanpercentile(bs, 97.5)), "n_boot": B})
            F30.log(f"  cutoff sweep {chain} {scope} done")
            del S
    out = pd.DataFrame(rows)
    out.to_csv(SP30 / "pct_by_distance_cutoff_C1.tsv", sep="\t", index=False)
    # ---- check against the primary tables ----
    Fc = pd.read_csv(SP30 / "focal30_C1_full.tsv", sep="\t"); Fc = Fc[Fc.dataset == "oas"]
    Pb = pd.read_csv(SP30 / "pct_boot30_C1.tsv", sep="\t")
    mp = {"8": "pct_short8", "10": "pct_short", "12": "pct_short12", "all": "pct_all", "window2": "pct_window2"}
    bad = 0
    for r in out[out.cutoff.isin(mp)].itertuples():
        f = Fc[(Fc.chain == r.chain) & (Fc.scope == r.scope) & (Fc.pair == r.pair) & (Fc.kind == "positional")].iloc[0]
        p = Pb[(Pb.chain == r.chain) & (Pb.scope == r.scope) & (Pb.pair == r.pair)].iloc[0]
        col = mp[r.cutoff]
        ok = np.isclose(r.pct, f[col], rtol=0, atol=1e-9) and np.isclose(r.ci_low, p[col + "_ci_low"], atol=1e-9) and np.isclose(r.ci_high, p[col + "_ci_high"], atol=1e-9)
        if not ok:
            bad += 1; print("MISMATCH", r.chain, r.scope, r.pair, r.cutoff, r.pct, f[col], r.ci_low, p[col + "_ci_low"], r.ci_high, p[col + "_ci_high"])
    print(f"check vs focal30_C1_full / pct_boot30_C1: {bad} mismatches of {int(out.cutoff.isin(mp).sum())} rows")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
