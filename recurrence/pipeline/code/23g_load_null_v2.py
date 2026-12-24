"""
23g_load_null_v2.py -- SPEC_23: replacement load null for coupling (22b and its outputs are untouched).  BioPhy-Seq env.

WHY 22b's CURVEBALL NULL CANNOT TEST COUPLING. Its incidence matrix has only the Omi-32 positions as columns, so
each antibody's row sum is its count of Omi-32 hits and each column sum is a position's prevalence. A curveball /
bipartite-swap permutation preserves both margins exactly. The number of co-mutated pairs in an antibody with h hits
is h(h-1)/2, so the TOTAL number of co-mutated pairs is fixed by construction; only WHICH pair co-mutates is
reshuffled. A null that holds the quantity under test fixed cannot test it -- it can only test how the fixed total
is distributed across pairs (which is what produced the load-confounded sign flips in the specific-coupling <->
epistasis correlation). In addition, its fixed 20,000 swaps over ~38k rows, many of them zero-hit rows (a swap
between two rows needs a hit each), leave it under-mixed.

THE NEW NULL (analytic, no permutations). Within each n_mutations decile bin b (per scope, clone level; bins are
value-based on the consensus load L so equal loads never straddle a bin; weights as in each estimator):
        E_null[co(i,j)] = sum_b W_b * p_ib * p_jb ,   p_ib = (sum_{c in b} w_c y_ci) / W_b ,  W_b = sum_{c in b} w_c
i.e. positions are independent GIVEN load. Reported: log((obs + 0.5) / (E_null + 0.5)) for the 11 Omi-32 pairs
(positional: also for EVERY intrachain pair in the V window = the landscape; specific: the 11 pairs) per scope and
weighting (clone_pooled w=1, donor_balanced w=1/n_clones(donor, scope)), next to the S5F-targeting coupling.
Specific pairs use the per-pair eligible clones (single-step-accessible alleles at both positions, not masked); the
positional landscape uses the clone-level event matrix of 23e1b (masked / screen-flagged events removed).
CROSS-CHECK on the k=100 OAS table (Kabat pipeline) against result/cooccurrence_mantel_haenszel.tsv: the direction of
the HC 55-58 load-null coupling (family, switched) must agree with the MH odds ratio (>1 <-> positive).
Output: result/full_depth/coupling_load_null_v2.tsv
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import sparse

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

S = seqproc._load_module("s23", "23_stats.py")
L23 = seqproc._load_module("l23", "23e1b_landscape.py")
common = S.common
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
AMAP, PAIRS = S.AMAP, S.PAIRS
INV = {ck: {ip: kn for kn, ip in AMAP[ck].items()} for ck in AMAP}


def bins_of(L):
    edges = np.unique(np.quantile(L, np.linspace(0, 1, 11)))
    return np.searchsorted(edges[1:-1], L, side="right") if len(edges) > 2 else np.zeros(len(L), int)


def weights(donor, scale_donor):
    if not scale_donor:
        return np.ones(len(donor), np.float64)
    s = pd.Series(donor)
    return 1.0 / s.map(s.value_counts()).to_numpy(np.float64)


def null_pair(yi, yj, w, L):
    """obs and analytic load-null expectation for one pair (arrays already restricted to the population)."""
    b = bins_of(L)
    nb = b.max() + 1
    W = np.bincount(b, weights=w, minlength=nb)
    Si = np.bincount(b, weights=w * yi, minlength=nb)
    Sj = np.bincount(b, weights=w * yj, minlength=nb)
    ok = W > 0
    return float((w * yi * yj).sum()), float((Si[ok] * Sj[ok] / W[ok]).sum())


def null_matrix(Y, w, L):
    b = bins_of(L)
    nb = b.max() + 1
    B = sparse.csr_matrix((w.astype(np.float64), (np.arange(len(L)), b)), shape=(len(L), nb))
    Sm = (Y.T.astype(np.float64) @ B).toarray()
    W = np.asarray(B.sum(axis=0)).ravel()
    ok = W > 0
    Z = Sm[:, ok] / np.sqrt(W[ok])
    return Z @ Z.T


def s5f_from_stats(D, chain, scope, kind, name, weighting):
    g = D[(D.chain == chain) & (D.scope == scope) & (D.kind == kind) & (D.metric == name)]
    if g.empty:
        return np.nan
    if weighting == "clone_pooled":
        return float(np.log((g.O.sum() + 0.5) / (g.E.sum() + 0.5)))
    w = 1.0 / g.n.to_numpy(float)
    return float(np.log(((g.O.to_numpy(float) * w).sum() + 0.5) / ((g.E.to_numpy(float) * w).sum() + 0.5)))


def cross_check_mh():
    """k=100 table: HC family switched, positional 55-58, inverse_clone weights, load-null coupling vs MH direction."""
    d06 = seqproc._load_module("d06", "06d_coupling.py")
    df = d06.load_oas_standardized_table("switched")
    pop = df[(df.chain == "HC") & df.germline_gene.str.startswith("IGHV3-")].copy()
    cid = d06.assign_cluster_id(pop, "donor_clonotype")
    work, weight = d06.with_weights(pop, cid, "inverse_clone", [], None)
    w = np.asarray(weight, dtype=np.float64)
    x55 = work["has_55"].to_numpy(float)
    x58 = work["has_58"].to_numpy(float)
    L = work["n_mutations"].to_numpy(float)
    obs, e = null_pair(x55, x58, w, L)
    mh = pd.read_csv(cfg.RESULT / "cooccurrence_mantel_haenszel.tsv", sep="\t")
    mh = mh[(mh.stratum == "family_IGHV3") & (mh.comparison == "both_55_58_vs_neither")].iloc[0]
    c = float(np.log((obs + 0.5) / (e + 0.5)))
    agree = (c > 0) == (mh.mh_odds_ratio > 1)
    print(f"CROSS-CHECK vs MH (k=100, family IGHV3, 55-58): load-null coupling = {c:+.3f} (obs {obs:.1f}, E_null {e:.1f}); "
          f"MH OR = {mh.mh_odds_ratio:.3f} (p {mh.mh_p_value:.3f}) -> directions {'AGREE' if agree else 'DISAGREE'}")
    return {"check": "MH cross-check k=100 HC 55-58 family", "load_null_coupling": c, "mh_or": float(mh.mh_odds_ratio),
            "directions_agree": bool(agree)}


def main():
    t0 = time.time()
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    D = pd.read_parquet(OUT / "donor_stats.parquet")
    D = D[(D.dataset == "oas") & (D.config == "main") & (D.evidence == "all")]
    rows = []
    for chain in ("HC", "LC"):
        # ---- positional: full landscape from the event matrix ----
        df, labels, pidx, Y, Bad, Sh, a_of, L, donor = L23.build_events(chain, pm, scr)
        members = common.scope_members(df, chain)
        omi = {(AMAP[chain][a], AMAP[chain][b]): (a, b) for a, b in PAIRS[chain]}
        land = {sc: pd.read_csv(OUT / f"landscape_{chain}_{sc}.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
                for sc in members}
        for scope, sm in members.items():
            idx = np.flatnonzero(sm)
            for wname in ("clone_pooled", "donor_balanced"):
                w = weights(donor[idx], wname == "donor_balanced")
                Ys = Y[idx]
                Obs = (Ys.T.astype(np.float64) @ sparse.diags(w) @ Ys.astype(np.float64)).toarray()
                En = null_matrix(Ys, w, L[idx])
                lt = land[scope].set_index(["pos_i", "pos_j"])
                for i in range(len(labels)):
                    for j in range(i + 1, len(labels)):
                        pi_, pj_ = labels[i], labels[j]
                        a_b = omi.get((pi_, pj_)) or omi.get((pj_, pi_))
                        s5f = float(lt.loc[(pi_, pj_), f"coupling_{wname}"]) if (pi_, pj_) in lt.index else np.nan
                        rows.append({"dataset": "oas", "chain": chain, "scope": scope, "weighting": wname,
                                     "kind": "positional", "pos_i": pi_, "pos_j": pj_,
                                     "pair": f"{chain}{a_b[0]}-{a_b[1]}" if a_b else "",
                                     "is_omi32_pair": bool(a_b), "focal": bool(a_b and (chain, a_b[0], a_b[1]) in common.FOCAL_PAIRS),
                                     "obs": float(Obs[i, j]), "exp_load_null": float(En[i, j]),
                                     "coupling_load_null": float(np.log((Obs[i, j] + 0.5) / (En[i, j] + 0.5))),
                                     "coupling_s5f": s5f, "n_clones": len(idx)})
        # ---- specific: the 11 pairs on per-pair eligible clones ----
        cols = ["variant", "donor_id", "v_allele", "v_gene", "n_mutations", "consensus_detail", "n_distinct_seqs"]
        for kn in AMAP[chain]:
            cols += [f"{chain}{kn}_cons_mut_aa", f"{chain}{kn}_tier", f"{chain}{kn}_germ_aa"]
        cl = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=cols).to_pandas()
        cl = cl[cl.variant == "primary"].reset_index(drop=True)
        A = S.clone_arrays(cl, chain, "all", "conditional", pm, blk, scr)
        for scope, sm in common.scope_members(cl, chain).items():
            for a, b in PAIRS[chain]:
                m = sm & A[f"ok_spec_{a}"] & A[f"ok_spec_{b}"]
                if m.sum() < 2:
                    continue
                for wname in ("clone_pooled", "donor_balanced"):
                    w = weights(A["donor"][m], wname == "donor_balanced")
                    obs, e = null_pair(A[f"y_spec_{a}"][m], A[f"y_spec_{b}"][m], w, A["L"][m])
                    nm = f"{S.SPEC_NAMES[(chain, a)]}-{S.SPEC_NAMES[(chain, b)]}"
                    rows.append({"dataset": "oas", "chain": chain, "scope": scope, "weighting": wname, "kind": "specific",
                                 "pos_i": AMAP[chain][a], "pos_j": AMAP[chain][b], "pair": nm, "is_omi32_pair": True,
                                 "focal": (chain, a, b) in common.FOCAL_PAIRS, "obs": obs, "exp_load_null": e,
                                 "coupling_load_null": float(np.log((obs + 0.5) / (e + 0.5))),
                                 "coupling_s5f": s5f_from_stats(D, chain, scope, "pair_specific", nm, wname),
                                 "n_clones": int(m.sum())})
        print(f"  {chain} done {time.time() - t0:.0f}s", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "coupling_load_null_v2.tsv", sep="\t", index=False)
    mh = cross_check_mh()
    pd.DataFrame([mh]).to_csv(QCD / "g_mh_crosscheck.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    foc = R[(R.focal) & (R.weighting == "donor_balanced")]
    print("\nLOAD-NULL v2 for the 4 focal pairs (donor_balanced):")
    print(foc[["chain", "scope", "kind", "pair", "obs", "exp_load_null", "coupling_load_null", "coupling_s5f", "n_clones"]].round(3).to_string(index=False))
    o = R[(R.kind == "positional") & R.is_omi32_pair & (R.weighting == "donor_balanced")]
    print("\nall 11 pairs, positional, donor_balanced: load-null coupling by scope")
    print(o.pivot_table(index=["chain", "pair"], columns="scope", values="coupling_load_null").round(3).to_string())
    print(f"\n23g wall {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
