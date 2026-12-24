"""
23e1b_landscape.py -- SPEC_23 23e 'Landscape' (BioPhy-Seq env: dense matmul; numpy 2 envs hang in BLAS here).

Coupling log((obs+0.5)/(exp+0.5)) for ALL intrachain IMGT position pairs in the V window, per scope
(germline / family / broad), clone level, PRIMARY read set, conditional mask, evidence = all.
  obs_ij = sum_c w_c y_ci y_cj        y = consensus substitution at the position (sparse)
  exp_ij = sum_c w_c t_ci t_cj        t = 1-(1-share[allele,pos])^L (08.s5f_thinned_prob form, IMGT-keyed)
A clone is dropped from a position (y and t -> 0) when its call there is conditionally masked or screen-flagged
(same eligibility as the focal estimates), so obs and exp see the same clones.
Weights: clone_pooled w = 1; donor_balanced w = 1/n_clones(donor, scope). (GLMM is for the 11 Omi-32 pairs only,
23e2; a GLMM per landscape pair is not run.)  Pair positions are the allele-independent IMGT labels.
Outputs: result/full_depth/landscape_{HC,LC}_{scope}.tsv, landscape_omi32_percentiles.tsv
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
AMAP, PAIRS = common.AMAP, common.PAIRS
KAB = {("HC", "31"): "36"}
WIN_LO = {"HC": 36, "LC": 24}


def build_events(chain, pm, screen):
    """clone table (primary), IMGT position index, share matrix S, event matrices Y (kept) / Bad (masked or
    screen-flagged), allele index, load and donor arrays. Shared with 23g."""
    t0 = time.time()
    df = pq.read_table(OUT / f"oas_clones_{chain}.parquet",
                       columns=["variant", "donor_id", "v_allele", "v_gene", "n_mutations", "consensus_mutations"]).to_pandas()
    df = df[df.variant == "primary"].reset_index(drop=True)
    G = common.germline_imgt()
    cut = cfg.IMGT_POS_CUTOFF[chain]
    labels = sorted({l for (c, a), g in G.items() if c == chain for l in g["labels"]
                     if l is not None and WIN_LO[chain] <= common.imgt_int(l) < cut}, key=lambda x: (common.imgt_int(x), x))
    pidx = {l: i for i, l in enumerate(labels)}
    P = len(labels)
    sh = pd.read_csv(OUT / "s5f_imgt_position.tsv", sep="\t", dtype={"imgt_pos": str},
                     usecols=["germline_allele", "chain", "imgt_pos", "p_pos_replacement_share"])
    sh = sh[sh.chain == chain]
    alleles = sorted(df.v_allele.unique())
    aidx = {a: i for i, a in enumerate(alleles)}
    S = np.full((len(alleles), P), np.nan, dtype=np.float32)
    for r in sh[sh.germline_allele.isin(aidx) & sh.imgt_pos.isin(pidx)].itertuples():
        S[aidx[r.germline_allele], pidx[r.imgt_pos]] = r.p_pos_replacement_share
    a_of = df.v_allele.map(aidx).to_numpy()
    L = df.n_mutations.to_numpy(dtype=np.float32)
    donor = df.donor_id.to_numpy()
    tok = df.consensus_mutations.str.split(",").explode()
    tok = tok[tok.notna() & (tok != "")]
    ci = tok.index.to_numpy()
    tks = tok.to_numpy()
    pos = np.array([t[1:-1] for t in tks])
    aa = np.array([t[-1] for t in tks])
    keep_pos = np.array([p in pidx for p in pos])
    ci, pos, aa = ci[keep_pos], pos[keep_pos], aa[keep_pos]
    al = df.v_allele.to_numpy()[ci]
    dn = donor[ci]
    bad = np.array([(a_ in pm.get((chain, al_, p_), {})) or ((d_, al_, p_, a_) in screen)
                    for a_, al_, p_, d_ in zip(aa, al, pos, dn)])
    pj = np.array([pidx[p] for p in pos])
    n = len(df)
    Y = sparse.csr_matrix((np.ones((~bad).sum(), dtype=np.float32), (ci[~bad], pj[~bad])), shape=(n, P))
    Bad = sparse.csr_matrix((np.ones(bad.sum(), dtype=np.float32), (ci[bad], pj[bad])), shape=(n, P))
    print(f"  {chain}: {n:,} clones, {P} positions, {len(ci):,} events ({int(bad.sum()):,} masked/screened) {time.time() - t0:.0f}s", flush=True)
    return df, labels, pidx, Y, Bad, S, a_of, L, donor


def run_chain(chain, pm, screen):
    df, labels, pidx, Y, Bad, S, a_of, L, donor = build_events(chain, pm, screen)
    P = len(labels)
    scopes = common.scope_members(df, chain)
    out = {}
    for scope, sm in scopes.items():
        idx = np.flatnonzero(sm)
        d = pd.Series(donor[idx])
        nd = d.map(d.value_counts()).to_numpy(dtype=np.float32)
        res = {}
        for wname, w in (("clone_pooled", np.ones(len(idx), np.float32)), ("donor_balanced", 1.0 / nd)):
            Ys = Y[idx]
            Obs = (Ys.T @ sparse.diags(w) @ Ys).toarray()
            Exp = np.zeros((P, P), dtype=np.float64)
            for s in range(0, len(idx), 100000):
                sl = idx[s:s + 100000]
                ws = w[s:s + 100000]
                Sa = S[a_of[sl]]
                T = 1 - (1 - np.nan_to_num(Sa)) ** L[sl][:, None]
                ok = (~np.isnan(Sa)) & (Bad[sl].toarray() == 0)
                T = (T * ok).astype(np.float32)
                Exp += (T * ws[:, None]).T @ T
            res[wname] = (Obs, Exp)
        out[scope] = res
        rows = []
        for i in range(P):
            for j in range(i + 1, P):
                r = {"pos_i": labels[i], "pos_j": labels[j]}
                for wname, (Obs, Exp) in res.items():
                    r[f"obs_{wname}"] = float(Obs[i, j])
                    r[f"exp_{wname}"] = float(Exp[i, j])
                    r[f"coupling_{wname}"] = float(np.log((Obs[i, j] + 0.5) / (Exp[i, j] + 0.5)))
                rows.append(r)
        T_ = pd.DataFrame(rows)
        T_["n_clones"] = len(idx)
        T_.to_csv(OUT / f"landscape_{chain}_{scope}.tsv", sep="\t", index=False)
        print(f"    {chain} {scope}: {len(idx):,} clones, {len(T_)} pairs", flush=True)
    return out, labels


def main():
    t0 = time.time()
    pm = common.partner_residue_map()
    screen = common.load_screen_flags()
    prow = []
    for chain in ("HC", "LC"):
        res, labels = run_chain(chain, pm, screen)
        for scope in res:
            T_ = pd.read_csv(OUT / f"landscape_{chain}_{scope}.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
            for wname in ("clone_pooled", "donor_balanced"):
                col = f"coupling_{wname}"
                # pairs with some information (obs+exp > 0) form the background
                bg = T_[(T_[f"obs_{wname}"] + T_[f"exp_{wname}"]) > 0][col].to_numpy()
                for a, b in PAIRS[chain]:
                    ia, ib = AMAP[chain][a], AMAP[chain][b]
                    r = T_[((T_.pos_i == ia) & (T_.pos_j == ib)) | ((T_.pos_i == ib) & (T_.pos_j == ia))]
                    if r.empty:
                        continue
                    v = float(r[col].iloc[0])
                    prow.append({"chain": chain, "scope": scope, "weighting": wname, "pair": f"{chain}{a}-{b}",
                                 "focal": (chain, a, b) in common.FOCAL_PAIRS, "imgt_pair": f"{ia}-{ib}",
                                 "coupling": v, "percentile_in_landscape": float((bg <= v).mean() * 100),
                                 "n_background_pairs": len(bg)})
    Pp = pd.DataFrame(prow)
    Pp.to_csv(OUT / "landscape_omi32_percentiles.tsv", sep="\t", index=False)
    print(Pp[Pp.weighting == "donor_balanced"].round(3).to_string(index=False))
    print(f"\nlandscape wall {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
