"""
23p_display_tables.py -- tables behind the final display options (Cole 2026-11-13).  BioPhy-Seq env.  Stages (argv): indep | mhpairs | specfrac | residues
 indep    observed doubles / sum over L_bg strata of (n_i n_j / N), strata = deciles of each pair's L_bg (as the MH landscape), for EVERY intrachain pair
          (OAS, per scope), and donor-bootstrap CIs (2000) for the 11 Omi-32 pairs.  -> landscape_obs_over_indep_{HC,LC}_{scope}.tsv, landscape_obs_over_indep_omi32_pairs.tsv
 mhpairs  L_bg-stratified MH log OR with donor-bootstrap CI (1000; clone bootstrap for Cao) for the 11 Omi-32 pairs, positional and specific (joint / pairwise
          populations as in 23g3), Wu / OAS / Cao x scope, on the clones the Ising model uses.  -> coupling_mh_pairs.tsv
 specfrac fraction of SPECIFIC (Omi-32 residue) events whose consensus codon differs from the germline codon by >= 2 / >= 3 nt, per substitution and scope (OAS),
          next to the positional fractions.  -> multihit_specific_fractions.tsv
 residues residue usage v2 with each clone's OWN germline residue (callable clones: conditional mask + allele screen; primary read set) as a joint
          (own germline aa x consensus aa) table, + donor-level counts for OAS.  -> residue_usage_v2.tsv, residue_usage_v2_donor.tsv
"""
import sys
import time
import warnings
import zlib
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

G = seqproc._load_module("g3p", "23g3_ising_lbg.py")
common, S, L23, E1 = G.common, G.S, G.L23, G.E1
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
AMAP, PAIRS, SPEC = S.AMAP, S.PAIRS, S.SPEC_NAMES
FOCAL = set(common.FOCAL_PAIRS)
EV = {}


# ------------------------------------------------------------------ indep
def oi_from_tables(a, ni, nj, N):
    with np.errstate(divide="ignore", invalid="ignore"):
        ex = np.where(N > 0, ni * nj / N, 0).sum()
    return float(a.sum() / ex) if ex > 0 else np.nan


def oi_pair(xi, xj, strata, dcode=None, D=None, B=0, seed=0):
    nb = strata.max() + 1
    def tab(w):
        return (np.bincount(strata, weights=w * xi * xj, minlength=nb), np.bincount(strata, weights=w * xi, minlength=nb),
                np.bincount(strata, weights=w * xj, minlength=nb), np.bincount(strata, weights=w, minlength=nb))
    pt = oi_from_tables(*tab(np.ones(len(xi))))
    if not B:
        return pt, np.nan, np.nan
    key = dcode * nb + strata
    q = np.stack([np.bincount(key, weights=v, minlength=D * nb).reshape(D, nb) for v in (xi * xj, xi, xj, np.ones(len(xi)))])
    rng = np.random.default_rng(seed)
    vals = np.empty(B)
    for r in range(B):
        cnt = np.bincount(rng.integers(0, D, D), minlength=D).astype(float)
        vals[r] = oi_from_tables(*np.tensordot(q, cnt, axes=(1, 0)))
    return pt, float(np.nanpercentile(vals, 2.5)), float(np.nanpercentile(vals, 97.5))


def indep_task(args):
    chain, scope = args
    df, labels, pidx, Y, Bad, Sh_, a_of, L, donor, mem = EV[chain]
    idx = np.flatnonzero(mem[scope])
    n = len(idx)
    Ls = L[idx].astype(np.int64)
    Ysc = Y[idx].tocsc(); Msc = (Y + Bad)[idx].tocsc() if False else ((Y + Bad) > 0).astype(np.int8)[idx].tocsc()
    P = len(labels)
    Lmax = int(Ls.max()) + 1
    cntL = np.bincount(Ls, minlength=Lmax + 1).astype(np.int64)
    colY = [Ysc.indices[Ysc.indptr[p]:Ysc.indptr[p + 1]] for p in range(P)]
    colM = [np.sort(Msc.indices[Msc.indptr[p]:Msc.indptr[p + 1]]) for p in range(P)]
    def inset(rows_, col):
        if not len(col):
            return np.zeros(len(rows_), bool)
        pos = np.searchsorted(col, rows_)
        pos[pos >= len(col)] = len(col) - 1
        return col[pos] == rows_
    out = []
    for i in range(P):
        for j in range(i + 1, P):
            U = np.union1d(colM[i], colM[j])
            mu = inset(U, colM[i]).astype(np.int64) + inset(U, colM[j]).astype(np.int64)
            hist = cntL.copy()
            hist -= np.bincount(Ls[U], minlength=hist.size)
            hist += np.bincount(np.maximum(Ls[U] - mu, 0), minlength=hist.size)
            cdf = np.cumsum(hist) / n
            inner = np.unique(np.searchsorted(cdf, np.linspace(0.1, 0.9, 9), side="left"))
            bv = np.searchsorted(inner, np.arange(hist.size), side="left")
            nb = bv.max() + 1
            N = np.bincount(bv, weights=hist, minlength=nb)
            yi, yj = colY[i], colY[j]
            Li = np.maximum(Ls[yi] - inset(yi, colM[i]) - inset(yi, colM[j]), 0)
            Lj = np.maximum(Ls[yj] - inset(yj, colM[i]) - inset(yj, colM[j]), 0)
            both = np.intersect1d(yi, yj, assume_unique=True)
            Lb = np.maximum(Ls[both] - inset(both, colM[i]) - inset(both, colM[j]), 0)
            ni = np.bincount(bv[Li], minlength=nb).astype(float)
            nj = np.bincount(bv[Lj], minlength=nb).astype(float)
            nij = np.bincount(bv[Lb], minlength=nb).astype(float)
            out.append((labels[i], labels[j], oi_from_tables(nij, ni, nj, N), float(len(both))))
    allp = pd.DataFrame(out, columns=["pos_i", "pos_j", "obs_over_indep", "n_both"])
    allp["n_clones"] = n
    allp.to_csv(OUT / f"landscape_obs_over_indep_{chain}_{scope}.tsv", sep="\t", index=False)
    # CIs for the Omi-32 pairs
    dcode, uniq = pd.factorize(donor[idx])
    D = len(uniq)
    om = []
    for a, b in PAIRS[chain]:
        ia, ib = AMAP[chain][a], AMAP[chain][b]
        xi = np.asarray(Ysc[:, pidx[ia]].todense()).ravel().astype(float)
        xj = np.asarray(Ysc[:, pidx[ib]].todense()).ravel().astype(float)
        mi = np.asarray(Msc[:, pidx[ia]].todense()).ravel()
        mj = np.asarray(Msc[:, pidx[ib]].todense()).ravel()
        st = G.decile_codes(np.maximum(Ls - mi - mj, 0))
        pt, lo, hi = oi_pair(xi, xj, st, dcode, D, 2000, cfg.RANDOM_SEED + zlib.crc32(f"{chain}{scope}{a}{b}".encode()) % 999)
        om.append({"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "focal": (chain, a, b) in FOCAL, "obs_over_indep": pt, "ci_low": lo, "ci_high": hi,
                   "n_both": float(xi @ xj), "n_clones": n})
    return chain, scope, om


def stage_indep():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    for chain in ("HC", "LC"):
        r = L23.build_events(chain, pm, scr)
        EV[chain] = r + (common.scope_members(r[0], chain),)
    tasks = [(c, s) for c in ("HC", "LC") for s in ("broad", "family", "germline")]
    rows = []
    with get_context("fork").Pool(6) as pool:
        for c, s, om in pool.imap_unordered(indep_task, tasks):
            rows += om
            print(f"  {c} {s} done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "landscape_obs_over_indep_omi32_pairs.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print(R[R.focal].round(3).to_string(index=False))


# ------------------------------------------------------------------ mhpairs
def stage_mhpairs():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    G.load_payload(pm, blk, scr)
    rows = []
    for (ds, chain), (A, mem) in G.PAY.items():
        for scope in mem:
            if mem[scope].sum() < 30:
                continue
            for kind in ("positional", "specific"):
                which = "pos" if kind == "positional" else "spec"
                designs = ["pair"] if kind == "positional" else ["joint", "pair"]
                for design in designs:
                    if design == "joint":
                        mj = mem[scope].copy()
                        for kn in G.NODES_SPEC[chain]:
                            mj &= A[f"ok_{which}_{kn}"]
                    for a, b in PAIRS[chain]:
                        if design == "joint":
                            if a not in G.NODES_SPEC[chain] or b not in G.NODES_SPEC[chain]:
                                continue
                            m = mj
                        else:
                            m = mem[scope] & A[f"ok_{which}_{a}"] & A[f"ok_{which}_{b}"]
                        idx = np.flatnonzero(m)
                        if len(idx) < 30:
                            continue
                        xi, xj = A[f"y_{which}_{a}"][idx].astype(float), A[f"y_{which}_{b}"][idx].astype(float)
                        Msum = (A[f"cons_{a}"][idx] != "").astype(int) + (A[f"cons_{b}"][idx] != "").astype(int)
                        Lbg = np.maximum(A["L"][idx] - Msum, 0.0)
                        st = G.decile_codes(Lbg)
                        dcode, uniq = pd.factorize(A["donor"][idx]); D = len(uniq)
                        pt, lo, hi = G.mh_pair(xi, xj, st, dcode, D, 1000, cfg.RANDOM_SEED + zlib.crc32(f"{ds}{chain}{scope}{kind}{design}{a}{b}".encode()) % 999)
                        rows.append({"dataset": ds, "chain": chain, "scope": scope, "kind": kind, "design": design, "pair": f"{a}-{b}", "mh_log_or": pt,
                                     "ci_low": lo, "ci_high": hi, "n_clones": len(idx), "n_donors": D, "n_doubles": float(xi @ xj), "sparse_flag": bool(xi @ xj < 10)})
            print(f"  {ds} {chain} done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "coupling_mh_pairs.tsv", sep="\t", index=False)
    print(len(R))


# ------------------------------------------------------------------ specfrac
def stage_specfrac():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    M = seqproc._load_module("m23p", "23m_multihit_baseline.py")
    HAM, CIDX = M.HAM, M.CIDX
    rows = []
    for chain in ("HC", "LC"):
        df = E1.load("oas", chain, "primary")
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        cols = ["clone_id", "variant"] + [f"{chain}{kn}_{s}" for kn in AMAP[chain] for s in ("germ_codon", "obs_codon")]
        ex = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=cols).to_pandas()
        ex = ex[ex.variant == "primary"].set_index("clone_id").reindex(df.clone_id)
        mem = common.scope_members(df, chain)
        for kn in AMAP[chain]:
            g = ex[f"{chain}{kn}_germ_codon"].fillna("").to_numpy(); o = ex[f"{chain}{kn}_obs_codon"].fillna("").to_numpy()
            k = np.array([HAM[CIDX[x], CIDX[y]] if (x in CIDX and y in CIDX) else -1 for x, y in zip(g, o)])
            tgt = common.TARGET[(chain, kn)]
            sets = {"positional": A[f"y_pos_{kn}"] > 0}
            if SPEC[(chain, kn)] == "I51Y":
                sets["specific"] = (A[f"cons_{kn}"] == tgt) & A[f"ok_pos_{kn}"] & (A[f"germ_{kn}"] == "I")
            else:
                sets["specific"] = A[f"y_spec_{kn}"] > 0
            for sc, m in mem.items():
                for kind, ev in sets.items():
                    sel = ev & m & (k >= 0)
                    n = int(sel.sum())
                    if not n:
                        continue
                    kk = k[sel]
                    rows.append({"chain": chain, "position": f"{chain}{kn}", "substitution": SPEC[(chain, kn)], "scope": sc, "event_class": kind, "n_events": n,
                                 "n_donors": int(pd.Series(A["donor"][sel]).nunique()), "frac_1nt": float((kk == 1).mean()), "frac_ge2nt": float((kk >= 2).mean()),
                                 "frac_ge3nt": float((kk >= 3).mean()), "frac_2nt": float((kk == 2).mean()), "frac_3nt": float((kk == 3).mean())})
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "multihit_specific_fractions.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print(R[R.event_class == "specific"].round(3).to_string(index=False))


# ------------------------------------------------------------------ residues
def stage_residues():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    rows, drows = [], []
    for ds in ("oas", "wu", "cao"):
        for chain in ("HC", "LC"):
            df = E1.load(ds, chain, "primary")
            if df.empty:
                continue
            A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
            mem = common.scope_members(df, chain)
            for kn, ip in AMAP[chain].items():
                tgt = common.TARGET[(chain, kn)]
                germ, cons, ok = A[f"germ_{kn}"], A[f"cons_{kn}"], A[f"ok_pos_{kn}"]
                obs = np.where(cons != "", cons, germ)
                for sc, m in mem.items():
                    sel = m & ok & (germ != "") & (obs != "")
                    d = pd.DataFrame({"germ": germ[sel], "aa": obs[sel], "donor": A["donor"][sel]})
                    tot = len(d)
                    for (gg, aa), g in d.groupby(["germ", "aa"]):
                        rows.append({"dataset": ds, "chain": chain, "scope": sc, "kabat_name": kn, "imgt_pos": ip, "own_germline_aa": gg, "aa": aa,
                                     "mutated": bool(gg != aa), "n_clones": len(g), "n_donors": int(g.donor.nunique()), "n_clones_total": tot,
                                     "is_omi32_residue": aa == tgt})
                    if ds == "oas":
                        d["mut"] = d.germ != d.aa
                        d["omi"] = d.mut & (d.aa == tgt)
                        gg = d.groupby("donor").agg(n_total=("mut", "size"), n_mutated=("mut", "sum"), n_omi32=("omi", "sum")).reset_index()
                        gg.insert(0, "dataset", ds); gg.insert(1, "chain", chain); gg.insert(2, "scope", sc); gg.insert(3, "kabat_name", kn)
                        drows.append(gg)
            print(f"  {ds} {chain} done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "residue_usage_v2.tsv", sep="\t", index=False)
    pd.concat(drows).to_csv(OUT / "residue_usage_v2_donor.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    t = R[R.scope == "germline"].groupby(["dataset", "chain", "kabat_name"]).apply(lambda g: pd.Series({"pct_mutated": g[g.mutated].n_clones.sum() / g.n_clones.sum() * 100,
                                                                                                     "omi_share_among_mutated": g[g.mutated & g.is_omi32_residue].n_clones.sum() / max(g[g.mutated].n_clones.sum(), 1) * 100}))
    print(t.round(1).to_string())


def stage_silent():
    """2g with two metrics: MH log OR and log(obs / indep), L_bg deciles, donor-bootstrap CIs, paired replacement - silent difference."""
    K = seqproc._load_module("k23p", "23k_silent_control.py")
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    rows = []
    for chain in ("HC", "LC"):
        df = E1.load("oas", chain, "primary")
        sc_ = pd.read_parquet(OUT / f"silent_calls_{chain}.parquet").drop(columns=["donor_id", "n_distinct_seqs"]).set_index("clone_id")
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        mem = common.scope_members(df, chain)
        j = df[["clone_id"]].join(sc_, on="clone_id")
        for scope in ("germline", "family"):
            for a, b in K.PAIRS[chain]:
                idx = np.flatnonzero(mem[scope] & A[f"ok_pos_{a}"] & A[f"ok_pos_{b}"])
                Msum = (A[f"cons_{a}"][idx] != "").astype(int) + (A[f"cons_{b}"][idx] != "").astype(int)
                st = G.decile_codes(np.maximum(A["L"][idx] - Msum, 0.0))
                dcode, uniq = pd.factorize(A["donor"][idx]); D = len(uniq)
                nb = st.max() + 1
                xr = (A[f"y_pos_{a}"][idx], A[f"y_pos_{b}"][idx])
                xs = tuple(((j[f"silent_{k}"].fillna(0).to_numpy()[idx] > 0) & (A[f"y_pos_{k}"][idx] == 0)).astype(float) for k in (a, b))
                key = dcode * nb + st
                def tabs(xi, xj):
                    return np.stack([np.bincount(key, weights=v, minlength=D * nb).reshape(D, nb) for v in (xi * xj, xi, xj, np.ones(len(xi)))])
                q = {"replacement": tabs(*xr), "silent": tabs(*xs)}
                def val(qq, cnt, metric):
                    aa, ni, nj, N = np.tensordot(qq, cnt, axes=(1, 0))
                    if metric == "mh_log_or":
                        return G.mh_log_or(aa, ni - aa, nj - aa, N - ni - nj + aa)
                    return float(np.log(oi_from_tables(aa, ni, nj, N)))
                rng = np.random.default_rng(cfg.RANDOM_SEED + 77)
                B = 1000
                cnts = [np.bincount(rng.integers(0, D, D), minlength=D).astype(float) for _ in range(B)]
                for metric in ("mh_log_or", "log_obs_over_indep"):
                    pts = {c: val(q[c], np.ones(D), metric) for c in q}
                    bs = {c: np.array([val(q[c], cn, metric) for cn in cnts]) for c in q}
                    for c in q:
                        rows.append({"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "class": c, "metric": metric, "value": pts[c],
                                     "ci_low": float(np.nanpercentile(bs[c], 2.5)), "ci_high": float(np.nanpercentile(bs[c], 97.5)),
                                     "n_doubles": float((xr if c == "replacement" else xs)[0] @ (xr if c == "replacement" else xs)[1])})
                    dd = bs["replacement"] - bs["silent"]
                    rows.append({"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "class": "replacement_minus_silent", "metric": metric,
                                 "value": pts["replacement"] - pts["silent"], "ci_low": float(np.nanpercentile(dd, 2.5)), "ci_high": float(np.nanpercentile(dd, 97.5)),
                                 "n_doubles": float(xs[0] @ xs[1])})
            print(f"  {chain} {scope} done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "silent_control_v2.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    t0 = time.time()
    {"indep": stage_indep, "mhpairs": stage_mhpairs, "specfrac": stage_specfrac, "residues": stage_residues, "silent": stage_silent}[sys.argv[1]]()
    print(f"23p {sys.argv[1]} wall {time.time() - t0:.0f}s")
