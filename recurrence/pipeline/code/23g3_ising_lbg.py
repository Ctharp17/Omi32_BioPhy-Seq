"""
23g3_ising_lbg.py -- SPEC_23 coupling with BACKGROUND LOAD (Cole 2026-11-12 sign-off).  BioPhy-Seq env.
Supersedes 23g2 (its outputs are kept as *_v2).  23g2 used the TOTAL n_mutations (which contains the outcome sites) for the
S5F offset, the 06d load covariate and the MH strata; conditioning on a total that contains the outcomes distorts the
coupling.  Here everywhere:
  L_bg = n_mutations - (clone's consensus mutations at the model's site set S)
         S = all sites of the multivariate model; the two sites of a pair for pair models and the MH landscape.
  S5F offset for site i, clone c:  logit( 1 - (1 - r_ic)^(L_bg,c + 1) ),
         r_ic = share_ic / (1 - sum_{j in S} share_jc)   (positional share; specific uses the substitution probability E_ic
         in the numerator), i.e. the targeting share renormalised onto the window with the model's sites removed.
         "+1": given L_bg background draws the number of draws landing on S is negative-binomial with mean (L_bg+1) s/(1-s)
         (flat prior on the total); with the bare L_bg a clone that carries only a site mutation (L_bg = 0) would have
         offset logit(0) = -inf.  Stated in SUMMARY_23.
  Load covariate  Lz = standardised L_bg.   MH strata = deciles of L_bg (per pair).
Model, bootstrap and Firth rules are unchanged from 23g2 (node-wise pseudo-likelihood Ising, donor-bootstrap CIs, B=200 for
cells > 100k clones).  Specific HC multivariate = sites 31/55/58/84 (51 excluded: I51Y is never single-step accessible);
the pairwise specific design is kept as a sensitivity.
Importable (functions used by 23g3v_validation.py); `python 23g3_ising_lbg.py` runs the full rerun.
Outputs (same names as 23g2, which are now *_v2): result/full_depth/coupling_ising.tsv, landscape_mh_*.tsv,
interaction_ratio_crosscheck.tsv; qc/full_depth/coupling_ising_agreement.tsv
"""
import sys
import time
import warnings
import zlib
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

S = seqproc._load_module("s23", "23_stats.py")
E1 = seqproc._load_module("e1", "23e1_donor_stats.py")
L23 = seqproc._load_module("l23", "23e1b_landscape.py")
common = S.common
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
AMAP, PAIRS, SPEC_NAMES = S.AMAP, S.PAIRS, S.SPEC_NAMES
NODES_POS = {"HC": ["31", "51", "55", "58", "84"], "LC": ["28", "32"]}
NODES_SPEC = {"HC": ["31", "55", "58", "84"], "LC": ["28", "32"]}
BOOT_BIG, BOOT_SMALL, BIG_N = 200, 1000, 100_000
MIN_DOUBLES = 10
PAY = {}


# ------------------------------------------------------------------ model pieces
def logit(t):
    t = np.clip(t, 1e-9, 1 - 1e-9)
    return np.log(t / (1 - t))


def irls(X, y, off, w, firth=False, beta0=None, iters=40):
    k = X.shape[1]
    beta = np.zeros(k) if beta0 is None else beta0.copy()
    for _ in range(iters):
        eta = off + X @ beta
        p = 1.0 / (1.0 + np.exp(-np.clip(eta, -30, 30)))
        W = w * p * (1 - p)
        H = (X * W[:, None]).T @ X + 1e-8 * np.eye(k)
        if firth:
            inv = np.linalg.inv(H)
            h = W * np.einsum("ij,jk,ik->i", X, inv, X)
            sc = X.T @ (w * (y - p) + h * (0.5 - p))
        else:
            sc = X.T @ (w * (y - p))
        step = np.clip(np.linalg.solve(H, sc), -3, 3)
        beta = beta + step
        if np.abs(step).max() < 1e-7:
            break
    return beta


def fit_set(Y, OFF, Z, w, firth, beta0=None):
    """Node-wise pseudo-likelihood.  Z (n,q) = covariates shared by all nodes (e.g. Lz, or decile dummies) -- NO intercept
    column (added here).  OFF (n,k) or None.  Returns (J_sym, J_raw, betas); the J coefficients follow [1, Z, others]."""
    n, k = Y.shape
    Z = Z.reshape(n, -1) if Z.size else np.zeros((n, 0))
    q = Z.shape[1]
    J = np.zeros((k, k))
    betas = []
    for i in range(k):
        others = [j for j in range(k) if j != i]
        X = np.column_stack([np.ones(n), Z, Y[:, others]])
        off = OFF[:, i] if OFF is not None else np.zeros(n)
        b = irls(X, Y[:, i], off, w, firth, None if beta0 is None else beta0[i])
        betas.append(b)
        for qq, j in enumerate(others):
            J[i, j] = b[1 + q + qq]
    return (J + J.T) / 2, J, betas


def boot_J(Y, OFF, Z, dcode, D, firth, betas, B, seed):
    rng = np.random.default_rng(seed)
    k = Y.shape[1]
    out = np.full((B, k, k), np.nan)
    for r in range(B):
        cnt = np.bincount(rng.integers(0, D, D), minlength=D).astype(float)
        w = cnt[dcode]
        m = w > 0
        try:
            out[r] = fit_set(Y[m], OFF[m] if OFF is not None else None, Z[m], w[m], firth, betas)[0]
        except Exception:
            pass
    return out


def std(x):
    return (x - x.mean()) / (x.std() + 1e-9)


def offsets_bg(share, Lbg, E=None):
    """share (n,k) positional shares of the model sites; E (n,k) substitution probabilities (specific) or None.
    Returns T (n,k) = 1-(1-r)^(Lbg+1), r = (E or share)/(1 - sum share)."""
    den = np.clip(1.0 - share.sum(1, keepdims=True), 1e-6, None)
    r = np.clip((share if E is None else E) / den, 0, 0.999999)
    return 1.0 - (1.0 - r) ** (Lbg[:, None] + 1.0)


def offsets_const(share, E=None):
    """per-allele site-targeting constant (no load term): r = (E or share)/(1 - sum share)."""
    den = np.clip(1.0 - share.sum(1, keepdims=True), 1e-6, None)
    return np.clip((share if E is None else E) / den, 1e-9, 0.999999)


def decile_codes(v, nbin=10):
    """integer decile stratum codes for a discrete load v (ties merged)."""
    edges = np.unique(np.quantile(v, np.linspace(0, 1, nbin + 1)))
    return np.searchsorted(edges[1:-1], v, side="right") if len(edges) > 2 else np.zeros(len(v), int)


def strata_dummies(code):
    u = np.unique(code)
    return (code[:, None] == u[None, 1:]).astype(np.float64)


def mh_log_or(a, b, c, d):
    """a,b,c,d (nb,) stratum cell counts -> MH log OR with the 0.5 offset used throughout."""
    N = a + b + c + d
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.where(N > 0, a * d / N, 0).sum()
        Sx = np.where(N > 0, b * c / N, 0).sum()
    return float(np.log((R + 0.5) / (Sx + 0.5)))


def mh_pair(xi, xj, strata, dcode=None, D=None, B=0, seed=0):
    """MH log OR for two binary vectors under integer strata; donor-bootstrap CI if dcode given and B>0."""
    nb = strata.max() + 1
    def tab(w):
        a = np.bincount(strata, weights=w * xi * xj, minlength=nb)
        ni = np.bincount(strata, weights=w * xi, minlength=nb)
        nj = np.bincount(strata, weights=w * xj, minlength=nb)
        N = np.bincount(strata, weights=w, minlength=nb)
        return a, ni - a, nj - a, N - ni - nj + a
    pt = mh_log_or(*tab(np.ones(len(xi))))
    if not B:
        return pt, np.nan, np.nan
    # per-donor x stratum tables -> cheap resampling
    key = dcode * nb + strata
    q = []
    for v in (xi * xj, xi, xj, np.ones(len(xi))):
        q.append(np.bincount(key, weights=v, minlength=D * nb).reshape(D, nb))
    q = np.stack(q)                                           # 4 x D x nb
    rng = np.random.default_rng(seed)
    vals = np.empty(B)
    for r in range(B):
        cnt = np.bincount(rng.integers(0, D, D), minlength=D).astype(float)
        a, ni, nj, N = np.tensordot(q, cnt, axes=(1, 0))
        vals[r] = mh_log_or(a, ni - a, nj - a, N - ni - nj + a)
    return pt, float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


# ------------------------------------------------------------------ clone-level design
def build_design(A, mem_mask, nl, which, mode="bg"):
    """Rows (clones eligible at all of nl in this scope) and the model inputs.
    mode 'bg'  : L_bg offsets / covariate (this script).
    Returns dict(Y, Lbg, Share, E, T, OFF, Lz, donor, idx)."""
    m = mem_mask.copy()
    for kn in nl:
        m &= A[f"ok_{which}_{kn}"]
    idx = np.flatnonzero(m)
    Y = np.column_stack([A[f"y_{which}_{kn}"][idx] for kn in nl]).astype(np.float64)
    Msum = np.column_stack([(A[f"cons_{kn}"][idx] != "") for kn in nl]).sum(1)
    Lbg = np.maximum(A["L"][idx] - Msum, 0.0)
    Sh = np.column_stack([A[f"sh_{kn}"][idx] for kn in nl])
    E = np.column_stack([A[f"E_exact_{kn}"][idx] for kn in nl]) if which == "spec" else None
    T = offsets_bg(Sh, Lbg, E)
    return {"Y": Y, "Lbg": Lbg, "Sh": Sh, "E": E, "T": T, "OFF": logit(T), "Lz": std(Lbg),
            "donor": A["donor"][idx], "idx": idx}


def interaction_rows(Y, T):
    n, k = Y.shape
    O1, E1_ = Y.sum(0), T.sum(0)
    rows = {}
    for i in range(k):
        for j in range(i + 1, k):
            Oij, Eij = float((Y[:, i] * Y[:, j]).sum()), float((T[:, i] * T[:, j]).sum())
            ir = np.log(((Oij + .5) * (E1_[i] + .5) * (E1_[j] + .5)) / ((Eij + .5) * (O1[i] + .5) * (O1[j] + .5)))
            ao, bo, co, do = Oij, O1[i] - Oij, O1[j] - Oij, n - O1[i] - O1[j] + Oij
            ae, be, ce, de = Eij, E1_[i] - Eij, E1_[j] - Eij, n - E1_[i] - E1_[j] + Eij
            orr = np.log(((ao + .5) * (do + .5) / ((bo + .5) * (co + .5))) / ((ae + .5) * (de + .5) / ((be + .5) * (ce + .5))))
            rows[(i, j)] = (float(ir), float(orr), Oij, Eij)
    return rows


def run_cell(task):
    ds, chain, scope, kind, design = task
    t0 = time.time()
    A, mem = PAY[(ds, chain)]
    which = "pos" if kind == "positional" else "spec"
    blocks = []
    if design == "multivariate":
        blocks.append((NODES_POS[chain] if kind == "positional" else NODES_SPEC[chain]))
    else:
        blocks += [[a, b] for a, b in PAIRS[chain]]
    rows, irows = [], []
    for nl in blocks:
        d = build_design(A, mem[scope], nl, which)
        n, k = len(d["idx"]), len(nl)
        if n < 30:
            continue
        Y, OFF, T, Lz = d["Y"], d["OFF"], d["T"], d["Lz"]
        dcode, uniq = pd.factorize(d["donor"])
        D = len(uniq)
        npair = {(i, j): float((Y[:, i] * Y[:, j]).sum()) for i in range(k) for j in range(i + 1, k)}
        firth = min(npair.values()) < MIN_DOUBLES
        w1 = np.ones(n)
        res = {}
        for model, off in (("offset", OFF), ("nooffset", None)):
            Js, Jr, betas = fit_set(Y, off, Lz, w1, firth)
            B = BOOT_BIG if n > BIG_N else BOOT_SMALL
            if model == "nooffset" and n > BIG_N:
                bs = None
            else:
                bs = boot_J(Y, off, Lz, dcode, D, firth, betas, B,
                            cfg.RANDOM_SEED + zlib.crc32(f"{ds}|{chain}|{scope}|{kind}|{design}|{model}|{'-'.join(nl)}".encode()) % 9999)
            res[model] = (Js, Jr, bs)
        ir = interaction_rows(Y, T)
        for i in range(k):
            for j in range(i + 1, k):
                for model in ("offset", "nooffset"):
                    Js, Jr, bs = res[model]
                    lo = hi = np.nan
                    nb = 0
                    if bs is not None:
                        v = bs[:, i, j]
                        v = v[np.isfinite(v)]
                        nb = len(v)
                        if nb >= 20:
                            lo, hi = np.percentile(v, [2.5, 97.5])
                    rows.append({"dataset": ds, "chain": chain, "scope": scope, "kind": kind, "design": design,
                                 "model": model, "pair": f"{nl[i]}-{nl[j]}", "J": Js[i, j], "ci_low": lo, "ci_high": hi,
                                 "n_boot": nb, "J_asym_abs": abs(Jr[i, j] - Jr[j, i]), "n_clones": n, "n_donors": D,
                                 "n_doubles": npair[(i, j)], "n_single_i": float(Y[:, i].sum()), "n_single_j": float(Y[:, j].sum()),
                                 "firth": firth, "sparse_flag": bool(npair[(i, j)] < MIN_DOUBLES),
                                 "load": "L_bg", "n_Lbg0_with_event": int(((d["Lbg"] == 0) & (Y.sum(1) > 0)).sum())})
                irows.append({"dataset": ds, "chain": chain, "scope": scope, "kind": kind, "design": design,
                              "pair": f"{nl[i]}-{nl[j]}", "interaction_ratio_log": ir[(i, j)][0],
                              "interaction_ratio_odds_log": ir[(i, j)][1], "O_ij": ir[(i, j)][2], "E_ij": ir[(i, j)][3],
                              "J_offset": res["offset"][0][i, j], "J_nooffset": res["nooffset"][0][i, j],
                              "n_doubles": npair[(i, j)]})
    return rows, irows, task, time.time() - t0


# ------------------------------------------------------------------ landscape (per-pair L_bg strata)
def landscape(chain, pm, scr, rng):
    df, labels, pidx, Y, Bad, Sh_, a_of, L, donor = L23.build_events(chain, pm, scr)
    mem = common.scope_members(df, chain)
    omi = {(AMAP[chain][a], AMAP[chain][b]): (a, b) for a, b in PAIRS[chain]}
    P = len(labels)
    Mall = ((Y + Bad) > 0).astype(np.int8).tocsr()           # any consensus mutation at the position (masked included)
    orows = []
    for scope, sm in mem.items():
        idx = np.flatnonzero(sm)
        n = len(idx)
        Ls = L[idx].astype(np.int64)
        Ysc = Y[idx].tocsc()
        Msc = Mall[idx].tocsc()
        Lmax = int(Ls.max()) + 1
        cntL = np.bincount(Ls, minlength=Lmax + 1).astype(np.int64)
        colY = [Ysc.indices[Ysc.indptr[p]:Ysc.indptr[p + 1]] for p in range(P)]
        colM = [Msc.indices[Msc.indptr[p]:Msc.indptr[p + 1]] for p in range(P)]
        def inset(rows_, col):
            pos = np.searchsorted(col, rows_)
            pos[pos >= len(col)] = max(len(col) - 1, 0)
            return (col[pos] == rows_) if len(col) else np.zeros(len(rows_), bool)
        sortedM = [np.sort(c) for c in colM]
        allp_rows = []
        iu = [(i, j) for i in range(P) for j in range(i + 1, P)]
        for i, j in iu:
            U = np.union1d(colM[i], colM[j])
            mu = inset(U, sortedM[i]).astype(np.int64) + inset(U, sortedM[j]).astype(np.int64)
            hist = cntL.copy()
            hist -= np.bincount(Ls[U], minlength=hist.size)
            hist += np.bincount(np.maximum(Ls[U] - mu, 0), minlength=hist.size)
            cdf = np.cumsum(hist) / n
            inner = np.unique(np.searchsorted(cdf, np.linspace(0.1, 0.9, 9), side="left"))
            bv = np.searchsorted(inner, np.arange(hist.size), side="left")
            nb = bv.max() + 1
            N = np.bincount(bv, weights=hist, minlength=nb)
            yi, yj = colY[i], colY[j]
            Li = np.maximum(Ls[yi] - inset(yi, sortedM[i]) - inset(yi, sortedM[j]), 0)
            Lj = np.maximum(Ls[yj] - inset(yj, sortedM[i]) - inset(yj, sortedM[j]), 0)
            both = np.intersect1d(yi, yj, assume_unique=True)
            Lb = np.maximum(Ls[both] - inset(both, sortedM[i]) - inset(both, sortedM[j]), 0)
            ni = np.bincount(bv[Li], minlength=nb).astype(float)
            nj = np.bincount(bv[Lj], minlength=nb).astype(float)
            nij = np.bincount(bv[Lb], minlength=nb).astype(float)
            allp_rows.append((labels[i], labels[j], mh_log_or(nij, ni - nij, nj - nij, N - ni - nj + nij), float(len(both))))
        allp = pd.DataFrame(allp_rows, columns=["pos_i", "pos_j", "mh_log_or", "n_both"])
        allp["n_clones"] = n
        allp.to_csv(OUT / f"landscape_mh_{chain}_{scope}.tsv", sep="\t", index=False)
        ok = allp.n_both >= 1
        sub = allp.set_index(["pos_i", "pos_j"])
        dcode, uniq = pd.factorize(donor[idx])
        D = len(uniq)
        for (ia, ib), (a, b) in omi.items():
            xi = np.asarray(Ysc[:, pidx[ia]].todense()).ravel().astype(float)
            xj = np.asarray(Ysc[:, pidx[ib]].todense()).ravel().astype(float)
            mi = np.asarray(Msc[:, pidx[ia]].todense()).ravel()
            mj = np.asarray(Msc[:, pidx[ib]].todense()).ravel()
            Lbg = np.maximum(Ls - mi - mj, 0)
            st = decile_codes(Lbg)
            pt, lo, hi = mh_pair(xi, xj, st, dcode, D, 2000, cfg.RANDOM_SEED + zlib.crc32(f"{chain}{scope}{ia}{ib}".encode()) % 9999)
            ptl = float(sub.loc[(ia, ib), "mh_log_or"]) if (ia, ib) in sub.index else float(sub.loc[(ib, ia), "mh_log_or"])
            pct = float((allp.mh_log_or[ok] < ptl).mean() * 100)
            orows.append({"dataset": "oas", "chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "pos_i": ia, "pos_j": ib,
                          "focal": (chain, a, b) in common.FOCAL_PAIRS, "mh_log_or": ptl, "mh_log_or_decile_check": pt,
                          "ci_low": lo, "ci_high": hi, "n_boot": 2000, "n_clones": n, "n_both": float(xi @ xj),
                          "percentile_among_all_pairs": pct, "n_pairs_in_landscape": int(ok.sum()), "load": "L_bg_pair"})
        print(f"    landscape {chain} {scope}: {n:,} clones, {len(allp)} pairs", flush=True)
    return orows


# ------------------------------------------------------------------ main
def load_payload(pm, blk, scr):
    share, _ = S.s5f_tables()
    for ds in ("oas", "wu", "cao"):
        for chain in ("HC", "LC"):
            df = E1.load(ds, chain, "primary")
            if df.empty:
                continue
            A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
            al = df["v_allele"].to_numpy()
            for kn, ip in AMAP[chain].items():
                A[f"sh_{kn}"] = np.nan_to_num(np.array([share.get((a, chain, ip), np.nan) for a in al]))
            PAY[(ds, chain)] = (A, common.scope_members(df, chain))
            print(f"  loaded {ds} {chain}: {len(df):,} clones", flush=True)


def main():
    t0 = time.time()
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    if "landscape" in sys.argv:
        rng = np.random.default_rng(cfg.RANDOM_SEED + 11)
        orows = []
        for chain in ("HC", "LC"):
            orows += landscape(chain, pm, scr, rng)
        pd.DataFrame(orows).to_csv(OUT / "landscape_mh_omi32_pairs.tsv", sep="\t", index=False)
        print(f"landscape only done {time.time() - t0:.0f}s"); return
    load_payload(pm, blk, scr)
    tasks = []
    for (ds, chain), (A, mem) in PAY.items():
        for scope in mem:
            if mem[scope].sum() < 30:
                continue
            for kind, design in (("positional", "multivariate"), ("specific", "multivariate"), ("specific", "pair")):
                tasks.append((ds, chain, scope, kind, design))
    if "smoke" in sys.argv:
        tasks = [t for t in tasks if t[0] == "oas" and t[2] == "germline"]
    size = {t: int(PAY[(t[0], t[1])][1][t[2]].sum()) for t in tasks}
    tasks.sort(key=lambda t: -size[t])
    print(f"{len(tasks)} cells; workers {cfg.N_WORKERS}", flush=True)
    rows, irows = [], []
    with get_context("fork").Pool(cfg.N_WORKERS) as pool:
        for r, ir, task, secs in pool.imap_unordered(run_cell, tasks):
            rows += r
            irows += ir
            print(f"  cell {task} {secs:.0f}s ({len(r)} rows)", flush=True)
    J = pd.DataFrame(rows)
    I = pd.DataFrame(irows)
    if "smoke" in sys.argv:
        pd.set_option("display.width", 250, "display.max_columns", 30)
        print(J[J.kind == "positional"].round(3).to_string()); return
    J.to_csv(OUT / "coupling_ising.tsv", sep="\t", index=False)
    I.to_csv(OUT / "interaction_ratio_crosscheck.tsv", sep="\t", index=False)
    ag = []
    for (ds, chain, scope, kind, design), g in I.groupby(["dataset", "chain", "scope", "kind", "design"]):
        if len(g) < 3:
            continue
        for col in ("interaction_ratio_log", "interaction_ratio_odds_log"):
            rs = stats.spearmanr(g[col], g.J_offset)[0]
            nz = g[(g[col] != 0) & (g.J_offset != 0)]
            ag.append({"dataset": ds, "chain": chain, "scope": scope, "kind": kind, "design": design, "ratio": col,
                       "n_pairs": len(g), "spearman_vs_J": rs, "sign_agree": float((np.sign(nz[col]) == np.sign(nz.J_offset)).mean())})
    pd.DataFrame(ag).to_csv(QCD / "coupling_ising_agreement.tsv", sep="\t", index=False)
    print(f"ising cells done {time.time() - t0:.0f}s", flush=True)
    if "noland" in sys.argv:
        print(f"23g3 (Ising stage only) wall {time.time() - t0:.0f}s"); return
    rng = np.random.default_rng(cfg.RANDOM_SEED + 11)
    orows = []
    for chain in ("HC", "LC"):
        orows += landscape(chain, pm, scr, rng)
    O = pd.DataFrame(orows)
    O.to_csv(OUT / "landscape_mh_omi32_pairs.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print("\nFOCAL PAIRS, OAS, positional multivariate offset Ising J (L_bg):")
    f = J[(J.dataset == "oas") & (J.kind == "positional") & (J.design == "multivariate")]
    f = f[f.apply(lambda r: (r.chain, *r.pair.split("-")) in common.FOCAL_PAIRS, axis=1)]
    print(f.pivot_table(index=["chain", "pair", "scope"], columns="model", values=["J", "ci_low", "ci_high", "n_doubles"], aggfunc="first").round(3).to_string())
    print("\nMH landscape (L_bg per pair), focal pairs:")
    print(O[O.focal][["chain", "pair", "scope", "mh_log_or", "mh_log_or_decile_check", "ci_low", "ci_high", "percentile_among_all_pairs"]].round(3).to_string(index=False))
    print(f"\n23g3 wall {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
