"""
23g2_ising_offsets.py -- SPEC_23 coupling, the rigorous version (Cole 2026-11-12 amendment).  BioPhy-Seq env.
Supersedes 23g_load_null_v2 (its outputs are kept as *_v1) as the coupling metric; the S5F pair log-ratio and the
interaction ratio are kept as cross-checks only.

1. OFFSET ISING / LOGISTIC MODEL.  Per dataset x scope x {positional, specific}, chain focal set (HC 31/51/55/58/84,
   LC 28/32), clone level.  Node-wise (pseudo-likelihood) form of the pairwise Ising model, whose conditionals are exactly
        logit P(x_i = 1 | x_-i, clone c) = off_ic + a_i + b_i * Lz_c + sum_{j != i} J_ij x_jc
   with off_ic = logit(S5F-thinned probability at site i for clone c)  (23_stats t_pos / t_spec: 1-(1-share)^L, the SAME
   expectation the S5F estimators use) and Lz the standardised 06d load covariate L = max(n_mutations - k, 0).  J_ij is
   the average of the two node-wise estimates (J_ij from node i, J_ji from node j; asymmetry reported).  Fit by weighted
   IRLS (own implementation, offsets supported); Firth-penalised IRLS for any cell with a pair having < 10 doubles.
   A NO-OFFSET model (same fields a_i + b_i Lz, no targeting offset) is fitted alongside to show the effect of the
   targeting adjustment.  CIs: DONOR bootstrap (resample donors with replacement; clone unit for Cao, which has no
   donor) with a full refit per resample, warm-started.  B = BOOT_BIG for cells with >100k clones, BOOT_SMALL otherwise
   (fewer than cfg.N_BOOTSTRAP = 2000 for the big cells: the cost is O(clones) per refit; stated in SUMMARY_23).  The
   no-offset model gets a CI only for cells <= 100k clones (point estimate otherwise).
   Positional: clones callable (not masked / screen-flagged / NaN-expectation) at ALL nodes of the chain set.
   Specific: (design 'multivariate') clones eligible (single-step accessible, callable) at all nodes;
             (design 'pair') per-pair two-node model on per-pair eligible clones (the 23g/23e population).
2. LANDSCAPE.  Mantel-Haenszel log OR stratified by n_mutations decile, every intrachain position pair per scope (OAS,
   23e1b event matrix); donor-bootstrap CIs (2000 resamples, per-donor x per-stratum tables) for the 11 Omi-32 pairs, and
   their percentile among all pairs of the scope.   log OR = log((sum a d/N + 0.5) / (sum b c/N + 0.5)).
3. CROSS-CHECK.  Interaction ratio  log[(O_ij E_i E_j) / (E_ij O_i O_j)] (+0.5 pseudocounts) and its odds-scale form
   (observed 2x2 cross-product OR over the OR of the expected table) on the same clones; sign / Spearman agreement with J.
Outputs: result/full_depth/coupling_ising.tsv, landscape_mh_omi32_pairs.tsv, landscape_mh_{chain}_{scope}.tsv,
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
import pyarrow.parquet as pq
from scipy import stats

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
NODES = {"HC": ["31", "51", "55", "58", "84"], "LC": ["28", "32"]}
BOOT_BIG, BOOT_SMALL, BIG_N = 200, 1000, 100_000
MIN_DOUBLES = 10
PAY = {}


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
        step = np.linalg.solve(H, sc)
        step = np.clip(step, -3, 3)
        beta = beta + step
        if np.abs(step).max() < 1e-7:
            break
    return beta


def fit_set(Y, OFF, Lz, w, firth, beta0=None):
    """Y (n,k), OFF (n,k) or None, Lz (n,), w (n,). Returns (J_sym (k,k), J_raw (k,k), betas list)."""
    n, k = Y.shape
    J = np.zeros((k, k))
    betas = []
    for i in range(k):
        others = [j for j in range(k) if j != i]
        X = np.column_stack([np.ones(n), Lz, Y[:, others]])
        off = OFF[:, i] if OFF is not None else np.zeros(n)
        b0 = None if beta0 is None else beta0[i]
        b = irls(X, Y[:, i], off, w, firth, b0)
        betas.append(b)
        for q, j in enumerate(others):
            J[i, j] = b[2 + q]
    return (J + J.T) / 2, J, betas


def boot_J(Y, OFF, Lz, dcode, D, firth, betas, B, seed):
    rng = np.random.default_rng(seed)
    k = Y.shape[1]
    out = np.full((B, k, k), np.nan)
    for r in range(B):
        cnt = np.bincount(rng.integers(0, D, D), minlength=D).astype(float)
        w = cnt[dcode]
        m = w > 0
        try:
            Js, _, _ = fit_set(Y[m], OFF[m] if OFF is not None else None, Lz[m], w[m], firth, betas)
            out[r] = Js
        except Exception:
            pass
    return out


def interaction_rows(Y, T, w):
    """interaction ratio (log and odds scale) per pair on the same clones; unweighted (clone level)."""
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
    A, mem, nodes = PAY[(ds, chain)]
    which = "pos" if kind == "positional" else "spec"
    blocks = []                              # (node list, row mask)
    if design == "multivariate":
        m = mem[scope].copy()
        for kn in nodes:
            m &= A[f"ok_{which}_{kn}"]
        blocks.append((nodes, m))
    else:
        for a, b in PAIRS[chain]:
            m = mem[scope] & A[f"ok_{which}_{a}"] & A[f"ok_{which}_{b}"]
            blocks.append(([a, b], m))
    rows, irows = [], []
    for nl, m in blocks:
        idx = np.flatnonzero(m)
        n, k = len(idx), len(nl)
        if n < 30:
            continue
        Y = np.column_stack([A[f"y_{which}_{kn}"][idx] for kn in nl]).astype(np.float64)
        T = np.column_stack([A[f"t_{which}_{kn}"][idx] for kn in nl]).astype(np.float64)
        OFF = logit(T)
        Lraw = np.maximum(A["L"][idx] - k, 0.0)
        Lz = (Lraw - Lraw.mean()) / (Lraw.std() + 1e-9)
        donors = A["donor"][idx]
        dcode, uniq = pd.factorize(donors)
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
                bs = boot_J(Y, off, Lz, dcode, D, firth, betas, B, cfg.RANDOM_SEED + zlib.crc32(f"{ds}|{chain}|{scope}|{kind}|{design}|{model}".encode()) % 9999)
            res[model] = (Js, Jr, bs)
        ir = interaction_rows(Y, T, w1)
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
                                 "firth": firth, "sparse_flag": bool(npair[(i, j)] < MIN_DOUBLES)})
                irows.append({"dataset": ds, "chain": chain, "scope": scope, "kind": kind, "design": design,
                              "pair": f"{nl[i]}-{nl[j]}", "interaction_ratio_log": ir[(i, j)][0],
                              "interaction_ratio_odds_log": ir[(i, j)][1], "O_ij": ir[(i, j)][2], "E_ij": ir[(i, j)][3],
                              "J_offset": res["offset"][0][i, j], "J_nooffset": res["nooffset"][0][i, j],
                              "n_doubles": npair[(i, j)]})
    return rows, irows, task, time.time() - t0


# ------------------------------------------------------------------ landscape
def bins_of(L):
    edges = np.unique(np.quantile(L, np.linspace(0, 1, 11)))
    return np.searchsorted(edges[1:-1], L, side="right") if len(edges) > 2 else np.zeros(len(L), int)


def mh_from_tables(N, ni, nij):
    """N (nb,), ni (nb,k), nij (nb,k,k) -> log MH OR matrix."""
    a = nij
    b = ni[:, :, None] - nij
    c = ni[:, None, :] - nij
    d = N[:, None, None] - ni[:, :, None] - ni[:, None, :] + nij
    with np.errstate(divide="ignore", invalid="ignore"):
        Rr = np.nansum(np.where(N[:, None, None] > 0, a * d / N[:, None, None], 0), axis=0)
        Ss = np.nansum(np.where(N[:, None, None] > 0, b * c / N[:, None, None], 0), axis=0)
    return np.log((Rr + 0.5) / (Ss + 0.5))


def landscape(chain, pm, scr, rng):
    df, labels, pidx, Y, Bad, Sh, a_of, L, donor = L23.build_events(chain, pm, scr)
    mem = common.scope_members(df, chain)
    omi = {(AMAP[chain][a], AMAP[chain][b]): (a, b) for a, b in PAIRS[chain]}
    focal_idx = [pidx[AMAP[chain][kn]] for kn in AMAP[chain]]
    orows = []
    for scope, sm in mem.items():
        idx = np.flatnonzero(sm)
        Ys = Y[idx].tocsr()
        bins = bins_of(L[idx])
        nb = bins.max() + 1
        P = len(labels)
        N = np.zeros(nb)
        ni = np.zeros((nb, P))
        nij = np.zeros((nb, P, P))
        for b in range(nb):
            Yb = Ys[bins == b]
            N[b] = Yb.shape[0]
            ni[b] = np.asarray(Yb.sum(0)).ravel()
            nij[b] = (Yb.T @ Yb).toarray()
        M = mh_from_tables(N, ni, nij)
        iu = np.triu_indices(P, 1)
        allp = pd.DataFrame({"pos_i": [labels[i] for i in iu[0]], "pos_j": [labels[j] for j in iu[1]], "mh_log_or": M[iu],
                             "n_both": nij.sum(0)[iu]})
        allp["n_clones"] = len(idx)
        allp.to_csv(OUT / f"landscape_mh_{chain}_{scope}.tsv", sep="\t", index=False)
        ok = allp.n_both >= 1
        # per-donor x stratum tables for the Omi-32 positions only
        cols = focal_idx
        k = len(cols)
        Yd = Ys[:, cols].toarray().astype(np.float64)
        dcode, uniq = pd.factorize(donor[idx])
        D = len(uniq)
        key = dcode * nb + bins
        pairs_k = [(i, j) for i in range(k) for j in range(i + 1, k)]
        Q = [np.bincount(key, minlength=D * nb)]
        for i in range(k):
            Q.append(np.bincount(key, weights=Yd[:, i], minlength=D * nb))
        for i, j in pairs_k:
            Q.append(np.bincount(key, weights=Yd[:, i] * Yd[:, j], minlength=D * nb))
        Q = np.stack(Q, axis=1).reshape(D, nb, -1)                      # D x nb x (1 + k + npairs)
        Bn = 2000
        vals = np.full((Bn, k, k), np.nan)
        for r in range(Bn):
            cnt = np.bincount(rng.integers(0, D, D), minlength=D).astype(float)
            tot = np.tensordot(cnt, Q, axes=(0, 0))                      # nb x q
            Nn = tot[:, 0]
            nik = tot[:, 1:1 + k]
            nijk = np.zeros((nb, k, k))
            for q, (i, j) in enumerate(pairs_k):
                nijk[:, i, j] = nijk[:, j, i] = tot[:, 1 + k + q]
            for i in range(k):
                nijk[:, i, i] = nik[:, i]
            vals[r] = mh_from_tables(Nn, nik, nijk)
        sub = allp.set_index(["pos_i", "pos_j"])
        for (ia, ib), (a, b) in omi.items():
            i, j = focal_idx.index(pidx[ia]), focal_idx.index(pidx[ib])
            pt = float(sub.loc[(ia, ib), "mh_log_or"]) if (ia, ib) in sub.index else float(sub.loc[(ib, ia), "mh_log_or"])
            v = vals[:, i, j]
            v = v[np.isfinite(v)]
            pct = float((allp.mh_log_or[ok] < pt).mean() * 100)
            orows.append({"dataset": "oas", "chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "pos_i": ia, "pos_j": ib,
                          "focal": (chain, a, b) in common.FOCAL_PAIRS, "mh_log_or": pt,
                          "ci_low": float(np.percentile(v, 2.5)), "ci_high": float(np.percentile(v, 97.5)), "n_boot": len(v),
                          "n_clones": len(idx), "n_both": float(nij.sum(0)[pidx[ia], pidx[ib]]),
                          "percentile_among_all_pairs": pct, "n_pairs_in_landscape": int(ok.sum())})
        print(f"    landscape {chain} {scope}: {len(idx):,} clones, {len(allp)} pairs", flush=True)
    return orows


# ------------------------------------------------------------------ main
def load_payload(pm, blk, scr):
    for ds in ("oas", "wu", "cao"):
        for chain in ("HC", "LC"):
            df = E1.load(ds, chain, "primary")
            if df.empty:
                continue
            A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
            PAY[(ds, chain)] = (A, common.scope_members(df, chain), NODES[chain])
            print(f"  loaded {ds} {chain}: {len(df):,} clones", flush=True)


def main():
    t0 = time.time()
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    load_payload(pm, blk, scr)
    tasks = []
    for (ds, chain), (A, mem, nodes) in PAY.items():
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
    J.to_csv(OUT / "coupling_ising.tsv", sep="\t", index=False)
    I = pd.DataFrame(irows)
    I.to_csv(OUT / "interaction_ratio_crosscheck.tsv", sep="\t", index=False)
    # agreement of the interaction ratio with J (offset model), per cell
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
    if "smoke" in sys.argv:
        print(J[(J.kind == "positional")].round(3).to_string()); return
    rng = np.random.default_rng(cfg.RANDOM_SEED + 11)
    orows = []
    for chain in ("HC", "LC"):
        orows += landscape(chain, pm, scr, rng)
    O = pd.DataFrame(orows)
    O.to_csv(OUT / "landscape_mh_omi32_pairs.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print("\nFOCAL PAIRS, OAS, positional multivariate offset Ising J (clone level):")
    f = J[(J.dataset == "oas") & (J.kind == "positional") & (J.design == "multivariate")]
    f = f[f.apply(lambda r: (r.chain, *r.pair.split("-")) in common.FOCAL_PAIRS, axis=1)]
    print(f.pivot_table(index=["chain", "pair", "scope"], columns="model", values=["J", "ci_low", "ci_high", "n_doubles"], aggfunc="first").round(3).to_string())
    print("\nMH landscape, focal pairs:")
    print(O[O.focal][["chain", "pair", "scope", "mh_log_or", "ci_low", "ci_high", "percentile_among_all_pairs"]].round(3).to_string(index=False))
    print("\nagreement of interaction ratio with J:")
    print(pd.DataFrame(ag).groupby(["dataset", "kind", "ratio"])[["spearman_vs_J", "sign_agree"]].median().round(3).to_string())
    print(f"\n23g2 wall {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
