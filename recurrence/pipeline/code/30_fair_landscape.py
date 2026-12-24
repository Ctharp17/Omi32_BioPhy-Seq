"""
30_fair_landscape.py -- SPEC_30: a fair coupling landscape (stratified MH, evidence-supported calls, distance-matched rank).  BioPhy-Seq env.

Purpose.  One function (landscape / pair_modeB) computes the Mantel-Haenszel log OR of every intrachain IMGT position pair under a SPEC_32 call
definition (C0, C1, C1s, C2, C3, C4, W), with strata = donor x V allele x clone-size class x exact L_bg (top-coded at the 99th percentile of L
within chain x scope; SPEC_30 D1).  The landscape values, the focal points and every bootstrap replicate come from that one function.
Inputs.   result/full_depth/spec32/oas_clones_{chain}_{def}.parquet, oas_seqs_weighted_{chain}.parquet, seq_tokens_{chain}.parquet (SPEC_32 build);
          result/full_depth/oas_clones_{chain}.parquet (reproduction check only); the masks / screen / germline helpers of 23_common (imported).
Outputs.  result/full_depth/spec30/landscape30_{HC,LC}_{scope}_{calldef}.tsv, focal30*.tsv, sensitivity30*.tsv, cold_diag30.tsv, lowload30.tsv;
          qc/full_depth/spec30_31_32/ logs and gate tables.  Nothing existing is overwritten.
Stages (argv).
  check_c1                      SPEC_30 C1: deciles + C0 calls + no donor/allele/size strata reproduces landscape_mh_{chain}_germline.tsv exactly,
                                from the existing clone table and from spec32 C0.   Stop if not.
  run <calldef> <scopes>        landscape (all variants), focal (point, Breslow-Day, B=200 donor bootstrap), checks C2-C8 inputs for one definition.
Pair rule (SPEC_32 section 2).  C0: both called.  C1, C1s, C2, C3, C4: both called AND >= 2 distinct sequences carry a called token at i and a called
token at j together (seq_tokens).  The margins n_i, n_j stay the clone-level called counts; only the double cell a is reduced
(b = n_i - a, c = n_j - a, d = N - n_i - n_j + a, as in 23g3).  The number of doubles lost is reported.  W: sequence-level rows with weight 1/n.
Masked / screened tokens are non-carriers but still subtracted from L_bg (current landscape rule).
Strata variants.  exact (primary), deciles / bins20 (pooled L_bg quantile strata as 23g3 landscape, no donor/allele/size), noDonor, noAllele, noSize.
One pass of the primary variant also returns the MH sums over L_bg >= 3 and L_bg <= 2 strata (SPEC_30 sensitivity and C8).
"""
import os
import sys
import time
import zlib
import warnings
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import sparse, stats

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

C32 = seqproc._load_module("c32_30", "32_call_definitions.py")
common = C32.common
G3 = seqproc._load_module("g3_30", "23g3_ising_lbg.py")          # mh_log_or (imported, not edited)
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SP32, SP30 = OUT / "spec32", OUT
WORK = QCD
AMAP, PAIRS, FOCAL_PAIRS = common.AMAP, common.PAIRS, common.FOCAL_PAIRS
WIN_LO = {"HC": 36, "LC": 24}
REF = {"HC": "IGHV3-33*01", "LC": "IGKV3-20*01"}
CDEFS = ["C0", "C1", "C1s", "C2", "C3", "C4"]
SIZES = ["1", "2", "3-4", "5-9", "10+"]
E_MIN = 20.0
SHORT = (1, 10)
B_FOCAL_PRE = 200
LCAP_PCT = 99
mh_log_or = G3.mh_log_or


def log(msg):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [30] {msg}"
    print(line, flush=True)
    with open(WORK / "run.log", "a") as fh:
        fh.write(line + "\n")


# ============================================================ data loading ==
def window_labels(chain):
    G = common.germline_imgt()
    cut = cfg.IMGT_POS_CUTOFF[chain]
    labels = sorted({l for (c, a), g in G.items() if c == chain for l in g["labels"]
                     if l is not None and WIN_LO[chain] <= common.imgt_int(l) < cut}, key=lambda x: (common.imgt_int(x), x))
    return labels, {l: i for i, l in enumerate(labels)}


_PM, _SCREEN = None, None


def masks():
    global _PM, _SCREEN
    if _PM is None:
        _PM, _SCREEN = common.partner_residue_map(), common.load_screen_flags()
    return _PM, _SCREEN


def token_events(tokens, alleles, donors, chain, pidx, sep):
    """tokens: Series of token strings (sep-separated), aligned with alleles / donors (arrays).  Returns (row, col, bad) for tokens whose IMGT
    position is in the window (row = position in the Series).  bad = conditional partner mask or allele-screen flag (as 23e1b.build_events)."""
    pm, screen = masks()
    t = pd.Series(tokens.to_numpy(), index=np.arange(len(tokens))).str.split(sep).explode()
    t = t[t.notna() & (t != "")]
    ci = t.index.to_numpy()
    tk = t.to_numpy()
    pos = np.array([x[1:-1] for x in tk])
    aa = np.array([x[-1] for x in tk])
    keep = np.isin(pos, list(pidx))
    ci, pos, aa = ci[keep], pos[keep], aa[keep]
    al, dn = alleles[ci], donors[ci]
    key = pd.DataFrame({"a": al, "p": pos, "c": aa, "d": dn})
    codes = key.groupby(["a", "p", "c", "d"], sort=False).ngroup().to_numpy()
    first = np.unique(codes, return_index=True)[1]
    ub = np.zeros(codes.max() + 1 if len(codes) else 0, bool)
    for k in first:
        a_, p_, c_, d_ = al[k], pos[k], aa[k], dn[k]
        ub[codes[k]] = (c_ in pm.get((chain, a_, p_), {})) or ((d_, a_, p_, c_) in screen)
    bad = ub[codes] if len(codes) else np.zeros(0, bool)
    cj = np.array([pidx[p] for p in pos], dtype=np.int64)
    return ci, cj, bad


class Rows:
    """Rows of one chain (clones, or distinct sequences for W) with everything the landscape needs.  Scope rows are selected with .scope(name)."""
    pass


def load_clones(chain, source):
    """source = 'existing' (oas_clones_{chain}.parquet, primary) or a SPEC_32 definition id (C0..C4, C1s)."""
    cols = ["clone_id", "donor_id", "v_allele", "v_gene", "n_mutations", "consensus_mutations", "n_distinct_seqs"]
    if source == "existing":
        t = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=cols + ["variant"]).to_pandas()
        t = t[t.variant == "primary"].reset_index(drop=True)
        t["size_class"] = C32.size_class(t.n_distinct_seqs.to_numpy())
    else:
        t = pq.read_table(SP32 / f"oas_clones_{chain}_{source}.parquet", columns=cols + ["size_class", "study"]).to_pandas()
    labels, pidx = window_labels(chain)
    ci, cj, bad = token_events(t["consensus_mutations"], t["v_allele"].to_numpy(), t["donor_id"].to_numpy(), chain, pidx, ",")
    n, P = len(t), len(labels)
    Y = sparse.csr_matrix((np.ones((~bad).sum(), dtype=np.float32), (ci[~bad], cj[~bad])), shape=(n, P))
    Bad = sparse.csr_matrix((np.ones(bad.sum(), dtype=np.float32), (ci[bad], cj[bad])), shape=(n, P))
    R = Rows()
    R.kind, R.chain, R.source, R.labels, R.pidx = "clone", chain, source, labels, pidx
    R.df = t
    R.Y = Y
    R.M = ((Y + Bad) > 0).astype(np.int8).tocsr()
    R.L = t["n_mutations"].to_numpy(dtype=np.int64)
    R.w = np.ones(n)
    R.n_ev, R.n_bad = int(Y.nnz), int(Bad.nnz)
    R.Q = None
    return R


def load_Q(R):
    """Sequence-level called-token matrices for the pair co-carriage rule: (clone row, position, n_with, n) arrays over multi-sequence clones present in R."""
    chain = R.chain
    pidx = R.pidx
    crow = pd.Series(np.arange(len(R.df)), index=R.df["clone_id"].to_numpy())
    pf = pq.ParquetFile(SP32 / f"seq_tokens_{chain}.parquet")
    rows, cols, nws, ns, seqid = [], [], [], [], []
    base = 0
    for g in range(pf.num_row_groups):
        t = pf.read_row_group(g, columns=["clone_id", "weight", "tokens", "tokens_nw", "tokens_bad"]).to_pandas()
        cr = crow.reindex(t["clone_id"]).to_numpy()
        m = ~np.isnan(cr)
        t = t[m].reset_index(drop=True)
        cr = cr[m].astype(np.int64)
        if not len(t):
            continue
        n_c = np.rint(1.0 / t["weight"].to_numpy()).astype(np.int64)
        tk = t["tokens"].str.split(";")
        nw = t["tokens_nw"].str.split(";")
        bd = t["tokens_bad"].str.split(";")
        ex = pd.DataFrame({"t": tk, "nw": nw, "bd": bd, "r": np.arange(len(t))}).explode(["t", "nw", "bd"])
        ex = ex[ex["t"].notna() & (ex["t"] != "")]
        pos = ex["t"].str[1:-1].to_numpy()
        keep = np.isin(pos, list(pidx)) & (ex["bd"].to_numpy() == "0")
        ex = ex[keep]
        pos = pos[keep]
        r = ex["r"].to_numpy()
        rows.append(base + r)
        cols.append(np.array([pidx[p] for p in pos], dtype=np.int64))
        nws.append(ex["nw"].to_numpy().astype(np.int64))
        ns.append(n_c[r])
        seqid.append(np.full(len(t), -1))
        # sequence -> clone row map for this group
        seqid[-1] = cr
        base += len(t)
    R.Qraw = {"srow": np.concatenate(rows) if rows else np.zeros(0, np.int64), "col": np.concatenate(cols) if cols else np.zeros(0, np.int64),
              "nw": np.concatenate(nws) if nws else np.zeros(0, np.int64), "n": np.concatenate(ns) if ns else np.zeros(0, np.int64),
              "seq_clone": np.concatenate(seqid) if seqid else np.zeros(0, np.int64), "nseq": base}


def q_called(calldef, nw, n):
    if calldef in ("C1", "C1s"):
        return nw > 0.5 * n
    if calldef == "C2":
        return np.ones(len(nw), bool)
    if calldef == "C3":
        return nw >= 0.25 * n
    if calldef == "C4":
        return nw > 0.75 * n
    raise ValueError(calldef)


def load_weighted(chain):
    t = pq.read_table(SP32 / f"oas_seqs_weighted_{chain}.parquet").to_pandas()
    labels, pidx = window_labels(chain)
    ci, cj, bad = token_events(t["tokens"], t["v_allele"].to_numpy(), t["donor_id"].to_numpy(), chain, pidx, ";")
    n, P = len(t), len(labels)
    Y = sparse.csr_matrix((np.ones((~bad).sum(), dtype=np.float32), (ci[~bad], cj[~bad])), shape=(n, P))
    Bad = sparse.csr_matrix((np.ones(bad.sum(), dtype=np.float32), (ci[bad], cj[bad])), shape=(n, P))
    R = Rows()
    R.kind, R.chain, R.source, R.labels, R.pidx = "seq", chain, "W", labels, pidx
    R.df = t
    R.Y = Y
    R.M = ((Y + Bad) > 0).astype(np.int8).tocsr()
    R.L = t["L_s"].to_numpy(dtype=np.int64)
    R.w = t["weight"].to_numpy(dtype=np.float64)
    R.n_ev, R.n_bad = int(Y.nnz), int(Bad.nnz)
    R.Q = None
    return R


# ================================================================ scope + engine ==
class Scope:
    """One chain x scope x definition: scope rows, CSC columns, strata group codes per variant."""

    def __init__(self, R, scope, calldef):
        self.R, self.scope, self.calldef, self.chain = R, scope, calldef, R.chain
        pred = common.scope_pred(R.chain)[scope]
        if R.chain == "LC" and scope == "broad":                     # LC broad = all IGKV (Cole 2026-11-13, 23s)
            pred = lambda g: g.startswith("IGKV")
        sm = R.df["v_gene"].map(pred).to_numpy(dtype=bool)
        idx = np.flatnonzero(sm)
        self.idx = idx
        self.n = len(idx)
        self.w = R.w[idx]
        self.L = R.L[idx]
        self.Ysc = R.Y[idx].tocsc()
        self.Msc = R.M[idx].tocsc()
        P = len(R.labels)
        self.P = P
        self.colY = [self.Ysc.indices[self.Ysc.indptr[p]:self.Ysc.indptr[p + 1]] for p in range(P)]
        self.colM = [np.sort(self.Msc.indices[self.Msc.indptr[p]:self.Msc.indptr[p + 1]]) for p in range(P)]
        df = R.df.iloc[idx]
        self.donor, self.udonor = pd.factorize(df["donor_id"].to_numpy())
        self.allele, _ = pd.factorize(df["v_allele"].to_numpy())
        self.size, _ = pd.factorize(df["size_class"].to_numpy())
        self.nclone = df["n_distinct_seqs"].to_numpy() if "n_distinct_seqs" in df.columns else None
        self.D = len(self.udonor)
        self.n_donors = self.D
        self.n_studies = df["study"].nunique() if "study" in df.columns else np.nan
        # L cap: 99th percentile of L in this chain x scope (weighted for W)
        if R.kind == "clone":
            self.cap = int(np.percentile(self.L, LCAP_PCT)) if self.n else 0
        else:
            o = np.argsort(self.L)
            cw = np.cumsum(self.w[o]) / self.w.sum()
            self.cap = int(self.L[o][min(np.searchsorted(cw, LCAP_PCT / 100.0), self.n - 1)]) if self.n else 0
        self.cap = max(self.cap, 1)
        # sequence-level co-carriage matrices (C1, C1s, C2, C3, C4)
        self.Qcsc = None
        if R.Q is not None:
            raise RuntimeError
        if getattr(R, "Qraw", None) is not None and calldef in ("C1", "C1s", "C2", "C3", "C4"):   # C0 and W need no co-carriage matrix
            q = R.Qraw
            keepq = q_called(calldef, q["nw"], q["n"])
            inscope = np.zeros(len(R.df), bool)
            inscope[idx] = True
            sc = q["seq_clone"]
            ok = keepq & inscope[sc[q["srow"]]]
            srow, col = q["srow"][ok], q["col"][ok]
            useq = np.unique(srow)
            remap = np.full(q["nseq"], -1, np.int64)
            remap[useq] = np.arange(len(useq))
            Q = sparse.csc_matrix((np.ones(len(srow), np.int8), (remap[srow], col)), shape=(len(useq), P))
            Q.sum_duplicates()
            local = np.full(len(R.df), -1, np.int64)
            local[idx] = np.arange(len(idx))
            self.qseq_clone = local[sc[useq]]            # scope-local clone index of each Q row
            self.colQ = [np.sort(Q.indices[Q.indptr[p]:Q.indptr[p + 1]]) for p in range(P)]
            self.use_q = True
        else:
            self.use_q = False
        # histogram of L (modes A)
        self.Lmax = int(self.L.max()) + 1 if self.n else 1
        self.cntL = np.bincount(self.L, weights=self.w, minlength=self.Lmax + 1)

    # ------------------------------------------------------------ groups
    def groups(self, variant):
        parts = {"exact": (self.donor, self.allele, self.size), "noDonor": (self.allele, self.size),
                 "noAllele": (self.donor, self.size), "noSize": (self.donor, self.allele), "cao": (self.allele,)}[variant]
        code = np.zeros(self.n, np.int64)
        for p in parts:
            code = code * (p.max() + 2) + p
        g, u = pd.factorize(code)
        gdon = np.zeros(len(u), np.int64)
        gdon[g] = self.donor                              # donor of each group (valid for variants containing donor)
        return g.astype(np.int64), len(u), gdon


def inset(rows_, sortedcol):
    pos = np.searchsorted(sortedcol, rows_)
    pos[pos >= len(sortedcol)] = max(len(sortedcol) - 1, 0)
    return (sortedcol[pos] == rows_) if len(sortedcol) else np.zeros(len(rows_), bool)


def cocarry(S, i, j, both):
    """subset of `both` (scope-local clone rows with both called) with >= 2 distinct sequences carrying called tokens at i and j together."""
    if not len(both):
        return both
    qi, qj = S.colQ[i], S.colQ[j]
    common_q = np.intersect1d(qi, qj, assume_unique=True)
    ok = np.zeros(0, np.int64)
    if len(common_q):
        cl = S.qseq_clone[common_q]
        u, c = np.unique(cl, return_counts=True)
        ok = u[c >= 2]
    keep = np.isin(both, ok, assume_unique=True)
    if S.nclone is not None:                     # a singleton clone (C1s) has one sequence: its tokens are on the same molecule by construction
        keep |= S.nclone[both] == 1
    return both[keep]


# ---- shared globals for fork workers
_S = None
_G = None
DISC = "drop"          # 'drop' (SPEC_32 4b: discordant clones leave the pair's table) | 'union' (sensitivity: discordant clones count as doubles)


def pair_modeB(i, j, detail=False, per_donor=False):
    """MH sums for pair (i, j) with the exact-L_bg strata of the active variant (_G = (gcode, ng, gdon, nbin))."""
    S = _S
    gcode, ng, gdon, nbin, Nb = _G
    colM, colY, L, w, cap = S.colM, S.colY, S.L, S.w, S.cap
    U = np.union1d(colM[i], colM[j])
    mu = inset(U, colM[i]).astype(np.int64) + inset(U, colM[j]).astype(np.int64)
    Lbg = np.maximum(L[U] - mu, 0)
    ka = gcode[U] * nbin + np.minimum(Lbg, cap)
    kb = gcode[U] * nbin + np.minimum(L[U], cap)
    yi, yj = colY[i], colY[j]
    pi_, pj_ = np.searchsorted(U, yi), np.searchsorted(U, yj)
    ki, kj = ka[pi_], ka[pj_]
    both0 = np.intersect1d(yi, yj, assume_unique=True)
    both = cocarry(S, i, j, both0) if (S.use_q and DISC == "drop") else both0
    disc = np.setdiff1d(both0, both, assume_unique=True) if S.use_q else both0[:0]
    kdisc = ka[np.searchsorted(U, disc)] if len(disc) else np.zeros(0, np.int64)
    if len(disc):
        keepi, keepj = ~np.isin(yi, disc, assume_unique=True), ~np.isin(yj, disc, assume_unique=True)
        yi, yj, ki, kj = yi[keepi], yj[keepj], ki[keepi], kj[keepj]
    kbth = ka[np.searchsorted(U, both)]
    touched = np.unique(np.concatenate([ki, kj]))
    T = len(touched)
    out = {"n_both": float(w[both].sum()), "n_both_pre": float(w[both0].sum()), "n_i": float(w[yi].sum()), "n_j": float(w[yj].sum()), "n_disc": float(w[disc].sum())}
    if T == 0:
        out.update({"R_lo": 0.0, "R_hi": 0.0, "S_lo": 0.0, "S_hi": 0.0, "E": 0.0, "n_strata": 0})
        if per_donor:
            for k in ("R_d", "S_d", "Rlo_d", "Slo_d", "E_d"):
                out[k] = np.zeros(S.D)
        return out
    N_t = Nb[touched].copy()
    wu = w[U]
    for kk, sgn in ((kb, -1.0), (ka, 1.0)):
        pos = np.searchsorted(touched, kk)
        pos[pos >= T] = T - 1
        hit = touched[pos] == kk
        N_t += sgn * np.bincount(pos[hit], weights=wu[hit], minlength=T)
    if len(disc):                                   # discordant clones leave N of their stratum
        pos = np.searchsorted(touched, kdisc)
        pos[pos >= T] = T - 1
        hit = touched[pos] == kdisc
        N_t -= np.bincount(pos[hit], weights=w[disc][hit], minlength=T)
    ni = np.bincount(np.searchsorted(touched, ki), weights=w[yi], minlength=T)
    nj = np.bincount(np.searchsorted(touched, kj), weights=w[yj], minlength=T)
    a = np.bincount(np.searchsorted(touched, kbth), weights=w[both], minlength=T)
    b, c, d = ni - a, nj - a, N_t - ni - nj + a
    pos_ = N_t > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        Rt = np.where(pos_, a * d / N_t, 0.0)
        St = np.where(pos_, b * c / N_t, 0.0)
        Et = np.where(pos_, ni * nj / N_t, 0.0)
    lo = (touched % nbin) <= 2
    out.update({"R_lo": float(Rt[lo].sum()), "R_hi": float(Rt[~lo].sum()), "S_lo": float(St[lo].sum()), "S_hi": float(St[~lo].sum()),
                "E": float(Et.sum()), "n_strata": int(((a + b + c) > 0).sum())})
    if per_donor:
        gd = gdon[touched // nbin]
        out["R_d"] = np.bincount(gd, weights=Rt, minlength=S.D)
        out["S_d"] = np.bincount(gd, weights=St, minlength=S.D)
        out["Rlo_d"] = np.bincount(gd, weights=np.where(lo, Rt, 0), minlength=S.D)
        out["Slo_d"] = np.bincount(gd, weights=np.where(lo, St, 0), minlength=S.D)
        out["E_d"] = np.bincount(gd, weights=Et, minlength=S.D)
    if detail:
        out["tables"] = (touched % nbin, a, b, c, d)
    return out


def pair_modeA(i, j, nq):
    """port of 23g3.landscape (pooled L_bg quantile strata, no donor / allele / size); weighted."""
    S = _S
    colM, colY, L, w = S.colM, S.colY, S.L, S.w
    U = np.union1d(colM[i], colM[j])
    mu = inset(U, colM[i]).astype(np.int64) + inset(U, colM[j]).astype(np.int64)
    hist = S.cntL.copy()
    hist -= np.bincount(L[U], weights=w[U], minlength=hist.size)
    hist += np.bincount(np.maximum(L[U] - mu, 0), weights=w[U], minlength=hist.size)
    both0_ = np.intersect1d(colY[i], colY[j], assume_unique=True)
    disc_ = np.setdiff1d(both0_, cocarry(S, i, j, both0_), assume_unique=True) if (S.use_q and DISC == "drop") else both0_[:0]
    if len(disc_):                                 # discordant clones leave the pair's table (N)
        hist -= np.bincount(np.maximum(L[disc_] - inset(disc_, colM[i]) - inset(disc_, colM[j]), 0), weights=w[disc_], minlength=hist.size)
    cdf = np.cumsum(hist) / (S.w.sum() - (w[disc_].sum() if len(disc_) else 0.0))
    inner = np.unique(np.searchsorted(cdf, np.linspace(1.0 / nq, 1 - 1.0 / nq, nq - 1), side="left"))
    bv = np.searchsorted(inner, np.arange(hist.size), side="left")
    nb = bv.max() + 1
    N = np.bincount(bv, weights=hist, minlength=nb)
    yi, yj = colY[i], colY[j]
    if len(disc_):
        yi, yj = yi[~np.isin(yi, disc_, assume_unique=True)], yj[~np.isin(yj, disc_, assume_unique=True)]
    Li = np.maximum(L[yi] - inset(yi, colM[i]) - inset(yi, colM[j]), 0)
    Lj = np.maximum(L[yj] - inset(yj, colM[i]) - inset(yj, colM[j]), 0)
    both0 = np.intersect1d(yi, yj, assume_unique=True)
    both = cocarry(S, i, j, both0) if (S.use_q and DISC == "drop") else both0
    disc = np.setdiff1d(both0, both, assume_unique=True) if S.use_q else both0[:0]
    Lb = np.maximum(L[both] - inset(both, colM[i]) - inset(both, colM[j]), 0)
    ni = np.bincount(bv[Li], weights=w[yi], minlength=nb).astype(float)
    nj = np.bincount(bv[Lj], weights=w[yj], minlength=nb).astype(float)
    nij = np.bincount(bv[Lb], weights=w[both], minlength=nb).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        E = float(np.where(N > 0, ni * nj / N, 0).sum())
    return {"mh": mh_log_or(nij, ni - nij, nj - nij, N - ni - nj + nij), "n_both": float(w[both].sum()), "n_both_pre": float(w[both0].sum()), "E": E, "n_disc": float(w[disc].sum())}


def _task(args):
    mode, chunk, extra = args
    res = []
    for i, j in chunk:
        if mode == "A":
            res.append((i, j, pair_modeA(i, j, extra)))
        else:
            res.append((i, j, pair_modeB(i, j, per_donor=extra)))
    return res


def run_pairs(S, variant, pairs=None, per_donor=False, nproc=None):
    """Landscape rows for `variant`.  Returns a DataFrame (pos_i, pos_j, ...)."""
    global _S, _G
    _S = S
    P = S.P
    if pairs is None:
        pairs = [(i, j) for i in range(P) for j in range(i + 1, P)]
    if variant in ("deciles", "bins20"):
        mode, extra = "A", (10 if variant == "deciles" else 20)
    else:
        mode, extra = "B", per_donor
        gcode, ng, gdon = S.groups(variant)
        nbin = S.cap + 1
        Nb = np.bincount(gcode * nbin + np.minimum(S.L, S.cap), weights=S.w, minlength=ng * nbin)
        _G = (gcode, ng, gdon, nbin, Nb)
    nproc = nproc or cfg.N_WORKERS
    chunks = [pairs[k::nproc * 4] for k in range(nproc * 4)]
    chunks = [c for c in chunks if c]
    t0 = time.time()
    with get_context("fork").Pool(nproc) as pool:
        res = [x for r in pool.imap_unordered(_task, [(mode, c, extra) for c in chunks]) for x in r]
    res.sort(key=lambda t: (t[0], t[1]))
    rows = []
    for i, j, r in res:
        row = {"pos_i": S.R.labels[i], "pos_j": S.R.labels[j], "_i": i, "_j": j}
        if mode == "A":
            row.update({"mh_log_or": r["mh"], "n_both": r["n_both"], "n_both_pre": r["n_both_pre"], "n_discordant": r["n_disc"], "E_indep": r["E"]})
        else:
            row.update({"mh_log_or": float(np.log((r["R_lo"] + r["R_hi"] + 0.5) / (r["S_lo"] + r["S_hi"] + 0.5))),
                        "mh_log_or_Lbg3": float(np.log((r["R_hi"] + 0.5) / (r["S_hi"] + 0.5))),
                        "mh_log_or_Lbg02": float(np.log((r["R_lo"] + 0.5) / (r["S_lo"] + 0.5))),
                        "share_weight_Lbg02": float(r["S_lo"] / (r["S_lo"] + r["S_hi"])) if (r["S_lo"] + r["S_hi"]) > 0 else np.nan,
                        "R_lo": r["R_lo"], "R_hi": r["R_hi"], "S_lo": r["S_lo"], "S_hi": r["S_hi"],
                        "n_both": r["n_both"], "n_both_pre": r["n_both_pre"], "n_discordant": r["n_disc"], "E_indep": r["E"], "n_strata_used": r["n_strata"]})
            if per_donor:
                row.update({k: r[k] for k in ("R_d", "S_d", "Rlo_d", "Slo_d", "E_d")})
        rows.append(row)
    df = pd.DataFrame(rows)
    df["n_clones"] = S.n
    df["L_cap"] = S.cap
    log(f"    {S.chain} {S.scope} {S.calldef} {variant}: {len(pairs)} pairs {time.time() - t0:.0f}s")
    return df


# ================================================================ annotations ==
def reference_annotations(chain):
    G = common.germline_imgt()[(chain, REF[chain])]
    ci = G["by_label"]
    mut = pd.read_csv(OUT / "s5f_imgt_position.tsv", sep="\t", dtype={"imgt_pos": str},
                      usecols=["germline_allele", "chain", "imgt_pos", "p_pos_raw_mutability"])
    m = mut[(mut.germline_allele == REF[chain]) & (mut.chain == chain)].set_index("imgt_pos")["p_pos_raw_mutability"]
    rg = pd.read_csv(OUT / "region_scheme_imgt_to_kabat.tsv", sep="\t", dtype={"imgt_pos": str})
    rg = rg[rg.chain == chain].set_index("imgt_pos")
    return ci, m, rg


def annotate(df, chain, labels):
    ci, m, rg = reference_annotations(chain)
    win = [l for l in labels]
    med = float(m.reindex(win).median())
    df["codon_distance"] = [abs(ci[a] - ci[b]) if a in ci and b in ci else np.nan for a, b in zip(df.pos_i, df.pos_j)]
    df["mut_i"] = df.pos_i.map(m)
    df["mut_j"] = df.pos_j.map(m)
    df["mut_median_window"] = med
    cold = lambda x: x < med
    df["pair_class"] = np.where(cold(df.mut_i) & cold(df.mut_j), "cold-cold", np.where(~cold(df.mut_i) & ~cold(df.mut_j), "hot-hot", "cold-hot"))
    df["region_kabat"] = [f"{rg['region_kabat'].get(a, '?')}|{rg['region_kabat'].get(b, '?')}" for a, b in zip(df.pos_i, df.pos_j)]
    df["region_imgt"] = [f"{rg['region_imgt'].get(a, '?')}|{rg['region_imgt'].get(b, '?')}" for a, b in zip(df.pos_i, df.pos_j)]
    df["in_rank_set"] = (df["E_indep"] >= E_MIN) & df["codon_distance"].notna()
    df["short_range"] = df["in_rank_set"] & df["codon_distance"].between(*SHORT)
    return df


def percentile_block(L, a, b):
    """D4 percentiles of the pair (a, b) (pos labels) in landscape L (annotated, with in_rank_set)."""
    r = L[((L.pos_i == a) & (L.pos_j == b)) | ((L.pos_i == b) & (L.pos_j == a))]
    if r.empty:
        return {}
    r = r.iloc[0]
    v, d = r["mh_log_or"], r["codon_distance"]
    rs = L[L.in_rank_set]
    out = {"pct_short": float((rs[rs.short_range].mh_log_or < v).mean() * 100) if rs.short_range.any() else np.nan,
           "pct_all": float((rs.mh_log_or < v).mean() * 100),
           "n_short": int(rs.short_range.sum()), "n_rank": int(len(rs))}
    w2 = rs[(rs.codon_distance - d).abs() <= 2]
    out["pct_window2"] = float((w2.mh_log_or < v).mean() * 100) if len(w2) else np.nan
    for cut in (8, 12):
        sr = rs[rs.codon_distance.between(1, cut)]
        out[f"pct_short{cut}"] = float((sr.mh_log_or < v).mean() * 100) if len(sr) else np.nan
    return out


# ===================================================================== checks ==
def check_c1():
    """SPEC_30 C1: deciles, C0 calls, no strata: reproduce landscape_mh_{chain}_germline.tsv exactly (from the existing table and from spec32 C0)."""
    ok_all = True
    rows = []
    for chain in ("HC", "LC"):
        old = pd.read_csv(OUT / f"landscape_mh_{chain}_germline.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str}, float_precision="round_trip")
        for src in ("existing", "C0"):
            t0 = time.time()
            R = load_clones(chain, src)
            S = Scope(R, "germline", "C0")
            new = run_pairs(S, "deciles")
            m = old.merge(new, on=["pos_i", "pos_j"], suffixes=("_old", "_new"), how="outer", indicator=True)
            diff_mh = (m.mh_log_or_old - m.mh_log_or_new).abs().max()
            diff_nb = (m.n_both_old - m.n_both_new).abs().max()
            ncl = int((m.n_clones_old != m.n_clones_new).sum())
            ok = bool((m._merge == "both").all() and diff_mh == 0 and diff_nb == 0 and ncl == 0)
            ok_all &= ok
            rows.append({"chain": chain, "source": src, "pairs": len(m), "merge_only": int((m._merge != "both").sum()), "max_abs_diff_mh": diff_mh,
                         "max_abs_diff_n_both": diff_nb, "n_clones_mismatch": ncl, "pass": ok})
            log(f"C1(SPEC_30) {chain} {src}: pairs {len(m)}, max|diff| mh {diff_mh}, n_both {diff_nb}, n_clones mismatches {ncl} -> {'PASS' if ok else 'FAIL'} ({time.time() - t0:.0f}s)")
    pd.DataFrame(rows).to_csv(WORK / "G1_spec30_C1.tsv", sep="\t", index=False)
    return ok_all



# ================================================================== definition runs ==
FOCAL11 = [(ch, a, b) for ch in ("HC", "LC") for a, b in PAIRS[ch]]
VARIANTS = ["exact", "deciles", "bins20", "noDonor", "noAllele", "noSize"]


def focal_idx(S, chain):
    """[(i, j, name, focal)] for the 11 Omi-32 pairs (indices into the window labels)."""
    out = []
    for a, b in PAIRS[chain]:
        ia, ib = AMAP[chain][a], AMAP[chain][b]
        i, j = sorted((S.R.pidx[ia], S.R.pidx[ib]))
        out.append((i, j, f"{chain}{a}-{b}", (chain, a, b) in FOCAL_PAIRS))
    return out


def get_frame(L, a, b):
    r = L[((L.pos_i == a) & (L.pos_j == b)) | ((L.pos_i == b) & (L.pos_j == a))]
    return r.iloc[0] if len(r) else None


def breslow_day(S, i, j):
    """Breslow-Day test of equal odds over the (primary) strata with non-empty margins; returns (p, n_strata)."""
    from statsmodels.stats.contingency_tables import StratifiedTable
    global _S, _G
    _S = S
    gcode, ng, gdon = S.groups("exact")
    nbin = S.cap + 1
    Nb = np.bincount(gcode * nbin + np.minimum(S.L, S.cap), weights=S.w, minlength=ng * nbin)
    _G = (gcode, ng, gdon, nbin, Nb)
    r = pair_modeB(i, j, detail=True)
    if "tables" not in r:
        return np.nan, 0
    _, a, b, c, d = r["tables"]
    ok = ((a + b) > 0) & ((c + d) > 0) & ((a + c) > 0) & ((b + d) > 0)
    if ok.sum() < 2:
        return np.nan, int(ok.sum())
    t = np.array([[a[ok], b[ok]], [c[ok], d[ok]]], dtype=float)
    try:
        return float(StratifiedTable(t).test_equal_odds(adjust=False).pvalue), int(ok.sum())
    except Exception:
        return np.nan, int(ok.sum())


OUTTAG = ""        # suffix for output names (Phase 5 uses "_full" so pre-G2 tables are never overwritten)


def run_def(calldef, scopes=("germline", "family"), chains=("HC", "LC"), B=B_FOCAL_PRE):
    """All pre-G2 SPEC_30 computations for one definition.  Writes landscape30_* and returns (focal rows, sensitivity rows, summary rows)."""
    global DISC
    focal_rows, sens_rows, land_rows = [], [], []
    for chain in chains:
        t0 = time.time()
        R = load_weighted(chain) if calldef == "W" else load_clones(chain, calldef)
        if calldef in ("C1", "C1s", "C2", "C3", "C4"):
            load_Q(R)
        log(f"  {calldef} {chain}: rows {len(R.df):,}, events {R.n_ev:,} (bad {R.n_bad:,}), loaded {time.time() - t0:.0f}s")
        for scope in scopes:
            S = Scope(R, scope, calldef)
            fidx = focal_idx(S, chain)
            res = {}
            DISC = "drop"
            for v in VARIANTS:
                res[v] = run_pairs(S, v)
            if S.use_q:
                DISC = "union"
                res["union"] = run_pairs(S, "exact")
                DISC = "drop"
            L = res["exact"].copy()
            for v in VARIANTS[1:] + (["union"] if "union" in res else []):
                L[f"mh_log_or_{v}"] = res[v]["mh_log_or"].to_numpy()
            L = annotate(L, chain, S.R.labels)
            L["chain"], L["scope"], L["calldef"] = chain, scope, calldef
            L["n_donors"] = S.D
            cols = [c for c in L.columns if c not in ("R_d", "S_d", "Rlo_d", "Slo_d", "_i", "_j")]
            L[cols].to_csv(SP30 / f"landscape30_{chain}_{scope}_{calldef}{OUTTAG}.tsv", sep="\t", index=False)
            # ---- focal: per-donor sums, bootstrap, Breslow-Day
            pf = run_pairs(S, "exact", pairs=[(i, j) for i, j, _, _ in fidx], per_donor=True)
            rng = np.random.default_rng(cfg.RANDOM_SEED + zlib.crc32(f"{chain}|{scope}|{calldef}|boot".encode()) % 9999)
            Bsc = B[scope] if isinstance(B, dict) else B
            cnt = np.stack([np.bincount(rng.integers(0, S.D, S.D), minlength=S.D) for _ in range(Bsc)]).astype(float)
            for (i, j, name, foc) in fidx:
                a, b = S.R.labels[i], S.R.labels[j]
                row = get_frame(L, a, b)
                pr = pf[(pf._i == i) & (pf._j == j)].iloc[0]
                assert pr.mh_log_or == row.mh_log_or, f"C2 line != point {calldef} {chain} {scope} {name}"          # SPEC_30 C2
                Rb, Sb = cnt @ pr.R_d, cnt @ pr.S_d
                vals = np.log((Rb + 0.5) / (Sb + 0.5))
                bd_p, bd_n = breslow_day(S, i, j)
                rec = {"dataset": "oas", "chain": chain, "scope": scope, "kind": "positional", "pair": name, "focal": foc, "calldef": calldef,
                       "mh_log_or": row.mh_log_or, "mh_log_or_Lbg3": row.mh_log_or_Lbg3, "mh_log_or_Lbg02": row.mh_log_or_Lbg02,
                       "share_weight_Lbg02": row.share_weight_Lbg02, "breslow_day_p": bd_p, "n_bd_strata": bd_n,
                       "ci_low": float(np.percentile(vals, 2.5)), "ci_high": float(np.percentile(vals, 97.5)), "n_boot": Bsc,
                       "n_both": row.n_both, "n_both_pre": row.n_both_pre, "n_discordant": row.n_discordant if "n_discordant" in row else 0.0,
                       "E_indep": row.E_indep, "n_strata_used": row.n_strata_used, "n_clones": S.n, "n_donors": S.D, "L_cap": S.cap, "codon_distance": row.codon_distance}
                rec.update(percentile_block(L, a, b))
                # Lbg>=3 percentiles (landscape with only L_bg >= 3 strata)
                L3 = L.copy()
                L3["mh_log_or"] = L3["mh_log_or_Lbg3"]
                p3 = percentile_block(L3, a, b)
                rec["pct_short_Lbg3"], rec["pct_all_Lbg3"] = p3.get("pct_short"), p3.get("pct_all")
                if "mh_log_or_union" in L:
                    Lu = L.copy()
                    Lu["mh_log_or"] = Lu["mh_log_or_union"]
                    pu = percentile_block(Lu, a, b)
                    rec["mh_log_or_union"], rec["pct_short_union"] = row.mh_log_or_union, pu.get("pct_short")
                focal_rows.append(rec)
                for v in ["exact"] + VARIANTS[1:] + (["union"] if "union" in res else []):
                    Lv = L.copy()
                    Lv["mh_log_or"] = L["mh_log_or"] if v == "exact" else L[f"mh_log_or_{v}"]
                    pv = percentile_block(Lv, a, b)
                    sens_rows.append({"calldef": calldef, "chain": chain, "scope": scope, "pair": name, "focal": foc, "variant": v, "E_min": E_MIN,
                                      "mh_log_or": float(Lv[((Lv.pos_i == a) & (Lv.pos_j == b)) | ((Lv.pos_i == b) & (Lv.pos_j == a))].mh_log_or.iloc[0]),
                                      "pct_short": pv.get("pct_short"), "pct_all": pv.get("pct_all")})
                # E thresholds (rank-set membership)
                for emin in (10, 50):
                    Le = L.copy()
                    Le["in_rank_set"] = (Le.E_indep >= emin) & Le.codon_distance.notna()
                    Le["short_range"] = Le.in_rank_set & Le.codon_distance.between(*SHORT)
                    pe = percentile_block(Le, a, b)
                    sens_rows.append({"calldef": calldef, "chain": chain, "scope": scope, "pair": name, "focal": foc, "variant": "exact", "E_min": emin,
                                      "mh_log_or": row.mh_log_or, "pct_short": pe.get("pct_short"), "pct_all": pe.get("pct_all")})
            # ---- landscape-level diagnostics
            rk = L[L.in_rank_set]
            land = {"calldef": calldef, "chain": chain, "scope": scope, "n_pairs_total": len(L), "n_pairs_E_ge_20": int(L.in_rank_set.sum()),
                    "n_pairs_dropped_E_lt_20": int((~L.in_rank_set).sum()), "n_short_range": int(L.short_range.sum()), "L_cap": S.cap, "n_rows": S.n, "n_donors": S.D,
                    "n_studies": S.n_studies, "n_discordant_total": float(L.get("n_discordant", pd.Series([0])).sum()) if "n_discordant" in L else 0.0}
            from scipy import stats as sps
            for v in VARIANTS[1:] + (["union"] if "union" in res else []):
                ok = rk[f"mh_log_or_{v}"].notna()
                land[f"spearman_exact_vs_{v}"] = float(sps.spearmanr(rk.mh_log_or[ok], rk[f"mh_log_or_{v}"][ok])[0]) if ok.sum() > 3 else np.nan
            big = L[L.E_indep >= 100]
            cc = big[big.pair_class == "cold-cold"].mh_log_or.median()
            hh = big[big.pair_class == "hot-hot"].mh_log_or.median()
            land["C3_cold_minus_hot_E100"] = float(cc - hh)
            land["C3_flag_gt_0.05"] = bool(cc - hh > 0.05)
            land["n_pairs_E_ge_100"] = len(big)
            land_rows.append(land)
            # cold diagnostic by E bin, low-load by distance bin
            Lc = L[L.E_indep > 0].copy()
            Lc["E_bin"] = pd.cut(Lc.E_indep, [0, 5, 20, 50, 100, 1e12], labels=["<5", "5-20", "20-50", "50-100", ">=100"])
            cd = Lc.groupby(["pair_class", "E_bin"], observed=True).agg(n_pairs=("mh_log_or", "size"), median_log_or=("mh_log_or", "median")).reset_index()
            cd.insert(0, "calldef", calldef); cd.insert(1, "chain", chain); cd.insert(2, "scope", scope)
            cd.to_csv(SP30 / f"cold_diag30_{chain}_{scope}_{calldef}{OUTTAG}.tsv", sep="\t", index=False)
            Lr = L[L.in_rank_set & L.codon_distance.notna()].copy()
            Lr["lo"] = np.log((Lr.R_lo + 0.5) / (Lr.S_lo + 0.5))
            Lr["hi"] = np.log((Lr.R_hi + 0.5) / (Lr.S_hi + 0.5))
            Lr["dbin"] = pd.cut(Lr.codon_distance, [0, 1, 2, 3, 5, 10, 30, 1000], labels=["1", "2", "3", "4-5", "6-10", "11-30", ">30"])
            ll = Lr.groupby("dbin", observed=True).agg(n_pairs=("lo", "size"), median_lbg_le2=("lo", "median"), median_lbg_ge3=("hi", "median")).reset_index()
            ll.insert(0, "calldef", calldef); ll.insert(1, "chain", chain); ll.insert(2, "scope", scope)
            ll.to_csv(SP30 / f"lowload30_{chain}_{scope}_{calldef}{OUTTAG}.tsv", sep="\t", index=False)
            log(f"  {calldef} {chain} {scope}: done {time.time() - t0:.0f}s (rows {S.n:,}, donors {S.D}, L_cap {S.cap})")
            del S
    F = pd.DataFrame(focal_rows)
    F.to_csv(SP30 / f"focal30_{calldef}{OUTTAG}.tsv", sep="\t", index=False)
    pd.DataFrame(sens_rows).to_csv(SP30 / f"sensitivity30_{calldef}{OUTTAG}.tsv", sep="\t", index=False)
    pd.DataFrame(land_rows).to_csv(SP30 / f"landscape_summary30_{calldef}{OUTTAG}.tsv", sep="\t", index=False)
    return F


def main():
    stage = sys.argv[1] if len(sys.argv) > 1 else ""
    SP30.mkdir(parents=True, exist_ok=True)
    if stage == "run":
        d = sys.argv[2]
        sc = tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else ("germline", "family")
        t0 = time.time()
        F = run_def(d, sc)
        log(f"RUN {d} {sc}: {time.time() - t0:.0f}s, {len(F)} focal rows")
        return
    if stage == "full":                                 # Phase 5: C1 at production B, all scopes, tagged outputs
        global OUTTAG
        OUTTAG = "_full"
        t0 = time.time()
        F = run_def("C1", ("germline", "family", "broad"), B={"germline": 2000, "family": 1000, "broad": 1000})
        log(f"FULL C1 (germline,family,broad; B 2000/1000/1000): {time.time() - t0:.0f}s, {len(F)} focal rows")
        return
    if stage == "check_c1":
        ok = check_c1()
        sys.exit(0 if ok else 2)
    print(__doc__)


if __name__ == "__main__":
    main()
