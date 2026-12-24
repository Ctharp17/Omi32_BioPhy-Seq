"""
23m2_multihit_v2.py -- multi-hit baseline v2 (Cole 2026-11-12): nt-level allele screen + S5F-weighted outcomes.  BioPhy-Seq env.
Re-uses 23m's machinery (23b's IMGT walk, 23c clone partition, clone consensus codons) and adds, per donor:
 * NT-LEVEL ALLELE SCREEN (23d extended to the codon pattern): flag donor x allele x IMGT position x (germline codon > consensus codon) present in
   >= ALLELE_SCREEN_FRAC (0.30) of the donor's clones of that allele (clones covered at the position) AND >= ALLELE_SCREEN_LOWSHM_FRAC (0.20) of its
   clones with n_mutations <= 2 (>= SCREEN_MIN_CLONES = 10 clones, >= SCREEN_MIN_LOWSHM_CLONES = 5 low-SHM clones, as 23d).  Any k >= 1 pattern, any
   codon of the load window.  -> qc/full_depth/allele_screen_nt.tsv
 * rate tables per scope x codon-mutability decile x clone L_bg decile: nt-change counts k = 0..3 and replacement counts, BOTH unscreened
   and with flagged (clone, codon) pairs removed; plus the single-nt substitution spectrum (k = 1, screened) by mutability decile.
 -> result/full_depth/multihit_rate_tables_v2_{HC,LC}.npz
Analysis (HC): I51Y obs/E_emp for original / +screen / +weighting / +both, with donor-bootstrap CIs; weighting = S5F in context (mutability x
 substitution probability of every changed nt, germline 5-mer context, hh_s5f tables, per clone allele) with the empirical k=1 spectrum by mutability
 decile as cross-check.  -> result/full_depth/i51y_empirical_baseline_v2.tsv
 Empirical positional expectation (rate of consensus replacement at a codon in the matched mutability x L_bg stratum, screened) -> donor sums ->
 23e2 estimators -> result/full_depth/estimates_empirical_positional.tsv  (HC and LC, 7 positions)
"""
import csv
import gzip
import itertools
import sys
import time
import warnings
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

M = seqproc._load_module("m23", "23m_multihit_baseline.py")
B23, C23, common = M.B23, M.C23, M.common
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
FRAC = cfg.CLONE_CONSENSUS_FRAC
NB, SCOPES, HAM, AA, CIDX, CODS = M.NB, M.SCOPES, M.HAM, M.AA, M.CIDX, M.CODS
CH = np.full((64, 64), 255, np.uint8)
for gi, g in enumerate(CODS):
    for oi, o in enumerate(CODS):
        d = [j for j in range(3) if g[j] != o[j]]
        if len(d) == 1:
            CH[gi, oi] = "ACGT".index(g[d[0]]) * 4 + "ACGT".index(o[d[0]])


def worker(args):
    donor, files, chain = args
    B23.init_globals()
    cut = cfg.IMGT_POS_CUTOFF[chain]
    G, WIN, WINEXP = B23._G, B23._WIN, B23._WINEXP
    rec, obs_l, ger_l = [], [], []
    pref = ("IGHV",) if chain == "HC" else ("IGKV", "IGLV")
    for study, fname, _ in files:
        stem = fname.replace(".csv.gz", "")
        with gzip.open(cfg.OAS_RAW_DIR / study / fname, "rt") as fh:
            next(csv.reader([fh.readline()]))
            row_idx = -1
            for chunk in pd.read_csv(fh, usecols=M.COLS, chunksize=50000, dtype=str, keep_default_na=False, on_bad_lines="skip"):
                cols = {c: chunk[c].tolist() for c in M.COLS}
                for i in range(len(chunk)):
                    row_idx += 1
                    if cols["productive"][i] != "T":
                        continue
                    v_call = cols["v_call"][i]
                    if not v_call.startswith(pref):
                        continue
                    s, g = cols["sequence_alignment"][i], cols["germline_alignment"][i]
                    if not s or len(s) != len(g):
                        continue
                    try:
                        vgs = int(float(cols["v_germline_start"][i]))
                    except ValueError:
                        continue
                    allele, in_ref = B23.resolve_allele(chain, v_call)
                    info = G.get((chain, allele))
                    if info is None:
                        continue
                    s, g = s.upper(), g.upper()
                    w, j_end = B23.walk(s, g, vgs, info)
                    if not w:
                        continue
                    lo = WIN.get((chain, allele), 36 if chain == "HC" else 24)
                    n_cov = sum(1 for li, lab, sc, gc in w if lo <= li < cut and "-" not in sc)
                    if n_cov != WINEXP[(chain, allele)]:
                        continue                                    # win_covered == 0
                    v_indel = ("-" in s[:j_end]) or ("-" in g[:j_end])
                    ob = np.full(cut, 255, np.uint8)
                    ge = np.full(cut, 255, np.uint8)
                    for li, lab, sc, gc in w:
                        if li < cut and lab.isdigit():
                            ob[li] = M.CIDX.get(sc, 255)
                            ge[li] = M.CIDX.get(gc, 255)
                    rec.append((stem, row_idx, allele, allele.split("*")[0], cols["j_call"][i].split(",")[0].split("*")[0], cols["cdr3_aa"][i], lo, v_indel))
                    obs_l.append(ob)
                    ger_l.append(ge)
    if not rec:
        return donor, None
    df = pd.DataFrame(rec, columns=["file", "row_idx", "v_allele", "v_gene", "j_gene", "cdr3_aa", "lo", "v_indel"])
    obs, ger = np.stack(obs_l), np.stack(ger_l)
    order = np.lexsort((df.row_idx.to_numpy(), df.file.to_numpy()))
    df, obs, ger = df.iloc[order].reset_index(drop=True), obs[order], ger[order]
    df["donor_id"] = donor
    keys = C23.cluster_rows(df["donor_id"].to_numpy(), np.full(len(df), chain), df["v_gene"].to_numpy(), df["j_gene"].to_numpy(), df["cdr3_aa"].to_numpy())
    keep = (df.v_indel == 0).to_numpy()
    df, obs, ger, keys = df[keep].reset_index(drop=True), obs[keep], ger[keep], keys[keep]
    code, uniq = pd.factorize(keys)
    ncl = len(uniq)
    ncd = np.bincount(code, minlength=ncl).astype(float)
    first = np.zeros(ncl, int)
    first[code[::-1]] = np.arange(len(code))[::-1]               # first row of each clone
    allele_cl = df.v_allele.to_numpy()[first]
    vgene_cl = df.v_gene.to_numpy()[first]
    lo_cl = df.lo.to_numpy()[first]
    K = np.zeros((ncl, cut), np.uint8)
    REP = np.zeros((ncl, cut), bool)
    GOK = np.zeros((ncl, cut), bool)
    BO = np.full((ncl, cut), 255, np.uint8)
    BG = np.full((ncl, cut), 255, np.uint8)
    for p in range(int(lo_cl.min()), cut):
        vg, vo = ger[:, p], obs[:, p]
        okg, oko = vg < 64, vo < 64
        if not okg.any() or not oko.any():
            continue
        cg = np.bincount(code[okg].astype(np.int64) * 64 + vg[okg], minlength=ncl * 64).reshape(ncl, 64)
        gbest, gok = cg.argmax(1), cg.max(1) > 0
        co = np.bincount(code[oko].astype(np.int64) * 64 + vo[oko], minlength=ncl * 64).reshape(ncl, 64)
        best, bc = co.argmax(1), co.max(1)
        cons = bc > FRAC * ncd
        use = gok & cons & (best != gbest)
        K[:, p] = np.where(use, HAM[best, gbest], 0)
        BO[:, p] = np.where(cons, best, 255)
        BG[:, p] = np.where(gok, gbest, 255)
        REP[:, p] = use & (AA[best] != AA[gbest]) & (AA[best] != "*") & (AA[gbest] != "*")
        GOK[:, p] = gok & (p >= lo_cl)
    L_own = None
    nm = np.array([M.NMUT[chain].get(k_, -1) for k_ in uniq], float)
    have = nm >= 0
    low = have & (nm <= 2)
    # modal allele per clone
    ua_all, ainv_row = np.unique(df.v_allele.to_numpy(), return_inverse=True)
    cnt_a = np.bincount(code.astype(np.int64) * len(ua_all) + ainv_row, minlength=ncl * len(ua_all)).reshape(ncl, len(ua_all))
    ainv = cnt_a.argmax(1)
    allele_cl = ua_all[ainv]
    p0 = int(lo_cl.min())
    FL = np.zeros((ncl, cut), bool)
    flag_rows = []
    nA = len(ua_all)
    for p in range(p0, cut):
        e = GOK[:, p] & have
        if not e.any():
            continue
        nal = np.bincount(ainv[e], minlength=nA)
        nlow = np.bincount(ainv[e & low], minlength=nA)
        mut = e & (K[:, p] >= 1)
        if not mut.any():
            continue
        pc = (ainv[mut].astype(np.int64) * 64 + BG[mut, p]) * 64 + BO[mut, p]
        u, c = np.unique(pc, return_counts=True)
        ml = mut & low
        pcl = (ainv[ml].astype(np.int64) * 64 + BG[ml, p]) * 64 + BO[ml, p]
        ul, cl_ = np.unique(pcl, return_counts=True)
        cl_map = dict(zip(ul.tolist(), cl_.tolist()))
        flagged = []
        for key, n_with in zip(u.tolist(), c.tolist()):
            a = key // 4096
            if nal[a] < cfg.SCREEN_MIN_CLONES or nlow[a] < cfg.SCREEN_MIN_LOWSHM_CLONES:
                continue
            nl_with = cl_map.get(key, 0)
            if n_with >= cfg.ALLELE_SCREEN_FRAC * nal[a] and nl_with >= cfg.ALLELE_SCREEN_LOWSHM_FRAC * nlow[a]:
                flagged.append(key)
                g_, o_ = (key // 64) % 64, key % 64
                flag_rows.append((donor, ua_all[a], p, M.CODS[g_], M.CODS[o_], int(HAM[g_, o_]), M.AA[g_], M.AA[o_], int(nal[a]), int(n_with),
                                  n_with / nal[a], int(nlow[a]), int(nl_with), nl_with / nlow[a]))
        if flagged:
            ccode = (ainv.astype(np.int64) * 64 + BG[:, p]) * 64 + BO[:, p]
            FL[:, p] = mut & np.isin(ccode, flagged)
    nS = len(M.SCOPES)
    T = np.zeros((2, nS, NB, NB, 4), np.int64)          # [0] unscreened, [1] screened
    R = np.zeros((2, nS, NB, NB, 2), np.int64)
    SP = np.zeros((nS, NB, 16), np.int64)
    ua2, ainv2 = np.unique(allele_cl, return_inverse=True)
    mb = np.stack([M.MUTBIN[chain].get(a, np.full(cut, 255, np.uint8)) for a in ua2])[ainv2]
    rep_any = REP
    for si, sc in enumerate(M.SCOPES):
        vg = np.unique(vgene_cl)
        smap = {v: M.PRED[chain][sc](v) for v in vg}
        inscope = np.array([smap[v] for v in vgene_cl]) & have
        if not inscope.any():
            continue
        ed = M.EDGES[(chain, sc)]
        idx = np.flatnonzero(inscope)
        for p in range(p0, cut):
            g_ok = GOK[idx, p]
            if not g_ok.any():
                continue
            ii = idx[g_ok]
            m = mb[ii, p]
            good = m < 255
            ii, m = ii[good], m[good]
            lb = np.searchsorted(ed, np.maximum(nm[ii] - REP[ii, p], 0), side="right")
            kk = K[ii, p]
            rr = REP[ii, p].astype(np.int64)
            fl = FL[ii, p]
            base = (m.astype(np.int64) * NB + lb)
            for v, sel in ((0, np.ones(len(ii), bool)), (1, ~fl)):
                T[v, si] += np.bincount((base[sel]) * 4 + kk[sel], minlength=NB * NB * 4).reshape(NB, NB, 4)
                R[v, si] += np.bincount((base[sel]) * 2 + rr[sel], minlength=NB * NB * 2).reshape(NB, NB, 2)
            k1 = (kk == 1) & ~fl
            if k1.any():
                chc = CH[BG[ii[k1], p], BO[ii[k1], p]]
                okc = chc < 255
                SP[si] += np.bincount(m[k1][okc].astype(np.int64) * 16 + chc[okc], minlength=NB * 16).reshape(NB, 16)
    return donor, dict(T=T, R=R, SP=SP, flags=flag_rows)


def extract(chain):
    t0 = time.time()
    M.setup(chain)
    jobs = M.donor_jobs(chain)
    if "test" in sys.argv:
        jobs = jobs[len(jobs) // 2: len(jobs) // 2 + 3]
    print(f"{chain}: {len(jobs)} donors", flush=True)
    res, flags = {}, []
    with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
        for k, (d, out) in enumerate(pool.imap_unordered(worker, jobs), 1):
            if out is not None:
                res[d] = out
                flags += [(chain,) + r for r in out["flags"]]
            if k % 10 == 0 or k == len(jobs):
                print(f"  {chain} {k}/{len(jobs)} {time.time() - t0:.0f}s", flush=True)
    ds = sorted(res)
    F = pd.DataFrame(flags, columns=["chain", "donor_id", "allele", "imgt_pos", "germline_codon", "observed_codon", "k_nt", "germline_aa", "observed_aa",
                                     "n_clones_allele", "n_clones_pattern", "frac", "n_lowshm_allele", "n_lowshm_pattern", "frac_lowshm"])
    F.to_csv(QCD / f"allele_screen_nt_{chain}.tsv", sep="\t", index=False)
    if "test" in sys.argv:
        print(F.head(10).to_string(), len(F)); print(np.stack([res[d]["T"] for d in ds]).sum(axis=(0, 2, 3, 4))); return
    np.savez_compressed(OUT / f"multihit_rate_tables_v2_{chain}.npz", donors=np.array(ds), T=np.stack([res[d]["T"] for d in ds]), R=np.stack([res[d]["R"] for d in ds]),
                        SP=np.stack([res[d]["SP"] for d in ds]))
    print(f"{chain} extract done {time.time() - t0:.0f}s; screen flags: {len(F)} patterns in {F.donor_id.nunique()} donors", flush=True)


# ---------------------------------------------------------------- analysis
def outcome_tables():
    """for each Ile codon: arrays over the 63 other codons: k, is_tyr, change codes (a*4+b, 16 = unchanged) per codon position"""
    tabs = {}
    for g in ("ATA", "ATT", "ATC"):
        ks, ty, ch = [], [], []
        for o in M.CODS:
            if o == g:
                continue
            d = [j for j in range(3) if g[j] != o[j]]
            ks.append(len(d)); ty.append(M.CODON.get(o) == "Y")
            ch.append([("ACGT".index(g[j]) * 4 + "ACGT".index(o[j])) if g[j] != o[j] else 16 for j in range(3)])
        tabs[g] = (np.array(ks), np.array(ty), np.array(ch))
    return tabs


def f_from_p(g, p16, tabs):
    """f_k(Tyr) for codon g with weight(outcome) = prod over changed nt of p16[a*4+b]  (p16 length 16; padded with 1 for unchanged)"""
    ks, ty, ch = tabs[g]
    pp = np.append(p16, 1.0)
    w = pp[ch].prod(1)
    out = []
    for k in (2, 3):
        s = w[ks == k].sum()
        out.append(w[(ks == k) & ty].sum() / s if s > 0 else 0.0)
    return out


def s5f_weights(allele, tabs, d08, G, mut, sub):
    """S5F in context: weight of a changed nt = mutability(5-mer ctx of that site) x substitution probability to the new nt (germline context)."""
    g = G[("HC", allele)]
    seq = g["nt"].upper()
    ci = g["by_label"]["56"]
    cod = seq[3 * ci:3 * ci + 3]
    if cod not in tabs:
        return None
    p = np.zeros(16)
    ctxs = [d08.ctx5(seq, 3 * ci + j) for j in range(3)]
    ks, ty, ch = tabs[cod]
    # position-specific weights: build per-outcome weight directly
    w = np.ones(len(ks))
    for n_o, (o_ch) in enumerate(ch):
        for j in range(3):
            if o_ch[j] != 16:
                b = "ACGT"[o_ch[j] % 4]
                w[n_o] *= mut.get(ctxs[j], 0.0) * (float(sub.loc[b, ctxs[j]]) if ctxs[j] in sub.columns else 0.0)
    out = []
    for k in (2, 3):
        s = w[ks == k].sum()
        out.append(w[(ks == k) & ty].sum() / s if s > 0 else 0.0)
    return cod, out


def analyse_i51y():
    S = seqproc._load_module("s23m2", "23_stats.py")
    E1 = seqproc._load_module("e1m2", "23e1_donor_stats.py")
    d08 = seqproc._load_module("d08m2", "08_targeting_null.py")
    chain = "HC"
    M.setup(chain)
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    z = np.load(OUT / f"multihit_rate_tables_v2_{chain}.npz")
    donors_T = list(z["donors"]); T = z["T"]; SPd = z["SP"]
    flags = pd.read_csv(QCD / "allele_screen_nt_HC.tsv", sep="\t")
    f56 = flags[flags.imgt_pos == 56]
    fkeys = set(zip(f56.donor_id, f56.allele, f56.germline_codon, f56.observed_codon))
    df = E1.load("oas", chain, "primary")
    A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
    ex = pq_read(OUT / "oas_clones_HC.parquet", ["clone_id", "variant", "HC51_germ_codon", "HC51_obs_codon"])
    ex = ex[ex.variant == "primary"].set_index("clone_id").reindex(df.clone_id)
    gcod, ocod = ex.HC51_germ_codon.fillna("").to_numpy(), ex.HC51_obs_codon.fillna("").to_numpy()
    donor, al = df.donor_id.to_numpy(), df.v_allele.to_numpy()
    flagged = np.array([(d, a, g, o) in fkeys for d, a, g, o in zip(donor, al, gcod, ocod)])
    print(f"  clones with a flagged nt pattern at HC 56: {int(flagged.sum())} ({int((flagged & (A['cons_51'] != '')).sum())} with a consensus replacement)", flush=True)
    mem = common.scope_members(df, chain)
    ileOK = (A["ok_pos_51"] & (A["germ_51"] == "I") & np.isin(gcod, ["ATA", "ATT", "ATC"]))
    obsY = ileOK & (A["cons_51"] == "Y")
    nm = df.n_mutations.to_numpy(float)
    lbg = np.maximum(nm - (A["cons_51"] != "").astype(float), 0)
    ualle = np.unique(al)
    mb_by = {a: M.MUTBIN[chain].get(a, np.full(cfg.IMGT_POS_CUTOFF[chain], 255, np.uint8))[56] for a in ualle}
    mbin = np.array([mb_by[a] for a in al])
    tabs = outcome_tables()
    G = B23._G if B23._G else (B23.init_globals() or B23._G)
    germ = common.germline_imgt()
    mut, sub = d08.get_s5f("HC")
    ms = pd.read_csv(OUT / "multistep_specific.tsv", sep="\t", keep_default_na=False)
    ms = ms[(ms.dataset == "oas") & (ms.substitution == "I51Y")].set_index("scope")
    cidx = {"ATA": 0, "ATT": 1, "ATC": 2}
    rows = []
    dmap = {d: i for i, d in enumerate(donors_T)}
    uni = {g: f_from_p(g, np.ones(16), tabs) for g in cidx}                 # uniform over outcomes (original)
    s5w = {}
    for a in ualle:
        r = s5f_weights(a, tabs, d08, germ, mut, sub)
        s5w[a] = r
    for si, sc in enumerate(SCOPES):
        ed = M.EDGES[(chain, sc)]
        lb = np.searchsorted(ed, lbg, side="right")
        base = mem[sc] & ileOK & (mbin < 255)
        for scr_on in (False, True):
            m = base & ~flagged if scr_on else base
            idx = np.flatnonzero(m)
            dcode = np.array([dmap.get(d, -1) for d in donor[idx]])
            ok = dcode >= 0
            idx, dcode = idx[ok], dcode[ok]
            D = len(donors_T)
            als = np.unique(al[idx]); aidx = {a: i for i, a in enumerate(als)}
            ai = np.array([aidx[a] for a in al[idx]])
            N = np.zeros((D, NB, NB, len(als)))
            np.add.at(N, (dcode, mbin[idx], lb[idx], ai), 1.0)
            O = np.bincount(dcode, weights=obsY[idx].astype(float), minlength=D)
            Tsc = T[:, 1 if scr_on else 0, si].astype(float)
            SPsc = SPd[:, si].astype(float)
            acod = np.array([gc if (gc := next((c for c in cidx if germ[("HC", a)]["nt"].upper()[3 * germ[("HC", a)]["by_label"]["56"]:3 * germ[("HC", a)]["by_label"]["56"] + 3] == c), None)) else None for a in als])
            for wname in ("uniform", "s5f", "empirical_spectrum"):
                if (scr_on, wname) == (False, "empirical_spectrum"):
                    pass
                def fmat(cnt):
                    f2 = np.zeros((NB, len(als))); f3 = np.zeros((NB, len(als)))
                    if wname == "uniform":
                        for j, a in enumerate(als):
                            f2[:, j], f3[:, j] = uni[acod[j]] if acod[j] else (0, 0)
                    elif wname == "s5f":
                        for j, a in enumerate(als):
                            r = s5w.get(a)
                            if r:
                                f2[:, j], f3[:, j] = r[1]
                    else:
                        sp = np.tensordot(cnt, SPsc, axes=(0, 0))            # m,16
                        for mi in range(NB):
                            tot = sp[mi].sum()
                            if tot <= 0:
                                continue
                            p16 = sp[mi] / tot
                            for j, a in enumerate(als):
                                if acod[j]:
                                    f2[mi, j], f3[mi, j] = f_from_p(acod[j], p16, tabs)
                    return f2, f3
                def est(cnt):
                    tt = np.tensordot(cnt, Tsc, axes=(0, 0))
                    tot = tt.sum(-1)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        r2, r3 = np.where(tot > 0, tt[..., 2] / tot, 0), np.where(tot > 0, tt[..., 3] / tot, 0)
                    nn = np.tensordot(cnt, N, axes=(0, 0))
                    f2, f3 = fmat(cnt)
                    e2 = float(np.einsum("mla,ml,ma->", nn, r2, f2)); e3 = float(np.einsum("mla,ml,ma->", nn, r3, f3))
                    o = float(cnt @ O)
                    return e2, e3, o
                e2, e3, o = est(np.ones(D))
                rng = np.random.default_rng(cfg.RANDOM_SEED + 101 + si)
                act = np.flatnonzero(N.reshape(D, -1).sum(1) + O > 0)
                vals = []
                for _ in range(2000 if wname != "empirical_spectrum" else 400):
                    cnt = np.zeros(D)
                    cnt[act] = np.bincount(rng.integers(0, len(act), len(act)), minlength=len(act))
                    a2, a3, ob = est(cnt)
                    vals.append((a2 + a3, ob, ob / (a2 + a3) if a2 + a3 > 0 else np.nan))
                v = np.array(vals)
                E = e2 + e3
                lo, hi = np.nanpercentile(v[:, 2], [2.5, 97.5])
                wording = i51y_wording(sc, lo, hi)                       # SPEC_25 item 2 (flag B-03): agreed wording only; was "rarer than even its multi-step accessibility predicts"
                rows.append({"scope": sc, "screen": scr_on, "weighting": wname, "variant": ("original" if (not scr_on and wname == "uniform") else
                             "+screen" if (scr_on and wname == "uniform") else "+weighting" if (not scr_on and wname == "s5f") else "+both" if (scr_on and wname == "s5f") else
                             f"{'+screen' if scr_on else ''}+empirical_spectrum(cross-check)"),
                             "n_ile_clones": len(idx), "observed_I51Y_clones": int(o), "observed_I51Y_donors": int(pd.Series(donor[idx][obsY[idx]]).nunique()),
                             "E_emp_2hit": e2, "E_emp_3hit": e3, "E_emp": E, "E_emp_ci_low": float(np.percentile(v[:, 0], 2.5)), "E_emp_ci_high": float(np.percentile(v[:, 0], 97.5)), "obs_over_E_emp": o / E if E > 0 else np.nan, "ci_low": lo, "ci_high": hi,
                             "B": len(v), "wording": wording, "e_multistep_E_S5F_product_APPROX": ms.loc[sc].e_multistep_E, "e_multistep_ratio_APPROX": ms.loc[sc].e_multistep_ratio_APPROX})
                print(f"  {sc} screen={scr_on} {wname}: obs {o:.0f} E {E:.1f} ratio {o / E:.3f} [{lo:.3f},{hi:.3f}]", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "i51y_empirical_baseline_v2.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(R[["scope", "variant", "observed_I51Y_clones", "E_emp", "obs_over_E_emp", "ci_low", "ci_high", "wording"]].round(3).to_string(index=False))


def i51y_wording(scope, lo, hi):
    """SPEC_25 item 2 (flag B-03).  Agreed wording (rationale s10): at the germline and family tiers I51Y is never more frequent than its multi-step codon accessibility predicts.
    No 'rarer than predicted' claim (it depends on the weighting) and, at broad, no 'above expectation' claim (does not survive at the lineage / donor unit; see i51y_units.tsv).
    lo, hi = bootstrap CI of obs/E_emp.  If the CI at germline / family ever sits ABOVE 1 the agreed wording would be false, and the rule says so instead of emitting it."""
    if scope == "broad":
        return "not interpretable at the lineage/donor unit (see i51y_units)"
    if lo > 1:
        return "CHECK: I51Y is more frequent than its multi-step accessibility predicts at this tier (the agreed wording does not hold)"
    return "never more frequent than its multi-step codon accessibility predicts at the germline/family tier"


def pq_read(path, cols):
    import pyarrow.parquet as pq
    return pq.read_table(path, columns=cols).to_pandas()


def analyse_positional():
    S = seqproc._load_module("s23m3", "23_stats.py")
    E1 = seqproc._load_module("e1m3", "23e1_donor_stats.py")
    E2 = seqproc._load_module("e2m3", "23e2_estimators.py")
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    rows = []
    flags_all = pd.concat([pd.read_csv(QCD / f"allele_screen_nt_{c}.tsv", sep="\t") for c in ("HC", "LC")])
    groups = []
    for chain in ("HC", "LC"):
        M.setup(chain)
        z = np.load(OUT / f"multihit_rate_tables_v2_{chain}.npz")
        Rr = z["R"][:, 1].sum(0).astype(float)                      # screened (scope, m, l, 2)
        fl = flags_all[flags_all.chain == chain]
        df = E1.load("oas", chain, "primary")
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        ex = pq_read(OUT / f"oas_clones_{chain}.parquet", ["clone_id", "variant"] + [f"{chain}{kn}_{s}" for kn in S.AMAP[chain] for s in ("germ_codon", "obs_codon")])
        ex = ex[ex.variant == "primary"].set_index("clone_id").reindex(df.clone_id)
        mem = common.scope_members(df, chain)
        nm = df.n_mutations.to_numpy(float)
        al, donor = df.v_allele.to_numpy(), df.donor_id.to_numpy()
        ua = np.unique(al)
        for kn, ip in S.AMAP[chain].items():
            pos = int(ip)
            fk = set(zip(fl[fl.imgt_pos == pos].donor_id, fl[fl.imgt_pos == pos].allele, fl[fl.imgt_pos == pos].germline_codon, fl[fl.imgt_pos == pos].observed_codon))
            g_, o_ = ex[f"{chain}{kn}_germ_codon"].fillna("").to_numpy(), ex[f"{chain}{kn}_obs_codon"].fillna("").to_numpy()
            flagged = np.array([(d, a, g, o) in fk for d, a, g, o in zip(donor, al, g_, o_)])
            mb_by = {a: M.MUTBIN[chain].get(a, np.full(cfg.IMGT_POS_CUTOFF[chain], 255, np.uint8))[pos] for a in ua}
            mbin = np.array([mb_by[a] for a in al])
            y = A[f"y_pos_{kn}"]
            lbg = np.maximum(nm - (A[f"cons_{kn}"] != "").astype(float), 0)
            for si, sc in enumerate(SCOPES):
                ed = M.EDGES[(chain, sc)]
                lb = np.searchsorted(ed, lbg, side="right")
                tot = Rr[si].sum(-1)
                with np.errstate(divide="ignore", invalid="ignore"):
                    rrep = np.where(tot > 0, Rr[si][..., 1] / tot, 0)
                m = mem[sc] & A[f"ok_pos_{kn}"] & ~flagged & (mbin < 255)
                Ecl = rrep[np.clip(mbin, 0, NB - 1), np.clip(lb, 0, NB - 1)]
                d = pd.DataFrame({"donor": donor[m], "O": y[m], "E": Ecl[m], "nseq": df.n_distinct_seqs.to_numpy(float)[m]})
                g = d.groupby("donor", sort=False).agg(n=("O", "size"), O=("O", "sum"), E=("E", "sum"), nseq=("nseq", "sum")).reset_index()
                key = ("oas", chain, sc, "all", "primary", "conditional", "main", "positional", f"{chain}{kn}")
                groups.append((key, g.O.to_numpy(float), g.E.to_numpy(float), g.n.to_numpy(float), g.nseq.to_numpy(float)))
        print(f"  {chain} done", flush=True)
    with get_context("fork").Pool(4) as pool:
        for r in pool.imap(run_group, groups, chunksize=1):
            rows.extend(r)
    T_ = pd.DataFrame(rows)
    T_["expectation"] = "empirical (matched mutability x L_bg strata, nt-screened)"
    T_.to_csv(OUT / "estimates_empirical_positional.tsv", sep="\t", index=False)
    s = T_[(T_.estimator == "glmm_marginal")][["chain", "pos_or_pair", "scope", "estimate", "ci_low", "ci_high"]]
    print(s.round(3).to_string(index=False))


E2G = {}


def run_group(args):
    return E2G["m"].process_group(args)


if __name__ == "__main__":
    t0 = time.time()
    stages = [a for a in sys.argv[1:] if a in ("extract", "i51y", "positional")] or ["extract", "i51y", "positional"]
    if "extract" in stages:
        for ch in ("HC", "LC"):
            extract(ch)
        if "test" not in sys.argv:
            pd.concat([pd.read_csv(QCD / f"allele_screen_nt_{c}.tsv", sep="\t") for c in ("HC", "LC")]).to_csv(QCD / "allele_screen_nt.tsv", sep="\t", index=False)
    if "test" in sys.argv:
        sys.exit()
    if "i51y" in stages:
        analyse_i51y()
    if "positional" in stages:
        E2G["m"] = seqproc._load_module("e2m3", "23e2_estimators.py")
        analyse_positional()
    print(f"23m2 wall {time.time() - t0:.0f}s")
