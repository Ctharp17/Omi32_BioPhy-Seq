"""
23t_all_site_enrichment.py -- enrichment at EVERY position of the analysis window (Cole 2026-11-13; display of the same estimators; analysis otherwise frozen).  BioPhy-Seq env.

OAS, primary reads, evidence 'all', conditional mask + allele screen (23d) exactly as 23e (S.clone_arrays rules, applied per position), scopes germline (IGHV3-33 / IGKV3-20, primary)
and family (IGHV3- / IGKV3-).  Broad is run only as a separate broad-only mode (ALLSITE_BROAD=1, 2026-11-18: positional + specific replacement, no silent / R-S; HC all IGHV, LC all IGKV; raw outputs -> qc/full_depth/allsite_broad/, appended by 23t2_append_broad.py); the default germline + family run is unchanged.  Analysis window = IMGT positions from each allele's load-window start (23b _WIN: HC 36-ish, LC 24-ish)
to the IMGT cutoff (HC < 104, LC < 103), i.e. through the end of FR3; no CDR3.  Regions (IMGT): FR1 1-26, CDR1 27-38, FR2 39-55, CDR2 56-65, FR3 66-104.

Per position p (replacement, as 23e):  eligible clone = allele has an S5F share at p and p is in its load window, not conditionally masked, not allele-screen flagged;
  observed y = clone consensus replacement (any aa) at p (clone table consensus_detail, all positions);  expected t = 1-(1-share)^L, L = n_mutations.
Per position and destination aa d reachable by one nt from the allele's germline codon (E_exact > 0 in s5f_imgt_per_substitution_E):  eligible = as above and E_exact(d) > 0;
  y = consensus aa == d;  t = 1-(1-E_exact)^L.   Germline scope: one codon per position;  family: per-allele codons, pooled by (position, d).  Substitutions with summed expected < MIN_EXPECTED
  are flagged (kept = False), not dropped from the table; counts are reported.
Silent (item 6):  per clone and codon, silent = the clone's distinct sequences carrying a synonymous change at that codon exceed CLONE_CONSENSUS_FRAC of its sequences (the 23k definition) and the
  clone's codon-level consensus is not a replacement (a consensus replacement from consensus_detail takes precedence, so the classes are exclusive: replacement / silent / unmutated).  Raw OAS is
  re-walked with 23b's walk() and the 23c clone partition (stage 'extract', like 23m2).  The nt-level allele screen (qc/full_depth/allele_screen_nt.tsv: donor x allele x position x germline codon >
  observed codon) removes flagged silent calls; all usual masks (conditional mask, aa screen) apply to the codon as for replacement.  S5F expectation split by outcome, same code as 08.compute_propensities:
  per codon, E_R = sum p_i s_ib over single-nt changes that change the aa (stops excluded), E_S = same over synonymous changes; share_S = E_S(codon) / sum over the window of E_S (the share_R analogue,
  checked against s5f_imgt_position at every allele x position).  Thinning: replacement t = 1-(1-share_R)^L with L = n_mutations (23e); silent t = 1-(1-share_S)^L_S with L_S = the clone's own number of
  (screened) silent consensus codons in the window (the silent analogue of the replacement load; SILENT_LOAD = 'replacement' uses L = n_mutations instead, written as a sensitivity column).
  Clones stay in both denominators (a clone with a replacement at a codon is not silent there).  R/S = (obs_R/E_R) / (obs_S/E_S) with the estimator applied to R and to S.
Estimators: clone_pooled and glmm_marginal (23_glmm_quad ML on donor-level sums, E > 0 donors) -- point estimates for all sites; donor-bootstrap CIs (23e2.process_group, N_BOOTSTRAP) for the Omi-32
  positions / substitutions; shared donor resamples (B_PCT, glmm refits, all sites) for the CIs of the percentiles; ratio items (R/S, specific/silent) bootstrapped with the same donors for numerator and denominator.
Stages (argv): extract | rs5f | analyze
Outputs: result/full_depth/all_site_positional.tsv, all_site_specific.tsv, all_site_percentiles.tsv; silent_calls_allpos_{HC,LC}.parquet, silent_clones_allpos_{HC,LC}.parquet, s5f_imgt_silent_position.tsv
"""
import csv
import gzip
import os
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

OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
G3 = seqproc._load_module("g3t", "23g3_ising_lbg.py")
S, E1, common = G3.S, G3.E1, G3.common
E2 = seqproc._load_module("e2t", "23e2_estimators.py")
GQ = E2.GQ
B23 = seqproc._load_module("b23t", "23b_oas_full_extract.py")
MH = seqproc._load_module("m23t", "23m_multihit_baseline.py")
C23 = MH.C23
FRAC = cfg.CLONE_CONSENSUS_FRAC
WIN = os.environ.get("S5F_WINDOW_NORM") == "1"          # 23u: window-normalized S5F shares (each allele renormalized over its own load window)
MIN_EXPECTED = float(getattr(cfg, "MIN_EXPECTED", 5.0))
MIN_EXPECTED_SILENT = float(getattr(cfg, "MIN_EXPECTED_SILENT", 10.0))
LOW_PS_PR = 0.05                         # positions whose S5F silent / replacement mass ratio p_S/p_R is below this are excluded from R/S ranking and quoting (baseline artefact, e.g. HC84 = 0.018)
B_ITEM = int(cfg.N_BOOTSTRAP)
B_PCT = 200
SCOPES = ("germline", "family")
BROAD = os.environ.get("ALLSITE_BROAD") == "1"           # broad-only run (2026-11-18): HC all IGHV, LC all IGKV; positional + specific replacement only (NO silent / R-S path); raw outputs -> qc/full_depth/allsite_broad/, appended by 23t2_append_broad.py
NO_SILENT = BROAD                                        # the broad run skips the raw re-walk and every silent / R-S quantity (those columns stay NaN for broad)
SCOPES_RUN = ("broad",) if BROAD else SCOPES
CHAINS_RUN = tuple(c for c in os.environ.get("ALLSITE_CHAINS", "HC,LC").split(",") if c)
BROAD_PREFIX = {"HC": "IGHV", "LC": "IGKV"}
REF = {"HC": "IGHV3-33*01", "LC": "IGKV3-20*01"}
FAMPREF = {"HC": "IGHV3-", "LC": "IGKV3-"}
REGIONS = [("FR1", 1, 26), ("CDR1", 27, 38), ("FR2", 39, 55), ("CDR2", 56, 65), ("FR3", 66, 104)]
AMAP, TARGET, SPEC = S.AMAP, S.TARGET, S.SPEC_NAMES
OMI_POS = {(c, int(ip)): kn for c, d in AMAP.items() for kn, ip in d.items()}            # (chain, imgt int) -> kabat
OMI_SUB = {(c, int(AMAP[c][kn]), TARGET[(c, kn)]): SPEC[(c, kn)] for (c, kn) in SPEC if (c, kn) != ("HC", "51")}


def region_of(p):
    for nm, a, b in REGIONS:
        if a <= p <= b:
            return nm
    return "other"


def rclass(reg):
    return "CDR" if reg.startswith("CDR") else "FR"


# ----------------------------------------------------------------------------------- stage: extract (raw re-walk, silent calls at every codon)
SYN = np.zeros((64, 64), bool)
for _gi, _g in enumerate(MH.CODS):
    for _oi, _o in enumerate(MH.CODS):
        SYN[_gi, _oi] = (_gi != _oi) and MH.AA[_gi] == MH.AA[_oi] and MH.AA[_gi] != "*"


def worker_sil(args):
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
            for chunk in pd.read_csv(fh, usecols=MH.COLS, chunksize=50000, dtype=str, keep_default_na=False, on_bad_lines="skip"):
                cols = {c: chunk[c].tolist() for c in MH.COLS}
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
                        continue
                    v_indel = ("-" in s[:j_end]) or ("-" in g[:j_end])
                    ob = np.full(cut, 255, np.uint8)
                    ge = np.full(cut, 255, np.uint8)
                    for li, lab, sc, gc in w:
                        if li < cut and lab.isdigit():
                            ob[li] = MH.CIDX.get(sc, 255)
                            ge[li] = MH.CIDX.get(gc, 255)
                    rec.append((stem, row_idx, allele, allele.split("*")[0], cols["j_call"][i].split(",")[0].split("*")[0], cols["cdr3_aa"][i], lo, v_indel))
                    obs_l.append(ob)
                    ger_l.append(ge)
    if not rec:
        return donor, None, None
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
    first[code[::-1]] = np.arange(len(code))[::-1]
    vgene_cl = df.v_gene.to_numpy()[first]
    lo_cl = df.lo.to_numpy()[first]
    inscope = np.array([str(v).startswith(FAMPREF[chain]) for v in vgene_cl])
    rows = []
    p0 = int(lo_cl.min())
    for p in range(p0, cut):
        vg, vo = ger[:, p], obs[:, p]
        okc = (vg < 64) & (vo < 64)
        sil = np.zeros(len(vg), bool)
        sil[okc] = SYN[vg[okc], vo[okc]]
        if not sil.any():
            continue
        cnt = np.bincount(code[sil], minlength=ncl)
        called = (cnt > FRAC * ncd) & (p >= lo_cl) & inscope
        if not called.any():
            continue
        sel = sil & called[code]
        k = (code[sel].astype(np.int64) * 4096 + vg[sel].astype(np.int64) * 64 + vo[sel].astype(np.int64))
        u, c = np.unique(k, return_counts=True)
        cl = u // 4096
        o = np.lexsort((-c, cl))
        cl_s, u_s, c_s = cl[o], u[o], c[o]
        firsts = np.r_[True, cl_s[1:] != cl_s[:-1]]
        for cc, uu in zip(cl_s[firsts], u_s[firsts]):
            rows.append((uniq[cc], p, MH.CODS[(uu // 64) % 64], MH.CODS[uu % 64], int(cnt[cc])))
    sil_df = pd.DataFrame(rows, columns=["clone_id", "imgt_pos", "gcod", "ocod", "n_sil_seqs"])
    # ---- total consensus nt-mutation count per clone over its load window (consensus codon changes + silent calls without a consensus change), raw and after the nt-level allele screen
    ua_all, ainv_row = np.unique(df.v_allele.to_numpy(), return_inverse=True)
    cnt_a = np.bincount(code.astype(np.int64) * len(ua_all) + ainv_row, minlength=ncl * len(ua_all)).reshape(ncl, len(ua_all))
    allele_cl = ua_all[cnt_a.argmax(1)]
    dflags = _FLAGS.get(chain, {}).get(donor, [])
    flag_by_pos = {}
    for (fa, fp, fg, fo) in dflags:
        flag_by_pos.setdefault(int(fp), []).append((fa, MH.CIDX[fg], MH.CIDX[fo]))
    sil_idx = {}
    for r_ in rows:
        sil_idx.setdefault(r_[1], []).append(r_)
    Lraw = np.zeros(ncl); Lscr = np.zeros(ncl)
    cl_pos = {u_: i_ for i_, u_ in enumerate(uniq)}
    for p in range(p0, cut):
        vg, vo = ger[:, p], obs[:, p]
        okg, oko = vg < 64, vo < 64
        if not okg.any() or not oko.any():
            continue
        cg = np.bincount(code[okg].astype(np.int64) * 64 + vg[okg], minlength=ncl * 64).reshape(ncl, 64)
        gbest, gok = cg.argmax(1), cg.max(1) > 0
        co = np.bincount(code[oko].astype(np.int64) * 64 + vo[oko], minlength=ncl * 64).reshape(ncl, 64)
        best, bc = co.argmax(1), co.max(1)
        use = gok & (bc > FRAC * ncd) & (best != gbest) & (p >= lo_cl)
        Kp = np.where(use, MH.HAM[best, gbest], 0).astype(float)
        Ks = Kp.copy()
        for (fa, gi, oi) in flag_by_pos.get(p, []):
            fl = use & (allele_cl == fa) & (gbest == gi) & (best == oi)
            Ks[fl] = 0.0
        for r_ in sil_idx.get(p, []):
            ci_ = cl_pos[r_[0]]
            if Kp[ci_] == 0:                                   # silent call without a consensus codon change
                gi, oi = MH.CIDX[r_[2]], MH.CIDX[r_[3]]
                k_ = float(MH.HAM[gi, oi])
                Kp[ci_] += k_
                if not any((fa == allele_cl[ci_] and g_ == gi and o_ == oi) for (fa, g_, o_) in flag_by_pos.get(p, [])):
                    Ks[ci_] += k_
        Lraw += Kp; Lscr += Ks
    cl_df = pd.DataFrame({"clone_id": uniq[inscope], "n_distinct_seqs": ncd[inscope], "L_nt_raw": Lraw[inscope], "L_nt_screened": Lscr[inscope]})
    return donor, sil_df, cl_df


_FLAGS = {}


def stage_extract():
    for chain in ("HC", "LC"):
        t0 = time.time()
        MH.setup(chain)
        fl_ = pd.read_csv(QCD / f"allele_screen_nt_{chain}.tsv", sep="\t")
        _FLAGS[chain] = {d_: list(zip(g_.allele, g_.imgt_pos.astype(int), g_.germline_codon, g_.observed_codon)) for d_, g_ in fl_.groupby("donor_id")}
        jobs = MH.donor_jobs(chain)
        if "test" in sys.argv:
            jobs = jobs[len(jobs) // 2: len(jobs) // 2 + 3]
        print(f"{chain}: {len(jobs)} donors", flush=True)
        sils, cls = [], []
        with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
            for k, (d, s_, c_) in enumerate(pool.imap_unordered(worker_sil, jobs), 1):
                if s_ is not None:
                    sils.append(s_); cls.append(c_)
                if k % 10 == 0 or k == len(jobs):
                    print(f"  {chain} {k}/{len(jobs)} {time.time() - t0:.0f}s", flush=True)
        sil = pd.concat(sils, ignore_index=True)
        cl = pd.concat(cls, ignore_index=True)
        suffix = "_test" if "test" in sys.argv else ""
        sil.to_parquet(OUT / f"silent_calls_allpos_{chain}{suffix}.parquet", index=False)
        cl.to_parquet(OUT / f"silent_clones_allpos_{chain}{suffix}.parquet", index=False)
        print(f"{chain}: {len(sil):,} silent (clone, codon) calls in {len(cl):,} family-scope clones; {time.time() - t0:.0f}s", flush=True)


# ----------------------------------------------------------------------------------- stage: rs5f (S5F split by outcome; same code as 08.compute_propensities)
def stage_rs5f():
    S6 = seqproc._load_module("s6t", "23a6_s5f_imgt.py")
    d08 = S6.d08
    CODON = d08.CODON
    G = common.germline_imgt()
    P0 = pd.read_csv(OUT / "s5f_imgt_position.tsv", sep="\t", dtype={"imgt_pos": str})
    ref = {(r.germline_allele, r.imgt_pos): r.p_pos_replacement_share for r in P0[P0.chain.isin(["HC", "LC"])].itertuples()}
    rows, worst = [], 0.0
    for (ck, allele) in sorted(G):
        if not allele.startswith(FAMPREF[ck]):
            continue
        nt_ref = d08.get_nt_ref()
        ref_table, pos_cols = d08.get_kabat_ref(ck)
        mut, sub = d08.get_s5f(ck)
        seq = nt_ref.get(allele); row = ref_table.get(allele)
        if seq is None or row is None:
            continue
        seq = seq.upper()
        labels = d08.kabat_order(row, pos_cols)
        win = d08.analyzable_window_codons(labels, ck)
        if not win:
            continue
        idx = [i for ci in win for i in (ci * 3, ci * 3 + 1, ci * 3 + 2) if i < len(seq)]
        mu = {i: mut.get(d08.ctx5(seq, i), 0.0) for i in idx}
        mut_total = sum(mu.values())
        if mut_total == 0:
            continue
        rep, sil, nopt = {}, {}, {}
        for ci in win:
            cod = seq[ci * 3:ci * 3 + 3]
            if len(cod) < 3 or CODON.get(cod, "X") not in "ACDEFGHIKLMNPQRSTVWY":
                continue
            g_aa = CODON[cod]
            r_, s_, n_ = 0.0, 0.0, 0
            for j in range(3):
                nt_i = ci * 3 + j
                if nt_i not in mu:
                    continue
                p_i = mu[nt_i] / mut_total
                ctx = d08.ctx5(seq, nt_i)
                if ctx not in sub.columns:
                    continue
                for b in "ACGT":
                    if b == cod[j]:
                        continue
                    dest = CODON.get(cod[:j] + b + cod[j + 1:], "X")
                    if dest in ("*", "X"):
                        continue
                    s_ib = sub.loc[b, ctx] if b in sub.index else 0.0
                    if dest == g_aa:
                        s_ += p_i * s_ib; n_ += 1
                    else:
                        r_ += p_i * s_ib
            rep[ci], sil[ci], nopt[ci] = r_, s_, n_
        rt, st_ = sum(rep.values()), sum(sil.values())
        if rt == 0:
            continue
        for ci in rep:
            lab = labels[ci]
            shR = rep[ci] / rt
            worst = max(worst, abs(shR - ref.get((allele, lab), np.nan)) if (allele, lab) in ref else 0.0)
            rows.append((allele, ck, lab, CODON[seq[ci * 3:ci * 3 + 3]], sil[ci], (sil[ci] / st_) if st_ > 0 else 0.0, nopt[ci], shR))
    T = pd.DataFrame(rows, columns=["germline_allele", "chain", "imgt_pos", "germline_aa", "silent_propensity_raw", "p_pos_silent_share", "n_silent_single_nt_options", "p_pos_replacement_share_check"])
    T.to_csv(OUT / "s5f_imgt_silent_position.tsv", sep="\t", index=False)
    print(f"{len(T)} allele x position rows; max |replacement share (recomputed) - s5f_imgt_position| = {worst:.2e}")
    assert worst < 1e-9, "recomputed replacement shares differ from s5f_imgt_position"
    print(T.groupby("chain").agg(alleles=("germline_allele", "nunique"), no_silent_option=("n_silent_single_nt_options", lambda x: int((x == 0).sum()))))


# ----------------------------------------------------------------------------------- stage: rs5f_nt (replacement / silent per-nt-mutation probabilities over the OBSERVED window)
def stage_rs5f_nt():
    """p_R, p_S (and p_stop) per codon = sum over the codon's single-nt changes of p_i * s_ib (p_i = mu_i / mu over the allele's OBSERVED window [load-window start, IMGT cutoff)),
    split by the outcome of the change (replacement / synonymous / stop), plus p_cd per destination aa.  An nt mutation landing in the window hits codon c with outcome R / S with these probabilities, so
    the expected number of codons with >= 1 replacement (silent) after L window nt mutations is 1-(1-p_R)^L (1-(1-p_S)^L) -- the same exposure L for both outcomes."""
    S6 = seqproc._load_module("s6t2", "23a6_s5f_imgt.py")
    d08 = S6.d08
    CODON = d08.CODON
    B23.init_globals()
    G = common.germline_imgt()
    rows, subrows = [], []
    for (ck, allele) in sorted(G):
        if not allele.startswith(FAMPREF[ck]):
            continue
        nt_ref = d08.get_nt_ref()
        ref_table, pos_cols = d08.get_kabat_ref(ck)
        mut, sub = d08.get_s5f(ck)
        seq = nt_ref.get(allele); row = ref_table.get(allele)
        if seq is None or row is None:
            continue
        seq = seq.upper()
        labels = d08.kabat_order(row, pos_cols)
        win = d08.analyzable_window_codons(labels, ck)
        lo = B23._WIN.get((ck, allele), 36 if ck == "HC" else 24)
        win = [ci for ci in win if common.imgt_int(labels[ci]) >= lo]
        if not win:
            continue
        idx = [i for ci in win for i in (ci * 3, ci * 3 + 1, ci * 3 + 2) if i < len(seq)]
        mu = {i: mut.get(d08.ctx5(seq, i), 0.0) for i in idx}
        mt = sum(mu.values())
        if mt == 0:
            continue
        for ci in win:
            cod = seq[ci * 3:ci * 3 + 3]
            if len(cod) < 3 or CODON.get(cod, "X") not in "ACDEFGHIKLMNPQRSTVWY":
                continue
            g_aa = CODON[cod]
            pR = pS = pX = 0.0
            for j in range(3):
                nt_i = ci * 3 + j
                if nt_i not in mu:
                    continue
                p_i = mu[nt_i] / mt
                ctx = d08.ctx5(seq, nt_i)
                if ctx not in sub.columns:
                    continue
                for b in "ACGT":
                    if b == cod[j]:
                        continue
                    dest = CODON.get(cod[:j] + b + cod[j + 1:], "X")
                    s_ib = sub.loc[b, ctx] if b in sub.index else 0.0
                    if dest in ("*", "X"):
                        pX += p_i * s_ib
                    elif dest == g_aa:
                        pS += p_i * s_ib
                    else:
                        pR += p_i * s_ib
                        subrows.append((allele, ck, labels[ci], dest, p_i * s_ib))
            rows.append((allele, ck, labels[ci], g_aa, pR, pS, pX, mt))
    T = pd.DataFrame(rows, columns=["germline_allele", "chain", "imgt_pos", "germline_aa", "p_R", "p_S", "p_stop", "window_mutability_mass"])
    Sd = pd.DataFrame(subrows, columns=["germline_allele", "chain", "imgt_pos", "dest_aa", "p_cd"]).groupby(["germline_allele", "chain", "imgt_pos", "dest_aa"], as_index=False).p_cd.sum()
    T.to_csv(OUT / "s5f_imgt_rs_exposure.tsv", sep="\t", index=False)
    Sd.to_csv(OUT / "s5f_imgt_rs_per_substitution.tsv", sep="\t", index=False)
    tot = T.groupby(["germline_allele", "chain"])[["p_R", "p_S", "p_stop"]].sum()
    print(f"{len(T)} allele x position rows; per allele sum over the window of p_R / p_S / p_stop (should sum to ~1):")
    print(tot.assign(total=tot.sum(1)).groupby("chain").agg(["mean", "min", "max"]).round(3).T.to_string())


# ----------------------------------------------------------------------------------- stage: exposure (replacement and silent with the SAME exposure L = total window nt mutations)
def attach_nt(C):
    chain = C.chain
    T = pd.read_csv(OUT / "s5f_imgt_rs_exposure.tsv", sep="\t", dtype={"imgt_pos": str})
    T = T[(T.chain == chain) & T.germline_allele.isin(C.ua) & T.imgt_pos.str.fullmatch(r"\d+")].assign(p=lambda d: d.imgt_pos.astype(int))
    C.pR = T.pivot(index="germline_allele", columns="p", values="p_R").reindex(C.ua)
    C.pS = T.pivot(index="germline_allele", columns="p", values="p_S").reindex(C.ua)
    C.pstop = T.pivot(index="germline_allele", columns="p", values="p_stop").reindex(C.ua)
    Sd = pd.read_csv(OUT / "s5f_imgt_rs_per_substitution.tsv", sep="\t", dtype={"imgt_pos": str})
    Sd = Sd[(Sd.chain == chain) & Sd.germline_allele.isin(C.ua) & Sd.imgt_pos.str.fullmatch(r"\d+")].assign(p=lambda d: d.imgt_pos.astype(int))
    C.pCD = {k: g.set_index("germline_allele").p_cd.reindex(C.ua).fillna(0.0).to_numpy() for k, g in Sd.groupby(["p", "dest_aa"])}
    cl = pd.read_parquet(OUT / f"silent_clones_allpos_{chain}.parquet")
    rowof = pd.Series(np.arange(len(C.df)), index=C.df.clone_id.to_numpy())
    rows = rowof.reindex(cl.clone_id.to_numpy()).to_numpy()
    ok = ~np.isnan(rows)
    C.Lnt = np.full(len(C.df), np.nan); C.Lnt_raw = np.full(len(C.df), np.nan)
    C.Lnt[rows[ok].astype(int)] = cl.L_nt_screened.to_numpy()[ok]
    C.Lnt_raw[rows[ok].astype(int)] = cl.L_nt_raw.to_numpy()[ok]
    print(f"  {chain}: L_nt (screened) mean {np.nanmean(C.Lnt):.2f}, median {np.nanmedian(C.Lnt):.0f}; replacement n_mutations mean {C.L.mean():.2f}", flush=True)


def pcts_fn(vals_pt, ok, labels_cls, labels_reg, i, bvals=None):
    def one(vec):
        sel = ok & np.isfinite(vec)
        sel_i = sel.copy(); sel_i[i] = False
        x = vec[i]
        return (pct_rank(vec[sel_i], x), pct_rank(vec[sel_i & (labels_cls == labels_cls[i])], x), pct_rank(vec[sel_i & (labels_reg == labels_reg[i])], x))
    pt = one(vals_pt)
    if bvals is None:
        return pt, [(np.nan, np.nan)] * 3
    bb = np.array([one(bvals[b]) for b in range(len(bvals))])
    ci = [(np.nanpercentile(bb[:, j], 2.5), np.nanpercentile(bb[:, j], 97.5)) if np.isfinite(bb[:, j]).sum() >= 50 else (np.nan, np.nan) for j in range(3)]
    return pt, ci


def stage_exposure():
    t0 = time.time()
    import shutil
    for nm in ("all_site_positional", "all_site_specific", "all_site_percentiles"):
        if not (OUT / f"{nm}_pre_exposure.tsv").exists():
            shutil.copy(OUT / f"{nm}.tsv", OUT / f"{nm}_pre_exposure.tsv")          # pre-exposure version (replacement-load / own-silent-load silent), kept
    P0 = pd.read_csv(OUT / "all_site_positional_pre_exposure.tsv", sep="\t", keep_default_na=False, na_values=[""])
    S0 = pd.read_csv(OUT / "all_site_specific_pre_exposure.tsv", sep="\t", keep_default_na=False, na_values=[""])
    PC0 = pd.read_csv(OUT / "all_site_percentiles_pre_exposure.tsv", sep="\t", keep_default_na=False, na_values=[""])
    SPEC_NT = []
    newP, newS, newPC, POOL, CMP, HC84 = [], [], [], [], [], []
    ITEMS = []
    for chain in ("HC", "LC"):
        C = Chain(chain)
        attach_nt(C)
        a = C.acode
        n = len(C.df)
        Lnt_f = np.nan_to_num(C.Lnt)
        DATA = {sc: {"R": {}, "S": {}, "Slrep": {}, "SPN": {}} for sc in SCOPES}
        for p in C.positions:
            ok, cons, y, t, elig_s, ys, ts, ts_rep = C.position_arrays(p)
            pR = C.pR[p].to_numpy()[a] if p in C.pR.columns else np.full(n, np.nan)
            pS = C.pS[p].to_numpy()[a] if p in C.pS.columns else np.full(n, np.nan)
            have = ~np.isnan(C.Lnt)
            eR = ok & ~np.isnan(pR) & (pR > 0) & have
            eS = ok & ~np.isnan(pS) & (pS > 0) & have & C.sil_matched
            tR = 1 - (1 - np.nan_to_num(pR)) ** Lnt_f
            tS = 1 - (1 - np.nan_to_num(pS)) ** Lnt_f
            for sc in SCOPES:
                DATA[sc]["R"][p] = C.sums(C.mem[sc] & eR, y, tR)
                DATA[sc]["S"][p] = C.sums(C.mem[sc] & eS, ys, tS)
                DATA[sc]["Slrep"][p] = C.sums(C.mem[sc] & elig_s, ys, ts_rep)
            for (c_, p_, d_), nm in OMI_SUB.items():
                if c_ != chain or p_ != p or (p, d_) not in C.pCD:
                    continue
                pc = C.pCD[(p, d_)][a]
                e = ok & (pc > 0) & have
                tt = 1 - (1 - pc) ** Lnt_f
                for sc in SCOPES:
                    DATA[sc]["SPN"][(p, d_)] = C.sums(C.mem[sc] & e, ((cons == d_) & e).astype(float), tt)
        print(f"{chain}: arrays built {time.time() - t0:.0f}s", flush=True)
        ref_allele = REF[chain]
        for sc in SCOPES:
            D = DATA[sc]
            Ps = P0[(P0.chain == chain) & (P0.scope == sc)].set_index("imgt_pos")
            pos_list = sorted(p for p in Ps.index if p in D["R"] and D["R"][p][0].sum() > 0)
            # ---- point estimates, all sites
            rec = {}
            for p in pos_list:
                nR, OR, ER = D["R"][p]; nS, OS, ES = D["S"][p]; nL, OL, EL = D["Slrep"][p]
                R_cp, R_gl = pooled(OR, ER), fit_glmm(OR, ER)
                hasS = nS.sum() > 0
                S_cp, S_gl = (pooled(OS, ES), fit_glmm(OS, ES)) if hasS else (np.nan, np.nan)
                hasL = nL.sum() > 0
                L_cp, L_gl = (pooled(OL, EL), fit_glmm(OL, EL)) if hasL else (np.nan, np.nan)
                Rf_cp, Rf_gl = Ps.loc[p, "enr_R_clone_pooled"], Ps.loc[p, "enr_R_glmm_marginal"]
                rec[p] = dict(imgt_pos=p, chain=chain, scope=sc, enr_R_nt_clone_pooled=R_cp, enr_R_nt_glmm_marginal=R_gl, E_R_nt=float(ER.sum()),
                              obs_S_nt=float(OS.sum()), E_S_nt=float(ES.sum()), enr_S_nt_clone_pooled=S_cp, enr_S_nt_glmm_marginal=S_gl,
                              r_over_s_nt_clone_pooled=(R_cp / S_cp if np.isfinite(S_cp) and S_cp > 0 else np.nan), r_over_s_nt_glmm_marginal=(R_gl / S_gl if np.isfinite(S_gl) and S_gl > 0 else np.nan),
                              E_S_Lrep=float(EL.sum()), enr_S_Lrep_clone_pooled=L_cp, enr_S_Lrep_glmm_marginal=L_gl,
                              r_over_s_Lrep_clone_pooled=(Rf_cp / L_cp if np.isfinite(L_cp) and L_cp > 0 else np.nan), r_over_s_Lrep_glmm_marginal=(Rf_gl / L_gl if np.isfinite(L_gl) and L_gl > 0 else np.nan),
                              flag_E_S_nt_below_min=bool(ES.sum() < MIN_EXPECTED_SILENT))
            Pn = pd.DataFrame(rec.values())
            wcnt = pd.Series(C.alleles[C.mem[sc]]).value_counts().reindex(C.ua).fillna(0.0).to_numpy()
            def wmean(tab, p):
                col = tab[p].to_numpy() if p in tab.columns else np.full(len(C.ua), np.nan)
                okc = ~np.isnan(col)
                return float((col[okc] * wcnt[okc]).sum() / wcnt[okc].sum()) if wcnt[okc].sum() > 0 else np.nan
            Pn["p_R_scope"] = [wmean(C.pR, p) for p in Pn.imgt_pos]
            Pn["p_S_scope"] = [wmean(C.pS, p) for p in Pn.imgt_pos]
            Pn["p_S_over_p_R"] = Pn.p_S_scope / Pn.p_R_scope
            Pn["flag_low_silent_baseline"] = Pn.p_S_over_p_R < LOW_PS_PR
            newP.append(Pn)
            # ---- pooled sanity checks (silent / replacement enrichment pooled over all positions of the chain and scope), donor-bootstrap CI
            def donor_tot(key, idx=None):
                O = sum(D[key][p][1] for p in pos_list if p in D[key] and (idx is None or p in idx))
                E = sum(D[key][p][2] for p in pos_list if p in D[key] and (idx is None or p in idx))
                return O, E
            cls_of = {p: rclass(region_of(p)) for p in pos_list}
            pooled_defs = {"R_nt": ("R", None), "S_nt": ("S", None), "S_Lrep": ("Slrep", None), "S_nt_CDR": ("S", {p for p in pos_list if cls_of[p] == "CDR"}), "S_nt_FR": ("S", {p for p in pos_list if cls_of[p] == "FR"})}
            O_S_sil = sum(sum(0 for _ in [0]) for _ in [0])
            rng = np.random.default_rng(cfg.RANDOM_SEED + 555 + (chain == "LC") + 10 * (sc == "family"))
            dm = np.zeros(C.D, bool)
            for p in pos_list:
                dm |= D["R"][p][0] > 0
            didx = np.flatnonzero(dm)
            rs_ = [didx[rng.integers(0, len(didx), len(didx))] for _ in range(2000)]
            for nm_, (key, idx) in pooled_defs.items():
                O, E = donor_tot(key, idx)
                vals = np.array([O[r].sum() / E[r].sum() for r in rs_]) if E.sum() > 0 else np.array([np.nan])
                POOL.append(dict(chain=chain, scope=sc, quantity=nm_, observed=float(O.sum()), expected=float(E.sum()), pooled_enrichment=float(O.sum() / E.sum()) if E.sum() > 0 else np.nan,
                                 ci_low=float(np.nanpercentile(vals, 2.5)), ci_high=float(np.nanpercentile(vals, 97.5)), n_positions=len(pos_list)))
            # the two earlier exposures for silent, from the stored tables (replacement-load and own-silent-load)
            for nm_, ocol, ecol in (("S_Lsil(own silent load; earlier primary)", "obs_S", "E_S"),):
                O_ = Ps.loc[pos_list, ocol].sum(); E_ = Ps.loc[pos_list, ecol].sum()
                POOL.append(dict(chain=chain, scope=sc, quantity=nm_, observed=float(O_), expected=float(E_), pooled_enrichment=float(O_ / E_), ci_low=np.nan, ci_high=np.nan, n_positions=len(pos_list)))
            # ---- item CIs (Omi-32 positions and substitutions), 2000 donor resamples refitting numerator and denominator on the same donors
            tasks = []
            for (c_, p_), kn in OMI_POS.items():
                if c_ != chain or p_ not in D["R"]:
                    continue
                nR, OR, ER = D["R"][p_]; nS, OS, ES = D["S"][p_]
                m_ = (nR > 0) | (nS > 0)
                tasks.append((("R_nt", p_, ""), (OR[m_], ER[m_]), (None, None), 1))
                if nS.sum() > 0:
                    tasks.append((("S_nt", p_, ""), (OS[m_], ES[m_]), (None, None), 2))
                    tasks.append((("r_over_s_nt", p_, ""), (OR[m_], ER[m_]), (OS[m_], ES[m_]), 3))
            for (c_, p_, d_), nm in OMI_SUB.items():
                if c_ != chain or (p_, d_) not in D["SPN"]:
                    continue
                n_, O_, E_ = D["SPN"][(p_, d_)]; nS, OS, ES = D["S"][p_]
                m_ = (n_ > 0) | (nS > 0)
                tasks.append((("spec_nt", p_, d_), (O_[m_], E_[m_]), (None, None), 4))
                if nS.sum() > 0:
                    tasks.append((("spec_nt_over_S_nt", p_, d_), (O_[m_], E_[m_]), (OS[m_], ES[m_]), 5))
            targs = [(t_[0], t_[1], t_[2], cfg.RANDOM_SEED + 1000 * t_[0][1] + t_[3] + 77) for t_ in tasks]
            with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
                rr = pool.map(_item_boot, targs, chunksize=1)
            for nm_, vn, vd in rr:
                q, p_, d_ = nm_
                if q in ("R_nt", "S_nt", "spec_nt"):
                    vals = vn
                else:
                    vals = vn / vd
                v = vals[np.isfinite(vals)]
                ITEMS.append(dict(chain=chain, scope=sc, quantity=q, imgt_pos=p_, dest_aa=d_, ci_low=float(np.percentile(v, 2.5)), ci_high=float(np.percentile(v, 97.5)), B=len(v)))
            for (p_, d_), (n_, O_, E_) in D["SPN"].items():
                S_gl = Pn.set_index("imgt_pos").loc[p_, "enr_S_nt_glmm_marginal"] if p_ in Pn.imgt_pos.values else np.nan
                g_ = fit_glmm(O_, E_)
                SPEC_NT.append(dict(chain=chain, scope=sc, imgt_pos=p_, dest_aa=d_, enr_spec_nt_clone_pooled=pooled(O_, E_), enr_spec_nt_glmm_marginal=g_, E_spec_nt=float(E_.sum()),
                                    spec_nt_over_S_nt_glmm_marginal=(g_ / S_gl if np.isfinite(S_gl) and S_gl > 0 else np.nan)))
            print(f"  {chain} {sc}: point estimates, pooled checks, item CIs done {time.time() - t0:.0f}s", flush=True)
            # ---- percentile CIs for the primary exposure (200 shared resamples, glmm refits at every site)
            mats = {"R": ([D["R"][p][1] for p in pos_list], [D["R"][p][2] for p in pos_list]), "S": ([D["S"][p][1] for p in pos_list], [D["S"][p][2] for p in pos_list])}
            rng2 = np.random.default_rng(cfg.RANDOM_SEED + 99 + (chain == "LC") + 10 * (sc == "family"))
            idxs = [didx[rng2.integers(0, len(didx), len(didx))] for _ in range(B_PCT)]
            _BS["mats"], _BS["idx"] = mats, idxs
            with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
                reps = pool.map(_boot_rep, [(b,) for b in range(B_PCT)], chunksize=4)
            R_b = np.stack([r["R"] for r in reps]); S_b = np.stack([r["S"] for r in reps])
            RS_b = R_b / S_b
            pidx = {p: i for i, p in enumerate(pos_list)}
            regs = np.array([region_of(p) for p in pos_list]); cls_ = np.array([rclass(r) for r in regs])
            kept_R = np.array([Ps.loc[p, "E_R"] >= MIN_EXPECTED for p in pos_list])
            Pn_i = Pn.set_index("imgt_pos")
            S_ok = np.array([(Pn_i.loc[p, "E_S_nt"] >= MIN_EXPECTED_SILENT) for p in pos_list])
            S_ok_old = np.array([(Ps.loc[p, "E_S"] >= MIN_EXPECTED_SILENT) and (not Ps.loc[p, "flag_no_silent_option"]) for p in pos_list])
            S_ok_lrep = np.array([(Pn_i.loc[p, "E_S_Lrep"] >= MIN_EXPECTED_SILENT) for p in pos_list])
            lowps = np.array([bool(Pn_i.loc[p, "flag_low_silent_baseline"]) for p in pos_list])
            vec = lambda col, df_=Pn_i: np.array([df_.loc[p, col] for p in pos_list])
            vec_old = lambda col: np.array([Ps.loc[p, col] for p in pos_list])
            specs = [("silent_nt_glmm_marginal", vec("enr_S_nt_glmm_marginal"), kept_R & S_ok, S_b), ("r_over_s_nt_glmm_marginal", vec("r_over_s_nt_glmm_marginal"), kept_R & S_ok & ~lowps, RS_b),
                     ("r_over_s_Lsil_glmm_marginal", vec_old("r_over_s_glmm_marginal"), kept_R & S_ok_old & ~lowps, None), ("r_over_s_Lrep_glmm_marginal", vec("r_over_s_Lrep_glmm_marginal"), kept_R & S_ok_lrep & ~lowps, None),
                     ("silent_Lsil_glmm_marginal", vec_old("enr_S_glmm_marginal"), kept_R & S_ok_old, None), ("silent_Lrep_glmm_marginal", vec("enr_S_Lrep_glmm_marginal"), kept_R & S_ok_lrep, None)]
            for qname, vals, okm, bv in specs:
                for (c_, p_), kn in OMI_POS.items():
                    if c_ != chain or p_ not in pidx:
                        continue
                    i = pidx[p_]
                    pt, ci = pcts_fn(vals, okm, cls_, regs, i, bv)
                    newPC.append(dict(table="omi32", chain=chain, scope=sc, metric=qname, item=f"{chain}{kn}", imgt_pos=p_, dest_aa="", region=regs[i], region_class=cls_[i], value=vals[i],
                                      rank_set_n=int((okm & np.isfinite(vals)).sum()), pctile_overall=pt[0], pctile_overall_ci_low=ci[0][0], pctile_overall_ci_high=ci[0][1], pctile_within_class=pt[1],
                                      pctile_within_class_ci_low=ci[1][0], pctile_within_class_ci_high=ci[1][1], pctile_within_region=pt[2], pctile_within_region_ci_low=ci[2][0], pctile_within_region_ci_high=ci[2][1],
                                      item_in_rank_set=bool(okm[i] and np.isfinite(vals[i]))))
                order = np.argsort(-np.where(okm & np.isfinite(vals), vals, -np.inf))[:10]
                for r_, i in enumerate(order, 1):
                    newPC.append(dict(table="top10", chain=chain, scope=sc, metric=qname, rank=r_, item=(f"{chain}{OMI_POS[(chain, pos_list[i])]}" if (chain, pos_list[i]) in OMI_POS else f"IMGT {pos_list[i]}"),
                                      imgt_pos=pos_list[i], dest_aa="", region=regs[i], region_class=cls_[i], value=vals[i]))
            # excluded-from-ranking counts (E_S < MIN_EXPECTED_SILENT) per exposure
            POOL.append(dict(chain=chain, scope=sc, quantity="positions with summed E_S < MIN_EXPECTED_SILENT (excluded from ranking): nt / own-silent-load / replacement-load",
                             observed=float((~S_ok).sum()), expected=float((~S_ok_old).sum()), pooled_enrichment=float((~S_ok_lrep).sum()), ci_low=np.nan, ci_high=np.nan, n_positions=len(pos_list)))
            # ---- HC84 / per-site silent baseline check
            germ_ref = C.germ.loc[ref_allele] if ref_allele in C.germ.index else None
            if chain == "HC":
                allel_ref = C.ua.tolist().index(ref_allele) if ref_allele in C.ua.tolist() else None
                for p in pos_list:
                    cod_ref = ""
                    gr = germ_ref[p] if germ_ref is not None and p in germ_ref.index else ""
                    row = Pn_i.loc[p]
                    HC84.append(dict(scope=sc, imgt_pos=p, omi32_name=(f"HC{OMI_POS[(chain, p)]}" if (chain, p) in OMI_POS else ""), ref_germline_aa=gr,
                                     p_R_ref=(float(C.pR[p].iloc[allel_ref]) if allel_ref is not None and p in C.pR.columns else np.nan), p_S_ref=(float(C.pS[p].iloc[allel_ref]) if allel_ref is not None and p in C.pS.columns else np.nan),
                                     p_stop_ref=(float(C.pstop[p].iloc[allel_ref]) if allel_ref is not None and p in C.pstop.columns else np.nan),
                                     obs_S=row.obs_S_nt, E_S_nt=row.E_S_nt, enr_S_nt_glmm=row.enr_S_nt_glmm_marginal, enr_S_nt_clone_pooled=row.enr_S_nt_clone_pooled, E_S_Lrep=row.E_S_Lrep, enr_S_Lrep_clone_pooled=row.enr_S_Lrep_clone_pooled,
                                     enr_S_Lsil_clone_pooled=Ps.loc[p, "enr_S_clone_pooled"], E_S_Lsil=Ps.loc[p, "E_S"]))
    Pn = pd.concat(newP, ignore_index=True)
    ITm = pd.DataFrame(ITEMS)
    # ---------------- merge into the stored tables
    P = P0.copy()
    ren = {"enr_S_clone_pooled": "enr_S_Lsil_clone_pooled", "enr_S_glmm_marginal": "enr_S_Lsil_glmm_marginal", "r_over_s_clone_pooled": "r_over_s_Lsil_clone_pooled", "r_over_s_glmm_marginal": "r_over_s_Lsil_glmm_marginal",
           "enr_S_glmm_marginal_ci_low": "enr_S_Lsil_glmm_marginal_ci_low", "enr_S_glmm_marginal_ci_high": "enr_S_Lsil_glmm_marginal_ci_high",
           "r_over_s_glmm_marginal_ci_low": "r_over_s_Lsil_glmm_marginal_ci_low", "r_over_s_glmm_marginal_ci_high": "r_over_s_Lsil_glmm_marginal_ci_high",
           "obs_S": "obs_S", "E_S": "E_S_Lsil", "enr_S_clone_pooled_Lrep": "enr_S_Lrep_clone_pooled_stored",
           "flag_E_S_below_min": "flag_E_S_Lsil_below_min", "n_clones_silent_eligible": "n_clones_silent_eligible_Lsil"}
    if "r_over_s_Lsil_glmm_marginal" not in P.columns:
        P = P.rename(columns={k: v for k, v in ren.items() if k in P.columns})
    P = P.merge(Pn.drop(columns=[]), on=["chain", "scope", "imgt_pos"], how="left", suffixes=("", "_dup"))
    for q, base in (("R_nt", "enr_R_nt_glmm_marginal"), ("S_nt", "enr_S_nt_glmm_marginal"), ("r_over_s_nt", "r_over_s_nt_glmm_marginal"), ("spec_nt", None)):
        if base is None:
            continue
        s_ = ITm[ITm.quantity == q].set_index(["chain", "scope", "imgt_pos"])
        P[base + "_ci_low"] = [s_.ci_low.get((r.chain, r.scope, r.imgt_pos), np.nan) for r in P.itertuples()]
        P[base + "_ci_high"] = [s_.ci_high.get((r.chain, r.scope, r.imgt_pos), np.nan) for r in P.itertuples()]
    P["flag_E_S_nt_below_min"] = P.flag_E_S_nt_below_min.fillna(True)
    P.to_csv(OUT / "all_site_positional.tsv", sep="\t", index=False)
    S = S0.copy()
    if "spec_over_silent_Lsil_glmm_marginal" not in S.columns:
        S = S.rename(columns={c: c.replace("spec_over_silent_glmm_marginal", "spec_over_silent_Lsil_glmm_marginal") for c in S.columns if c.startswith("spec_over_silent_glmm_marginal")})
        S = S.rename(columns={"enr_S_glmm_marginal_at_codon": "enr_S_Lsil_glmm_marginal_at_codon"})
    SN = pd.DataFrame(SPEC_NT)
    for q, col in (("spec_nt", "enr_spec_nt_glmm_marginal"), ("spec_nt_over_S_nt", "spec_nt_over_S_nt_glmm_marginal")):
        s_ = ITm[ITm.quantity == q].set_index(["chain", "scope", "imgt_pos", "dest_aa"])
        SN[col + "_ci_low"] = [s_.ci_low.get((r.chain, r.scope, r.imgt_pos, r.dest_aa), np.nan) for r in SN.itertuples()]
        SN[col + "_ci_high"] = [s_.ci_high.get((r.chain, r.scope, r.imgt_pos, r.dest_aa), np.nan) for r in SN.itertuples()]
    S = S.merge(SN, on=["chain", "scope", "imgt_pos", "dest_aa"], how="left")
    S.to_csv(OUT / "all_site_specific.tsv", sep="\t", index=False)
    PCold = PC0.copy()
    PCold["metric"] = PCold.metric.replace({"r_over_s_glmm_marginal": "r_over_s_Lsil_glmm_marginal"}) if "r_over_s_Lsil_glmm_marginal" not in set(PCold.metric) else PCold.metric
    PCnew = pd.concat([PCold[~PCold.metric.isin(set(pd.DataFrame(newPC).metric))], pd.DataFrame(newPC)], ignore_index=True)
    PCnew.to_csv(OUT / "all_site_percentiles.tsv", sep="\t", index=False)
    pool = pd.DataFrame(POOL)
    pool.to_csv(OUT / "all_site_exposure_pooled_checks.tsv", sep="\t", index=False)
    pd.DataFrame(HC84).to_csv(QCD / "all_site_silent_baseline_germline_hc.tsv", sep="\t", index=False)
    ITm.to_csv(QCD / "all_site_exposure_item_cis.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200)
    print(pool[~pool.quantity.str.startswith("positions")].round(3).to_string(index=False))
    print(f"23t exposure wall {time.time() - t0:.0f}s")


# ----------------------------------------------------------------------------------- stage: analyze
def fit_glmm(O, E):
    ok = E > 0
    if ok.sum() < 10:
        return np.nan
    r = GQ.fit(O[ok], E[ok])
    return float(np.exp(r["marginal_log"])) if r is not None else np.nan


def pooled(O, E):
    return float(O.sum() / E.sum()) if E.sum() > 0 else np.nan


def pct_rank(vals, x):
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    return float(100 * (v < x).mean()) if len(v) and np.isfinite(x) else np.nan


class Chain:
    """per chain: family-scope clone arrays, per-position donor-level sums for both scopes"""

    def __init__(self, chain):
        t0 = time.time()
        self.chain = chain
        df = E1.load("oas", chain, "primary")
        df = df[df.v_gene.str.startswith(BROAD_PREFIX[chain] if BROAD else FAMPREF[chain])].reset_index(drop=True)
        self.df = df
        n = len(df)
        self.alleles = df.v_allele.to_numpy()
        self.acode, self.ua = pd.factorize(self.alleles)
        self.donor_codes, self.udon = pd.factorize(df.donor_id.to_numpy())
        self.D = len(self.udon)
        self.L = df.n_mutations.to_numpy(float)
        mem = common.scope_members(df, chain)
        self.mem = {sc: (np.ones(len(df), bool) if BROAD else mem[sc]) for sc in SCOPES_RUN}
        B23.init_globals()
        cut = cfg.IMGT_POS_CUTOFF[chain]
        self.cut = cut
        self.lo = np.array([B23._WIN.get((chain, a), 36 if chain == "HC" else 24) for a in self.ua])
        # S5F tables over this chain's alleles (replacement share, silent share, per-substitution E, germline aa)
        P = pd.read_csv(OUT / ("s5f_imgt_position_win.tsv" if WIN else "s5f_imgt_position.tsv"), sep="\t", dtype={"imgt_pos": str})
        P = P[(P.chain == chain) & P.germline_allele.isin(self.ua) & P.imgt_pos.str.fullmatch(r"\d+")]
        P = P.assign(p=P.imgt_pos.astype(int))
        P = P[P.p < cut]
        self.shR = P.pivot(index="germline_allele", columns="p", values="p_pos_replacement_share").reindex(self.ua)
        self.germ = P.pivot(index="germline_allele", columns="p", values="germline_aa").reindex(self.ua)
        if NO_SILENT:                             # broad run: no silent quantities (columns stay NaN)
            self.shS = pd.DataFrame(index=self.ua); self.nsopt = pd.DataFrame(index=self.ua)
        else:
            SS = pd.read_csv(OUT / "s5f_imgt_silent_position.tsv", sep="\t", dtype={"imgt_pos": str})
            SS = SS[(SS.chain == chain) & SS.imgt_pos.str.fullmatch(r"\d+")].assign(p=lambda d: d.imgt_pos.astype(int))
            self.shS = SS.pivot(index="germline_allele", columns="p", values="p_pos_silent_share").reindex(self.ua)
            self.nsopt = SS.pivot(index="germline_allele", columns="p", values="n_silent_single_nt_options").reindex(self.ua)
            if WIN:                                   # silent share renormalized over the allele's own load window as well
                inwin = np.array([[int(c) >= lo_ for c in self.shS.columns] for lo_ in self.lo])
                self.shS = self.shS.where(inwin)
                self.shS = self.shS.div(self.shS.sum(axis=1), axis=0)
                self.nsopt = self.nsopt.where(inwin)
        ES = pd.read_csv(OUT / ("s5f_imgt_per_substitution_E_win.tsv" if WIN else "s5f_imgt_per_substitution_E.tsv"), sep="\t", dtype={"imgt_pos": str})
        ES = ES[(ES.chain == chain) & ES.germline_allele.isin(self.ua) & ES.imgt_pos.str.fullmatch(r"\d+")].assign(p=lambda d: d.imgt_pos.astype(int))
        self.ES = {k: g.set_index("germline_allele").E_replacement.reindex(self.ua).fillna(0.0).to_numpy() for k, g in ES.groupby(["p", "dest_aa"])}
        self.positions = sorted(int(p) for p in self.shR.columns if ((~self.shR[p].isna()).to_numpy() & (self.lo <= p)).any())
        # consensus replacements at every position
        ex = df["consensus_detail"].fillna("").str.extractall(r"(?:^|;)([A-Z])(\d+)([A-Z*]):\d+:\d+:\w+")
        ex.columns = ["g", "p", "c"]
        ex["row"] = ex.index.get_level_values(0)
        ex["p"] = ex.p.astype(int)
        self.mut = {p: (g.row.to_numpy(), g.c.to_numpy()) for p, g in ex.groupby("p")}
        self.pm, self.scr = common.partner_residue_map(), common.load_screen_flags()
        # silent calls, nt-level allele screen
        if NO_SILENT:
            self.n_sil_unscreened, self.n_sil_flagged = 0, 0
            self.sil_matched = np.zeros(n, bool); self.LS = np.zeros(n); self.sil = {}
        else:
            sc = pd.read_parquet(OUT / f"silent_calls_allpos_{chain}.parquet")
            cl = pd.read_parquet(OUT / f"silent_clones_allpos_{chain}.parquet")
            rowof = pd.Series(np.arange(n), index=df.clone_id.to_numpy())
            have = rowof.reindex(cl.clone_id.to_numpy()).to_numpy()
            self.sil_matched = np.zeros(n, bool)
            self.sil_matched[have[~np.isnan(have)].astype(int)] = True
            sc["row"] = rowof.reindex(sc.clone_id.to_numpy()).to_numpy()
            sc = sc[~sc.row.isna()].assign(row=lambda d: d.row.astype(int))
            fl = pd.read_csv(QCD / f"allele_screen_nt_{chain}.tsv", sep="\t")
            flagset = set(zip(fl.donor_id, fl.allele, fl.imgt_pos.astype(int), fl.germline_codon, fl.observed_codon))
            don_a, all_a = df.donor_id.to_numpy(), self.alleles
            flg = np.array([(don_a[r], all_a[r], p, g, o) in flagset for r, p, g, o in zip(sc.row.to_numpy(), sc.imgt_pos.to_numpy(), sc.gcod.to_numpy(), sc.ocod.to_numpy())])
            self.n_sil_unscreened, self.n_sil_flagged = len(sc), int(flg.sum())
            sc = sc[~flg]
            self.LS = np.bincount(sc.row.to_numpy(), minlength=n).astype(float)
            self.sil = {p: g.row.to_numpy() for p, g in sc.groupby("imgt_pos")}
        print(f"  {chain}: {n:,} family clones, {len(self.positions)} positions, silent calls {self.n_sil_unscreened:,} (nt-screen removed {self.n_sil_flagged:,}), "
              f"{self.sil_matched.mean():.4f} of clones matched to the re-walk, prep {time.time() - t0:.0f}s", flush=True)

    # ------------------------------------------------------------------
    def sums(self, m, y, t):
        """donor-level (n, O, E) over the mask m (full donor index; zeros for absent donors)"""
        dc = self.donor_codes[m]
        n = np.bincount(dc, minlength=self.D).astype(float)
        return n, np.bincount(dc, weights=y[m], minlength=self.D), np.bincount(dc, weights=t[m], minlength=self.D)

    def position_arrays(self, p):
        """ok mask (replacement eligibility), cons-aa vector, y_R, t_R, silent y/t for position p"""
        n = len(self.df)
        a = self.acode
        shr = self.shR[p].to_numpy()[a] if p in self.shR.columns else np.full(n, np.nan)
        valid = ~np.isnan(shr) & (self.lo[a] <= p)
        ok = valid.copy()
        cons = np.full(n, "", dtype="<U1")
        rows, cs = self.mut.get(p, (np.array([], int), np.array([], object)))
        if len(rows):
            ps = str(p)
            ua, don, al = self.ua, self.donor_codes, self.alleles
            bad = np.array([(c in self.pm.get((self.chain, al[r], ps), {})) or ((self.udon[don[r]], al[r], ps, c) in self.scr) for r, c in zip(rows, cs)])
            cons[rows] = cs
            ok[rows[bad]] = False
        y = ((cons != "") & ok).astype(float)
        t = 1 - (1 - np.nan_to_num(shr)) ** self.L
        # silent
        shs = self.shS[p].to_numpy()[a] if p in self.shS.columns else np.full(n, np.nan)
        elig_s = ok & ~np.isnan(shs) & (shs > 0) & self.sil_matched
        ys = np.zeros(n)
        r_s = self.sil.get(p)
        if r_s is not None:
            ys[r_s] = 1.0
        ts = 1 - (1 - np.nan_to_num(shs)) ** self.LS
        ts_rep = 1 - (1 - np.nan_to_num(shs)) ** self.L
        return ok, cons, y, t, elig_s, ys, ts, ts_rep


def run_chain(chain):
    C = Chain(chain)
    ref_allele = REF[chain]
    cw = pd.read_csv(QCD / "allele_kabat_imgt_crosswalk.tsv", sep="\t", dtype=str)
    cw = cw[(cw.chain == chain) & (cw.allele == ref_allele)]
    kab_of = dict(zip(cw.imgt_pos.astype(int), cw.kabat_pos))
    germ_ref = C.germ.loc[ref_allele] if ref_allele in C.germ.index else None
    pos_rows, sub_rows = [], []
    DATA = {sc: {"pos": {}, "sub": {}, "sil": {}} for sc in SCOPES_RUN}
    for p in C.positions:
        ok, cons, y, t, elig_s, ys, ts, ts_rep = C.position_arrays(p)
        for sc in SCOPES_RUN:
            m = C.mem[sc] & ok
            n, O, E = C.sums(m, y, t)
            ms = C.mem[sc] & elig_s
            ns, Os, Es = C.sums(ms, ys, ts)
            _, _, Es_rep = C.sums(ms, ys, ts_rep)
            DATA[sc]["pos"][p] = (n, O, E)
            DATA[sc]["sil"][p] = (ns, Os, Es, Es_rep)
        # specific substitutions
        dests = sorted({d for (pp, d) in C.ES if pp == p})
        for d in dests:
            Ea = C.ES[(p, d)][C.acode]
            for sc in SCOPES_RUN:
                m = C.mem[sc] & ok & (Ea > 0)
                if not m.any():
                    continue
                yy = ((cons == d) & m).astype(float)
                tt = 1 - (1 - Ea) ** C.L
                n, O, E = C.sums(m, yy, tt)
                germ_aa = pd.Series(C.germ[p].to_numpy()[C.acode][m]).value_counts()
                DATA[sc]["sub"][(p, d)] = (n, O, E, germ_aa, int(len(np.unique(C.acode[m]))))
    return C, DATA, kab_of, germ_ref


def estimate_tables(chain, C, DATA, kab_of, germ_ref):
    pos_rows, sub_rows = [], []
    for sc in SCOPES_RUN:
        D = DATA[sc]
        for p, (n, O, E) in D["pos"].items():
            if n.sum() == 0:
                continue
            ns, Os, Es, Es_rep = D["sil"][p]
            reg = region_of(p)
            R_cp, R_gl = pooled(O, E), fit_glmm(O, E)
            has_s = ns.sum() > 0
            S_cp, S_gl = (pooled(Os, Es), fit_glmm(Os, Es)) if has_s else (np.nan, np.nan)
            Srep_cp = pooled(Os, Es_rep) if has_s else np.nan
            sopt = C.nsopt[p].to_numpy()[C.acode][C.mem[sc]] if p in C.nsopt.columns else np.array([])
            pos_rows.append(dict(chain=chain, scope=sc, imgt_pos=p, region=reg, region_class=rclass(reg), kabat_pos=kab_of.get(p, ""), ref_germline_aa=(germ_ref[p] if germ_ref is not None and p in germ_ref.index else ""),
                                 omi32_name=(f"{chain}{OMI_POS[(chain, p)]}" if (chain, p) in OMI_POS else ""),
                                 n_clones=int(n.sum()), n_donors=int((n > 0).sum()), obs_R=float(O.sum()), E_R=float(E.sum()),
                                 enr_R_clone_pooled=R_cp, enr_R_glmm_marginal=R_gl,
                                 n_clones_silent_eligible=int(ns.sum()), obs_S=float(Os.sum()), E_S=float(Es.sum()),
                                 enr_S_clone_pooled=S_cp, enr_S_glmm_marginal=S_gl, enr_S_clone_pooled_Lrep=Srep_cp,
                                 r_over_s_clone_pooled=(R_cp / S_cp if np.isfinite(S_cp) and S_cp > 0 else np.nan), r_over_s_glmm_marginal=(R_gl / S_gl if np.isfinite(S_gl) and S_gl > 0 else np.nan),
                                 flag_E_S_below_min=bool(Es.sum() < MIN_EXPECTED_SILENT), flag_no_silent_option=bool(len(sopt) == 0 or np.nanmax(sopt) == 0),
                                 flag_E_R_below_min=bool(E.sum() < MIN_EXPECTED)))
        for (p, d), (n, O, E, germ_aa, nal) in D["sub"].items():
            reg = region_of(p)
            Rg = fit_glmm(O, E) if E.sum() > 0 else np.nan
            sub_rows.append(dict(chain=chain, scope=sc, imgt_pos=p, dest_aa=d, region=reg, region_class=rclass(reg), kabat_pos=kab_of.get(p, ""), ref_germline_aa=(germ_ref[p] if germ_ref is not None and p in germ_ref.index else ""),
                                 start_aa=",".join(f"{a}:{c}" for a, c in germ_aa.items()), n_alleles=nal,
                                 omi32_name=OMI_SUB.get((chain, p, d), ""), n_clones=int(n.sum()), n_donors=int((n > 0).sum()), obs=float(O.sum()), E=float(E.sum()),
                                 enr_clone_pooled=pooled(O, E), enr_glmm_marginal=Rg, kept=bool(E.sum() >= MIN_EXPECTED)))
    P = pd.DataFrame(pos_rows)
    Sb = pd.DataFrame(sub_rows)
    # normalized specific = specific / positional (same position, same estimator); specific / silent
    pp = P.set_index(["scope", "imgt_pos"])
    for est, col in (("clone_pooled", "enr_clone_pooled"), ("glmm_marginal", "enr_glmm_marginal")):
        Sb[f"norm_{est}"] = [getattr(r, col) / pp.loc[(r.scope, r.imgt_pos), f"enr_R_{est}"] if (r.scope, r.imgt_pos) in pp.index else np.nan for r in Sb.itertuples()]
    Sb["enr_S_glmm_marginal_at_codon"] = [pp.loc[(r.scope, r.imgt_pos), "enr_S_glmm_marginal"] if (r.scope, r.imgt_pos) in pp.index else np.nan for r in Sb.itertuples()]
    Sb["spec_over_silent_glmm_marginal"] = Sb.enr_glmm_marginal / Sb.enr_S_glmm_marginal_at_codon
    return P, Sb


# ----- donor bootstrap
_BS = {}


def _boot_rep(args):
    b, = args
    st = _BS
    idx = st["idx"][b]
    out = {}
    for key, (Om, Em) in st["mats"].items():
        v = np.full(len(Om), np.nan)
        for i in range(len(Om)):
            O, E = Om[i][idx], Em[i][idx]
            v[i] = fit_glmm(O, E)
        out[key] = v
    return out


def _item_boot(args):
    """B_ITEM donor resamples; numerator and denominator refit on the SAME donors"""
    name, (On, En), (Od, Ed), seed = args
    rng = np.random.default_rng(seed)
    D = len(On)
    vals_n, vals_d = [], []
    for _ in range(B_ITEM):
        idx = rng.integers(0, D, D)
        vals_n.append(fit_glmm(On[idx], En[idx]))
        vals_d.append(fit_glmm(Od[idx], Ed[idx]) if Od is not None else 1.0)
    vn, vd = np.array(vals_n), np.array(vals_d)
    return name, vn, vd


def _pg(args):
    return E2.process_group(args)


def analyze():
    t0 = time.time()
    P_all, S_all, PCT, TOP, ITEMS = [], [], [], [], []
    for chain in CHAINS_RUN:
        C, DATA, kab_of, germ_ref = run_chain(chain)
        P, Sb = estimate_tables(chain, C, DATA, kab_of, germ_ref)
        print(f"{chain}: prepared {len(P)} position rows, {len(Sb)} substitution rows in {time.time() - t0:.0f}s", flush=True)
        for sc in SCOPES_RUN:
            D = DATA[sc]
            Ps = P[P.scope == sc].set_index("imgt_pos")
            Ss = Sb[(Sb.scope == sc)].set_index(["imgt_pos", "dest_aa"])
            # ---------- CIs for the Omi-32 positions / substitutions (23e2.process_group, N_BOOTSTRAP) + silent / ratio items (same donors for num and den)
            groups, gmeta = [], []
            for (c, p), kn in OMI_POS.items():
                if c != chain or p not in D["pos"]:
                    continue
                n, O, E = D["pos"][p]
                k = ("oas", chain, sc, "all", "primary", "conditional", "main", "positional", f"{chain}{kn}")
                groups.append((k, O[n > 0], E[n > 0], n[n > 0], n[n > 0])); gmeta.append(("pos", p))
            for (c, p, d), nm in OMI_SUB.items():
                if c != chain or (p, d) not in D["sub"]:
                    continue
                n, O, E, _, _ = D["sub"][(p, d)]
                k = ("oas", chain, sc, "all", "primary", "conditional", "main", "specific", nm)
                groups.append((k, O[n > 0], E[n > 0], n[n > 0], n[n > 0])); gmeta.append(("sub", (p, d)))
            with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
                res = pool.map(_pg, groups, chunksize=1)
            for (kind, key), r in zip(gmeta, res):
                for x in r:
                    if x["estimator"] in ("clone_pooled", "glmm_marginal"):
                        ITEMS.append(dict(chain=chain, scope=sc, item_type=kind, imgt_pos=key if kind == "pos" else key[0], dest_aa="" if kind == "pos" else key[1], quantity="replacement" if kind == "pos" else "specific",
                                          estimator=x["estimator"], estimate=x["estimate"], ci_low=x["ci_low"], ci_high=x["ci_high"], ci_method=x["ci_method"]))
            # ratio / silent items
            tasks = []
            for (c, p), kn in OMI_POS.items():
                if c != chain or p not in D["pos"]:
                    continue
                n, O, E = D["pos"][p]
                ns, Os, Es, _ = D["sil"][p]
                m_ = (n > 0) | (ns > 0)
                if ns.sum() > 0:
                    tasks.append((("silent", p, ""), (Os[m_], Es[m_]), (None, None), 5))
                    tasks.append((("r_over_s", p, ""), (O[m_], E[m_]), (Os[m_], Es[m_]), 6))
            for (c, p, d), nm in OMI_SUB.items():
                if c != chain or (p, d) not in D["sub"]:
                    continue
                n, O, E, _, _ = D["sub"][(p, d)]
                ns, Os, Es, _ = D["sil"][p]
                m_ = (n > 0) | (ns > 0)
                if ns.sum() > 0:
                    tasks.append((("spec_over_silent", p, d), (O[m_], E[m_]), (Os[m_], Es[m_]), 7))
            targs = [(t[0], t[1], t[2], cfg.RANDOM_SEED + 1000 * t[0][1] + t[3]) for t in tasks]
            with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
                rr = pool.map(_item_boot, targs, chunksize=1)
            for (nm, vn, vd) in rr:
                q, p, d = nm
                if q == "silent":
                    est = Ps.loc[p, "enr_S_glmm_marginal"]; vals = vn
                elif q == "r_over_s":
                    est = Ps.loc[p, "r_over_s_glmm_marginal"]; vals = vn / vd
                else:
                    est = Ss.loc[(p, d), "spec_over_silent_glmm_marginal"]; vals = vn / vd
                v = vals[np.isfinite(vals)]
                ITEMS.append(dict(chain=chain, scope=sc, item_type="pos" if q != "spec_over_silent" else "sub", imgt_pos=p, dest_aa=d, quantity=q, estimator="glmm_marginal", estimate=est,
                                  ci_low=float(np.percentile(v, 2.5)) if len(v) >= 50 else np.nan, ci_high=float(np.percentile(v, 97.5)) if len(v) >= 50 else np.nan,
                                  ci_method=f"donor_bootstrap(refit,B={len(v)}, same donors for numerator and denominator)"))
            print(f"  {chain} {sc}: item CIs done {time.time() - t0:.0f}s", flush=True)
            # ---------- percentile CIs: B_PCT shared donor resamples, glmm_marginal refit at every site
            pos_list = sorted(p for p in Ps.index if Ps.loc[p, "n_clones"] > 0)
            sub_list = sorted(Ss.index.tolist())
            mats = {"R": ([D["pos"][p][1] for p in pos_list], [D["pos"][p][2] for p in pos_list]),
                    **({} if NO_SILENT else {"S": ([D["sil"][p][1] for p in pos_list], [D["sil"][p][2] for p in pos_list])}),
                    "SP": ([D["sub"][k][1] for k in sub_list], [D["sub"][k][2] for k in sub_list])}
            dmask = np.zeros(C.D, bool)
            for p in pos_list:
                dmask |= D["pos"][p][0] > 0
            didx = np.flatnonzero(dmask)
            rng = np.random.default_rng(cfg.RANDOM_SEED + 77 + (1 if chain == "LC" else 0) + ({"family": 10, "broad": 20}.get(sc, 0)))
            idxs = [didx[rng.integers(0, len(didx), len(didx))] for _ in range(B_PCT)]
            _BS["mats"], _BS["idx"] = mats, idxs
            with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
                reps = pool.map(_boot_rep, [(b,) for b in range(B_PCT)], chunksize=4)
            R_b = np.stack([r["R"] for r in reps]); S_b = (np.full_like(np.stack([r["R"] for r in reps]), np.nan) if NO_SILENT else np.stack([r["S"] for r in reps])); SP_b = np.stack([r["SP"] for r in reps])
            print(f"  {chain} {sc}: percentile bootstrap ({B_PCT} resamples, {len(pos_list)} positions, {len(sub_list)} substitutions) done {time.time() - t0:.0f}s", flush=True)
            # ---------- percentiles of the Omi-32 sites
            pidx = {p: i for i, p in enumerate(pos_list)}
            sidx = {k: i for i, k in enumerate(sub_list)}
            regs = np.array([region_of(p) for p in pos_list]); cls_ = np.array([rclass(r) for r in regs])
            sregs = np.array([region_of(k[0]) for k in sub_list]); scls = np.array([rclass(r) for r in sregs])
            kept_pos = np.array([Ps.loc[p, "E_R"] >= MIN_EXPECTED for p in pos_list])
            kept_sub = np.array([Ss.loc[k, "kept"] for k in sub_list])
            S_ok = np.array([(Ps.loc[p, "E_S"] >= MIN_EXPECTED_SILENT) and (not Ps.loc[p, "flag_no_silent_option"]) for p in pos_list])
            Rpos_pt = np.array([Ps.loc[p, "enr_R_glmm_marginal"] for p in pos_list])
            Rpos_cp = np.array([Ps.loc[p, "enr_R_clone_pooled"] for p in pos_list])
            RS_pt = np.array([Ps.loc[p, "r_over_s_glmm_marginal"] for p in pos_list])
            SP_pt = np.array([Ss.loc[k, "enr_glmm_marginal"] for k in sub_list])
            NORM_pt = np.array([Ss.loc[k, "norm_glmm_marginal"] for k in sub_list])
            RS_b = R_b / S_b
            Rb_at_sub = np.stack([R_b[:, pidx[k[0]]] if k[0] in pidx else np.full(B_PCT, np.nan) for k in sub_list], axis=1)
            NORM_b = SP_b / Rb_at_sub

            def pcts(vals_pt, ok, labels_cls, labels_reg, i, bvals=None):
                """overall / within class / within region percentiles of item i among the ok items (others), with donor-bootstrap CIs from bvals (B x items)"""
                def one(vec):
                    sel = ok & np.isfinite(vec)
                    sel_i = sel.copy(); sel_i[i] = False
                    x = vec[i]
                    return (pct_rank(vec[sel_i], x), pct_rank(vec[sel_i & (labels_cls == labels_cls[i])], x), pct_rank(vec[sel_i & (labels_reg == labels_reg[i])], x))
                pt = one(vals_pt)
                if bvals is None:
                    return pt, [(np.nan, np.nan)] * 3
                bb = np.array([one(bvals[b]) for b in range(len(bvals))])
                ci = [(np.nanpercentile(bb[:, j], 2.5), np.nanpercentile(bb[:, j], 97.5)) if np.isfinite(bb[:, j]).sum() >= 50 else (np.nan, np.nan) for j in range(3)]
                return pt, ci
            specs = [("positional_glmm_marginal", Rpos_pt, kept_pos, R_b, "pos"), ("positional_clone_pooled", Rpos_cp, kept_pos, None, "pos"),
                     *([] if NO_SILENT else [("r_over_s_glmm_marginal", RS_pt, kept_pos & S_ok, RS_b, "pos")]),
                     ("specific_glmm_marginal", SP_pt, kept_sub, SP_b, "sub"), ("specific_normalized_glmm_marginal", NORM_pt, kept_sub, NORM_b, "sub")]
            for qname, vals, ok, bv, typ in specs:
                if typ == "pos":
                    for (c, p), kn in OMI_POS.items():
                        if c != chain or p not in pidx:
                            continue
                        i = pidx[p]
                        pt, ci = pcts(vals, ok, cls_, regs, i, bv)
                        PCT.append(dict(table="omi32", chain=chain, scope=sc, metric=qname, item=f"{chain}{kn}", imgt_pos=p, dest_aa="", region=regs[i], region_class=cls_[i], value=vals[i], rank_set_n=int((ok & np.isfinite(vals)).sum()),
                                        pctile_overall=pt[0], pctile_overall_ci_low=ci[0][0], pctile_overall_ci_high=ci[0][1], pctile_within_class=pt[1], pctile_within_class_ci_low=ci[1][0], pctile_within_class_ci_high=ci[1][1],
                                        pctile_within_region=pt[2], pctile_within_region_ci_low=ci[2][0], pctile_within_region_ci_high=ci[2][1], item_in_rank_set=bool(ok[i] and np.isfinite(vals[i]))))
                    order = np.argsort(-np.where(ok & np.isfinite(vals), vals, -np.inf))[:10]
                    for r_, i in enumerate(order, 1):
                        TOP.append(dict(table="top10", chain=chain, scope=sc, metric=qname, rank=r_, item=f"{chain}{OMI_POS.get((chain, pos_list[i]), '')}" if (chain, pos_list[i]) in OMI_POS else f"IMGT {pos_list[i]}",
                                        imgt_pos=pos_list[i], dest_aa="", region=regs[i], region_class=cls_[i], value=vals[i]))
                else:
                    for (c, p, d), nm in OMI_SUB.items():
                        if c != chain or (p, d) not in sidx:
                            continue
                        i = sidx[(p, d)]
                        pt, ci = pcts(vals, ok, scls, sregs, i, bv)
                        PCT.append(dict(table="omi32", chain=chain, scope=sc, metric=qname, item=nm, imgt_pos=p, dest_aa=d, region=sregs[i], region_class=scls[i], value=vals[i], rank_set_n=int((ok & np.isfinite(vals)).sum()),
                                        pctile_overall=pt[0], pctile_overall_ci_low=ci[0][0], pctile_overall_ci_high=ci[0][1], pctile_within_class=pt[1], pctile_within_class_ci_low=ci[1][0], pctile_within_class_ci_high=ci[1][1],
                                        pctile_within_region=pt[2], pctile_within_region_ci_low=ci[2][0], pctile_within_region_ci_high=ci[2][1], item_in_rank_set=bool(ok[i] and np.isfinite(vals[i]))))
                    order = np.argsort(-np.where(ok & np.isfinite(vals), vals, -np.inf))[:10]
                    for r_, i in enumerate(order, 1):
                        k = sub_list[i]
                        TOP.append(dict(table="top10", chain=chain, scope=sc, metric=qname, rank=r_, item=f"{Ss.loc[k, 'omi32_name'] or ('IMGT %d>%s' % k)}", imgt_pos=k[0], dest_aa=k[1], region=sregs[i], region_class=scls[i], value=vals[i]))
        P_all.append(P); S_all.append(Sb)
    P = pd.concat(P_all, ignore_index=True)
    Sb = pd.concat(S_all, ignore_index=True)
    IT = pd.DataFrame(ITEMS)
    # attach the bootstrap CIs of the Omi-32 items to the tables
    for df_, qs in ((P, [("replacement", "R"), ("silent", "S"), ("r_over_s", "r_over_s")]),):
        pass
    cip = IT[IT.item_type == "pos"]
    for qn, col in (("replacement", "enr_R"), ("silent", "enr_S"), ("r_over_s", "r_over_s")):
        for est in ("clone_pooled", "glmm_marginal"):
            s = cip[(cip.quantity == qn) & (cip.estimator == est)].set_index(["chain", "scope", "imgt_pos"])
            if not len(s):
                continue
            P[f"{col}_{est}_ci_low"] = [s.ci_low.get((r.chain, r.scope, r.imgt_pos), np.nan) for r in P.itertuples()]
            P[f"{col}_{est}_ci_high"] = [s.ci_high.get((r.chain, r.scope, r.imgt_pos), np.nan) for r in P.itertuples()]
    cis = IT[IT.item_type == "sub"]
    for qn, col in (("specific", "enr"), ("spec_over_silent", "spec_over_silent")):
        for est in ("clone_pooled", "glmm_marginal"):
            s = cis[(cis.quantity == qn) & (cis.estimator == est)].set_index(["chain", "scope", "imgt_pos", "dest_aa"])
            if not len(s):
                continue
            nm = f"{col}_{est}" if qn == "specific" else "spec_over_silent_glmm_marginal"
            Sb[f"{nm}_ci_low"] = [s.ci_low.get((r.chain, r.scope, r.imgt_pos, r.dest_aa), np.nan) for r in Sb.itertuples()]
            Sb[f"{nm}_ci_high"] = [s.ci_high.get((r.chain, r.scope, r.imgt_pos, r.dest_aa), np.nan) for r in Sb.itertuples()]
    if BROAD:                                   # raw broad outputs only; result/ tables are untouched (23t2_append_broad.py appends them)
        BD = QCD / "allsite_broad"; BD.mkdir(exist_ok=True, parents=True); tag = "_".join(CHAINS_RUN)
        P.to_csv(BD / f"raw_positional_{tag}.tsv", sep="\t", index=False)
        Sb.to_csv(BD / f"raw_specific_{tag}.tsv", sep="\t", index=False)
        pd.concat([pd.DataFrame(PCT), pd.DataFrame(TOP)], ignore_index=True).to_csv(BD / f"raw_percentiles_{tag}.tsv", sep="\t", index=False)
        IT.to_csv(BD / f"raw_item_cis_{tag}.tsv", sep="\t", index=False)
    else:
      P.to_csv(OUT / "all_site_positional.tsv", sep="\t", index=False)
      Sb.to_csv(OUT / "all_site_specific.tsv", sep="\t", index=False)
      pd.concat([pd.DataFrame(PCT), pd.DataFrame(TOP)], ignore_index=True).to_csv(OUT / "all_site_percentiles.tsv", sep="\t", index=False)
      IT.to_csv(QCD / "all_site_item_cis.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200)
    drop = Sb.groupby(["chain", "scope"]).kept.agg(total="size", kept="sum")
    drop["dropped_by_MIN_EXPECTED"] = drop.total - drop.kept
    print(f"\nsubstitutions (MIN_EXPECTED = {MIN_EXPECTED:g}):"); print(drop)
    pc = pd.DataFrame(PCT)
    print(pc[(pc.scope == "germline") & pc.metric.isin(["positional_glmm_marginal", "specific_normalized_glmm_marginal", "r_over_s_glmm_marginal"])][["chain", "metric", "item", "value", "pctile_overall", "pctile_within_class", "pctile_within_region"]].round(2).to_string(index=False))
    print(f"23t analyze wall {time.time() - t0:.0f}s")


RERUN_WARNING = """
################################################################################################################
#  WARNING -- 23t REGENERATES result/full_depth/all_site_{positional,specific,percentiles}.tsv WITHOUT the      #
#  columns added by the later scripts. In particular it SILENTLY DROPS the CRP columns (crp_*, and the          #
#  crp_glmm_marginal percentile rows) and the 23v region-scheme columns (region_/class_ imgt + kabat).          #
#  After 23t (analyze and/or exposure) you MUST rerun, in this order:                                           #
#    0. BEFORE rerunning 23t analyze / exposure: move result/full_depth/all_site_*_pre_exposure.tsv aside        #
#       (the exposure stage rebuilds from them and refreshes them only when absent -> stale values otherwise).   #
#    1. python3 code/23y2_crp.py allsite                                                                         #
#    2. python3 code/23y2_crp.py merge                                                                           #
#    3. refresh qc/full_depth/region_scheme/*_before_region_scheme.tsv from the tables WITHOUT the 23v columns   #
#       (23v 'columns' builds from those snapshots; stale snapshots create _x/_y duplicate columns)              #
#    4. python3 code/23v_region_scheme.py columns   (then 'compare' and 'flagged' if the percentiles changed)    #
#  Then re-execute 1d, 1e, 1f (and any notebook reading all_site_*.tsv). See SUMMARY_23.md "SPEC_26 / Trap".    #
################################################################################################################
"""


if __name__ == "__main__":
    st = [a for a in sys.argv[1:] if a in ("extract", "rs5f", "rs5f_nt", "analyze", "exposure")]
    _warn = any(s_ in ("analyze", "exposure") for s_ in st)
    if _warn:
        print(RERUN_WARNING, flush=True)
        print(RERUN_WARNING, file=sys.stderr, flush=True)
    for s_ in st:
        {"extract": stage_extract, "rs5f": stage_rs5f, "rs5f_nt": stage_rs5f_nt, "analyze": analyze, "exposure": stage_exposure}[s_]()
    if _warn:
        print(RERUN_WARNING, flush=True)
