"""
23m_multihit_baseline.py -- I51Y empirical multi-hit baseline (Cole 2026-11-12, Part B additions item 5).  BioPhy-Seq env.
S5F-product expectations for I51Y (e_multistep, labelled approximate) multiply single-nt S5F probabilities; here the multi-hit rate is
measured instead.
Stage 1 (extract, ~10 min): for every OAS donor re-read its raw files with 23b's own walk() (same IMGT mapping, same win_covered / v_indel
  rows, same row order and the same 23c clone partition), and for every clone and every V codon in the load window (allele window start .. IMGT
  cutoff) take the clone's CONSENSUS codon (modal observed codon carried by > CLONE_CONSENSUS_FRAC of the clone's distinct sequences; no
  consensus = germline) and its number of nt differences k = 0..3 from the clone's germline codon.  Tabulate, per donor and scope
  (germline / family / broad, by clone v_gene), counts of (clone, codon) pairs by codon S5F-mutability decile (s5f_imgt_position
  p_pos_raw_mutability of the clone's allele x IMGT position; deciles over all allele x position rows of the chain) x clone L_bg decile x k.
  L_bg = clone n_mutations (23c table) minus the codon's own consensus replacement (0/1); decile edges = quantiles of n_mutations per scope.
  -> result/full_depth/multihit_rate_tables.npz, multihit_rates.tsv
Stage 2 (analyse): clones with a germline Ile codon at IMGT 56 (HC51; ATA/ATT/ATC; callable; same eligibility as the I51Y analysis):
  E_emp = sum_clones [ r2(m,l) * f2(codon) + r3(m,l) * f3(codon) ],  r_k = empirical probability of exactly k nt changes at a codon in the clone's
  (mutability decile m, L_bg decile l) stratum of the scope,  f_k(codon) = fraction of the 27 (k=3) / 27 (k=2) outcomes with exactly k changes
  from that codon that encode Tyr (uniform over outcomes, stops included in the denominator).  Observed = Ile-start clones with consensus Tyr.
  Donor bootstrap (2000) resamples donors for BOTH the rates and the clone strata.  Next to it: e_multistep (S5F product) from multistep_specific.tsv.
  Also: fraction of positional (any-aa) events whose consensus codon carries >= 2 / >= 3 nt changes, per focal position and scope (from the clone
  table's germline and observed codons), -> multihit_positional_fractions.tsv
Outputs: result/full_depth/multihit_rates.tsv, i51y_empirical_baseline.tsv, multihit_positional_fractions.tsv; qc/full_depth/23m_clone_match.tsv
"""
import csv
import gzip
import itertools
import json
import sys
import time
import warnings
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
import oas_adapter

B23 = seqproc._load_module("b23m", "23b_oas_full_extract.py")
C23 = seqproc._load_module("c23m", "23c_clonotype_and_consensus.py")
common = B23.common
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
FRAC = cfg.CLONE_CONSENSUS_FRAC
CODON = common.CODON
BASES = "ACGT"
CODS = ["".join(c) for c in itertools.product(BASES, repeat=3)]
CIDX = {c: i for i, c in enumerate(CODS)}
HAM = np.array([[sum(a != b for a, b in zip(x, y)) for y in CODS] for x in CODS], dtype=np.uint8)
AA = np.array([CODON.get(c, "*") for c in CODS])
NB = 10
SCOPES = ["germline", "family", "broad"]
PRED = {}
EDGES = {}
NMUT = {}
MUTBIN = {}
STATE = {}


def setup(chain):
    B23.init_globals()
    sp = common.scope_pred(chain)
    PRED[chain] = sp
    s5 = pd.read_csv(OUT / "s5f_imgt_position.tsv", sep="\t", dtype={"imgt_pos": str}, usecols=["germline_allele", "chain", "imgt_pos", "p_pos_raw_mutability"])
    s5 = s5[(s5.chain == chain) & s5.imgt_pos.str.fullmatch(r"\d+")]
    cut = cfg.IMGT_POS_CUTOFF[chain]
    s5 = s5.assign(p=s5.imgt_pos.astype(int))
    s5 = s5[s5.p < cut]
    me = np.unique(np.quantile(s5.p_pos_raw_mutability, np.linspace(0, 1, NB + 1)[1:-1]))
    EDGES[(chain, "mut")] = me
    d = {}
    for a, g in s5.groupby("germline_allele"):
        arr = np.full(cut, 255, np.uint8)
        arr[g.p.to_numpy()] = np.searchsorted(me, g.p_pos_raw_mutability.to_numpy(), side="right")
        d[a] = arr
    MUTBIN[chain] = d
    t = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=["clone_id", "variant", "v_gene", "n_mutations"]).to_pandas()
    t = t[t.variant == "primary"]
    NMUT[chain] = dict(zip(t.clone_id, t.n_mutations))
    for sc, f in sp.items():
        m = t.v_gene.map(f).to_numpy(dtype=bool)
        EDGES[(chain, sc)] = np.unique(np.quantile(t.n_mutations[m], np.linspace(0, 1, NB + 1)[1:-1]))


def donor_jobs(chain):
    jobs = {}
    for sd in sorted(p for p in cfg.OAS_RAW_DIR.iterdir() if p.is_dir()):
        for f in sorted(sd.glob("*.csv.gz")):
            ok = (("_Heavy_" in f.name) and oas_adapter.classify_heavy_file(f.name) == "switched") if chain == "HC" else ("_Light_" in f.name)
            if not ok:
                continue
            with gzip.open(f, "rt") as fh:
                subj = json.loads(next(csv.reader([fh.readline()]))[0]).get("Subject", "NA")
            jobs.setdefault(f"{sd.name}:{subj}", []).append((sd.name, f.name, f.stat().st_size))
    out = [(d, v, chain) for d, v in jobs.items()]
    out.sort(key=lambda j: -sum(x[2] for x in j[1]))
    return out


COLS = ["productive", "v_call", "j_call", "sequence_alignment", "germline_alignment", "v_germline_start", "cdr3_aa"]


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
            for chunk in pd.read_csv(fh, usecols=COLS, chunksize=50000, dtype=str, keep_default_na=False, on_bad_lines="skip"):
                cols = {c: chunk[c].tolist() for c in COLS}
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
                            ob[li] = CIDX.get(sc, 255)
                            ge[li] = CIDX.get(gc, 255)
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
        REP[:, p] = use & (AA[best] != AA[gbest]) & (AA[best] != "*") & (AA[gbest] != "*")
        GOK[:, p] = gok & (p >= lo_cl)
    L_own = REP[:, int(lo_cl.min()):].sum(1)
    nm = np.array([NMUT[chain].get(k_, -1) for k_ in uniq], float)
    have = nm >= 0
    T = np.zeros((len(SCOPES), NB, NB, 4), np.int64)
    ua, ainv = np.unique(allele_cl, return_inverse=True)
    mb = np.stack([MUTBIN[chain].get(a, np.full(cut, 255, np.uint8)) for a in ua])[ainv]
    for si, sc in enumerate(SCOPES):
        ms = np.array([PRED[chain][sc](v) for v in np.unique(vgene_cl)])
        smap = dict(zip(np.unique(vgene_cl), ms))
        inscope = np.array([smap[v] for v in vgene_cl]) & have
        if not inscope.any():
            continue
        ed = EDGES[(chain, sc)]
        idx = np.flatnonzero(inscope)
        for p in range(int(lo_cl.min()), cut):
            g_ok = GOK[idx, p]
            if not g_ok.any():
                continue
            ii = idx[g_ok]
            m = mb[ii, p]
            good = m < 255
            ii, m = ii[good], m[good]
            lbg = np.maximum(nm[ii] - REP[ii, p], 0)
            lb = np.searchsorted(ed, lbg, side="right")
            kk = K[ii, p]
            flat = (m.astype(np.int64) * NB + lb) * 4 + kk
            T[si] += np.bincount(flat, minlength=NB * NB * 4).reshape(NB, NB, 4)
    return donor, T


def extract(chain):
    t0 = time.time()
    setup(chain)
    jobs = donor_jobs(chain)
    if "test" in sys.argv:
        jobs = jobs[len(jobs) // 2: len(jobs) // 2 + 3]
    print(f"{chain}: {len(jobs)} donors, largest {sum(x[2] for x in jobs[0][1]) / 1e6:.0f} MB gz; {time.time() - t0:.0f}s setup", flush=True)
    res = {}
    with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
        for k, (d, T) in enumerate(pool.imap_unordered(worker, jobs), 1):
            if T is not None:
                res[d] = T
            if k % 10 == 0 or k == len(jobs):
                print(f"  {chain} {k}/{len(jobs)} donors {time.time() - t0:.0f}s", flush=True)
    ds = sorted(res)
    if not res:
        print("no donors"); return
    np.savez_compressed(OUT / f"multihit_rate_tables_{chain}.npz", donors=np.array(ds), T=np.stack([res[d] for d in ds]),
                        mut_edges=EDGES[(chain, "mut")], **{f"load_edges_{s}": EDGES[(chain, s)] for s in SCOPES})
    print(f"{chain} extract done {time.time() - t0:.0f}s; table sums per scope (k=0..3):", flush=True)
    if res:
        print(np.stack(list(res.values())).sum(axis=(0, 2, 3)), flush=True)


# ------------------------------------------------------------------ analysis
F2, F3 = {}, {}
for gc in ("ATA", "ATT", "ATC"):
    for kk, tab in ((2, F2), (3, F3)):
        outs = [c for c in CODS if HAM[CIDX[gc], CIDX[c]] == kk]
        tab[gc] = sum(1 for c in outs if CODON.get(c) == "Y") / len(outs)


def analyse():
    chain = "HC"
    S = seqproc._load_module("s23m", "23_stats.py")
    E1 = seqproc._load_module("e1m", "23e1_donor_stats.py")
    setup(chain)
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    z = np.load(OUT / f"multihit_rate_tables_{chain}.npz")
    donors_T = list(z["donors"])
    T = z["T"]                                                   # (D, scope, m, l, k)
    df = E1.load("oas", chain, "primary")
    A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
    ex = pq.read_table(OUT / "oas_clones_HC.parquet", columns=["clone_id", "variant", "HC51_germ_codon", "HC51_obs_codon", "HC51_germ_aa"]).to_pandas()
    ex = ex[ex.variant == "primary"].set_index("clone_id")
    gcod = ex.reindex(df.clone_id).HC51_germ_codon.fillna("").to_numpy()
    mem = common.scope_members(df, chain)
    ileOK = (A["ok_pos_51"] & (A["germ_51"] == "I") & np.isin(gcod, ["ATA", "ATT", "ATC"]))
    obsY = ileOK & (A["cons_51"] == "Y")
    nm = df.n_mutations.to_numpy(float)
    lbg = np.maximum(nm - (A["cons_51"] != "").astype(float), 0)
    mbin = np.array([MUTBIN[chain].get(a, np.full(cfg.IMGT_POS_CUTOFF[chain], 255, np.uint8))[56] for a in A["v_allele"] if True]) if False else None
    al = df.v_allele.to_numpy()
    mb_by_allele = {a: MUTBIN[chain].get(a, np.full(cfg.IMGT_POS_CUTOFF[chain], 255, np.uint8))[56] for a in np.unique(al)}
    mbin = np.array([mb_by_allele[a] for a in al])
    ms = pd.read_csv(OUT / "multistep_specific.tsv", sep="\t", keep_default_na=False)
    ms = ms[(ms.dataset == "oas") & (ms.substitution == "I51Y")].set_index("scope")
    rows = []
    rate_rows = []
    codes = {"ATA": 0, "ATT": 1, "ATC": 2}
    f2 = np.array([F2["ATA"], F2["ATT"], F2["ATC"]])
    f3 = np.array([F3["ATA"], F3["ATT"], F3["ATC"]])
    dmap = {d: i for i, d in enumerate(donors_T)}
    for si, sc in enumerate(SCOPES):
        m = mem[sc] & ileOK
        ed = EDGES[(chain, sc)]
        lb = np.searchsorted(ed, lbg, side="right")
        idx = np.flatnonzero(m & (mbin < 255))
        dcode = np.array([dmap.get(d, -1) for d in df.donor_id.to_numpy()[idx]])
        ok = dcode >= 0
        idx, dcode = idx[ok], dcode[ok]
        D = len(donors_T)
        # per donor x cell x codon-type clone counts and observed counts
        N = np.zeros((D, NB, NB, 3))
        np.add.at(N, (dcode, mbin[idx], lb[idx], np.array([codes[c] for c in gcod[idx]])), 1.0)
        O = np.bincount(dcode, weights=obsY[idx].astype(float), minlength=D)
        Tsc = T[:, si].astype(float)
        def est(cnt):
            tt = np.tensordot(cnt, Tsc, axes=(0, 0))              # m,l,k
            tot = tt.sum(-1)
            with np.errstate(divide="ignore", invalid="ignore"):
                r2, r3 = np.where(tot > 0, tt[..., 2] / tot, 0), np.where(tot > 0, tt[..., 3] / tot, 0)
            nn = np.tensordot(cnt, N, axes=(0, 0))                # m,l,type
            e2 = float((nn * (r2[..., None] * f2)).sum())
            e3 = float((nn * (r3[..., None] * f3)).sum())
            return e2, e3, float(cnt @ O)
        e2, e3, o = est(np.ones(D))
        rng = np.random.default_rng(cfg.RANDOM_SEED + 31 + si)
        act = np.flatnonzero(N.reshape(D, -1).sum(1) + O > 0)
        vals = []
        for _ in range(2000):
            cnt = np.zeros(D)
            cnt[act] = np.bincount(rng.integers(0, len(act), len(act)), minlength=len(act))
            a2, a3, ob = est(cnt)
            vals.append((a2 + a3, ob, ob / (a2 + a3) if a2 + a3 > 0 else np.nan))
        v = np.array(vals)
        Eemp = e2 + e3
        don_obs = int(pd.Series(df.donor_id.to_numpy()[idx][obsY[idx]]).nunique())
        r = ms.loc[sc]
        rows.append({"scope": sc, "n_ile_clones": len(idx), "observed_I51Y_clones": int(o), "observed_I51Y_donors": don_obs,
                     "E_emp_2hit": e2, "E_emp_3hit": e3, "E_emp": Eemp, "obs_over_E_emp": o / Eemp if Eemp > 0 else np.nan,
                     "obs_over_E_emp_ci_low": np.nanpercentile(v[:, 2], 2.5), "obs_over_E_emp_ci_high": np.nanpercentile(v[:, 2], 97.5),
                     "E_emp_ci_low": np.percentile(v[:, 0], 2.5), "E_emp_ci_high": np.percentile(v[:, 0], 97.5),
                     "e_multistep_E_S5F_product_APPROX": r.e_multistep_E, "e_multistep_ratio_APPROX": r.e_multistep_ratio_APPROX,
                     "multistep_observed_clones_all_starts": r.n_clones_with_target})
        tt = Tsc.sum(0)
        for mi in range(NB):
            for li in range(NB):
                n = tt[mi, li].sum()
                if n:
                    rate_rows.append({"scope": sc, "mut_decile": mi, "load_decile": li, "n_codon_clone_pairs": int(n),
                                      "rate_k1": tt[mi, li, 1] / n, "rate_k2": tt[mi, li, 2] / n, "rate_k3": tt[mi, li, 3] / n})
    pd.DataFrame(rate_rows).to_csv(OUT / "multihit_rates.tsv", sep="\t", index=False)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "i51y_empirical_baseline.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(R.round(4).T.to_string())
    print("f2 (Tyr | 2-change outcomes):", F2, "f3:", F3)
    # ---- positional multi-hit fractions (clone table codons) ----
    pos_rows = []
    for chain_ in ("HC", "LC"):
        t = pq.read_table(OUT / f"oas_clones_{chain_}.parquet").to_pandas()
        t = t[t.variant == "primary"].reset_index(drop=True)
        mm = common.scope_members(t, chain_)
        A2 = S.clone_arrays(t, chain_, "all", "conditional", pm, blk, scr)
        for kn in common.AMAP[chain_] if hasattr(common, "AMAP") else S.AMAP[chain_]:
            g = t[f"{chain_}{kn}_germ_codon"].fillna("").to_numpy()
            o = t[f"{chain_}{kn}_obs_codon"].fillna("").to_numpy()
            ev = A2[f"y_pos_{kn}"] > 0
            kk = np.array([HAM[CIDX[a], CIDX[b]] if (a in CIDX and b in CIDX) else -1 for a, b in zip(g, o)])
            for sc in SCOPES:
                sel = ev & mm[sc]
                n = int(sel.sum())
                if n == 0:
                    continue
                k = kk[sel]
                dn = pd.Series(A2["donor"][sel])
                pos_rows.append({"chain": chain_, "position": f"{chain_}{kn}", "scope": sc, "n_events": n, "n_donors": int(dn.nunique()),
                                 "n_codon_known": int((k >= 0).sum()), "frac_1nt": float((k == 1).sum() / max((k >= 0).sum(), 1)),
                                 "frac_ge2nt": float((k >= 2).sum() / max((k >= 0).sum(), 1)), "frac_ge3nt": float((k >= 3).sum() / max((k >= 0).sum(), 1)),
                                 "n_ge2nt": int((k >= 2).sum()), "n_3nt": int((k >= 3).sum())})
    P = pd.DataFrame(pos_rows)
    P.to_csv(OUT / "multihit_positional_fractions.tsv", sep="\t", index=False)
    print(P.round(4).to_string(index=False))


if __name__ == "__main__":
    t0 = time.time()
    if "analyse" not in sys.argv:
        extract("HC")
    if "test" not in sys.argv:
        analyse()
    print(f"23m wall {time.time() - t0:.0f}s")
