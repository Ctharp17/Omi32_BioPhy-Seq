"""
31_allsite_evidence.py -- SPEC_31 item B: all-site positional / specific / CRP enrichment tables (the 1d / 1e / 1f backgrounds) under a SPEC_32 call definition.  BioPhy-Seq env.

Imports the 23t `Chain` machinery (run_chain / estimate_tables / pct_rank), the 23y2 CRP core and the 23v region map WITHOUT editing them.  The derived clone table of the definition is swapped
in through E1.FILES (input path in memory); T.NO_SILENT = True in memory (silent / R-S are out of scope: the silent calls come from a raw re-walk with no per-sequence support).
S5F_WINDOW_NORM=1.  Scopes germline + family (broad only after G2).  Point estimates for every site; percentiles of the Omi-32 sites are POINT percentiles (overall, within class, within region,
IMGT and Kabat schemes), no bootstrap before G2.
Multi-destination positions (C2-C4): the position's `cons` is the destination with the largest n_with (ties: alphabetical, flagged) and the specific event for (p, d) is any called token d
at p; CRP excludes ties (counted).  C0 / C1 / C1s have at most one called destination per position, so for them the machinery is run exactly as 23t.
W: not implemented here for the all-site tables; see the report (W all-site = positional + specific with the weighted ratio estimators, written by `run W`).
Outputs: result/full_depth/spec31/all_site_positional_{calldef}.tsv, all_site_specific_{calldef}.tsv, all_site_percentiles_{calldef}.tsv.
Usage: python code/31_allsite_evidence.py run <calldef> | b0
"""
import os

os.environ["S5F_WINDOW_NORM"] = "1"
os.environ.pop("ALLSITE_BROAD", None)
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

T = seqproc._load_module("t23_31", "23t_all_site_enrichment.py")
T.NO_SILENT = True
T.BROAD = False
Y2 = seqproc._load_module("y2_31a", "23y2_crp.py")
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SP31 = OUT
WORK = QCD
S, common = T.S, T.common
SCOPES = ("germline", "family")
MIN_EXPECTED = T.MIN_EXPECTED


def log(msg):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [31a] {msg}"
    print(line, flush=True)
    with open(WORK / "run.log", "a") as fh:
        fh.write(line + "\n")


def region_maps():
    rg = pd.read_csv(OUT / "region_scheme_imgt_to_kabat.tsv", sep="\t", dtype={"imgt_pos": str})
    return {ch: g.assign(p=g.imgt_pos.astype(int)).set_index("p") for ch, g in rg.groupby("chain")}


# ---------------------------------------------------------------- multi-destination extras (C2-C4)
def multidest_extras(C):
    """from the clone table's consensus_detail: {p: rows, top aa, tie flag} and has_dest {(p, d): bool(n)}.  Only needed when a position has several called destinations."""
    ex = C.df["consensus_detail"].fillna("").str.extractall(r"(?:^|;)([A-Z])(\d+)([A-Z*]):(\d+):\d+:\w+")
    ex.columns = ["g", "p", "c", "nw"]
    ex["row"] = ex.index.get_level_values(0)
    ex["p"] = ex.p.astype(int)
    ex["nw"] = ex.nw.astype(int)
    multi = ex[ex.duplicated(["row", "p"], keep=False)]
    return ex, multi


def patch_multidest(C, ex, multi):
    """overwrite C.mut so that every (row, p) keeps ONE token = largest n_with (alphabetical on ties); returns tie rows per p and the full has-destination row sets"""
    ties, has = {}, {}
    if len(multi):
        for (p, d), g in ex.groupby(["p", "c"]):
            has[(p, d)] = g.row.to_numpy()
        srt = ex.sort_values(["row", "p", "nw", "c"], ascending=[True, True, False, True], kind="stable")
        top = srt.drop_duplicates(["row", "p"], keep="first")
        mx = ex.groupby(["row", "p"]).nw.transform("max")
        ntie = (ex.nw == mx).groupby([ex.row, ex.p]).sum()
        tie_idx = ntie[ntie > 1].index
        tt = pd.DataFrame(list(tie_idx), columns=["row", "p"]) if len(tie_idx) else pd.DataFrame({"row": [], "p": []})
        C.mut = {p: (g.row.to_numpy(), g.c.to_numpy()) for p, g in top.groupby("p")}
        ties = {p: g.row.to_numpy().astype(int) for p, g in tt.groupby("p")}
        for p in ex.p.unique():
            ties.setdefault(p, np.array([], int))
    return ties, has


def run_chain_md(chain, ties, has):
    """copy of 23t.run_chain with the specific event = any called token d at p (has) and with ties/has available for CRP."""
    C = T.Chain(chain)
    ex, multi = multidest_extras(C)
    ties, has = patch_multidest(C, ex, multi)
    ref_allele = T.REF[chain]
    cw = pd.read_csv(QCD / "allele_kabat_imgt_crosswalk.tsv", sep="\t", dtype=str)
    cw = cw[(cw.chain == chain) & (cw.allele == ref_allele)]
    kab_of = dict(zip(cw.imgt_pos.astype(int), cw.kabat_pos))
    germ_ref = C.germ.loc[ref_allele] if ref_allele in C.germ.index else None
    DATA = {sc: {"pos": {}, "sub": {}, "sil": {}} for sc in T.SCOPES_RUN}
    n = len(C.df)
    C.ties, C.has_dest, C.n_multidest = ties, has, len(multi)
    for p in C.positions:
        ok, cons, y, t, elig_s, ys, ts, ts_rep = C.position_arrays(p)
        for sc in T.SCOPES_RUN:
            m = C.mem[sc] & ok
            n_, O, E = C.sums(m, y, t)
            ms = C.mem[sc] & elig_s
            ns, Os, Es = C.sums(ms, ys, ts)
            _, _, Es_rep = C.sums(ms, ys, ts_rep)
            DATA[sc]["pos"][p] = (n_, O, E)
            DATA[sc]["sil"][p] = (ns, Os, Es, Es_rep)
        dests = sorted({d for (pp, d) in C.ES if pp == p})
        for d in dests:
            Ea = C.ES[(p, d)][C.acode]
            hv = np.zeros(n, bool)
            if (p, d) in has:
                hv[has[(p, d)]] = True
            for sc in T.SCOPES_RUN:
                m = C.mem[sc] & ok & (Ea > 0)
                if not m.any():
                    continue
                yy = (((cons == d) | hv) & m).astype(float)
                tt = 1 - (1 - Ea) ** C.L
                n_, O, E = C.sums(m, yy, tt)
                germ_aa = pd.Series(C.germ[p].to_numpy()[C.acode][m]).value_counts()
                DATA[sc]["sub"][(p, d)] = (n_, O, E, germ_aa, int(len(np.unique(C.acode[m]))))
    return C, DATA, kab_of, germ_ref


def crp_allsite(C, scopes=SCOPES):
    """per-destination CRP sums for every position (23y2.stage_allsite port, point estimates only); ties excluded."""
    chain = C.chain
    dcodes, nD = C.donor_codes, C.D
    rows = []
    n = len(C.df)
    for p in C.positions:
        ok, cons = C.position_arrays(p)[:2]
        tie = np.zeros(n, bool)
        if getattr(C, "ties", None) and p in C.ties and len(C.ties[p]):
            tie[C.ties[p]] = True
        ok = ok & ~tie
        dests = sorted({d for (pp, d) in C.ES if pp == p})
        if not dests:
            continue
        Evecs = {d: C.ES[(p, d)] for d in dests}
        dd, Emat, psum, ci, M, ex = Y2.crp_core(C.acode, Evecs, cons, ok)
        psum_a = psum[C.acode]
        for sc in scopes:
            m = C.mem[sc] & M
            n_excl = int((C.mem[sc] & ex).sum())
            if not m.any():
                continue
            for j, d in enumerate(dd):
                n_, O_, E_, _ = Y2.donor_sums_crp(dcodes, nD, m, Emat[C.acode, j], psum_a, ci, j)
                if E_.sum() > 0 or O_.sum() > 0:
                    rows.append(dict(chain=chain, scope=sc, imgt_pos=p, dest_aa=d, crp_n_single_step_mutated=int(m.sum()), crp_n_multistep_excluded=n_excl,
                                     crp_O=float(O_.sum()), crp_E=float(E_.sum()), crp_clone_pooled=float(O_.sum() / E_.sum()) if E_.sum() > 0 else np.nan,
                                     crp_glmm_marginal=T.fit_glmm(O_, E_) if E_.sum() > 0 else np.nan, crp_kept=bool(E_.sum() >= MIN_EXPECTED)))
    return pd.DataFrame(rows)


def percentiles_point(P, Sb, Crp, chain, rmap):
    """point percentiles of the Omi-32 sites / substitutions (overall, within class, within region; IMGT and Kabat schemes), 23t rules (strictly below, others in the rank set)."""
    rows = []
    rg = rmap[chain]
    for sc in SCOPES:
        Ps = P[(P.chain == chain) & (P.scope == sc)].set_index("imgt_pos")
        Ss = Sb[(Sb.chain == chain) & (Sb.scope == sc)].set_index(["imgt_pos", "dest_aa"])
        Cs = Crp[(Crp.chain == chain) & (Crp.scope == sc)].set_index(["imgt_pos", "dest_aa"]) if len(Crp) else pd.DataFrame()
        pos_list = sorted(p for p in Ps.index if Ps.loc[p, "n_clones"] > 0)
        sub_list = sorted(Ss.index.tolist())
        crp_list = sorted(Cs.index.tolist()) if len(Cs) else []

        def labels(lst, kind):
            ps = [k if kind == "pos" else k[0] for k in lst]
            return {f"{kk}_{s}": np.array([rg.loc[p, f"{kk}_{s}"] if p in rg.index else "?" for p in ps]) for kk in ("region", "class") for s in ("imgt", "kabat")}
        specs = []
        kept_pos = np.array([Ps.loc[p, "E_R"] >= MIN_EXPECTED for p in pos_list])
        specs.append(("positional_glmm_marginal", np.array([Ps.loc[p, "enr_R_glmm_marginal"] for p in pos_list]), kept_pos, pos_list, "pos"))
        specs.append(("positional_clone_pooled", np.array([Ps.loc[p, "enr_R_clone_pooled"] for p in pos_list]), kept_pos, pos_list, "pos"))
        kept_sub = np.array([Ss.loc[k, "kept"] for k in sub_list])
        specs.append(("specific_glmm_marginal", np.array([Ss.loc[k, "enr_glmm_marginal"] for k in sub_list]), kept_sub, sub_list, "sub"))
        specs.append(("specific_normalized_glmm_marginal", np.array([Ss.loc[k, "norm_glmm_marginal"] for k in sub_list]), kept_sub, sub_list, "sub"))
        if crp_list:
            specs.append(("crp_glmm_marginal", np.array([Cs.loc[k, "crp_glmm_marginal"] for k in crp_list]), np.array([Cs.loc[k, "crp_kept"] for k in crp_list]), crp_list, "crp"))
        for qname, vals, ok, lst, typ in specs:
            lab = labels(lst, "pos" if typ == "pos" else "sub")
            for i, k in enumerate(lst):
                p, d = (k, "") if typ == "pos" else k
                nm = T.OMI_POS.get((chain, p), "") if typ == "pos" else T.OMI_SUB.get((chain, p, d), "")
                if (typ == "pos" and (chain, p) not in T.OMI_POS) or (typ != "pos" and not nm):
                    continue
                name = f"{chain}{T.OMI_POS[(chain, p)]}" if typ == "pos" else nm
                sel = ok & np.isfinite(vals)
                sel_i = sel.copy()
                sel_i[i] = False
                x = vals[i]
                r = dict(table="omi32", chain=chain, scope=sc, metric=qname, item=name, imgt_pos=p, dest_aa=d, value=x, rank_set_n=int(sel.sum()),
                         pctile_overall=T.pct_rank(vals[sel_i], x), item_in_rank_set=bool(ok[i] and np.isfinite(x)))
                for s in ("imgt", "kabat"):
                    r[f"region_{s}"], r[f"class_{s}"] = lab[f"region_{s}"][i], lab[f"class_{s}"][i]
                    r[f"pctile_within_class_{s}"] = T.pct_rank(vals[sel_i & (lab[f"class_{s}"] == lab[f"class_{s}"][i])], x)
                    r[f"pctile_within_region_{s}"] = T.pct_rank(vals[sel_i & (lab[f"region_{s}"] == lab[f"region_{s}"][i])], x)
                rows.append(r)
    return rows


def error_floor(C, calldef, scopes=SCOPES):
    """SPEC_31 E: the 23d error-floor definition at EVERY window site (positional and specific).  Floor = event rate among eligible clones with n_mutations <= 1 under the
    definition; overall_over_floor = overall rate / floor; flag = overall < 10 x floor (23d)."""
    rows = []
    low = C.L <= 1
    for p in C.positions:
        ok, cons = C.position_arrays(p)[:2]
        dests = sorted({d for (pp, d) in C.ES if pp == p})
        items = [("positional", "", ok, (cons != "") & ok)]
        for d in dests:
            Ea = C.ES[(p, d)][C.acode]
            el = ok & (Ea > 0)
            hv = ((cons == d) | (np.isin(np.arange(len(cons)), C.has_dest[(p, d)]) if (p, d) in getattr(C, "has_dest", {}) else False)) & el
            items.append(("specific", d, el, hv))
        for sc in scopes:
            m = C.mem[sc]
            for kind, d, elig, ev in items:
                den, den_l = m & elig, m & elig & low
                n_all, n_low = int(den.sum()), int(den_l.sum())
                k_all, k_low = int((ev & den).sum()), int((ev & den_l).sum())
                r_all = k_all / n_all if n_all else np.nan
                r_low = k_low / n_low if n_low else np.nan
                ratio = r_all / r_low if (r_low and r_low > 0) else (np.inf if (r_all and r_all > 0) else np.nan)
                rows.append(dict(calldef=calldef, chain=C.chain, scope=sc, imgt_pos=p, dest_aa=d, kind=kind, region_imgt=T.region_of(p), n_callable=n_all, n_events=k_all,
                                 overall_rate=r_all, n_low=n_low, n_events_low=k_low, floor_rate=r_low, overall_over_floor=ratio,
                                 flag_lt_10x=bool(n_low > 0 and r_low > 0 and r_all < 10 * r_low) if k_all > 0 else False,
                                 omi32=(T.OMI_POS.get((C.chain, p), "") if kind == "positional" else T.OMI_SUB.get((C.chain, p, d), ""))))
    return rows


def run_def(calldef, scopes=SCOPES):
    t0 = time.time()
    T.SCOPES_RUN = tuple(scopes)
    T.SCOPES = tuple(scopes)
    Ps, Ss, Cs, PCT, MD, FL = [], [], [], [], [], []
    rmap = region_maps()
    for chain in ("HC", "LC"):
        rel = f"spec32/oas_clones_{chain}_{calldef}.parquet" if calldef != "existing" else f"oas_clones_{chain}.parquet"
        T.E1.FILES["oas"][chain] = rel
        if calldef in ("C2", "C3", "C4"):
            C, DATA, kab_of, germ_ref = run_chain_md(chain, None, None)
        else:
            C, DATA, kab_of, germ_ref = T.run_chain(chain)
            C.ties, C.has_dest, C.n_multidest = {}, {}, 0
        P, Sb = T.estimate_tables(chain, C, DATA, kab_of, germ_ref)
        Crp = crp_allsite(C)
        FL += error_floor(C, calldef)
        Sb = Sb.merge(Crp, on=["chain", "scope", "imgt_pos", "dest_aa"], how="left")
        Ps.append(P)
        Ss.append(Sb)
        Cs.append(Crp)
        MD.append(dict(chain=chain, calldef=calldef, n_multidest_tokens=int(getattr(C, "n_multidest", 0))))
        log(f"  {calldef} {chain}: positional {len(P)}, specific {len(Sb)}, crp {len(Crp)} rows, {time.time() - t0:.0f}s")
    P = pd.concat(Ps, ignore_index=True)
    Sb = pd.concat(Ss, ignore_index=True)
    Crp = pd.concat(Cs, ignore_index=True)
    for chain in ("HC", "LC"):
        PCT += percentiles_point(P, Sb, Crp, chain, rmap)
    for df_ in (P, Sb):
        df_.insert(0, "calldef", calldef)
    pc = pd.DataFrame(PCT)
    pc.insert(0, "calldef", calldef)
    run_def.floor = pd.DataFrame(FL)
    return P, Sb, pc, pd.DataFrame(MD)


def b0(src="C0"):
    """B0: C0 reproduces the existing all_site_positional / all_site_specific point estimates (max |diff| < 1e-9).  src='existing' runs the wrapper on the existing clone table (diagnostic)."""
    P, Sb, pc, md = run_def(src)
    rd = lambda p: pd.read_csv(OUT / p, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    op, os_ = rd("all_site_positional.tsv"), rd("all_site_specific.tsv")
    op, os_ = op[op.scope.isin(SCOPES)], os_[os_.scope.isin(SCOPES)]
    rows = []
    mp = P.merge(op, on=["chain", "scope", "imgt_pos"], suffixes=("_new", "_old"))
    ms = Sb.merge(os_, on=["chain", "scope", "imgt_pos", "dest_aa"], suffixes=("_new", "_old"))
    log(f"B0: positional rows new {len(P)} old {len(op)} merged {len(mp)}; specific new {len(Sb)} old {len(os_)} merged {len(ms)}")
    for tab, m, cols in (("positional", mp, ["n_clones", "n_donors", "obs_R", "E_R", "enr_R_clone_pooled", "enr_R_glmm_marginal"]),
                         ("specific", ms, ["n_clones", "n_donors", "obs", "E", "enr_clone_pooled", "enr_glmm_marginal", "norm_clone_pooled", "norm_glmm_marginal",
                                           "crp_O", "crp_E", "crp_clone_pooled", "crp_glmm_marginal", "crp_n_single_step_mutated"])):
        for c in cols:
            a, b = m[c + "_new"].astype(float), m[c + "_old"].astype(float)
            d = (a - b).abs()
            d[a.isna() & b.isna()] = 0.0
            rel = (d / b.abs().clip(lower=1.0)).max()
            rows.append(dict(table=tab, column=c, rows=len(m), max_abs_diff=float(d.max()), max_rel_diff=float(rel), nan_mismatch=int((a.isna() != b.isna()).sum())))
    R = pd.DataFrame(rows)
    R.to_csv(WORK / ("G1_B0.tsv" if src == "C0" else f"G1_B0_{src}.tsv"), sep="\t", index=False)
    print(R.to_string())
    log("B0 summary: " + "; ".join(f"{r.table}.{r.column} {r.max_abs_diff:.1e}" for r in R.itertuples() if r.max_abs_diff > 1e-9) or "all < 1e-9")
    return R



# ---------------------------------------------------------------- W (sequence level) all-site tables
def run_w_allsite(scopes=SCOPES, chains=("HC", "LC")):
    """positional + specific enrichment at every window site with the weighted ratio estimators (clone_pooled, donor_balanced; NO GLMM; percentiles on donor_balanced).
    CRP is skipped for W at the all-site level (see SUMMARY_31): the focal weighted CRP is in estimates_calldef_W.tsv.  Window-normalized S5F tables."""
    import pyarrow.parquet as pq
    t0 = time.time()
    Pw = pd.read_csv(OUT / "s5f_imgt_position_win.tsv", sep="\t", dtype={"imgt_pos": str}, usecols=["germline_allele", "chain", "imgt_pos", "p_pos_replacement_share"])
    Ew = pd.read_csv(OUT / "s5f_imgt_per_substitution_E_win.tsv", sep="\t", dtype={"imgt_pos": str}, usecols=["germline_allele", "chain", "imgt_pos", "dest_aa", "E_replacement"])
    pm, screen = common.partner_residue_map(), common.load_screen_flags()
    rmap = region_maps()
    Prow, Srow, PCT, FL = [], [], [], []
    for chain in chains:
        R = pq.read_table(OUT / "spec32" / f"oas_seqs_weighted_{chain}.parquet", columns=["clone_id", "donor_id", "v_allele", "v_gene", "weight", "tokens", "L_s"]).to_pandas()
        fam = {"HC": "IGHV3-", "LC": "IGKV3-"}[chain]
        R = R[R.v_gene.str.startswith(fam)].reset_index(drop=True)
        n = len(R)
        al, dn = R.v_allele.to_numpy(), R.donor_id.to_numpy()
        acode, ua = pd.factorize(al)
        dcode, ud = pd.factorize(dn)
        ccode, _ = pd.factorize(R.clone_id.to_numpy())
        clone_donor = np.zeros(ccode.max() + 1, np.int64)
        clone_donor[ccode] = dcode
        D = len(ud)
        w, L = R.weight.to_numpy(float), R.L_s.to_numpy(float)
        P = Pw[(Pw.chain == chain) & Pw.germline_allele.isin(ua) & Pw.imgt_pos.str.fullmatch(r"\d+")].assign(p=lambda d: d.imgt_pos.astype(int))
        shR = P.pivot(index="germline_allele", columns="p", values="p_pos_replacement_share").reindex(ua)
        Eh = Ew[(Ew.chain == chain) & Ew.germline_allele.isin(ua) & Ew.imgt_pos.str.fullmatch(r"\d+")].assign(p=lambda d: d.imgt_pos.astype(int))
        ES = {k: g.set_index("germline_allele").E_replacement.reindex(ua).fillna(0.0).to_numpy() for k, g in Eh.groupby(["p", "dest_aa"])}
        positions = sorted(int(p) for p in shR.columns if (~shR[p].isna()).any())
        # tokens
        t = R["tokens"].str.split(";").explode()
        t = t[t.notna() & (t != "")]
        ri = t.index.to_numpy()
        tk = t.to_numpy()
        pos = np.array([int(common.imgt_int(x[1:-1])) if x[1:-1].isdigit() else -1 for x in tk])
        aa = np.array([x[-1] for x in tk])
        key = pd.DataFrame({"a": al[ri], "p": [x[1:-1] for x in tk], "c": aa, "d": dn[ri]})
        codes = key.groupby(["a", "p", "c", "d"], sort=False).ngroup().to_numpy()
        first = np.unique(codes, return_index=True)[1]
        ub = np.zeros(codes.max() + 1, bool)
        for k in first:
            a_, p_, c_, d_ = key.a.iat[k], key.p.iat[k], key.c.iat[k], key.d.iat[k]
            ub[codes[k]] = (c_ in pm.get((chain, a_, p_), {})) or ((d_, a_, p_, c_) in screen)
        bad = ub[codes]
        byp = {p: (ri[pos == p], aa[pos == p], bad[pos == p]) for p in np.unique(pos)}
        print(f"  W {chain}: {n:,} family sequences, {len(positions)} positions, tokens {len(tk):,} prep {time.time() - t0:.0f}s", flush=True)
        for sc in scopes:
            sm = R.v_gene.map(common.scope_pred(chain)[sc]).to_numpy(dtype=bool)
            def donor_est(m, y, tt):
                dd = dcode[m]
                O = np.bincount(dd, weights=(w * y)[m], minlength=D)
                E = np.bincount(dd, weights=(w * tt)[m], minlength=D)
                uc = np.unique(ccode[m])
                ncl = np.bincount(clone_donor[uc], minlength=D).astype(float)
                present = ncl > 0
                cp = O.sum() / E.sum() if E.sum() > 0 else np.nan
                keep = ncl >= cfg.MIN_CLONES_PER_DONOR
                db = ((O[keep] / ncl[keep]).sum() / (E[keep] / ncl[keep]).sum()) if keep.sum() >= 2 and E[keep].sum() > 0 else np.nan
                return cp, db, float(O.sum()), float(E.sum()), int(m.sum()), len(uc), int(present.sum())
            Pd, Sd_ = {}, {}
            for p in positions:
                sh = shR[p].to_numpy()[acode]
                ok = ~np.isnan(sh)
                cons = np.full(n, "", dtype="<U1")
                if p in byp:
                    rr, cc, bb = byp[p]
                    cons[rr] = cc
                    ok[rr[bb]] = False
                y = ((cons != "") & ok).astype(float)
                tt = 1 - (1 - np.nan_to_num(sh)) ** L
                m = sm & ok
                if m.any():
                    cp, db, O_, E_, nn, ncl_, nd = donor_est(m, y, tt)
                    Pd[p] = dict(chain=chain, scope=sc, imgt_pos=p, region_imgt=T.region_of(p), n_seq=nn, n_clones=ncl_, n_donors=nd, obs_R=O_, E_R=E_,
                                 enr_R_clone_pooled=cp, enr_R_donor_balanced=db, flag_E_R_below_min=bool(E_ < MIN_EXPECTED))
                    low = m & (L <= 1)
                    if low.any():
                        rl = (w * y)[low].sum() / w[low].sum()
                        ra = (w * y)[m].sum() / w[m].sum()
                        FL.append(dict(calldef="W", chain=chain, scope=sc, imgt_pos=p, dest_aa="", kind="positional", region_imgt=T.region_of(p), n_callable=float(w[m].sum()), n_events=float((w * y)[m].sum()),
                                       overall_rate=ra, n_low=float(w[low].sum()), n_events_low=float((w * y)[low].sum()), floor_rate=rl, overall_over_floor=ra / rl if rl > 0 else np.inf,
                                       flag_lt_10x=bool(rl > 0 and ra < 10 * rl and ra > 0), omi32=T.OMI_POS.get((chain, p), "")))
                for (pp, d), Ev in ES.items():
                    if pp != p:
                        continue
                    Ea = Ev[acode]
                    el = ok & (Ea > 0) & sm
                    if not el.any():
                        continue
                    yy = (cons == d).astype(float)
                    ts = 1 - (1 - Ea) ** L
                    cp, db, O_, E_, nn, ncl_, nd = donor_est(el, yy, ts)
                    Sd_[(p, d)] = dict(chain=chain, scope=sc, imgt_pos=p, dest_aa=d, region_imgt=T.region_of(p), n_seq=nn, n_clones=ncl_, n_donors=nd, obs=O_, E=E_,
                                       enr_clone_pooled=cp, enr_donor_balanced=db, kept=bool(E_ >= MIN_EXPECTED), omi32_name=T.OMI_SUB.get((chain, p, d), ""))
                    low = el & (L <= 1)
                    if low.any():
                        rl = (w * yy)[low].sum() / w[low].sum()
                        ra = (w * yy)[el].sum() / w[el].sum()
                        FL.append(dict(calldef="W", chain=chain, scope=sc, imgt_pos=p, dest_aa=d, kind="specific", region_imgt=T.region_of(p), n_callable=float(w[el].sum()), n_events=float((w * yy)[el].sum()),
                                       overall_rate=ra, n_low=float(w[low].sum()), n_events_low=float((w * yy)[low].sum()), floor_rate=rl, overall_over_floor=ra / rl if rl > 0 else np.inf,
                                       flag_lt_10x=bool(rl > 0 and ra < 10 * rl and ra > 0), omi32=T.OMI_SUB.get((chain, p, d), "")))
            Pdf = pd.DataFrame(Pd.values())
            Sdf = pd.DataFrame(Sd_.values())
            Sdf["norm_donor_balanced"] = [r.enr_donor_balanced / Pd[r.imgt_pos]["enr_R_donor_balanced"] if r.imgt_pos in Pd else np.nan for r in Sdf.itertuples()]
            Prow.append(Pdf)
            Srow.append(Sdf)
            # point percentiles of the Omi-32 sites on donor_balanced
            rg = rmap[chain]
            for qname, df_, val, ok_, isub in (("positional_donor_balanced", Pdf, "enr_R_donor_balanced", ~Pdf.flag_E_R_below_min.to_numpy(), False),
                                               ("specific_donor_balanced", Sdf, "enr_donor_balanced", Sdf.kept.to_numpy(), True),
                                               ("specific_normalized_donor_balanced", Sdf, "norm_donor_balanced", Sdf.kept.to_numpy(), True)):
                vals = df_[val].to_numpy(float)
                okv = ok_ & np.isfinite(vals)
                ps = df_.imgt_pos.to_numpy()
                lab = {f"{kk}_{s_}": np.array([rg.loc[p, f"{kk}_{s_}"] if p in rg.index else "?" for p in ps]) for kk in ("region", "class") for s_ in ("imgt", "kabat")}
                for i in range(len(df_)):
                    r_ = df_.iloc[i]
                    nm = r_["omi32_name"] if isub else (f"{chain}{T.OMI_POS[(chain, int(r_.imgt_pos))]}" if (chain, int(r_.imgt_pos)) in T.OMI_POS else "")
                    if not nm:
                        continue
                    sel = okv.copy(); sel[i] = False
                    x = vals[i]
                    rec = dict(calldef="W", table="omi32", chain=chain, scope=sc, metric=qname, item=nm, imgt_pos=int(r_.imgt_pos), dest_aa=r_.get("dest_aa", ""), value=x, rank_set_n=int(okv.sum()),
                               pctile_overall=T.pct_rank(vals[sel], x), item_in_rank_set=bool(okv[i]))
                    for s_ in ("imgt", "kabat"):
                        rec[f"region_{s_}"], rec[f"class_{s_}"] = lab[f"region_{s_}"][i], lab[f"class_{s_}"][i]
                        rec[f"pctile_within_class_{s_}"] = T.pct_rank(vals[sel & (lab[f"class_{s_}"] == lab[f"class_{s_}"][i])], x)
                        rec[f"pctile_within_region_{s_}"] = T.pct_rank(vals[sel & (lab[f"region_{s_}"] == lab[f"region_{s_}"][i])], x)
                    PCT.append(rec)
            log(f"  W allsite {chain} {sc}: {len(Pdf)} positions, {len(Sdf)} substitutions, {time.time() - t0:.0f}s")
    P = pd.concat(Prow, ignore_index=True); Sb = pd.concat(Srow, ignore_index=True)
    for d_ in (P, Sb):
        d_.insert(0, "calldef", "W")
    P.to_csv(SP31 / "all_site_positional_W.tsv", sep="\t", index=False)
    Sb.to_csv(SP31 / "all_site_specific_W.tsv", sep="\t", index=False)
    pd.DataFrame(PCT).to_csv(SP31 / "all_site_percentiles_W.tsv", sep="\t", index=False)
    pd.DataFrame(FL).to_csv(SP31 / "error_floor_allsite_W.tsv", sep="\t", index=False)


def main():
    SP31.mkdir(parents=True, exist_ok=True)
    stage = sys.argv[1] if len(sys.argv) > 1 else ""
    if stage == "b0":
        b0(sys.argv[2] if len(sys.argv) > 2 else "C0")
    elif stage == "run":
        d = sys.argv[2]
        if d == "W":
            run_w_allsite()
            return
        P, Sb, pc, md = run_def(d)
        P.to_csv(SP31 / f"all_site_positional_{d}.tsv", sep="\t", index=False)
        Sb.to_csv(SP31 / f"all_site_specific_{d}.tsv", sep="\t", index=False)
        pc.to_csv(SP31 / f"all_site_percentiles_{d}.tsv", sep="\t", index=False)
        md.to_csv(SP31 / f"all_site_multidest_{d}.tsv", sep="\t", index=False)
        run_def.floor.to_csv(SP31 / f"error_floor_allsite_{d}.tsv", sep="\t", index=False)
    else:
        print(__doc__)


if __name__ == "__main__":
    main()
