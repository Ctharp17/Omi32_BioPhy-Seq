"""
23m3_i51y_units.py -- I51Y observed vs expected at three units of independence (Cole 2026-11-13; addition to 23m, I51Y only).  BioPhy-Seq env.

Nulls (both unchanged from 23e1 / 23m2; per-clone expectations E_c rebuilt from the same tables):
  s5f_product      S5F product (23e1.multistep_E): eligible clones = callable, single-step-INaccessible, germline aa != Tyr (multistep_specific.tsv definition);
                   E_c = 1-(1-e_multistep)^L for clones with e_multistep > 0 (the 'okm' set of 23e1); observed = consensus Tyr among them.
  empirical_both   '+both' of 23m2 (nt-level allele screen + S5F-weighted outcomes): Ile-start clones (ATA/ATT/ATC, callable, screened), E_c = r2[m,l] f2[a] + r3[m,l] f3[a]
                   with r_k the empirical k-nt rates in the clone's codon-mutability decile m x L_bg decile l stratum (rates re-estimated in every donor resample, as 23m2).
Units:
  clones     as before.
  lineages   clones merged within a donor when they share the V ALLELE and CDR3 length and have >= 0.8 CDR3 identity (single linkage; J gene is NOT required, which is what
             separates a lineage from the 23c clone); applied to ALL clones of the null's eligible set, so observed = lineages with >= 1 I51Y clone and
             expected = sum over lineages of 1 - prod_c(1 - E_c).  The merged I51Y lineages are listed in qc/full_depth/i51y_lineage_merges.tsv.
  donors     observed = donors with >= 1 I51Y clone; expected = sum over eligible donors of 1 - exp(-E_d), E_d = the donor's own expected clone count.
Every unit is a sum over donors of (O_d, E_d), so one donor bootstrap (2000 resamples; the empirical null re-estimates its rates inside each resample with the 23m2 resampling
scheme, so the clones/empirical row reproduces the 23m2 CI) gives obs/E with a CI for every unit x null.
Scopes germline / family / broad (HC).  Output: result/full_depth/i51y_units.tsv
"""
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

M2 = seqproc._load_module("m2u", "23m2_multihit_v2.py")
M, common = M2.M, M2.common
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
NB, SCOPES = M2.NB, M2.SCOPES
LIN_ID = 0.8
B = 2000


RULES = {"any_J_0.80": (False, 0.80), "same_J_0.80": (True, 0.80), "same_J_0.85": (True, 0.85)}      # lineage rule -> (J gene required, CDR3 identity threshold); any_J_0.80 is the first (and the earlier) definition


def max_mm(L, ident=LIN_ID):
    m = 0
    while L > 0 and (L - (m + 1)) / L >= ident - 1e-12:
        m += 1
    return m


def group_edges(S, ids, ident=LIN_ID):
    """edges (global string-node ids) between unique same-length CDR3 strings with Hamming distance <= floor(0.2 L); S = list of unique strings, ids = their global node ids"""
    n, L = len(S), len(S[0])
    mm = max_mm(L, ident)
    if n < 2 or mm == 0:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    Mx = np.frombuffer("".join(S).encode(), dtype=np.uint8).reshape(n, L)
    ea, eb = [], []

    def dense(ix):
        for s0 in range(0, len(ix), 2000):
            rows = ix[s0:s0 + 2000]
            d = (Mx[rows][:, None, :] != Mx[ix][None, :, :]).sum(2)
            r, c = np.nonzero(d <= mm)
            keep = ix[c] > rows[r]
            ea.append(ids[rows[r][keep]]); eb.append(ids[ix[c][keep]])
    if n <= 400:
        dense(np.arange(n))
    else:
        segs = np.array_split(np.arange(L), mm + 1)
        for sg in segs:
            key = np.ascontiguousarray(Mx[:, sg]).view(np.dtype((np.void, len(sg)))).ravel()
            u, inv = np.unique(key, return_inverse=True)
            order = np.argsort(inv, kind="stable")
            bounds = np.flatnonzero(np.r_[True, np.diff(inv[order]) != 0, True])
            for a, b in zip(bounds[:-1], bounds[1:]):
                if b - a > 1:
                    dense(order[a:b])
    if not ea:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    return np.concatenate(ea), np.concatenate(eb)


def lineages(donor, allele, cdr3, jg=None, ident=LIN_ID):
    """lineage id per clone (single linkage within donor x V allele [x J gene] x CDR3 length, identity >= ident)"""
    n = len(donor)
    d = pd.DataFrame({"d": donor, "a": allele if jg is None else pd.Series(allele).astype(str) + "|" + pd.Series(jg).astype(str), "s": cdr3})
    d["L"] = d.s.str.len().fillna(0).astype(int)
    d["node"] = d.groupby(["d", "a", "s"], sort=False).ngroup()          # unique (donor, allele, cdr3) strings
    un = d.drop_duplicates("node")
    nn = len(un)
    ea, eb = [], []
    for (dd, aa, L), g in un.groupby(["d", "a", "L"], sort=False):
        if L == 0 or len(g) < 2:
            continue
        a_, b_ = group_edges(g.s.tolist(), g.node.to_numpy(), ident)
        ea.append(a_); eb.append(b_)
    if ea:
        ea, eb = np.concatenate(ea), np.concatenate(eb)
    else:
        ea = eb = np.empty(0, np.int64)
    g = coo_matrix((np.ones(len(ea)), (ea, eb)), shape=(nn_all := d.node.max() + 1, nn_all))
    nc, lab = connected_components(g, directed=False)
    return lab[d.node.to_numpy()]


def ratio_ci(vals):
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    return (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))) if len(v) else (np.nan, np.nan)


def main():
    t0 = time.time()
    S = seqproc._load_module("s23u", "23_stats.py")
    E1 = seqproc._load_module("e1u", "23e1_donor_stats.py")
    d08 = seqproc._load_module("d08u", "08_targeting_null.py")
    chain = "HC"
    M.setup(chain)
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    z = np.load(OUT / f"multihit_rate_tables_v2_{chain}.npz")
    donors_T = list(z["donors"]); T = z["T"]
    dmap = {d: i for i, d in enumerate(donors_T)}
    D = len(donors_T)
    flags = pd.read_csv(QCD / "allele_screen_nt_HC.tsv", sep="\t")
    f56 = flags[flags.imgt_pos == 56]
    fkeys = set(zip(f56.donor_id, f56.allele, f56.germline_codon, f56.observed_codon))
    df = E1.load("oas", chain, "primary")
    A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
    ex = M2.pq_read(OUT / "oas_clones_HC.parquet", ["clone_id", "variant", "HC51_germ_codon", "HC51_obs_codon", "cdr3_aa", "j_gene"])
    ex = ex[ex.variant == "primary"].set_index("clone_id").reindex(df.clone_id)
    gcod, ocod = ex.HC51_germ_codon.fillna("").to_numpy(), ex.HC51_obs_codon.fillna("").to_numpy()
    cdr3 = ex.cdr3_aa.fillna("").to_numpy(); jg = ex.j_gene.fillna("").to_numpy()
    donor, al = df.donor_id.to_numpy(), df.v_allele.to_numpy()
    cid = df.clone_id.to_numpy()
    flagged = np.array([(d, a, g, o) in fkeys for d, a, g, o in zip(donor, al, gcod, ocod)])
    mem = common.scope_members(df, chain)
    L = A["L"]
    cons, germ_aa = A["cons_51"], A["germ_51"]
    ileOK = A["ok_pos_51"] & (germ_aa == "I") & np.isin(gcod, ["ATA", "ATT", "ATC"])
    obsY_emp = ileOK & (cons == "Y")
    nm = df.n_mutations.to_numpy(float)
    lbg = np.maximum(nm - (cons != "").astype(float), 0)
    ualle = np.unique(al)
    mb_by = {a: M.MUTBIN[chain].get(a, np.full(cfg.IMGT_POS_CUTOFF[chain], 255, np.uint8))[56] for a in ualle}
    mbin = np.array([mb_by[a] for a in al])
    # ---- S5F product null: per-allele e_multistep
    _prev = os.environ.get("S5F_WINDOW_NORM")
    os.environ["S5F_WINDOW_NORM"] = "1"                                       # 23u: the S5F-product null uses the window-normalized per-step probabilities (everything else here is unchanged)
    em_by = {a: E1.multistep_E(a, chain, "56", "Y") for a in ualle}
    if _prev is None:
        os.environ.pop("S5F_WINDOW_NORM", None)
    else:
        os.environ["S5F_WINDOW_NORM"] = _prev
    em = np.array([em_by[a] for a in al], float)
    el = A["ok_pos_51"] & (A["E_exact_51"] == 0) & (germ_aa != "Y") & (germ_aa != "")
    okm = el & ~np.isnan(em) & (em > 0)
    Ec_s5f = np.where(okm, 1 - (1 - np.nan_to_num(em)) ** L, 0.0)
    obsY_s5f = okm & (cons == "Y")
    obs_all = el & (cons == "Y")                                     # the 1b bar definition (multistep_specific k): el & consensus Tyr, not restricted to e_multistep > 0
    emp_el = ileOK & (mbin < 255) & ~flagged
    emp_el_unscr = ileOK & (mbin < 255)                              # SPEC_25 item 3: the unscreened set ('+weighting' null; default of 1b)
    # ---- lineages over the union of eligible clones (broad is the superset scope)
    U = np.flatnonzero(mem["broad"] & (emp_el | okm | obs_all))
    print(f"clones in the lineage clustering: {len(U):,}", flush=True)
    LIN = {}
    for rname, (samej, ident) in RULES.items():
        lu = lineages(donor[U], al[U], cdr3[U], jg[U] if samej else None, ident)
        lin_r = np.full(len(df), -1, np.int64); lin_r[U] = lu
        LIN[rname] = lin_r
        print(f"lineages [{rname}]: {len(np.unique(lu)):,} (vs {len(U):,} clones); {time.time() - t0:.0f}s", flush=True)
    lin = LIN["any_J_0.80"]
    ev = np.flatnonzero(mem["broad"] & ((obs_all) | (obsY_emp & ~flagged)))
    SUMR = []
    for rname, lin_r in LIN.items():
        rep = pd.DataFrame({"lineage": lin_r[ev], "clone_id": cid[ev], "donor_id": donor[ev], "v_allele": al[ev], "j_gene": jg[ev], "cdr3_aa": cdr3[ev], "cdr3_len": [len(x) for x in cdr3[ev]],
                            "germline_aa": germ_aa[ev], "n_mutations": nm[ev], "scope_germline": mem["germline"][ev], "scope_family": mem["family"][ev],
                            "in_s5f_product_observed": obsY_s5f[ev], "in_empirical_observed": (obsY_emp & emp_el)[ev]})
        cnt_l = rep.groupby("lineage").clone_id.transform("size")
        merged = rep[cnt_l >= 2].sort_values(["donor_id", "lineage"])
        merged.insert(0, "n_I51Y_clones_in_lineage", cnt_l[cnt_l >= 2])
        merged.to_csv(QCD / ("i51y_lineage_merges.tsv" if rname == "any_J_0.80" else f"i51y_lineage_merges_{rname}.tsv"), sep="\t", index=False)
        sa = merged[(merged.donor_id == "Kim_2020:Subject-A") & merged.scope_germline]
        for sc_ in SCOPES:
            r_ = rep if sc_ == "broad" else rep[rep["scope_" + sc_]]
            c_ = r_.groupby("lineage").clone_id.transform("size")
            SUMR.append(dict(lineage_rule=rname, scope=sc_, n_I51Y_clones=len(r_), n_I51Y_lineages=int(r_.lineage.nunique()), n_merged_lineages=int(r_[c_ >= 2].lineage.nunique()),
                             n_I51Y_clones_in_merged_lineages=int((c_ >= 2).sum()), lineages_among_all_eligible_clones=int(len(np.unique(lin_r[U]))), eligible_clones=int(len(U)),
                             subjectA_pair_merged=bool(len(sa) and sa.groupby("lineage").size().max() >= 2) if sc_ == "germline" else np.nan))
        print(f"[{rname}] I51Y lineages: {rep.lineage.nunique()} from {len(rep)} I51Y clones (broad); merged lineages (>= 2 I51Y clones): {merged.lineage.nunique()}; Subject-A germline pair merged: {len(sa) > 0}", flush=True)
    pd.DataFrame(SUMR).to_csv(QCD / "i51y_lineage_rules_summary.tsv", sep="\t", index=False)
    tabs = M2.outcome_tables()
    germ = common.germline_imgt()
    mut, sub = d08.get_s5f("HC")
    s5w = {a: M2.s5f_weights(a, tabs, d08, germ, mut, sub) for a in ualle}
    rows = []

    def make_lin(dcode, lcode):
        u, inv = np.unique(lcode, return_inverse=True)
        first = np.zeros(len(u), int); first[inv[::-1]] = np.arange(len(inv))[::-1]
        return inv, dcode[first]

    def unit_donor_sums(unit, dcode, Ec, obs, lin_struct, nD):
        """donor-level (O_d, E_d) for one unit from per-clone arrays"""
        if unit == "clones":
            return np.bincount(dcode, weights=obs, minlength=nD), np.bincount(dcode, weights=Ec, minlength=nD)
        if unit == "lineages":
            inv, dl = lin_struct
            s_ = np.bincount(inv, weights=-np.log1p(-np.minimum(Ec, 1 - 1e-12)))
            o = np.bincount(inv, weights=obs) > 0
            return np.bincount(dl, weights=o.astype(float), minlength=nD), np.bincount(dl, weights=1 - np.exp(-s_), minlength=nD)
        Od = np.bincount(dcode, weights=obs, minlength=nD)
        Ed = np.bincount(dcode, weights=Ec, minlength=nD)
        return (Od > 0).astype(float), 1 - np.exp(-Ed)

    for si, sc in enumerate(SCOPES):
        ed = M.EDGES[(chain, sc)]
        lb = np.searchsorted(ed, lbg, side="right")
        # ================= empirical nulls: empirical_both (nt screen + S5F weighting; the original 23m3 rows, unchanged) and empirical_weighting (SPEC_25 item 3: S5F weighting, NO nt screen, unscreened clone set)
        for nul, scr_idx, el_set in (("empirical_both", 1, emp_el), ("empirical_weighting", 0, emp_el_unscr)):
            m = mem[sc] & el_set
            idx = np.flatnonzero(m)
            dcode = np.array([dmap.get(d_, -1) for d_ in donor[idx]]); ok = dcode >= 0
            idx, dcode = idx[ok], dcode[ok]
            als = np.unique(al[idx]); aidx = {a: i for i, a in enumerate(als)}
            ai = np.array([aidx[a] for a in al[idx]])
            f2a = np.array([s5w[a][1][0] if s5w.get(a) else 0.0 for a in als]); f3a = np.array([s5w[a][1][1] if s5w.get(a) else 0.0 for a in als])
            mb, lbi, obs = mbin[idx].astype(int), lb[idx].astype(int), obsY_emp[idx].astype(float)
            LS = {rn: make_lin(dcode, lr[idx]) for rn, lr in LIN.items()}
            ls = LS["any_J_0.80"]
            N_d = np.bincount(dcode, minlength=D)
            O_d = np.bincount(dcode, weights=obs, minlength=D)
            Tsc = T[:, scr_idx, si].astype(float)                            # 1 = nt-screened, 0 = unscreened
            def Ec_of(cnt):
                tt = np.tensordot(cnt, Tsc, axes=(0, 0)); tot = tt.sum(-1)
                with np.errstate(divide="ignore", invalid="ignore"):
                    r2, r3 = np.where(tot > 0, tt[..., 2] / tot, 0), np.where(tot > 0, tt[..., 3] / tot, 0)
                return r2[mb, lbi] * f2a[ai] + r3[mb, lbi] * f3a[ai]
            rng = np.random.default_rng(cfg.RANDOM_SEED + 101 + si)
            act = np.flatnonzero(N_d + O_d > 0)
            units = [("clones", ""), ("lineages", "any_J_0.80"), ("lineages", "same_J_0.80"), ("lineages", "same_J_0.85"), ("donors", "")]
            point = {}
            Ec0 = Ec_of(np.ones(D))
            for u in units:
                O_u, E_u = unit_donor_sums(u[0], dcode, Ec0, obs, LS.get(u[1]), D)
                point[u] = (O_u, E_u)
            vals = {u: [] for u in units}; Evals = {u: [] for u in units}
            for _ in range(B):
                cnt = np.zeros(D); cnt[act] = np.bincount(rng.integers(0, len(act), len(act)), minlength=len(act))
                Ec = Ec_of(cnt)
                for u in units:
                    O_u, E_u = unit_donor_sums(u[0], dcode, Ec, obs, LS.get(u[1]), D)
                    o_, e_ = float(cnt @ O_u), float(cnt @ E_u)
                    vals[u].append(o_ / e_ if e_ > 0 else np.nan); Evals[u].append(e_)
            for u in units:
                O_u, E_u = point[u]
                lo, hi = ratio_ci(vals[u]); elo, ehi = ratio_ci(Evals[u])
                rows.append(dict(scope=sc, unit=u[0], lineage_rule=(u[1] or "n/a"), null=nul, n_eligible_clones=len(idx), n_eligible_donors=int((N_d > 0).sum()), observed=float(O_u.sum()), expected=float(E_u.sum()),
                                 expected_ci_low=elo, expected_ci_high=ehi, obs_over_expected=float(O_u.sum() / E_u.sum()), ci_low=lo, ci_high=hi, B=B,
                                 ci_method="donor bootstrap; empirical rates re-estimated in each resample (23m2 scheme)", observed_all_multistep=np.nan))
            print(f"  {sc} {nul} done {time.time() - t0:.0f}s", flush=True)
        # ================= s5f_product
        m = mem[sc] & okm
        idx = np.flatnonzero(m)
        udon = {d_: i for i, d_ in enumerate(pd.unique(donor[idx]))}
        dcode = np.array([udon[d_] for d_ in donor[idx]]); nD = len(udon)
        obs = obsY_s5f[idx].astype(float); Ec = Ec_s5f[idx]; LS = {rn: make_lin(dcode, lr[idx]) for rn, lr in LIN.items()}
        # all-multistep observed (bar definition) per unit
        idx_all = np.flatnonzero(mem[sc] & obs_all)
        rng = np.random.default_rng(cfg.RANDOM_SEED + 202 + si)
        for u in units:
            O_u, E_u = unit_donor_sums(u[0], dcode, Ec, obs, LS.get(u[1]), nD)
            vals = []
            for _ in range(B):
                cnt = np.bincount(rng.integers(0, nD, nD), minlength=nD).astype(float)
                vals.append((cnt @ O_u) / (cnt @ E_u) if (cnt @ E_u) > 0 else np.nan)
            lo, hi = ratio_ci(vals)
            if u[0] == "clones":
                oall = float(len(idx_all))
            elif u[0] == "lineages":
                oall = float(len(np.unique(LIN[u[1]][idx_all])))
            else:
                oall = float(len(np.unique(donor[idx_all])))
            rows.append(dict(scope=sc, unit=u[0], lineage_rule=(u[1] or "n/a"), null="s5f_product", n_eligible_clones=len(idx), n_eligible_donors=nD, observed=float(O_u.sum()), expected=float(E_u.sum()),
                             expected_ci_low=np.nan, expected_ci_high=np.nan, obs_over_expected=float(O_u.sum() / E_u.sum()), ci_low=lo, ci_high=hi, B=B,
                             ci_method="donor bootstrap (expectation fixed per clone)", observed_all_multistep=oall))
        print(f"  {sc} s5f_product done {time.time() - t0:.0f}s", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "i51y_units.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(R[["scope", "null", "unit", "lineage_rule", "n_eligible_clones", "observed", "expected", "obs_over_expected", "ci_low", "ci_high", "observed_all_multistep"]].round(3).to_string(index=False))
    # validation against the existing clone-level tables
    b = pd.read_csv(OUT / "i51y_empirical_baseline_v2.tsv", sep="\t", keep_default_na=False)
    for nul, var in (("empirical_both", "+both"), ("empirical_weighting", "+weighting")):
        bb = b[b.variant == var].set_index("scope")
        for sc in SCOPES:
            r = R[(R.scope == sc) & (R.unit == "clones") & (R.null == nul)].iloc[0]
            print(f"validation {nul} {sc}: units file obs {r.observed:.0f} E {r.expected:.3f} ratio {r.obs_over_expected:.4f} [{r.ci_low:.4f}, {r.ci_high:.4f}]  vs 23m2 {var} obs {bb.loc[sc].observed_I51Y_clones} E {bb.loc[sc].E_emp:.3f} ratio {bb.loc[sc].obs_over_E_emp:.4f} [{bb.loc[sc].ci_low:.4f}, {bb.loc[sc].ci_high:.4f}]")
    print(f"23m3 wall {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
