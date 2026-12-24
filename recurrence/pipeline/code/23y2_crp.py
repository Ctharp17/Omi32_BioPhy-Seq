"""
23y2_crp.py -- SPEC_26: conditional residue preference (CRP) replaces "normalized specific = specific / positional" as the residue-preference metric.  BioPhy-Seq env, S5F_WINDOW_NORM=1.

Definition (per position p, destination d reachable in ONE nt step from the clone's germline codon, e_d(allele) > 0; clone eligibility, masks, screens and evidence exactly as positional / specific):
  M_k   = 1 if clone k's consensus residue at p is ANY single-step-reachable non-germline residue of its allele (e > 0), else 0; clones mutated to a MULTI-STEP residue are excluded from numerator and
          denominator (counted, never dropped silently: n_multistep_mutated_excluded).
  y_kd  = 1 if the consensus residue is d (y <= M).         pi_kd = e_d(allele_k) / sum_{d' single-step} e_d'(allele_k)   (= e_d / p_pos, an identity after the SPEC_25 fix).
  Per donor: O = sum_k y_kd,  E = sum_k M_k pi_kd.   CRP_d = O/E with the usual estimators (clone_pooled, donor_balanced, two_stage_dl, glmm_marginal [primary], 2,000-refit donor bootstrap: 23e2.process_group).
No thinning, no L.  sum_d E_d = sum_d O_d = n_M by construction, so pooled CRP over all destinations is exactly 1 (verification 1).
Stages (argv): focal | allsite | merge
  focal  : OAS / Wu / Cao x 6 substitutions x 3 scopes (+ same-start, + LC broad = IGKV twin) -> rows (metric 'crp') appended to estimates.tsv, estimates_same_start.tsv, lc_broad_igkv/*.tsv; crp_focal.tsv;
           pooled_crp_checks.tsv (all destinations at the 7 Omi-32 positions, every dataset x chain x scope); crp_hand_check.tsv (germline clone_pooled recomputed from the clone table).
  allsite: OAS germline + family, every position x single-step destination (23t.Chain machinery): crp columns for all_site_specific.tsv, rank rows for all_site_percentiles.tsv (donor-bootstrap CIs, B_PCT).
Outputs besides the tables: qc/full_depth/condpref/*.tsv.  The old specific/positional ratio stays in all_site_specific.tsv (norm_* and normalized_specific_ratio_*).
Rerun note: any rerun of 23t (analyze + exposure) regenerates all_site_*.tsv WITHOUT the crp columns; rerun `23y2_crp.py allsite` and then `23v columns` (snapshots refreshed) afterwards.
"""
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

assert os.environ.get("S5F_WINDOW_NORM") == "1", "run with S5F_WINDOW_NORM=1 (estimators use the window-normalized E)"
E2 = seqproc._load_module("e2y", "23e2_estimators.py")
E1 = seqproc._load_module("e1y", "23e1_donor_stats.py")
S = E2.S
common = S.common
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
CP = QCD / "condpref"
CP.mkdir(exist_ok=True)
SUBS = [("HC", "31"), ("HC", "55"), ("HC", "58"), ("HC", "84"), ("LC", "28"), ("LC", "32")]
XW = pd.read_csv(QCD / "omi32_kabat_imgt_crosswalk.tsv", sep="\t", dtype=str)
GERM = {(c, k): XW[(XW.chain == c) & (XW.kabat_pos == k)].germline_aa.iloc[0] for c, k in SUBS}
MIN_EXPECTED, B_PCT = 5.0, 200


# ------------------------------------------------------------------------------------------------ core
def crp_core(acode, Evecs, cons, ok):
    """acode (n,) allele index; Evecs {dest: (n_alleles,) single-step e}; cons (n,) consensus aa ('' = none); ok (n,) eligibility.
    Returns dests, Emat (n_alleles, nd), psum (n_alleles,), ci (n,) index of the consensus dest (-1 = not single-step reachable / none), M, excl."""
    dests = sorted(Evecs)
    Emat = np.stack([np.nan_to_num(Evecs[d]) for d in dests], 1) if dests else np.zeros((len(np.unique(acode)), 0))
    psum = Emat.sum(1)
    didx = {d: i for i, d in enumerate(dests)}
    ci = pd.Series(cons).map(didx).fillna(-1).to_numpy().astype(int)
    Econs = np.where(ci >= 0, Emat[acode, np.clip(ci, 0, None)], 0.0) if dests else np.zeros(len(cons))
    mutated = ok & (cons != "")
    M = mutated & (Econs > 0)
    excl = mutated & ~M
    return dests, Emat, psum, ci, M, excl


def donor_sums_crp(dcodes, nD, mask, Emat_col, psum_a, ci, j, nseq=None):
    """donor-level n (single-step-mutated clones), O (consensus == dest j), E (sum pi_j) over `mask` (= scope & M)"""
    idx = np.flatnonzero(mask)
    dc = dcodes[idx]
    pi = np.where(psum_a[idx] > 0, Emat_col[idx] / np.where(psum_a[idx] > 0, psum_a[idx], 1.0), 0.0)
    n = np.bincount(dc, minlength=nD).astype(float)
    O = np.bincount(dc, weights=(ci[idx] == j).astype(float), minlength=nD)
    E = np.bincount(dc, weights=pi, minlength=nD)
    ns = np.bincount(dc, weights=(nseq[idx] if nseq is not None else np.ones(len(idx))), minlength=nD)
    return n, O, E, ns


def run_group(args):
    return E2.process_group(args)


# ------------------------------------------------------------------------------------------------ focal
def stage_focal():
    t0 = time.time()
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    _, esub = S.s5f_tables()
    dests_at = {}
    for (a, ch, ip, d) in esub:
        dests_at.setdefault((ch, ip), set()).add(d)
    groups, meta, groups_sd, meta_sd, pooled_rows, hand = [], {}, [], {}, [], []
    lc_groups, lc_meta, lc_groups_sd, lc_meta_sd = [], {}, [], {}
    for ds in ("oas", "wu", "cao"):
        for chain in ("HC", "LC"):
            df = E1.load(ds, chain, "primary")
            if df.empty:
                continue
            mem0 = common.scope_members(df, chain)
            al = df["v_allele"].to_numpy()
            acode, ua = pd.factorize(al)
            dcodes, udon = pd.factorize(df["donor_id"].to_numpy())
            nD = len(udon)
            variants = [("main", mem0)]
            if chain == "LC" and ds != "cao" or (chain == "LC" and ds == "cao"):
                m2 = dict(mem0); m2["broad"] = np.array([a.startswith("IGKV") for a in al]); variants.append(("igkv", m2))
            for ev in (("all", "strict") if ds != "cao" else ("all",)):
                A = S.clone_arrays(df, chain, ev, "conditional", pm, blk, scr)
                nseq = A["nseq"]
                for kn, ip in S.AMAP[chain].items():
                    cons, ok = A[f"cons_{kn}"], A[f"ok_pos_{kn}"]
                    Evecs = {d: np.array([esub.get((a, chain, ip, d), 0.0) for a in ua]) for d in dests_at[(chain, ip)]}
                    dests, Emat, psum, ci, M, excl = crp_core(acode, Evecs, cons, ok)
                    psum_a = psum[acode]
                    name = S.SPEC_NAMES.get((chain, kn))
                    for vname, mem in variants:
                        for sc, sm in mem.items():
                            if vname == "igkv" and sc != "broad":
                                continue
                            m = sm & M
                            # pooled check over ALL destinations at this position (verification 1)
                            if vname == "main" and m.any():
                                sO = sE = 0.0
                                for j, d in enumerate(dests):
                                    n_, O_, E_, _ = donor_sums_crp(dcodes, nD, m, Emat[acode, j], psum_a, ci, j)
                                    sO += O_.sum(); sE += E_.sum()
                                pooled_rows.append(dict(dataset=ds, chain=chain, scope=sc, evidence=ev, position=f"{chain}{kn}", n_single_step_mutated=int(m.sum()), sum_O=sO, sum_E=sE, pooled_crp=sO / sE, abs_diff_over_n=abs(sO - sE) / max(m.sum(), 1),
                                                        n_multistep_mutated_excluded=int((sm & excl).sum())))
                            if name is None or (chain, kn) == ("HC", "51"):
                                continue
                            tgt = S.TARGET[(chain, kn)]
                            if tgt not in dests:
                                continue
                            j = dests.index(tgt)
                            nsel, Osel, Esel, nsq = donor_sums_crp(dcodes, nD, m, Emat[acode, j], psum_a, ci, j, nseq)
                            present = nsel > 0
                            if not present.any():
                                continue
                            key = (ds, chain, sc, ev, "primary", "conditional", "main", "crp", name)
                            g = (key, Osel[present], Esel[present], nsel[present], nsq[present])
                            info = dict(n_multistep_mutated_excluded=int((sm & excl).sum()), n_single_step_mutated=int(m.sum()), n_target=float(Osel.sum()), n_eligible_callable=int((sm & ok).sum()))
                            same = m & (A[f"germ_{kn}"] == GERM[(chain, kn)])
                            ns2, Os2, Es2, nq2 = donor_sums_crp(dcodes, nD, same, Emat[acode, j], psum_a, ci, j, nseq)
                            p2 = ns2 > 0
                            g2 = (key, Os2[p2], Es2[p2], ns2[p2], nq2[p2]) if p2.any() else None
                            info2 = dict(n_multistep_mutated_excluded=int((sm & excl & (A[f"germ_{kn}"] == GERM[(chain, kn)])).sum()), n_single_step_mutated=int(same.sum()), n_target=float(Os2.sum()),
                                         n_clones_any_start=int(m.sum()), same_start_fraction=float(same.sum() / m.sum()) if m.sum() else np.nan)
                            if vname == "main":
                                groups.append(g); meta[key] = info
                                if g2 is not None:
                                    groups_sd.append(g2); meta_sd[key] = info2
                            else:
                                lc_groups.append(g); lc_meta[key] = info
                                if g2 is not None:
                                    lc_groups_sd.append(g2); lc_meta_sd[key] = info2
                            # hand check (germline scope, one codon, any start): (n_d / n_M) / pi_d
                            if sc == "germline" and ev == "all" and vname == "main":
                                ref = {"HC": "IGHV3-33*01", "LC": "IGKV3-20*01"}[chain]
                                if ref in set(ua):
                                    ai = list(ua).index(ref)
                                    pi_d = Evecs[tgt][ai] / psum[ai]
                                    hand.append(dict(dataset=ds, chain=chain, substitution=name, pi_d=pi_d, n_single_step_mutated=int(m.sum()), n_d=int(((ci == j) & m).sum()), hand_crp=(((ci == j) & m).sum() / m.sum()) / pi_d if m.sum() else np.nan))
            print(f"  loaded {ds} {chain} {time.time() - t0:.0f}s", flush=True)
    print(f"{len(groups)} + {len(groups_sd)} + {len(lc_groups)} + {len(lc_groups_sd)} groups", flush=True)
    PR = pd.DataFrame(pooled_rows); PR.to_csv(CP / "pooled_crp_checks.tsv", sep="\t", index=False)
    print(f"VERIFICATION 1: {len(PR)} dataset x chain x scope x evidence x position cells; max |pooled CRP - 1| = {abs(PR.pooled_crp - 1).max():.3e}; max |sumO - sumE| / n = {PR.abs_diff_over_n.max():.3e}", flush=True)
    HD = pd.DataFrame(hand)
    results = {}
    with get_context("fork").Pool(min(8, cfg.N_WORKERS)) as pool:
        for tag, gl in (("main", groups), ("same", groups_sd), ("lc", lc_groups), ("lc_same", lc_groups_sd)):
            res = pool.map(run_group, gl, chunksize=1)
            results[tag] = list(zip(gl, res))
            print(f"  estimators {tag} done {time.time() - t0:.0f}s", flush=True)
    metas = {"main": meta, "same": meta_sd, "lc": lc_meta, "lc_same": lc_meta_sd}
    outs = {}
    for tag, pairs in results.items():
        rows = []
        for g, r in pairs:
            for x in r:
                x.update({k: v for k, v in metas[tag][g[0]].items() if k != "n_target"})
                if tag.endswith("same") or tag == "same":
                    x["start_residue_filter"] = f"germline_aa={GERM[(g[0][1], [k for c, k in SUBS if c == g[0][1] and S.SPEC_NAMES[(c, k)] == g[0][8]][0])]}"
                    x["n_clones_any_start"] = metas[tag][g[0]]["n_clones_any_start"]; x["same_start_fraction"] = metas[tag][g[0]]["same_start_fraction"]
            rows.extend(r)
        outs[tag] = pd.DataFrame(rows)
    # hand check vs clone_pooled estimate
    cpool = outs["main"][(outs["main"].estimator == "clone_pooled") & (outs["main"].scope == "germline") & (outs["main"].evidence == "all")][["dataset", "chain", "pos_or_pair", "estimate"]].rename(columns={"pos_or_pair": "substitution", "estimate": "estimates_clone_pooled"})
    HD = HD.merge(cpool, on=["dataset", "chain", "substitution"], how="left")
    HD["abs_diff"] = (HD.hand_crp - HD.estimates_clone_pooled).abs()
    HD.to_csv(CP / "crp_hand_check.tsv", sep="\t", index=False)
    print("VERIFICATION 4 (germline clone_pooled by hand vs estimator): max |diff| = %.3e over %d cells" % (HD.abs_diff.max(), len(HD)), flush=True)
    print(HD.round(4).to_string(index=False))
    # ---- append to the estimate tables (refuse to run twice)
    def append(path, new, lcpath=False):
        old = pd.read_csv(path, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
        assert "crp" not in set(old.metric), f"{path} already carries crp rows"
        pd.concat([old, new], ignore_index=True).to_csv(path, sep="\t", index=False)
    # main files: LC broad rows there are IGKV+IGLV (as all other metrics); the IGKV twin goes to lc_broad_igkv/
    append(OUT / "estimates.tsv", outs["main"])
    append(OUT / "estimates_same_start.tsv", outs["same"])
    append(OUT / "lc_broad_igkv" / "estimates.tsv", outs["lc"])
    append(OUT / "lc_broad_igkv" / "estimates_same_start.tsv", outs["lc_same"])
    # convenience table in the spec's column names (primary estimator for each dataset)
    def conv(df):
        d = df[((df.dataset == "oas") & (df.estimator == "glmm_marginal")) | ((df.dataset != "oas") & (df.estimator == "clone_pooled"))]
        d = d[(d.evidence == "all")]
        return d.assign(crp=d.estimate, crp_ci_low=d.ci_low, crp_ci_high=d.ci_high, n_target=d.n_events)[["dataset", "chain", "scope", "pos_or_pair", "estimator", "crp", "crp_ci_low", "crp_ci_high", "n_clones", "n_multistep_mutated_excluded", "n_target", "n_donors"]].rename(columns={"pos_or_pair": "substitution", "n_clones": "n_single_step_mutated"})
    cf = pd.concat([conv(outs["main"]).assign(lc_broad="igkv+iglv" if True else ""), conv(outs["lc"]).assign(lc_broad="igkv")], ignore_index=True)
    cf.to_csv(OUT / "crp_focal.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(cf[(cf.dataset == "oas")].round(3).to_string(index=False))
    print(f"23y2 focal wall {time.time() - t0:.0f}s")


# ------------------------------------------------------------------------------------------------ all-site
_BS = {}


def _boot(b):
    idx = _BS["idx"][b]
    Om, Em = _BS["O"], _BS["E"]
    out = np.full(len(Om), np.nan)
    for i in range(len(Om)):
        out[i] = T.fit_glmm(Om[i][idx], Em[i][idx])
    return out


def stage_allsite():
    global T
    t0 = time.time()
    T = seqproc._load_module("t23y", "23t_all_site_enrichment.py")
    sys.modules["t23y"] = T
    rows, pct, top = [], [], []
    for chain in ("HC", "LC"):
        C = T.Chain(chain)
        dcodes, nD = C.donor_codes, C.D
        data = {sc: {} for sc in T.SCOPES}
        excl = {sc: {} for sc in T.SCOPES}
        for p in C.positions:
            ok, cons = C.position_arrays(p)[:2]
            dests = sorted({d for (pp, d) in C.ES if pp == p})
            if not dests:
                continue
            Evecs = {d: C.ES[(p, d)] for d in dests}
            dd, Emat, psum, ci, M, ex = crp_core(C.acode, Evecs, cons, ok)
            psum_a = psum[C.acode]
            for sc in T.SCOPES:
                m = C.mem[sc] & M
                excl[sc][p] = (int((C.mem[sc] & ex).sum()), int(m.sum()))
                if not m.any():
                    continue
                for j, d in enumerate(dd):
                    n_, O_, E_, _ = donor_sums_crp(dcodes, nD, m, Emat[C.acode, j], psum_a, ci, j)
                    if E_.sum() > 0 or O_.sum() > 0:
                        germ_ok = None
                        data[sc][(p, d)] = (n_, O_, E_)
        print(f"  {chain}: per-destination sums done {time.time() - t0:.0f}s", flush=True)
        for sc in T.SCOPES:
            D = data[sc]
            keys = sorted(D)
            Sub = []
            for (p, d) in keys:
                n_, O_, E_ = D[(p, d)]
                Sub.append(dict(chain=chain, scope=sc, imgt_pos=p, dest_aa=d, crp_n_single_step_mutated=int(excl[sc][p][1]), crp_n_multistep_excluded=int(excl[sc][p][0]), crp_O=float(O_.sum()), crp_E=float(E_.sum()),
                                crp_clone_pooled=float(O_.sum() / E_.sum()) if E_.sum() > 0 else np.nan, crp_glmm_marginal=T.fit_glmm(O_, E_) if E_.sum() > 0 else np.nan, crp_kept=bool(E_.sum() >= MIN_EXPECTED)))
            Sd = pd.DataFrame(Sub)
            rows.append(Sd)
            # ---- percentiles (23t rules: strictly-below among the other kept items; IMGT classes / regions)
            sub_list = keys
            vals = Sd.crp_glmm_marginal.to_numpy(float)
            ok = Sd.crp_kept.to_numpy(bool) & np.isfinite(vals)
            regs = np.array([T.region_of(p) for p, d in sub_list]); cls_ = np.array([T.rclass(r) for r in regs])
            didx = np.flatnonzero(np.any([D[k][0] > 0 for k in sub_list[:200]], axis=0)) if False else None
            seen = np.zeros(nD, bool)
            for k in sub_list:
                seen |= D[k][0] > 0
            didx = np.flatnonzero(seen)
            rng = np.random.default_rng(cfg.RANDOM_SEED + 261 + (1 if chain == "LC" else 0) + (10 if sc == "family" else 0))
            idxs = [didx[rng.integers(0, len(didx), len(didx))] for _ in range(B_PCT)]
            _BS["O"] = [D[k][1] for k in sub_list]; _BS["E"] = [D[k][2] for k in sub_list]; _BS["idx"] = idxs
            with get_context("fork").Pool(min(cfg.N_WORKERS, 8)) as pool:
                reps = pool.map(_boot, range(B_PCT), chunksize=4)
            Bv = np.stack(reps)                         # B x items
            print(f"  {chain} {sc}: {len(sub_list)} destinations, percentile bootstrap ({B_PCT}) done {time.time() - t0:.0f}s", flush=True)

            def pcts(i, vec):
                sel = ok & np.isfinite(vec); sel_i = sel.copy(); sel_i[i] = False; x = vec[i]
                return (T.pct_rank(vec[sel_i], x), T.pct_rank(vec[sel_i & (cls_ == cls_[i])], x), T.pct_rank(vec[sel_i & (regs == regs[i])], x))
            for i, (p, d) in enumerate(sub_list):
                nm = T.OMI_SUB.get((chain, p, d), "")
                if not nm:
                    continue
                pt = pcts(i, vals)
                bb = np.array([pcts(i, Bv[b]) for b in range(B_PCT)])
                ci = [(np.nanpercentile(bb[:, j], 2.5), np.nanpercentile(bb[:, j], 97.5)) if np.isfinite(bb[:, j]).sum() >= 50 else (np.nan, np.nan) for j in range(3)]
                pct.append(dict(table="omi32", chain=chain, scope=sc, metric="crp_glmm_marginal", item=nm, imgt_pos=p, dest_aa=d, region=regs[i], region_class=cls_[i], value=vals[i], rank_set_n=int((ok & np.isfinite(vals)).sum()),
                                pctile_overall=pt[0], pctile_overall_ci_low=ci[0][0], pctile_overall_ci_high=ci[0][1], pctile_within_class=pt[1], pctile_within_class_ci_low=ci[1][0], pctile_within_class_ci_high=ci[1][1],
                                pctile_within_region=pt[2], pctile_within_region_ci_low=ci[2][0], pctile_within_region_ci_high=ci[2][1], item_in_rank_set=bool(ok[i])))
            order = np.argsort(-np.where(ok, vals, -np.inf))[:10]
            for r_, i in enumerate(order, 1):
                p, d = sub_list[i]
                top.append(dict(table="top10", chain=chain, scope=sc, metric="crp_glmm_marginal", rank=r_, item=T.OMI_SUB.get((chain, p, d)) or f"IMGT {p}>{d}", imgt_pos=p, dest_aa=d, region=regs[i], region_class=cls_[i], value=vals[i]))
    Sd = pd.concat(rows, ignore_index=True)
    Sd.to_csv(CP / "crp_allsite_raw.tsv", sep="\t", index=False)
    pd.DataFrame(pct + top).to_csv(CP / "crp_percentile_rows_raw.tsv", sep="\t", index=False)
    print(f"23y2 allsite wall {time.time() - t0:.0f}s", flush=True)


def stage_merge():
    """merge the raw all-site CRP outputs into all_site_specific.tsv / all_site_percentiles.tsv (idempotence guard) -- run before `23v columns` (after refreshing its snapshots)"""
    A = pd.read_csv(OUT / "all_site_specific.tsv", sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    assert "crp_glmm_marginal" not in A.columns, "already merged"
    Sd = pd.read_csv(CP / "crp_allsite_raw.tsv", sep="\t", keep_default_na=False, na_values=[""], dtype={"dest_aa": str})
    A["normalized_specific_ratio_clone_pooled"] = A["norm_clone_pooled"]          # SPEC_26: the old specific / positional ratio, kept under its new name (norm_* columns also kept)
    A["normalized_specific_ratio_glmm_marginal"] = A["norm_glmm_marginal"]
    M = A.merge(Sd, on=["chain", "scope", "imgt_pos", "dest_aa"], how="left")
    assert len(M) == len(A)
    # item CIs for the Omi-32 substitutions from the 2,000-refit focal estimates
    E = pd.read_csv(OUT / "estimates.tsv", sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    El = pd.read_csv(OUT / "lc_broad_igkv" / "estimates.tsv", sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    e = E[(E.metric == "crp") & (E.dataset == "oas") & (E.estimator == "glmm_marginal") & (E.evidence == "all") & E.scope.isin(["germline", "family"])]
    e = e[["chain", "scope", "pos_or_pair", "ci_low", "ci_high"]].rename(columns={"pos_or_pair": "omi32_name", "ci_low": "crp_glmm_marginal_ci_low", "ci_high": "crp_glmm_marginal_ci_high"})
    M = M.merge(e, on=["chain", "scope", "omi32_name"], how="left")
    assert len(M) == len(A)
    M.to_csv(OUT / "all_site_specific.tsv", sep="\t", index=False)
    Pc = pd.read_csv(OUT / "all_site_percentiles.tsv", sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    assert "crp_glmm_marginal" not in set(Pc.metric)
    New = pd.read_csv(CP / "crp_percentile_rows_raw.tsv", sep="\t", keep_default_na=False, na_values=[""], dtype={"dest_aa": str})
    pd.concat([Pc, New], ignore_index=True).to_csv(OUT / "all_site_percentiles.tsv", sep="\t", index=False)
    print("merged: all_site_specific", M.shape, "all_site_percentiles", len(Pc) + len(New))


if __name__ == "__main__":
    {"focal": stage_focal, "allsite": stage_allsite, "merge": stage_merge}[sys.argv[1]]()
