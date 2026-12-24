"""
31_compare.py -- SPEC_31 item F (and the SPEC_30 / SPEC_31 parts of the G2 memo): comparison of the candidate call definitions.  Any env with pandas / scipy.

Inputs : result/full_depth/spec31/{estimates_calldef_,all_site_*_,error_floor_allsite_,pooled_crp_}{def}.tsv, spec30/{focal30_,landscape_summary30_}{def}.tsv, spec32/calldef_summary.tsv
Outputs: result/full_depth/spec31/compare_calldef.tsv, compare_sites_calldef.tsv; result/full_depth/spec30/focal30.tsv and sensitivity30.tsv, cold_diag30.tsv, lowload30.tsv,
         landscape_summary30.tsv (concatenations); qc/full_depth/spec30_31_32/g2_numbers.json (trigger quantities T1-T5)
Estimator conventions.  C-definitions: glmm_marginal (OAS primary) for single-site values and percentiles.  W has no GLMM (SPEC_32): its single-site values are donor_balanced
(and clone_pooled); clone_pooled is the like-for-like comparison with C-definitions.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg

OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SP30, SP31, SP32 = OUT, OUT, OUT / "spec32"
WORK = QCD
DEFS = ["C0", "C1", "C1s", "C2", "C3", "C4", "W"]
CDEFS = ["C0", "C1", "C1s", "C2", "C3", "C4"]
LADDER = ["C1", "C2", "C3", "C4"]
SCOPES = ("germline", "family")


def rd(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)


def cat30():
    F = pd.concat([rd(SP30 / f"focal30_{d}.tsv") for d in DEFS if (SP30 / f"focal30_{d}.tsv").exists()], ignore_index=True)
    F.to_csv(SP30 / "focal30.tsv", sep="\t", index=False)
    S = pd.concat([rd(SP30 / f"sensitivity30_{d}.tsv") for d in DEFS if (SP30 / f"sensitivity30_{d}.tsv").exists()], ignore_index=True)
    S.to_csv(SP30 / "sensitivity30.tsv", sep="\t", index=False)
    LS = pd.concat([rd(SP30 / f"landscape_summary30_{d}.tsv") for d in DEFS if (SP30 / f"landscape_summary30_{d}.tsv").exists()], ignore_index=True)
    LS.to_csv(SP30 / "landscape_summary30.tsv", sep="\t", index=False)
    cd = pd.concat([rd(f) for f in sorted(SP30.glob("cold_diag30_*.tsv"))], ignore_index=True)
    cd.to_csv(SP30 / "cold_diag30.tsv", sep="\t", index=False)
    ll = pd.concat([rd(f) for f in sorted(SP30.glob("lowload30_*.tsv"))], ignore_index=True)
    ll.to_csv(SP30 / "lowload30.tsv", sep="\t", index=False)
    return F, S, LS, cd, ll


def single_site_table():
    """one row per (calldef, scope, chain, metric, quantity, estimator) for the focal single-site quantities"""
    parts = []
    for d in DEFS:
        f = SP31 / f"estimates_calldef_{d}.tsv"
        if f.exists():
            parts.append(rd(f).assign(calldef=d))
    E = pd.concat(parts, ignore_index=True)
    return E


def main():
    F, Sx, LS, cd, ll = cat30()
    E = single_site_table()
    nums = {}
    # ----------------------------------------------------- coupling focal comparison
    cur = rd(OUT / "landscape_mh_omi32_pairs.tsv")
    cur = cur[cur.focal & (cur.scope.isin(SCOPES))][["chain", "scope", "pair", "mh_log_or", "ci_low", "ci_high"]].rename(columns={"mh_log_or": "cur", "ci_low": "cur_lo", "ci_high": "cur_hi"})
    Fm = F[F.focal].merge(cur, on=["chain", "scope", "pair"], how="left")
    Fm["C5_shift_over_current_hw"] = (Fm.mh_log_or - Fm.cur) / ((Fm.cur_hi - Fm.cur_lo) / 2)
    Fm["hw"] = (Fm.ci_high - Fm.ci_low) / 2
    c0 = Fm[Fm.calldef == "C0"].set_index(["chain", "scope", "pair"])
    Fm["shift_over_C0_hw"] = [(r.mh_log_or - c0.loc[(r.chain, r.scope, r.pair), "mh_log_or"]) / c0.loc[(r.chain, r.scope, r.pair), "hw"] for r in Fm.itertuples()]
    Fm["pct_shift_vs_C0"] = [r.pct_short - c0.loc[(r.chain, r.scope, r.pair), "pct_short"] for r in Fm.itertuples()]
    Fm["ci_width_ratio_vs_C0"] = [(r.ci_high - r.ci_low) / (c0.loc[(r.chain, r.scope, r.pair), "ci_high"] - c0.loc[(r.chain, r.scope, r.pair), "ci_low"]) for r in Fm.itertuples()]
    Fm.to_csv(WORK / "g2_coupling_focal.tsv", sep="\t", index=False)
    lad = Fm[Fm.calldef.isin(LADDER)]
    nums["T1_coupling_max_shift_over_C0_hw"] = float(lad.shift_over_C0_hw.abs().max())
    nums["T1_coupling_max_pct_shift"] = float(lad.pct_shift_vs_C0.abs().max())
    nums["C5_any_gt_1"] = bool((Fm.C5_shift_over_current_hw.abs() > 1).any())
    # ----------------------------------------------------- single-site focal comparison (OAS)
    E = E[(E.dataset == "oas") & E.scope.isin(SCOPES) & E.metric.isin(["positional", "specific", "crp"])]
    rows = []
    for est_name, est_for_c in (("glmm_marginal", "glmm_marginal"), ("clone_pooled", "clone_pooled")):
        e = E[E.estimator == est_name]
        base = e[e.calldef == "C0"].set_index(["chain", "scope", "metric", "pos_or_pair"])
        for r in e.itertuples():
            k = (r.chain, r.scope, r.metric, r.pos_or_pair)
            if k not in base.index:
                continue
            b = base.loc[k]
            hw0 = (b.ci_high - b.ci_low) / 2
            rows.append(dict(estimator=est_name, calldef=r.calldef, scope=r.scope, chain=r.chain, metric=r.metric, quantity=r.pos_or_pair, value=r.estimate, ci_low=r.ci_low, ci_high=r.ci_high,
                             shift_over_C0_hw=(r.estimate - b.estimate) / hw0 if hw0 > 0 else np.nan, ci_width_ratio_vs_C0=(r.ci_high - r.ci_low) / (b.ci_high - b.ci_low) if (b.ci_high - b.ci_low) > 0 else np.nan,
                             n_clones=r.n_clones, n_donors=r.n_donors, n_events=r.n_events))
    SS = pd.DataFrame(rows)
    SS.to_csv(WORK / "g2_single_site_focal.tsv", sep="\t", index=False)
    g = SS[(SS.estimator == "glmm_marginal") & SS.calldef.isin(LADDER)]
    nums["T1_single_max_shift_over_C0_hw"] = float(g.shift_over_C0_hw.abs().max())
    # ----------------------------------------------------- all-site percentiles + site-level correlations
    pcs, sites_p, sites_s = [], {}, {}
    for d in DEFS:
        f = SP31 / f"all_site_percentiles_{d}.tsv"
        if f.exists():
            pcs.append(rd(f).assign(calldef=d))
        fp, fs = SP31 / f"all_site_positional_{d}.tsv", SP31 / f"all_site_specific_{d}.tsv"
        if fp.exists():
            sites_p[d] = rd(fp)
            sites_s[d] = rd(fs)
    PC = pd.concat(pcs, ignore_index=True)
    # percentile metric used per definition: glmm_marginal for C, donor_balanced for W (+ clone_pooled positional)
    PC["metric_family"] = PC.metric.str.replace("_glmm_marginal", "").str.replace("_donor_balanced", "").str.replace("_clone_pooled", "")
    PCg = PC[PC.metric.str.endswith("glmm_marginal") | PC.metric.str.endswith("donor_balanced")]
    base = PCg[PCg.calldef == "C0"].set_index(["chain", "scope", "metric_family", "item"])
    prow = []
    for r in PCg.itertuples():
        k = (r.chain, r.scope, r.metric_family, r.item)
        if k not in base.index:
            continue
        b = base.loc[k]
        prow.append(dict(calldef=r.calldef, chain=r.chain, scope=r.scope, metric=r.metric, item=r.item, value=r.value, pctile_overall=r.pctile_overall,
                         d_overall=r.pctile_overall - b.pctile_overall, d_class_imgt=r.pctile_within_class_imgt - b.pctile_within_class_imgt,
                         d_class_kabat=r.pctile_within_class_kabat - b.pctile_within_class_kabat, d_region_imgt=r.pctile_within_region_imgt - b.pctile_within_region_imgt,
                         d_region_kabat=r.pctile_within_region_kabat - b.pctile_within_region_kabat, pctile_within_class_imgt=r.pctile_within_class_imgt,
                         pctile_within_class_kabat=r.pctile_within_class_kabat, pctile_within_region_imgt=r.pctile_within_region_imgt, pctile_within_region_kabat=r.pctile_within_region_kabat))
    PP = pd.DataFrame(prow)
    PP.to_csv(WORK / "g2_percentile_shifts.tsv", sep="\t", index=False)
    dcols = ["d_overall", "d_class_imgt", "d_class_kabat", "d_region_imgt", "d_region_kabat"]
    nums["T1_single_max_pct_shift"] = float(PP[PP.calldef.isin(LADDER)][dcols].abs().max().max())
    # site-level Spearman (positional + specific enrichment) between definitions
    cor = []
    pairs = [(d, "C0") for d in DEFS if d != "C0"] + [("C3", "C1"), ("C1", "C4"), ("C2", "C3"), ("C1", "C1s"), ("W", "C1"), ("W", "C2")]
    for a, b in pairs:
        if a not in sites_p or b not in sites_p:
            continue
        for tab, S_, key, cols in (("positional", sites_p, ["chain", "scope", "imgt_pos"], ("enr_R_glmm_marginal", "enr_R_clone_pooled", "enr_R_donor_balanced")),
                                   ("specific", sites_s, ["chain", "scope", "imgt_pos", "dest_aa"], ("enr_glmm_marginal", "enr_clone_pooled", "enr_donor_balanced"))):
            for sc in SCOPES:
                for chain in ("HC", "LC"):
                    A_, B_ = S_[a], S_[b]
                    A_, B_ = A_[(A_.chain == chain) & (A_.scope == sc)], B_[(B_.chain == chain) & (B_.scope == sc)]
                    ca = next((c for c in cols if c in A_.columns and A_[c].notna().any()), None)
                    cb = ca if ca in B_.columns and B_[ca].notna().any() else next((c for c in cols if c in B_.columns and B_[c].notna().any()), None)
                    if "W" in (a, b):                 # like-for-like: clone_pooled on both sides
                        ca = cb = cols[1]
                    m = A_.merge(B_, on=key, suffixes=("_a", "_b"))
                    kept = ("kept_a", "kept_b") if tab == "specific" else (None, None)
                    if tab == "specific":
                        m = m[m.kept_a.astype(bool) & m.kept_b.astype(bool)]
                    else:
                        m = m[~m.flag_E_R_below_min_a.astype(bool) & ~m.flag_E_R_below_min_b.astype(bool)]
                    x, y = m[ca + "_a"].astype(float), m[cb + "_b"].astype(float)
                    ok = np.isfinite(x) & np.isfinite(y)
                    cor.append(dict(a=a, b=b, table=tab, scope=sc, chain=chain, column=ca, n_sites=int(ok.sum()), spearman=float(stats.spearmanr(x[ok], y[ok])[0]) if ok.sum() > 3 else np.nan))
    CR = pd.DataFrame(cor)
    # pooled positional enrichment over all sites (neutral-reference check) and pooled CRP
    pool = []
    for d, P in sites_p.items():
        for (chain, sc), g_ in P.groupby(["chain", "scope"]):
            oc = "obs_R" if "obs_R" in g_ else None
            pool.append(dict(calldef=d, chain=chain, scope=sc, pooled_positional=g_.obs_R.sum() / g_.E_R.sum()))
    PO = pd.DataFrame(pool)
    crp = []
    for d, S_ in sites_s.items():
        if "crp_O" in S_.columns:
            for (chain, sc, p), g_ in S_.groupby(["chain", "scope", "imgt_pos"]):
                if g_.crp_E.notna().any():
                    crp.append(dict(calldef=d, chain=chain, scope=sc, imgt_pos=p, pooled_crp=g_.crp_O.sum() / g_.crp_E.sum()))
    CP = pd.DataFrame(crp)
    if len(CP):
        nums["pooled_crp_allsite_max_abs_dev"] = {d: float((CP[CP.calldef == d].pooled_crp - 1).abs().max()) for d in CP.calldef.unique()}
    CR.to_csv(SP31 / "compare_sites_calldef.tsv", sep="\t", index=False)
    PO.to_csv(WORK / "g2_pooled_positional.tsv", sep="\t", index=False)
    json.dump(nums, open(WORK / "g2_numbers.json", "w"), indent=1)
    print(json.dumps(nums, indent=1))


if __name__ == "__main__":
    main()
