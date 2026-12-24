#!/usr/bin/env python3
"""
23v_region_scheme.py -- region labelling under both schemes (IMGT regions vs Kabat CDRs) + flagged-position R/S ranks.  Numbering stays IMGT throughout; only CDR/FR labels differ.

Stages (python3 code/23v_region_scheme.py <stage>):
  crosswalk : IMGT position -> Kabat region per chain (modal over alleles in qc/full_depth/allele_kabat_imgt_crosswalk.tsv; agreement fraction recorded)
              Kabat CDRs: HC H1 31-35B, H2 50-65, H3 95-102; LC L1 24-34, L2 50-56, L3 89-97.  -> qc/full_depth/region_scheme/imgt_to_kabat_region.tsv
  columns   : add region_imgt, region_kabat, class_imgt, class_kabat to all_site_positional / all_site_specific / all_site_percentiles (existing columns untouched; backups in qc/full_depth/region_scheme/)
              + pctile_within_class_{imgt,kabat}, pctile_within_region_{imgt,kabat}, n_class_*, n_region_* for the Omi-32 items (point estimates; reproduces the stored IMGT values exactly = check)
  compare   : both-scheme percentiles for the 7 positions and 6 substitutions, flags |diff| > 5 points, pair classification counts, Omi-32 class changes
  flagged   : supp_table_rs_absolute.tsv gets pctile_if_included for flagged positions; supp_table_rs_flagged_positions.tsv lists every flagged position (all sites)
"""
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]   # recurrence/
OUT = ROOT / "pipeline" / "intermediates" / "full_depth"
QC = OUT
QS = QC / "region_scheme"
QS.mkdir(exist_ok=True, parents=True)
MIN_E, MIN_E_SIL, MIN_COMP, FLAG_DIFF = 5.0, 10.0, 10, 5.0
KABAT_CDR = {"HC": [("CDR1", 31, 35), ("CDR2", 50, 65), ("CDR3", 95, 102)], "LC": [("CDR1", 24, 34), ("CDR2", 50, 56), ("CDR3", 89, 97)]}
IMGT_REG = [("FR1", 1, 26), ("CDR1", 27, 38), ("FR2", 39, 55), ("CDR2", 56, 65), ("FR3", 66, 104)]


def rd(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False, na_values=[""])


def num(x):
    return int(re.match(r"\d+", str(x)).group())


def kabat_region(chain, kpos):
    k = num(kpos)
    for nm, a, b in KABAT_CDR[chain]:
        if a <= k <= b:
            return nm
    cd = KABAT_CDR[chain]
    if k < cd[0][1]:
        return "FR1"
    if k < cd[1][1]:
        return "FR2"
    if k < cd[2][1]:
        return "FR3"
    return "FR4"


def imgt_region(p):
    for nm, a, b in IMGT_REG:
        if a <= p <= b:
            return nm
    return "other"


cls = lambda r: "CDR" if str(r).startswith("CDR") else "FR"


def load_map():
    return rd(QS / "imgt_to_kabat_region.tsv")


def stage_crosswalk():
    x = rd(QC / "allele_kabat_imgt_crosswalk.tsv")
    x["imgt_i"] = x.imgt_pos.map(num)
    x["reg"] = [kabat_region(c, k) for c, k in zip(x.chain, x.kabat_pos)]
    rows = []
    for (c, p), g in x.groupby(["chain", "imgt_i"]):
        vc = g.reg.value_counts()
        rows.append(dict(chain=c, imgt_pos=p, region_kabat=vc.index[0], class_kabat=cls(vc.index[0]), frac_alleles_agree=vc.iloc[0] / len(g), n_alleles=len(g),
                         regions_seen=";".join(f"{k}:{v}" for k, v in vc.items()), region_imgt=imgt_region(p), class_imgt=cls(imgt_region(p)),
                         kabat_label_modal=g.kabat_pos.value_counts().index[0]))
    M = pd.DataFrame(rows)
    M.to_csv(QS / "imgt_to_kabat_region.tsv", sep="\t", index=False)
    d = M[M.region_kabat != M.region_imgt]
    print("IMGT positions whose region label differs between schemes (modal Kabat):")
    print(d[["chain", "imgt_pos", "kabat_label_modal", "region_imgt", "region_kabat", "frac_alleles_agree"]].to_string(index=False))
    print("positions with allele disagreement <1.0:", int((M.frac_alleles_agree < 1).sum()), "of", len(M))
    print(M[M.frac_alleles_agree < 1][["chain", "imgt_pos", "regions_seen"]].to_string(index=False))


def add_cols(T, M):
    T = T.drop(columns=[c for c in ("region_imgt", "region_kabat", "class_imgt", "class_kabat") if c in T.columns])
    T = T.copy(); T["_p"] = T.imgt_pos.map(num)
    m = M.set_index(["chain", "imgt_pos"])
    T["region_imgt"] = T.region
    T["class_imgt"] = T.region_class
    T["region_kabat"] = [m.region_kabat.get((c, p), np.nan) for c, p in zip(T.chain, T._p)]
    T["class_kabat"] = [m.class_kabat.get((c, p), np.nan) for c, p in zip(T.chain, T._p)]
    return T.drop(columns="_p")


def rank_sets(P, S):
    """(name, table, value col, keep mask) reproducing the 23t rank sets (point estimates)"""
    base = [("positional_glmm_marginal", P, "enr_R_glmm_marginal", P.E_R >= MIN_E),
            ("r_over_s_nt_glmm_marginal", P, "r_over_s_nt_glmm_marginal", (P.E_R >= MIN_E) & (P.E_S_nt >= MIN_E_SIL) & ~P.flag_low_silent_baseline.astype(bool)),
            ("specific_glmm_marginal", S, "enr_glmm_marginal", S.kept.astype(bool)),
            ("specific_normalized_glmm_marginal", S, "norm_glmm_marginal", S.kept.astype(bool))]
    if "crp_glmm_marginal" in S.columns:                                                  # SPEC_26
        base.append(("crp_glmm_marginal", S, "crp_glmm_marginal", S.crp_kept.fillna(False).astype(bool)))
    return base


def pr(v, x):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return float(100 * (v < x).mean()) if len(v) and np.isfinite(x) else np.nan


def item_pcts(P, S, C):
    rows = []
    for qname, T, vc, keep in rank_sets(P, S):
        for (ch, sc), g in T.groupby(["chain", "scope"]):
            g = g[keep.loc[g.index] & g[vc].notna()]
            om = T.loc[(T.chain == ch) & (T.scope == sc) & T.omi32_name.notna() & (T.omi32_name != "")]
            for i, r in om.iterrows():
                x = r[vc]
                if not np.isfinite(x):
                    continue
                o = g.drop(index=i, errors="ignore")
                d = dict(metric=qname, chain=ch, scope=sc, item=r.omi32_name, imgt_pos=r.imgt_pos, value=x, in_rank_set=bool(i in g.index), n_overall=len(o))
                d["pctile_overall"] = pr(o[vc], x)
                for sch in ("imgt", "kabat"):
                    oc = o[o[f"class_{sch}"] == r[f"class_{sch}"]]; orr = o[o[f"region_{sch}"] == r[f"region_{sch}"]]
                    d.update({f"region_{sch}": r[f"region_{sch}"], f"class_{sch}": r[f"class_{sch}"], f"n_class_{sch}": len(oc), f"pctile_within_class_{sch}": pr(oc[vc], x),
                              f"n_region_{sch}": len(orr), f"pctile_within_region_{sch}": pr(orr[vc], x)})
                rows.append(d)
    return pd.DataFrame(rows)


def stage_columns():
    M = load_map()
    for n in ("all_site_positional", "all_site_specific", "all_site_percentiles"):
        b = QS / f"{n}_before_region_scheme.tsv"
        if not b.exists():
            shutil.copy(OUT / f"{n}.tsv", b)
    P = add_cols(rd(QS / "all_site_positional_before_region_scheme.tsv"), M)
    S = add_cols(rd(QS / "all_site_specific_before_region_scheme.tsv"), M)
    C = add_cols(rd(QS / "all_site_percentiles_before_region_scheme.tsv"), M)
    P.to_csv(OUT / "all_site_positional.tsv", sep="\t", index=False)
    S.to_csv(OUT / "all_site_specific.tsv", sep="\t", index=False)
    # item percentiles under both schemes (point estimates) + reproduction check against the stored IMGT values
    Pm, Sm = P.copy(), S.copy()
    ip = item_pcts(Pm, Sm, C)
    ip.to_csv(QS / "item_percentiles_both_schemes_raw.tsv", sep="\t", index=False)
    chk = []
    cc = C[C.table == "omi32"]
    for r in ip.itertuples():
        c = cc[(cc.metric == r.metric) & (cc.chain == r.chain) & (cc.scope == r.scope) & (cc.item == r.item)]
        if len(c) and c.item_in_rank_set.iloc[0]:
            chk.append(dict(metric=r.metric, item=r.item, scope=r.scope, d_overall=abs(c.pctile_overall.iloc[0] - r.pctile_overall),
                            d_class=abs(c.pctile_within_class.iloc[0] - r.pctile_within_class_imgt) if np.isfinite(r.pctile_within_class_imgt) else 0,
                            d_region=abs(c.pctile_within_region.iloc[0] - r.pctile_within_region_imgt) if np.isfinite(r.pctile_within_region_imgt) else 0))
    ch = pd.DataFrame(chk)
    print("reproduction of stored IMGT percentiles (max abs diff, points): overall %.3g class %.3g region %.3g (n=%d)" % (ch.d_overall.max(), ch.d_class.max(), ch.d_region.max(), len(ch)))
    ch.to_csv(QS / "reproduction_check.tsv", sep="\t", index=False)
    # attach to the percentiles table
    key = ["metric", "chain", "scope", "item"]
    add = ip[key + ["region_kabat", "class_kabat", "n_class_imgt", "n_region_imgt", "n_class_kabat", "n_region_kabat", "pctile_within_class_kabat", "pctile_within_region_kabat"]]
    C2 = C.drop(columns=["region_kabat", "class_kabat"]).merge(add, on=key, how="left")
    C3 = add_cols(C.drop(columns=["region_kabat", "class_kabat"]), M)[["region_kabat", "class_kabat"]]
    C2["region_kabat"], C2["class_kabat"] = C3.region_kabat.values, C3.class_kabat.values
    C2.to_csv(OUT / "all_site_percentiles.tsv", sep="\t", index=False)
    print("wrote columns to all_site_positional/specific/percentiles")


def stage_compare():
    ip = rd(QS / "item_percentiles_both_schemes_raw.tsv")
    ip = ip[ip.metric.isin(["positional_glmm_marginal", "r_over_s_nt_glmm_marginal", "specific_normalized_glmm_marginal", "specific_glmm_marginal", "crp_glmm_marginal"])]
    for sch in ("imgt", "kabat"):
        for lv in ("class", "region"):
            ip[f"quoted_{lv}_{sch}"] = ip[f"n_{lv}_{sch}"] >= MIN_COMP
    ip["d_class"] = ip.pctile_within_class_kabat - ip.pctile_within_class_imgt
    ip["d_region"] = ip.pctile_within_region_kabat - ip.pctile_within_region_imgt
    ip["class_changes"] = ip.class_imgt != ip.class_kabat
    ip["flag_diff_gt5"] = (ip.d_class.abs() > FLAG_DIFF) | (ip.d_region.abs() > FLAG_DIFF) | ip.class_changes
    ip.to_csv(OUT / "supp_table_region_scheme_percentiles.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    g = ip[(ip.scope == "germline") & ip.metric.isin(["positional_glmm_marginal", "specific_normalized_glmm_marginal"])]
    cols = ["metric", "chain", "item", "pctile_overall", "region_imgt", "n_class_imgt", "pctile_within_class_imgt", "n_region_imgt", "pctile_within_region_imgt", "region_kabat", "n_class_kabat",
            "pctile_within_class_kabat", "n_region_kabat", "pctile_within_region_kabat", "flag_diff_gt5"]
    print(g[cols].round(1).to_string(index=False))
    print("\nOmi-32 items whose CDR/FR class changes between schemes:", sorted(set(ip[ip.class_changes].item)))
    print("items with a within-class or within-region percentile differing by > 5 points (any metric/scope):")
    print(ip[ip.flag_diff_gt5][["metric", "scope", "item", "region_imgt", "region_kabat", "pctile_within_class_imgt", "pctile_within_class_kabat", "pctile_within_region_imgt", "pctile_within_region_kabat"]].round(1).to_string(index=False))
    # pair classification under both schemes (11 pairs)
    M = load_map().set_index(["chain", "imgt_pos"])
    L = rd(OUT / "landscape_mh_omi32_pairs.tsv") if (OUT / "landscape_mh_omi32_pairs.tsv").exists() else None
    pairs = [("HC", 36, 56), ("HC", 36, 63), ("HC", 36, 66), ("HC", 36, 96), ("HC", 56, 63), ("HC", 56, 66), ("HC", 56, 96), ("HC", 63, 66), ("HC", 63, 96), ("HC", 66, 96), ("LC", 29, 38)]
    rows = []
    for c, a, b in pairs:
        r = dict(chain=c, pair=f"{c}{a}-{b} (IMGT)")
        for sch in ("imgt", "kabat"):
            ca, cb = M.loc[(c, a), f"class_{sch}"], M.loc[(c, b), f"class_{sch}"]
            r[f"class_{sch}"] = "CDR-CDR" if ca == cb == "CDR" else ("FR-FR" if ca == cb == "FR" else "mixed")
        rows.append(r)
    R = pd.DataFrame(rows); R.to_csv(QS / "pair_classification_both_schemes.tsv", sep="\t", index=False)
    print(R.to_string(index=False))
    print("counts imgt:", R.class_imgt.value_counts().to_dict(), "| kabat:", R.class_kabat.value_counts().to_dict())


def stage_flagged():
    P = rd(OUT / "all_site_positional.tsv")
    ok = (P.E_R >= MIN_E) & (P.E_S_nt >= MIN_E_SIL)
    vals = "r_over_s_nt_glmm_marginal"
    rows = []
    for (ch, sc), g in P.groupby(["chain", "scope"]):
        std = g[ok.loc[g.index] & ~g.flag_low_silent_baseline.astype(bool)]
        for i, r in g[g.flag_low_silent_baseline.astype(bool)].iterrows():
            d = dict(chain=ch, scope=sc, imgt_pos=r.imgt_pos, site=r.omi32_name if isinstance(r.omi32_name, str) else "", p_S_over_p_R=r.p_S_over_p_R, RS_nt_primary=r[vals],
                     in_standard_rank_set_otherwise=bool(ok.loc[i]), n_comparators=len(std))
            if ok.loc[i]:
                d["pctile_overall_if_included"] = pr(std[vals], r[vals])
                for sch in ("imgt", "kabat"):
                    c_ = std[std[f"class_{sch}"] == r[f"class_{sch}"]]
                    d[f"pctile_within_class_if_included_{sch}"] = pr(c_[vals], r[vals]); d[f"n_class_{sch}"] = len(c_)
            rows.append(d)
    F = pd.DataFrame(rows).sort_values(["chain", "scope", "imgt_pos"])
    F["status"] = "EXCLUDED from ranking/quoting (pre-specified rule p_S/p_R < 0.05); rank shown for transparency only"
    F.drop(columns="_k", errors="ignore").to_csv(OUT / "supp_table_rs_flagged_positions.tsv", sep="\t", index=False)
    T = rd(OUT / "supp_table_rs_absolute.tsv")
    T = T.drop(columns=[c for c in T.columns if c.startswith("pctile_if_included") or c in ("rank_status",)])
    F["_k"] = F.chain + "|" + F.scope + "|" + F.imgt_pos.astype(str)
    f = F.set_index("_k")
    T["_k"] = T.site.str[:2] + "|" + T.scope + "|" + T.imgt_pos.astype(str)
    T["pctile_overall_if_included_nt"] = [f.pctile_overall_if_included.get(k, np.nan) if "pctile_overall_if_included" in f.columns else np.nan for k in T._k]
    T["pctile_within_class_if_included_nt_imgt"] = [f.pctile_within_class_if_included_imgt.get(k, np.nan) if "pctile_within_class_if_included_imgt" in f.columns else np.nan for k in T._k]
    T["pctile_within_class_if_included_nt_kabat"] = [f.pctile_within_class_if_included_kabat.get(k, np.nan) if "pctile_within_class_if_included_kabat" in f.columns else np.nan for k in T._k]
    T["rank_status"] = np.where(T.excluded_from_rank, "EXCLUDED (p_S/p_R < 0.05): rank if included shown in *_if_included_* columns, not quotable", "included")
    # chain disambiguation: the supp table has HC and LC positions; guard against imgt_pos collisions across chains (HC and LC both use 1-128)
    T = T.drop(columns="_k"); F = F.drop(columns="_k")
    T.to_csv(OUT / "supp_table_rs_absolute.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(F.round(3).drop(columns="status").to_string(index=False))
    print(T[T.excluded_from_rank][["scope", "site", "imgt_pos", "p_S_over_p_R", "RS_nt_primary", "pctile_overall_if_included_nt", "pctile_within_class_if_included_nt_imgt"]].round(3).to_string(index=False))


if __name__ == "__main__":
    {"crosswalk": stage_crosswalk, "columns": stage_columns, "compare": stage_compare, "flagged": stage_flagged}[sys.argv[1]]()
