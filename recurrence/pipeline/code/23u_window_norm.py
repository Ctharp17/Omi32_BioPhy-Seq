"""
23u_window_norm.py -- window normalization of the S5F expectation (Cole 2026-11-13; narrow un-freeze).  BioPhy-Seq env.

THE ERROR.  08.compute_propensities (and 23a6, which keys it by IMGT) normalizes each codon's replacement propensity over ALL positions of the allele below the IMGT cutoff
(from position 1), i.e. share_v1(p) = trep(p) / sum_{p' < cutoff} trep(p').  But a clone's mutations and its load L = n_mutations are counted only inside the allele's load window
[lo, cutoff) (23b: `lo <= li < cutoff`; lo = 34-36 for IGHV, 24 for IGLV/IGKV), so numerator and L have a smaller support than the denominator: the share mass that sits in positions
before the load window (no read covers them) is lost and every expectation is too small by the factor 1 / M_window, M_window = sum_{p in [lo, cutoff)} share_v1(p).
THE FIX.  share_win(p) = share_v1(p) / M_window and E_win(p, d) = E_v1(p, d) / M_window for p in [lo, cutoff); positions outside the window have no support (NaN: the clone is not eligible
there).  Written to result/full_depth/s5f_imgt_position_win.tsv and s5f_imgt_per_substitution_E_win.tsv (same column names; the v1 files are untouched).
Switch: environment variable S5F_WINDOW_NORM=1 makes 23_stats.s5f_tables() and 23e1.multistep_E (the S5F-product null) read / use the window-normalized quantities; the default (unset) is v1,
which keeps every coupling script (23g3 offsets, 23k, 23o, 23g3v/w) numerically identical.
Stage 'tables' writes the *_win.tsv files and prints the size of the error.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC


def stage_tables():
    B23 = seqproc._load_module("b23u", "23b_oas_full_extract.py")
    B23.init_globals()
    P = pd.read_csv(OUT / "s5f_imgt_position.tsv", sep="\t", dtype={"imgt_pos": str})
    S = pd.read_csv(OUT / "s5f_imgt_per_substitution_E.tsv", sep="\t", dtype={"imgt_pos": str})
    P = P[P.imgt_pos.str.fullmatch(r"\d+")].assign(p=lambda d: d.imgt_pos.astype(int))
    S = S[S.imgt_pos.str.fullmatch(r"\d+")].assign(p=lambda d: d.imgt_pos.astype(int))
    outP, outS, summ = [], [], []
    for (ch, al), g in P.groupby(["chain", "germline_allele"]):
        cut = cfg.IMGT_POS_CUTOFF[ch]
        lo = B23._WIN.get((ch, al), 36 if ch == "HC" else 24)
        g = g[g.p < cut]
        inw = g[g.p >= lo]
        mass = inw.p_pos_replacement_share.sum()
        summ.append(dict(chain=ch, germline_allele=al, window_lo=lo, cutoff=cut, share_mass_total=g.p_pos_replacement_share.sum(), M_window=mass, n_positions_total=len(g), n_positions_window=len(inw)))
        if mass <= 1e-9:
            continue
        w = inw.assign(window_lo=lo, M_window=mass, p_pos_replacement_share_v1=inw.p_pos_replacement_share, p_pos_replacement_share=inw.p_pos_replacement_share / mass)
        outP.append(w.drop(columns="p"))
        s = S[(S.chain == ch) & (S.germline_allele == al) & (S.p >= lo) & (S.p < cut)]
        outS.append(s.assign(M_window=mass, E_replacement_v1=s.E_replacement, E_replacement=s.E_replacement / mass).drop(columns="p"))
    pd.concat(outP).to_csv(OUT / "s5f_imgt_position_win.tsv", sep="\t", index=False)
    pd.concat(outS).to_csv(OUT / "s5f_imgt_per_substitution_E_win.tsv", sep="\t", index=False)
    T = pd.DataFrame(summ)
    T.to_csv(QCD / "winnorm" / "window_mass_by_allele.tsv", sep="\t", index=False)
    T["factor"] = 1 / T.M_window.replace(0, np.nan)
    pd.set_option("display.width", 200)
    print(T.groupby("chain").agg(alleles=("germline_allele", "size"), M_window_mean=("M_window", "mean"), M_window_min=("M_window", "min"), M_window_max=("M_window", "max"),
                                  factor_mean=("factor", "mean"), factor_max=("factor", "max"), alleles_zero_mass=("M_window", lambda x: int((x <= 1e-9).sum()))).round(3))
    print(T[T.M_window <= 1e-9][["chain", "germline_allele", "window_lo", "n_positions_total", "n_positions_window"]].head(10).to_string(index=False))
    print("window lo by chain:", T.groupby(["chain", "window_lo"]).size().to_dict())




# ----------------------------------------------------------------------------------- after the recompute: v1 columns, calibration, rankings
V1 = QCD / "winnorm" / "v1"
KEYS_EST = ["dataset", "scope", "evidence", "variant", "mask_mode", "config", "estimator", "metric", "chain", "pos_or_pair"]


def add_v1(new_path, v1_path, keys, cols, tag="_v1"):
    N = pd.read_csv(new_path, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    O = pd.read_csv(v1_path, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    cols = [c for c in cols if c in O.columns]
    O = O[keys + cols].drop_duplicates(keys).rename(columns={c: c + tag for c in cols})
    for c in [c + tag for c in cols]:
        if c in N.columns:
            N = N.drop(columns=c)
    M = N.merge(O, on=keys, how="left")
    M.to_csv(new_path, sep="\t", index=False)
    return len(N), len(M)


def stage_finalize():
    R = OUT
    print("estimates.tsv", add_v1(R / "estimates.tsv", V1 / "estimates.tsv", KEYS_EST, ["estimate", "ci_low", "ci_high", "n_clones", "n_events"]))
    print("estimates_same_start.tsv", add_v1(R / "estimates_same_start.tsv", V1 / "estimates_same_start.tsv", KEYS_EST, ["estimate", "ci_low", "ci_high"]))
    print("lc_broad_igkv/estimates.tsv", add_v1(R / "lc_broad_igkv" / "estimates.tsv", V1 / "lc_broad_igkv" / "estimates.tsv", KEYS_EST, ["estimate", "ci_low", "ci_high"]))
    print("lc_broad_igkv/estimates_same_start.tsv", add_v1(R / "lc_broad_igkv" / "estimates_same_start.tsv", V1 / "lc_broad_igkv" / "estimates_same_start.tsv", KEYS_EST, ["estimate", "ci_low", "ci_high"]))
    k_r = ["chain", "scope", "metric", "kind", "depth", "estimator"]
    print("rarefaction_summary", add_v1(R / "rarefaction_summary.tsv", V1 / "rarefaction_summary.tsv", k_r, ["median", "lo", "hi", "median_all_depth"]))
    print("lc_broad rarefaction_summary", add_v1(R / "lc_broad_igkv" / "rarefaction_summary.tsv", V1 / "lc_broad_igkv" / "rarefaction_summary.tsv", k_r, ["median", "lo", "hi", "median_all_depth"]))
    k_t = ["chain", "scope", "stratum", "stratum_type", "tertile", "metric", "kind", "estimator"]
    print("depth_tertiles", add_v1(R / "depth_tertiles.tsv", V1 / "depth_tertiles.tsv", k_t, ["estimate"]))
    print("lc_broad depth_tertiles", add_v1(R / "lc_broad_igkv" / "depth_tertiles.tsv", V1 / "lc_broad_igkv" / "depth_tertiles.tsv", k_t, ["estimate"]))
    print("multistep_specific", add_v1(R / "multistep_specific.tsv", V1 / "multistep_specific.tsv", ["dataset", "chain", "scope", "substitution"], ["e_multistep_O", "e_multistep_E", "e_multistep_ratio_APPROX"]))
    print("lc_broad multistep_specific", add_v1(R / "lc_broad_igkv" / "multistep_specific.tsv", V1 / "lc_broad_igkv" / "multistep_specific.tsv", ["dataset", "chain", "scope", "substitution"], ["e_multistep_O", "e_multistep_E", "e_multistep_ratio_APPROX"]))
    pu = pd.read_csv(V1 / "i51y_units.tsv", sep="\t", nrows=1)
    print("i51y_units", add_v1(R / "i51y_units.tsv", V1 / "i51y_units.tsv", ["scope", "unit", "lineage_rule", "null"], ["expected", "expected_ci_low", "expected_ci_high", "obs_over_expected", "ci_low", "ci_high"]))
    print("aho estimates", add_v1(QCD / "aho_sensitivity_estimates.tsv", V1 / "aho_sensitivity_estimates.tsv", KEYS_EST + ["registration"], ["estimate", "ci_low", "ci_high"]))
    pcols = ["E_R", "enr_R_clone_pooled", "enr_R_glmm_marginal", "enr_R_clone_pooled_ci_low", "enr_R_glmm_marginal_ci_low", "enr_R_glmm_marginal_ci_high", "enr_S_Lsil_clone_pooled", "enr_S_Lsil_glmm_marginal", "E_S_Lsil",
             "r_over_s_Lsil_clone_pooled", "r_over_s_Lsil_glmm_marginal", "enr_S_Lrep_clone_pooled", "enr_S_Lrep_glmm_marginal", "E_S_Lrep", "r_over_s_Lrep_clone_pooled", "r_over_s_Lrep_glmm_marginal"]
    print("all_site_positional", add_v1(R / "all_site_positional.tsv", V1 / "all_site_positional.tsv", ["chain", "scope", "imgt_pos"], pcols))
    scols = ["E", "enr_clone_pooled", "enr_glmm_marginal", "enr_glmm_marginal_ci_low", "enr_glmm_marginal_ci_high", "norm_clone_pooled", "norm_glmm_marginal", "spec_over_silent_Lsil_glmm_marginal", "enr_S_Lsil_glmm_marginal_at_codon", "enr_spec_nt_glmm_marginal", "spec_nt_over_S_nt_glmm_marginal"]
    print("all_site_specific", add_v1(R / "all_site_specific.tsv", V1 / "all_site_specific.tsv", ["chain", "scope", "imgt_pos", "dest_aa"], scols))
    pc = pd.read_csv(R / "all_site_percentiles.tsv", sep="\t", keep_default_na=False, na_values=[""])
    po = pd.read_csv(V1 / "all_site_percentiles.tsv", sep="\t", keep_default_na=False, na_values=[""])
    kk = ["table", "chain", "scope", "metric", "item", "imgt_pos", "dest_aa"]
    po = po[po.table == "omi32"][kk + ["value", "pctile_overall", "pctile_within_class", "pctile_within_region"]].drop_duplicates(kk).rename(columns={c: c + "_v1" for c in ("value", "pctile_overall", "pctile_within_class", "pctile_within_region")})
    pc = pc.drop(columns=[c for c in pc.columns if c.endswith("_v1")]).merge(po, on=kk, how="left")
    pc.to_csv(R / "all_site_percentiles.tsv", sep="\t", index=False)
    print("all_site_percentiles", len(pc))


def pooled(d, o, e):
    return float(d[o].sum() / d[e].sum())


def stage_report():
    from scipy.stats import spearmanr
    Pn = pd.read_csv(OUT / "all_site_positional.tsv", sep="\t", keep_default_na=False, na_values=[""])
    Po = pd.read_csv(V1 / "all_site_positional.tsv", sep="\t", keep_default_na=False, na_values=[""])
    Sn = pd.read_csv(OUT / "all_site_specific.tsv", sep="\t", keep_default_na=False, na_values=[""])
    So = pd.read_csv(V1 / "all_site_specific.tsv", sep="\t", keep_default_na=False, na_values=[""])
    pc = pd.read_csv(OUT / "all_site_percentiles.tsv", sep="\t", keep_default_na=False, na_values=[""])
    rows = []
    for (ch, sc), g in Pn.groupby(["chain", "scope"]):
        go = Po[(Po.chain == ch) & (Po.scope == sc)]
        for cls in ("all", "CDR", "FR"):
            a = g if cls == "all" else g[g.region_class == cls]
            b = go if cls == "all" else go[go.region_class == cls]
            rows.append(dict(chain=ch, scope=sc, region_class=cls, n_positions=len(a), pooled_R_v1=pooled(b, "obs_R", "E_R"), pooled_R_win=pooled(a, "obs_R", "E_R"),
                             pooled_S_ownload_v1=pooled(b, "obs_S", "E_S_Lsil") if "E_S_Lsil" in b else np.nan, pooled_S_ownload_win=pooled(a, "obs_S", "E_S_Lsil"),
                             pooled_S_replload_v1=float(b.obs_S.sum() / b.E_S_Lrep.sum()) if "E_S_Lrep" in b else np.nan, pooled_S_replload_win=float(a.obs_S.sum() / a.E_S_Lrep.sum()),
                             pooled_R_nt=pooled(a, "obs_R", "E_R_nt") if "E_R_nt" in a else np.nan, pooled_S_nt=pooled(a, "obs_S_nt", "E_S_nt")))
    # obs_R is the observed replacement count under the frozen eligibility; E_R_nt / obs for the nt exposure were computed on slightly different eligibility -> use the stored pooled checks for the nt exposure
    T = pd.DataFrame(rows)
    T.to_csv(QCD / "winnorm" / "calibration_pooled_by_class.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(T.round(3).to_string(index=False))
    # rank changes
    out = []
    for nm, dn, do, keys, val in (("positional (glmm)", Pn, Po, ["chain", "scope", "imgt_pos"], "enr_R_glmm_marginal"), ("positional (clone_pooled)", Pn, Po, ["chain", "scope", "imgt_pos"], "enr_R_clone_pooled"),
                                  ("specific (glmm)", Sn, So, ["chain", "scope", "imgt_pos", "dest_aa"], "enr_glmm_marginal"), ("specific normalized (glmm)", Sn, So, ["chain", "scope", "imgt_pos", "dest_aa"], "norm_glmm_marginal")):
        m = dn.merge(do[keys + [val]], on=keys, suffixes=("", "_old"))
        ek = "E_R" if "positional" in nm else "E"
        m = m[m[ek] >= MIN_E]
        for (ch, sc), g in m.groupby(["chain", "scope"]):
            r = spearmanr(g[val], g[val + "_old"])[0]
            out.append(dict(table=nm, chain=ch, scope=sc, n=len(g), spearman_old_vs_new=r, median_ratio_new_over_old=float((g[val] / g[val + "_old"]).median()), ratio_p10=float((g[val] / g[val + "_old"]).quantile(.1)), ratio_p90=float((g[val] / g[val + "_old"]).quantile(.9))))
    RK = pd.DataFrame(out); RK.to_csv(QCD / "winnorm" / "ranking_stability.tsv", sep="\t", index=False)
    print(RK.round(4).to_string(index=False))
    # Omi-32 percentile moves
    o = pc[(pc.table == "omi32") & pc.pctile_overall_v1.notna()].copy()
    for k in ("overall", "within_class", "within_region"):
        o[f"d_{k}"] = o[f"pctile_{k}"] - o[f"pctile_{k}_v1"]
    big = o[(o[["d_overall", "d_within_class", "d_within_region"]].abs() > 5).any(axis=1)]
    o.to_csv(QCD / "winnorm" / "omi32_percentile_moves.tsv", sep="\t", index=False)
    print(f"Omi-32 percentile moves: {len(o)} item x metric x scope rows; {len(big)} move > 5 points in some percentile")
    print(big[["chain", "scope", "metric", "item", "pctile_overall_v1", "pctile_overall", "pctile_within_class_v1", "pctile_within_class", "pctile_within_region_v1", "pctile_within_region"]].round(1).to_string(index=False))


MIN_E = 5.0

if __name__ == "__main__" and False:
    pass


def stage_rs_supp():
    """supp_table_rs_absolute.tsv (absolute R/S with caveat and the exposure comparison) and all_site_rank_set_sizes.tsv (comparator counts per class / region)"""
    P = pd.read_csv(OUT / "all_site_positional.tsv", sep="\t", keep_default_na=False, na_values=[""])
    S = pd.read_csv(OUT / "all_site_specific.tsv", sep="\t", keep_default_na=False, na_values=[""])
    C = pd.read_csv(OUT / "all_site_percentiles.tsv", sep="\t", keep_default_na=False, na_values=[""])
    caveat = ("absolute scale carries a ~20-25% systematic uncertainty from the pooled silent baseline (pooled silent enrichment 1.16-1.29 under the primary nucleotide exposure; the own-silent-load and "
              "replacement-load variants are not independent calibrations); rankings are robust (Omi-32 percentiles move <= 8 points across the three exposures)")
    rows = []
    o = P[P.omi32_name.notna() & (P.omi32_name != "")].sort_values(["scope", "chain", "imgt_pos"])
    for r in o.itertuples():
        d = dict(scope=r.scope, site=r.omi32_name, imgt_pos=r.imgt_pos, region=r.region, p_S_over_p_R=r.p_S_over_p_R, excluded_from_rank=bool(r.flag_low_silent_baseline),
                 R_nt=r.enr_R_nt_glmm_marginal, R_nt_ci_low=r.enr_R_nt_glmm_marginal_ci_low, R_nt_ci_high=r.enr_R_nt_glmm_marginal_ci_high,
                 S_nt=r.enr_S_nt_glmm_marginal, S_nt_ci_low=r.enr_S_nt_glmm_marginal_ci_low, S_nt_ci_high=r.enr_S_nt_glmm_marginal_ci_high,
                 RS_nt_primary=r.r_over_s_nt_glmm_marginal, RS_nt_ci_low=r.r_over_s_nt_glmm_marginal_ci_low, RS_nt_ci_high=r.r_over_s_nt_glmm_marginal_ci_high,
                 RS_own_silent_load=r.r_over_s_Lsil_glmm_marginal, RS_replacement_load=r.r_over_s_Lrep_glmm_marginal)
        for tag, m in (("nt", "r_over_s_nt_glmm_marginal"), ("own_silent_load", "r_over_s_Lsil_glmm_marginal"), ("replacement_load", "r_over_s_Lrep_glmm_marginal")):
            c = C[(C.table == "omi32") & (C.metric == m) & (C.scope == r.scope) & (C.item == r.omi32_name)]
            d[f"pctile_overall_{tag}"] = c.pctile_overall.iloc[0] if len(c) else np.nan
            if tag == "nt" and len(c):
                d["pctile_overall_nt_ci_low"], d["pctile_overall_nt_ci_high"] = c.pctile_overall_ci_low.iloc[0], c.pctile_overall_ci_high.iloc[0]
        v = [d.get("pctile_overall_nt"), d.get("pctile_overall_own_silent_load"), d.get("pctile_overall_replacement_load")]
        d["pctile_range_across_exposures"] = float(np.nanmax(v) - np.nanmin(v)) if np.isfinite(v).any() else np.nan
        d["caveat"] = caveat + ("; EXCLUDED from ranking and quoting: S5F assigns this codon almost no silent mutability (p_S/p_R < 0.05), the R/S is a baseline artefact" if r.flag_low_silent_baseline else "")
        rows.append(d)
    pd.DataFrame(rows).to_csv(OUT / "supp_table_rs_absolute.tsv", sep="\t", index=False)
    # comparator counts
    out = []
    for nm, T, ek, keepcond in (("positional / R/S", P, "E_R", lambda d: d.E_R >= MIN_E), ("specific", S, "E", lambda d: d.E >= MIN_E)):
        for (ch, sc), g in T.groupby(["chain", "scope"]):
            g = g[keepcond(g)]
            for cls, gg in g.groupby("region_class"):
                out.append(dict(table=nm, chain=ch, scope=sc, level="class", group=cls, n=len(gg)))
            for reg, gg in g.groupby("region"):
                out.append(dict(table=nm, chain=ch, scope=sc, level="region", group=reg, n=len(gg)))
    R = pd.DataFrame(out); R["quoted_if_n_ge_10"] = R.n >= 10
    R.to_csv(QCD / "winnorm" / "all_site_rank_set_sizes.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print(R[(R.scope == "germline") & (R.table == "positional / R/S")].to_string(index=False))
    print(pd.DataFrame(rows)[["scope", "site", "p_S_over_p_R", "excluded_from_rank", "RS_nt_primary", "pctile_overall_nt", "pctile_overall_nt_ci_low", "pctile_overall_nt_ci_high", "pctile_range_across_exposures"]].round(3).to_string(index=False))


if __name__ == "__main__":
    {"tables": stage_tables, "finalize": stage_finalize, "report": stage_report, "rs_supp": stage_rs_supp}[sys.argv[1]]()
