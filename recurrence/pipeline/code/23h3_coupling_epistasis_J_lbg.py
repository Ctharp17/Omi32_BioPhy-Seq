"""
23h3_coupling_epistasis_J_lbg.py -- 23h2 rerun on the BACKGROUND-LOAD coupling (23g3; 23g2/23h2 outputs are kept as *_v2).
Also writes lbg_vs_totalL_11pairs.tsv (total-L v2 next to L_bg, 11 pairs x 3 scopes).  BioPhy-Seq env.
PRIMARY coupling metric = the offset Ising J (23g3, L_bg, clone level, positional multivariate; specific = pairwise design).
Kept as cross-checks: MH landscape log OR, no-offset J, and the v1 S5F pair log-ratio / analytic load null (the S5F pair
log-ratio INCLUDES single-site enrichment: it is ~ the sum of the two single-site log enrichments; table written).
SPEC_12 item-B comparison and the single-site-sum table are written too.

Re-runs the 22b correlation layers on the 11 intrachain pairs of the 7-position set (HC 10 + LC 1; the fitted pairwise
epistatic coefficients come from the same file 22b uses, result/omi32_pair_juxtaposition.tsv) with, per scope
(germline / family / broad) and weighting (clone_pooled / donor_balanced), FOUR coupling sources:
  s5f_positional, s5f_specific   (S5F-targeting-adjusted coupling, 23e / 23e1b)
  loadnull_positional, loadnull_specific   (analytic load-null coupling, 23g)
Layers: Spearman + Pearson (all 11 pairs pooled), naive p, and the position-aware permutation p (22b's own
permutation_test, reused: each chain's epistasis values are permuted among that chain's own pairs, fixed coupling
vector, cfg.N_PERMUTATIONS), plus the I51Y-pair-excluded sensitivity (drop the 4 HC pairs touching 51).
Also: descriptive table of the 4 focal pairs x 3 scopes (coupling + CI, load-null, S5F specific) next to every fitted
pairwise epistatic coefficient (each phenotype).
Outputs: result/full_depth/coupling_epistasis_J.tsv, focal_pairs_scope_J_vs_epistasis.tsv, lbg_vs_totalL_11pairs.tsv
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

S = seqproc._load_module("s23", "23_stats.py")
d22b = seqproc._load_module("d22b", "22b_coupling_epistasis_correlation.py")
common = S.common
OUT = cfg.FULL_DEPTH_RESULT
QCD = cfg.FULL_DEPTH_QC
AMAP, PAIRS = S.AMAP, S.PAIRS
PANELS = d22b.EPISTASIS_PANELS
SOURCES = [("s5f_positional", "positional", "coupling_s5f"), ("s5f_specific", "specific", "coupling_s5f"),
           ("loadnull_positional", "positional", "coupling_load_null"), ("loadnull_specific", "specific", "coupling_load_null")]
SOURCE_LABEL = {"s5f_positional": "S5F pair log-ratio (includes single-site enrichment)",
                "s5f_specific": "S5F pair log-ratio (includes single-site enrichment)",
                "loadnull_positional": "v1 analytic load null", "loadnull_specific": "v1 analytic load null"}
ALL_SOURCES = ["ising_offset_positional", "ising_offset_specific", "ising_nooffset_positional", "mh_positional"] + [x[0] for x in SOURCES]
SPEC12 = {("HC", "51", "55"): 0.75, ("HC", "51", "58"): 0.54, ("HC", "55", "58"): 0.52, ("LC", "28", "32"): 0.53}


def pair_table():
    J = pd.read_csv(cfg.RESULT / "omi32_pair_juxtaposition.tsv", sep="\t", dtype={"pos_a": str, "pos_b": str})
    L = pd.read_csv(OUT / "coupling_load_null_v2_v1.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
    L = L[L.is_omi32_pair]
    IS = pd.read_csv(OUT / "coupling_ising.tsv", sep="\t", dtype={"pair": str})
    IS = IS[IS.dataset == "oas"]
    MH = pd.read_csv(OUT / "landscape_mh_omi32_pairs.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
    rows = []
    for chain in ("HC", "LC"):
        for a, b in PAIRS[chain]:
            j = J[(J.chain == chain) & (((J.pos_a == a) & (J.pos_b == b)) | ((J.pos_a == b) & (J.pos_b == a)))]
            if j.empty:
                continue
            j = j.iloc[0]
            ia, ib = AMAP[chain][a], AMAP[chain][b]
            for scope in ("germline", "family", "broad"):
                for wname in ("clone_pooled", "donor_balanced"):
                    r = {"chain": chain, "pos_a": a, "pos_b": b, "scope": scope, "weighting": wname,
                         "touches_51": chain == "HC" and "51" in (a, b)}
                    for sname, kind, col in SOURCES:
                        if kind == "positional":
                            m = L[(L.chain == chain) & (L.scope == scope) & (L.weighting == wname) & (L.kind == "positional") &
                                  (((L.pos_i == ia) & (L.pos_j == ib)) | ((L.pos_i == ib) & (L.pos_j == ia)))]
                        else:
                            m = L[(L.chain == chain) & (L.scope == scope) & (L.weighting == wname) & (L.kind == "specific") &
                                  (((L.pos_i == ia) & (L.pos_j == ib)) | ((L.pos_i == ib) & (L.pos_j == ia)))]
                        r[sname] = float(m[col].iloc[0]) if len(m) else np.nan
                    def isv(kind, design, model):
                        m = IS[(IS.chain == chain) & (IS.scope == scope) & (IS.kind == kind) & (IS.design == design) &
                               (IS.model == model) & (IS.pair.isin([f"{a}-{b}", f"{b}-{a}"]))]
                        return float(m.J.iloc[0]) if len(m) else np.nan
                    r["ising_offset_positional"] = isv("positional", "multivariate", "offset")
                    r["ising_offset_specific"] = isv("specific", "pair", "offset")
                    r["ising_nooffset_positional"] = isv("positional", "multivariate", "nooffset")
                    mm = MH[(MH.chain == chain) & (MH.scope == scope) & (MH.pair == f"{chain}{a}-{b}")]
                    r["mh_positional"] = float(mm.mh_log_or.iloc[0]) if len(mm) else np.nan
                    for p in PANELS:
                        r[f"eps_{p}"] = j.get(f"eps_{p}", np.nan)
                    rows.append(r)
    return pd.DataFrame(rows), J


def main():
    t0 = time.time()
    T, J = pair_table()
    rows = []
    for (scope, wname), g in T.groupby(["scope", "weighting"]):
        for sname in ALL_SOURCES:
            for excl in (False, True):
                w = g[~g.touches_51] if excl else g
                for panel in PANELS:
                    c = w[sname].to_numpy(float)
                    e = w[f"eps_{panel}"].to_numpy(float)
                    chain_arr = w["chain"].to_numpy()
                    valid = ~(np.isnan(c) | np.isnan(e))
                    if valid.sum() < 4:
                        continue
                    r_s, p_s = stats.spearmanr(c[valid], e[valid])
                    r_p, p_p = stats.pearsonr(c[valid], e[valid])
                    rng = np.random.default_rng(cfg.RANDOM_SEED + zlib_hash(scope, wname, sname, panel, excl))
                    _, perm_p, n = d22b.permutation_test(c, e, chain_arr, cfg.N_PERMUTATIONS, rng)
                    rows.append({"scope": scope, "weighting": wname, "coupling_source": sname, "source_label": SOURCE_LABEL.get(sname, sname), "phenotype": panel,
                                 "i51y_pairs_excluded": excl, "n_pairs": int(valid.sum()), "r_spearman": r_s,
                                 "r_pearson": r_p, "naive_p_spearman": p_s, "naive_p_pearson": p_p,
                                 "perm_p_position_aware": perm_p})
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "coupling_epistasis_J.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print("CORRELATION (11 pairs; donor_balanced; all pairs, i51y included): Spearman r (position-aware perm p)")
    s = R[(R.weighting == "donor_balanced") & (~R.i51y_pairs_excluded)]
    s = s.assign(txt=[f"{r:+.2f} ({p:.3f})" for r, p in zip(s.r_spearman, s.perm_p_position_aware)])
    print(s.pivot_table(index=["scope", "coupling_source"], columns="phenotype", values="txt", aggfunc="first").to_string())
    print("\nsame with the I51Y pairs excluded (7 pairs):")
    s = R[(R.weighting == "donor_balanced") & (R.i51y_pairs_excluded)]
    s = s.assign(txt=[f"{r:+.2f} ({p:.3f})" for r, p in zip(s.r_spearman, s.perm_p_position_aware)])
    print(s.pivot_table(index=["scope", "coupling_source"], columns="phenotype", values="txt", aggfunc="first").to_string())
    sig = R[(R.perm_p_position_aware < 0.05)]
    print(f"\ncells with perm p < 0.05: {len(sig)} of {len(R)}")
    if len(sig):
        print(sig[["scope", "weighting", "coupling_source", "phenotype", "i51y_pairs_excluded", "r_spearman", "perm_p_position_aware"]].round(3).to_string(index=False))

    # ---- focal pairs x scopes: J (primary) next to the cross-checks and the epistatic coefficients ----
    IS = pd.read_csv(OUT / "coupling_ising.tsv", sep="\t", dtype={"pair": str})
    IS = IS[IS.dataset == "oas"]
    MH = pd.read_csv(OUT / "landscape_mh_omi32_pairs.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
    E = pd.read_csv(OUT / "estimates.tsv", sep="\t", dtype={"kabat_name": str})
    E = E[(E.dataset == "oas") & (E.config == "main") & (E.evidence == "all")]
    rows = []
    for chain, a, b in common.FOCAL_PAIRS:
        j = J[(J.chain == chain) & (((J.pos_a == a) & (J.pos_b == b)) | ((J.pos_a == b) & (J.pos_b == a)))].iloc[0]
        for scope in ("germline", "family", "broad"):
            for kind, design in (("positional", "multivariate"), ("specific", "pair"), ("specific", "multivariate")):
                row = {"chain": chain, "pair": f"{chain}{a}-{b}", "coupling_kind": kind, "design": design, "scope": scope}
                for model in ("offset", "nooffset"):
                    m = IS[(IS.chain == chain) & (IS.scope == scope) & (IS.kind == kind) & (IS.design == design) &
                           (IS.model == model) & IS.pair.isin([f"{a}-{b}", f"{b}-{a}"])]
                    if len(m):
                        m = m.iloc[0]
                        row.update({f"J_{model}": m.J, f"J_{model}_ci_low": m.ci_low, f"J_{model}_ci_high": m.ci_high})
                        if model == "offset":
                            row.update({"n_clones": m.n_clones, "n_donors": m.n_donors, "n_doubles": m.n_doubles,
                                        "firth": m.firth, "sparse_flag": m.sparse_flag})
                if kind == "positional":
                    mm = MH[(MH.chain == chain) & (MH.scope == scope) & (MH.pair == f"{chain}{a}-{b}")]
                    if len(mm):
                        row.update({"mh_log_or": mm.mh_log_or.iloc[0], "mh_ci_low": mm.ci_low.iloc[0], "mh_ci_high": mm.ci_high.iloc[0],
                                    "mh_percentile": mm.percentile_among_all_pairs.iloc[0]})
                nm = f"{chain}{a}-{b}" if kind == "positional" else f"{S.SPEC_NAMES[(chain, a)]}-{S.SPEC_NAMES[(chain, b)]}"
                e = E[(E.scope == scope) & (E.estimator == "donor_balanced") & (E.metric == f"pair_{kind}") & (E.pos_or_pair == nm)]
                if len(e):
                    row.update({"s5f_logratio_donor_balanced__includes_single_site_enrichment": e.estimate.iloc[0],
                                "s5f_ci_low": e.ci_low.iloc[0], "s5f_ci_high": e.ci_high.iloc[0]})
                for p in PANELS:
                    for suf in ("", "_ci_low", "_ci_high", "_p"):
                        row[f"eps_{p}{suf}"] = j.get(f"eps_{p}{suf}", np.nan)
                rows.append(row)
    F = pd.DataFrame(rows)
    F.to_csv(OUT / "focal_pairs_scope_J_vs_epistasis.tsv", sep="\t", index=False)
    print(f"\nfocal_pairs_scope_J_vs_epistasis.tsv: {len(F)} rows")
    print(F[(F.coupling_kind == "positional")][["pair", "scope", "J_offset", "J_offset_ci_low", "J_offset_ci_high", "J_nooffset",
                                               "mh_log_or", "n_doubles", "sparse_flag", "eps_wuhan", "eps_expression", "eps_psr_halflog"]].round(3).to_string(index=False))
    # ---- SPEC_12 item B comparison (germline positional J) ----
    rows = []
    for (chain, a, b), v in SPEC12.items():
        m = IS[(IS.chain == chain) & (IS.scope == "germline") & (IS.kind == "positional") & (IS.design == "multivariate") &
               (IS.pair == f"{a}-{b}")]
        r = {"pair": f"{chain}{a}-{b}", "spec12_itemB": v}
        for model in ("offset", "nooffset"):
            q = m[m.model == model]
            if len(q):
                r[f"J_{model}"] = q.J.iloc[0]
                r[f"J_{model}_ci"] = f"{q.ci_low.iloc[0]:.2f}..{q.ci_high.iloc[0]:.2f}"
        rows.append(r)
    sp = pd.DataFrame(rows)
    sp.to_csv(QCD / "spec12_itemB_vs_J.tsv", sep="\t", index=False)
    print("\nGERMLINE positional J vs SPEC_12 item B:")
    print(sp.round(3).to_string(index=False))
    # ---- total-L (v2) vs L_bg, 11 pairs x 3 scopes, OAS positional ----
    IS2 = pd.read_csv(OUT / "coupling_ising_v2.tsv", sep="\t", dtype={"pair": str})
    IS2 = IS2[(IS2.dataset == "oas") & (IS2.kind == "positional") & (IS2.design == "multivariate")]
    MH2 = pd.read_csv(OUT / "landscape_mh_omi32_pairs_v2.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
    ISn = IS[(IS.kind == "positional") & (IS.design == "multivariate")]
    rows = []
    for chain in ("HC", "LC"):
        for a, b in PAIRS[chain]:
            for scope in ("germline", "family", "broad"):
                r = {"chain": chain, "pair": f"{chain}{a}-{b}", "focal": (chain, a, b) in common.FOCAL_PAIRS, "scope": scope}
                for tag, tab in (("Lbg", ISn), ("totalL", IS2)):
                    for model in ("offset", "nooffset"):
                        m = tab[(tab.chain == chain) & (tab.scope == scope) & (tab.model == model) & (tab.pair == f"{a}-{b}")]
                        if len(m):
                            m = m.iloc[0]
                            r.update({f"J_{model}_{tag}": m.J, f"J_{model}_{tag}_lo": m.ci_low, f"J_{model}_{tag}_hi": m.ci_high})
                            if model == "offset" and tag == "Lbg":
                                r.update({"n_doubles": m.n_doubles, "n_clones": m.n_clones, "sparse_flag": m.sparse_flag})
                for tag, tab in (("Lbg", MH), ("totalL", MH2)):
                    mm = tab[(tab.chain == chain) & (tab.scope == scope) & (tab.pair == f"{chain}{a}-{b}")]
                    if len(mm):
                        mm = mm.iloc[0]
                        r.update({f"MH_{tag}": mm.mh_log_or if tag == "totalL" else mm.mh_log_or_decile_check, f"MH_{tag}_lo": mm.ci_low, f"MH_{tag}_hi": mm.ci_high,
                                  f"MH_{tag}_pctile": mm.percentile_among_all_pairs})
                rows.append(r)
    SB = pd.DataFrame(rows)
    SB.to_csv(OUT / "lbg_vs_totalL_11pairs.tsv", sep="\t", index=False)
    print("\nOFFSET J, total-L (v2) vs L_bg, 11 pairs x 3 scopes:")
    print(SB[["pair", "scope", "J_offset_totalL", "J_offset_Lbg", "J_offset_Lbg_lo", "J_offset_Lbg_hi", "MH_totalL", "MH_Lbg", "n_doubles"]].round(3).to_string(index=False))
    # ---- S5F pair log-ratio ~ sum of single-site log enrichments (clone_pooled) ----
    rows = []
    for scope in ("germline", "family", "broad"):
        for chain in ("HC", "LC"):
            for a, b in PAIRS[chain]:
                f = lambda kn: E[(E.scope == scope) & (E.estimator == "clone_pooled") & (E.metric == "positional") &
                                 (E.pos_or_pair == f"{chain}{kn}")].estimate
                pr = E[(E.scope == scope) & (E.estimator == "clone_pooled") & (E.metric == "pair_positional") &
                       (E.pos_or_pair == f"{chain}{a}-{b}")].estimate
                if len(pr) and len(f(a)) and len(f(b)):
                    ss = float(np.log(f(a).iloc[0]) + np.log(f(b).iloc[0]))
                    rows.append({"scope": scope, "pair": f"{chain}{a}-{b}", "s5f_pair_logratio": float(pr.iloc[0]),
                                 "sum_single_site_log_enrichment": ss, "difference": float(pr.iloc[0]) - ss})
    ss = pd.DataFrame(rows)
    ss.to_csv(OUT / "s5f_pair_vs_single_site_sum.tsv", sep="\t", index=False)
    print("\nS5F PAIR LOG-RATIO vs SUM OF SINGLE-SITE LOG ENRICHMENTS (clone_pooled, positional):")
    print(ss.round(3).to_string(index=False))
    for sc, g in ss.groupby("scope"):
        print(f"  {sc}: Pearson r = {np.corrcoef(g.s5f_pair_logratio, g.sum_single_site_log_enrichment)[0, 1]:.3f}; "
              f"mean |difference| = {g.difference.abs().mean():.3f}")
    print(f"\n23h3 wall {time.time() - t0:.0f}s")


def zlib_hash(*a):
    import zlib
    return zlib.crc32("|".join(map(str, a)).encode()) % 100000


if __name__ == "__main__":
    main()
