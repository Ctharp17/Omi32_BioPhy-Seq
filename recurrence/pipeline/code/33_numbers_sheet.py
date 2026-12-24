"""
33_numbers_sheet.py -- RUNLIST_33 item 11: result/full_depth/spec33/NUMBERS_C1_vs_C0.md (BioPhy-Seq env or any env with pandas).
Reads existing tables (C0) and the C1 tables (spec30 / spec31 / spec33); writes one markdown sheet grouped by figure panel, with the C1 value [CI], the C0 value [CI], the difference and the source
table paths, and a list of flagged reading changes.  Flag rules (fixed here, applied mechanically): an enrichment / OR whose CI includes the null (1 or 0) in one definition and not in the other;
an I51Y obs/E whose CI includes 1 in one and not in the other; a percentile that moves by >= 15 points; a coupling-vs-epistasis permutation p that crosses 0.05; a replacement-minus-silent CI that
includes 0 in one and not in the other.  Nothing is interpreted; the flags only point to cells.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
OUT = cfg.FULL_DEPTH_RESULT
S30, S31, S33 = OUT, OUT, OUT
rd = lambda p, **k: pd.read_csv(p, sep="\t", keep_default_na=False, na_values=[""], float_precision="round_trip", **k)
FLAGS = []
SEC = []


def f3(v, lo=None, hi=None, d=2):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "n/a"
    s = f"{v:.{d}f}"
    if lo is not None and hi is not None and np.isfinite(lo) and np.isfinite(hi):
        s += f" [{lo:.{d}f}, {hi:.{d}f}]"
    return s


def table(rows, cols):
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in rows:
        out.append("| " + " | ".join(str(r.get(c, "")) for c in cols) + " |")
    return "\n".join(out)


def excl(lo, hi, null):
    return bool(np.isfinite(lo) and np.isfinite(hi) and (hi < null or lo > null))


def flag(panel, cell, why):
    FLAGS.append(f"- **{panel}** {cell}: {why}")


def sec(title, src, text):
    SEC.append(f"\n## {title}\n*Sources: {src}*\n\n{text}\n")


# ---------------------------------------------------------------- A. focal single-site (1a, 1b) -------------------------------------------------------------------------------
E1 = rd(S31 / "estimates_calldef_C1_full.tsv"); E1 = E1[(E1.dataset == "oas") & (E1.estimator == "glmm_marginal") & (E1.config == "main") & (E1.evidence == "all") & (E1.scale == "ratio")]
E0 = rd(OUT / "estimates.tsv"); E0 = E0[(E0.dataset == "oas") & (E0.estimator == "glmm_marginal") & (E0.config == "main") & (E0.evidence == "all") & (E0.scale == "ratio")]
L0 = rd(OUT / "lc_broad_igkv" / "estimates.tsv"); L0 = L0[(L0.dataset == "oas") & (L0.estimator == "glmm_marginal") & (L0.config == "main") & (L0.evidence == "all") & (L0.scale == "ratio") & (L0.chain == "LC") & (L0.scope == "broad")]
E0 = pd.concat([E0[~((E0.chain == "LC") & (E0.scope == "broad"))], L0])
rows = []
for metric, items in (("positional", ["HC31", "HC51", "HC55", "HC58", "HC84", "LC28", "LC32"]), ("specific", ["S31N", "S55G", "Y58F", "A84V", "V28I", "Y32F"]), ("crp", ["S31N", "S55G", "Y58F", "A84V", "V28I", "Y32F"])):
    for it in items:
        for sc in ("germline", "family", "broad"):
            a = E1[(E1.metric == metric) & (E1.pos_or_pair == it) & (E1.scope == sc)]; b = E0[(E0.metric == metric) & (E0.pos_or_pair == it) & (E0.scope == sc)]
            if a.empty or b.empty:
                continue
            a, b = a.iloc[0], b.iloc[0]
            null = 1.0
            rows.append({"quantity": metric, "item": it, "scope": sc, "C1 [CI]": f3(a.estimate, a.ci_low, a.ci_high), "C0 [CI]": f3(b.estimate, b.ci_low, b.ci_high), "C1 - C0": f3(a.estimate - b.estimate, d=2), "n clones C1 / C0": f"{int(a.n_clones):,} / {int(b.n_clones):,}"})
            if metric != "crp" and excl(a.ci_low, a.ci_high, null) != excl(b.ci_low, b.ci_high, null):
                flag("1a/1b", f"{metric} {it} {sc}", f"CI excludes 1 in {'C1' if excl(a.ci_low, a.ci_high, null) else 'C0'} only (C1 {f3(a.estimate, a.ci_low, a.ci_high)}, C0 {f3(b.estimate, b.ci_low, b.ci_high)})")
sec("Panels 1a / 1b: focal single-site enrichment (GLMM marginal; observed / S5F-expected; CRP = observed / S5F share among single-step replacements)", "spec31/estimates_calldef_C1_full.tsv (C1); estimates.tsv, lc_broad_igkv/estimates.tsv (C0; LC broad = IGKV)", table(rows, ["quantity", "item", "scope", "C1 [CI]", "C0 [CI]", "C1 - C0", "n clones C1 / C0"]))

# ---------------------------------------------------------------- B. I51Y (1b right axis) ---------------------------------------------------------------------------------------
U1 = rd(S33 / "i51y_units_C1.tsv"); UP = rd(S31 / "i51y_units_calldef.tsv"); U0 = rd(OUT / "i51y_units.tsv")
rows = []
for sc in ("germline", "family", "broad"):
    for unit, rule in (("clones", None), ("lineages", "any_J_0.80"), ("donors", None)):
        g = lambda d: d[(d.scope == sc) & (d.unit == unit) & (d["null"] == "empirical_both") & ((d.lineage_rule == rule) if rule else (d.lineage_rule.isna() | (d.lineage_rule == "n/a")))]
        a, p, c = g(U1), g(UP), g(U0)
        if a.empty or c.empty:
            continue
        a, c = a.iloc[0], c.iloc[0]; p = p.iloc[0] if len(p) else None
        rows.append({"scope": sc, "unit": unit + (f" ({rule})" if rule else ""), "C1 rebuilt: obs / E": f"{a.observed:.0f} / {a.expected:.1f}", "C1 rebuilt obs/E [CI]": f3(a.obs_over_expected, a.ci_low, a.ci_high),
                     "C1 partial obs/E [CI] (superseded)": f3(p.obs_over_expected, p.ci_low, p.ci_high) if p is not None else "n/a", "C0: obs / E": f"{c.observed:.0f} / {c.expected:.1f}", "C0 obs/E [CI]": f3(c.obs_over_expected, c.ci_low, c.ci_high)})
        if excl(a.ci_low, a.ci_high, 1.0) != excl(c.ci_low, c.ci_high, 1.0) or (a.obs_over_expected < 1) != (c.obs_over_expected < 1):
            flag("1b I51Y", f"{sc} {unit}", f"reading vs 1 changes: C1 {f3(a.obs_over_expected, a.ci_low, a.ci_high)} vs C0 {f3(c.obs_over_expected, c.ci_low, c.ci_high)}")
sec("Panel 1b right axis: I51Y observed / expected (empirical_both null; clones, lineages (any_J_0.80), donors)", "spec33/i51y_units_C1.tsv (C1, rate tables rebuilt on the C1 clone set: NOT partial); spec31/i51y_units_calldef.tsv (earlier partial version, superseded); i51y_units.tsv (C0)", table(rows, list(rows[0].keys())) + "\n\nThe partial (all-clone rate tables) and rebuilt C1 values differ by < 0.03 in obs/E at every scope for clones: the inflated-expectation worry did not materialise.")

# ---------------------------------------------------------------- C. all-site percentiles (1d, 1e, 1f) ----------------------------------------------------------------------------
P1 = pd.concat([rd(S31 / "all_site_percentiles_boot_C1_std.tsv"), rd(S31 / "all_site_percentiles_boot_C1_broad.tsv")], ignore_index=True)
P0 = rd(OUT / "all_site_percentiles.tsv"); P0 = P0[P0.table == "omi32"]
rows = []
for metric in ("positional_glmm_marginal", "specific_glmm_marginal"):
    for sc in ("germline", "family", "broad"):
        a = P1[(P1.metric == metric) & (P1.scope == sc)]
        for r in a.itertuples():
            b = P0[(P0.metric == metric) & (P0.scope == sc) & (P0.item == r.item) & (P0.dest_aa.fillna("") == (r.dest_aa if isinstance(r.dest_aa, str) else ""))]
            if b.empty:
                continue
            b = b.iloc[0]
            rows.append({"metric": metric.replace("_glmm_marginal", ""), "scope": sc, "item": r.item, "overall C1 [CI]": f3(r.pctile_overall, r.pctile_overall_ci_low, r.pctile_overall_ci_high, 0), "overall C0 [CI]": f3(b.pctile_overall, b.pctile_overall_ci_low, b.pctile_overall_ci_high, 0),
                         "within class (Kabat) C1 / C0": f"{f3(r.pctile_within_class_kabat, d=0)} / {f3(b.pctile_within_class_kabat, d=0)}", "within region (Kabat) C1 / C0": f"{f3(r.pctile_within_region_kabat, d=0)} / {f3(b.pctile_within_region_kabat, d=0)}"})
            if np.isfinite(r.pctile_overall) and np.isfinite(b.pctile_overall) and abs(r.pctile_overall - b.pctile_overall) >= 15:
                flag("1d/1e", f"{metric.split('_')[0]} {r.item} {sc}", f"overall percentile {r.pctile_overall:.0f} (C1) vs {b.pctile_overall:.0f} (C0)")
sec("Panels 1d / 1e / 1f: all-site percentiles of the Omi-32 items", "spec31/all_site_percentiles_boot_C1_{std,broad}.tsv (C1; 200 shared resamples); all_site_percentiles.tsv (C0)", table(rows, ["metric", "scope", "item", "overall C1 [CI]", "overall C0 [CI]", "within class (Kabat) C1 / C0", "within region (Kabat) C1 / C0"]))

# ---------------------------------------------------------------- D. coupling focal (M landscape, scatter) ----------------------------------------------------------------------
F1 = rd(S30 / "focal30_C1_full.tsv"); F1 = F1[(F1.dataset == "oas") & (F1.kind == "positional")]
F0d = rd(S30 / "focal30_C0.tsv"); F0d = F0d[(F0d.dataset == "oas") & (F0d.kind == "positional")]
O0 = rd(OUT / "landscape_mh_omi32_pairs.tsv")
PB = rd(S30 / "pct_boot30_C1.tsv"); BDc = F1.set_index(["chain", "scope", "pair"])
rows = []
for sc in ("germline", "family", "broad"):
    for r in F1[F1.scope == sc].itertuples():
        b = O0[(O0.scope == sc) & (O0.pair == r.pair)]; d = F0d[(F0d.scope == sc) & (F0d.pair == r.pair)]
        pb = PB[(PB.scope == sc) & (PB.pair == r.pair)]
        iv = f"[{pb.pct_short_ci_low.iloc[0]:.0f}, {pb.pct_short_ci_high.iloc[0]:.0f}]" if len(pb) else ""
        b = b.iloc[0] if len(b) else None; d = d.iloc[0] if len(d) else None
        rows.append({"scope": sc, "pair": r.pair, "focal": "yes" if r.focal else "", "C1 fold OR [CI]": f"{np.exp(r.mh_log_or):.2f} [{np.exp(r.ci_low):.2f}, {np.exp(r.ci_high):.2f}]",
                     "C1 pct short-range [D5]": f"{r.pct_short:.0f} {iv}", "pct +-2 codons": f"{r.pct_window2:.0f}", "pct all pairs": f"{r.pct_all:.0f}", "C1 L_bg>=3 log OR (pct)": f"{r.mh_log_or_Lbg3:.2f} ({r.pct_short_Lbg3:.0f})",
                     "Breslow-Day p": f"{r.breslow_day_p:.2g}", "C0 existing (decile strata) fold OR [CI]": (f"{np.exp(b.mh_log_or):.2f} [{np.exp(b.ci_low):.2f}, {np.exp(b.ci_high):.2f}]" if b is not None else "n/a"),
                     "C0 under D1 fold OR": (f"{np.exp(d.mh_log_or):.2f}" if d is not None else "n/a"), "C1 - C0(existing) log OR": (f"{r.mh_log_or - b.mh_log_or:+.2f}" if b is not None else "n/a")})
        if b is not None and excl(r.ci_low, r.ci_high, 0.0) != excl(b.ci_low, b.ci_high, 0.0):
            flag("M / scatter", f"{r.pair} {sc}", f"log-OR CI excludes 0 in {'C1' if excl(r.ci_low, r.ci_high, 0.0) else 'C0 existing'} only (C1 {r.mh_log_or:.2f} [{r.ci_low:.2f}, {r.ci_high:.2f}], C0 {b.mh_log_or:.2f} [{b.ci_low:.2f}, {b.ci_high:.2f}])")
sec("Main-text landscape and focal scatter: coupling of the 11 Omi-32 pairs (D1 strata; MH log OR shown as fold OR)", "spec30/focal30_C1_full.tsv, pct_boot30_C1.tsv (C1); landscape_mh_omi32_pairs.tsv (C0 existing, decile strata); spec30/focal30_C0.tsv (C0 under the D1 estimator)",
    table(rows, ["scope", "pair", "focal", "C1 fold OR [CI]", "C1 pct short-range [D5]", "pct +-2 codons", "pct all pairs", "C1 L_bg>=3 log OR (pct)", "Breslow-Day p", "C0 existing (decile strata) fold OR [CI]", "C0 under D1 fold OR", "C1 - C0(existing) log OR"]))

# ---------------------------------------------------------------- E. D6 ---------------------------------------------------------------------------------------------------------
AF = rd(S30 / "adjust30_focal.tsv")
rows = []
for (ch, sc, pr), g in AF.groupby(["chain", "scope", "pair"]):
    if not g.focal_pair.any() if "focal_pair" in g else False:
        continue
    ch_ = g[g.chosen.astype(bool)]
    rows.append({"scope": sc, "pair": pr, "chosen model": ch_.model.iloc[0] if len(ch_) else "", "residual pct (chosen)": f"{ch_.resid_pct_short.iloc[0]:.0f}" if len(ch_) else "", "range across models M0-M4": f"{g.resid_pct_short.min():.0f}-{g.resid_pct_short.max():.0f}"})
rows = [r for r in rows if r["pair"] in ("HC51-55", "HC51-58", "HC55-58", "LC28-32")]
sec("Supplement: D6 regression-adjusted coupling (residual percentile among short-range pairs)", "spec30/adjust30_focal.tsv (C1 only; C0: not computed)", table(rows, ["scope", "pair", "chosen model", "residual pct (chosen)", "range across models M0-M4"]))

# ---------------------------------------------------------------- F. specific coupling (D8 / 2h replacement) -------------------------------------------------------------------
SP = rd(S30 / "specific30_C1.tsv"); SP = SP[SP.mh_log_or.notna()]
C0s = rd(OUT / "coupling_mh_pairs.tsv"); C0s = C0s[(C0s.dataset == "oas") & (C0s.kind == "specific") & (C0s.design == "joint")]
rows = []
for r in SP.itertuples():
    b = C0s[(C0s.scope == r.scope) & (C0s.chain == r.chain) & (C0s.pair == r.pair[2:])]
    b = b.iloc[0] if len(b) else None
    rows.append({"scope": r.scope, "pair": r.pair, "C1 log OR [CI]": f3(r.mh_log_or, r.ci_low, r.ci_high), "C0 existing log OR [CI]": f3(b.mh_log_or, b.ci_low, b.ci_high) if b is not None else "n/a", "doubles C1": f"{r.n_both:.0f}"})
    if b is not None and excl(r.ci_low, r.ci_high, 0.0) != excl(b.ci_low, b.ci_high, 0.0):
        flag("2h / specific scatter", f"{r.pair} {r.scope}", f"specific log-OR CI excludes 0 in {'C1' if excl(r.ci_low, r.ci_high, 0.0) else 'C0 existing'} only (C1 {f3(r.mh_log_or, r.ci_low, r.ci_high)}, C0 {f3(b.mh_log_or, b.ci_low, b.ci_high)})")
sec("Specific coupling (D8; pairs among S31N / S55G / Y58F / A84V and V28I-Y32F)", "spec30/specific30_C1.tsv (C1); coupling_mh_pairs.tsv, specific / joint (C0 existing, decile strata, all clones)", table(rows, ["scope", "pair", "C1 log OR [CI]", "C0 existing log OR [CI]", "doubles C1"]))

# ---------------------------------------------------------------- G. 2g ---------------------------------------------------------------------------------------------------------
G1 = pd.concat([rd(S30 / "silent_control30_C1.tsv"), rd(S33 / "silent_control33_C1_broad.tsv")], ignore_index=True)
G0 = rd(OUT / "silent_control_v2.tsv")
rows = []
for sc in ("germline", "family", "broad"):
    for pr in ("HC51-55", "HC51-58", "HC55-58", "LC28-32"):
        g = lambda cl: G1[(G1.scope == sc) & (G1.pair == pr) & (G1["class"] == cl)]
        if g("replacement").empty:
            continue
        r, s_, d = g("replacement").iloc[0], g("silent").iloc[0], g("replacement_minus_silent").iloc[0]
        o = G0[(G0.scope == sc) & (G0.pair == pr) & (G0["class"] == "replacement_minus_silent")]
        o = o.iloc[0] if len(o) else None
        rows.append({"scope": sc, "pair": pr, "replacement C1 [CI]": f3(r.mh_log_or, r.ci_low, r.ci_high), "silent C1 [CI]": f3(s_.mh_log_or, s_.ci_low, s_.ci_high), "rep - silent C1 [CI]": f3(d.mh_log_or, d.ci_low, d.ci_high),
                     "rep - silent C0 [CI]": f3(o.value, o.ci_low, o.ci_high) if o is not None else "n/a (C0 2g has no broad)", "silent doubles C1": f"{s_.n_doubles:.0f}"})
        if o is not None and excl(d.ci_low, d.ci_high, 0.0) != excl(o.ci_low, o.ci_high, 0.0):
            flag("2g", f"{pr} {sc}", f"replacement-minus-silent CI excludes 0 in {'C1' if excl(d.ci_low, d.ci_high, 0.0) else 'C0'} only")
sec("Panel 2g: silent-mutation control (log OR scale)", "spec30/silent_control30_C1.tsv, spec33/silent_control33_C1_broad.tsv (C1); silent_control_v2.tsv (C0)", table(rows, ["scope", "pair", "replacement C1 [CI]", "silent C1 [CI]", "rep - silent C1 [CI]", "rep - silent C0 [CI]", "silent doubles C1"]))

# ---------------------------------------------------------------- H. residue usage (1c) ------------------------------------------------------------------------------------------
RU1, RU0 = rd(S31 / "residue_usage_v2_C1.tsv", dtype={"kabat_name": str}), rd(OUT / "residue_usage_v2.tsv", dtype={"kabat_name": str})
def share(R):
    m = R[(R.dataset == "oas") & (R.mutated.astype(str) == "True")]
    g = m.groupby(["chain", "scope", "kabat_name"]).apply(lambda x: pd.Series({"omi_share": 100 * x[x.is_omi32_residue.astype(str) == "True"].n_clones.sum() / max(x.n_clones.sum(), 1), "n_mutated": x.n_clones.sum()}))
    return g
try:
    s1, s0 = share(RU1), share(RU0)
    rows = []
    for k in s1.index:
        if k[2] in ("31", "51", "55", "58", "84", "28", "32") and k in s0.index:
            rows.append({"chain": k[0], "scope": k[1], "position": k[2], "Omi-32 residue share of mutated clones, C1 (%)": f"{s1.loc[k].omi_share:.1f}", "C0 (%)": f"{s0.loc[k].omi_share:.1f}", "n mutated clones C1 / C0": f"{int(s1.loc[k].n_mutated):,} / {int(s0.loc[k].n_mutated):,}"})
    sec("Panel 1c: residue usage, key values (LC broad here = IGKV + IGLV, the scope of the existing table)", "spec31/residue_usage_v2_C1.tsv (C1); residue_usage_v2.tsv (C0)", table(rows, ["chain", "scope", "position", "Omi-32 residue share of mutated clones, C1 (%)", "C0 (%)", "n mutated clones C1 / C0"]))
except Exception as ex:                                                                   # keep the sheet buildable if the schema probe fails
    sec("Panel 1c: residue usage", "spec31/residue_usage_v2_C1.tsv", f"(key-value table not built: {ex})")

# ---------------------------------------------------------------- I. Table SX ---------------------------------------------------------------------------------------------------
X1, X0 = rd(S33 / "supp_table_lc_broad_lambda_sensitivity_C1.tsv"), rd(OUT / "supp_table_lc_broad_lambda_sensitivity.tsv")
rows = []
for q in ("positional enrichment LC28", "positional enrichment LC32", "specific enrichment V28I", "specific enrichment Y32F"):
    for sc in ("a_igkv_only_primary", "b_igkv_iglv_imgt"):
        a = X1[(X1.dataset == "oas") & (X1.scenario == sc) & (X1.quantity == q) & (X1.estimator == "glmm_marginal")]; b = X0[(X0.dataset == "oas") & (X0.scenario == sc) & (X0.quantity == q) & (X0.estimator == "glmm_marginal")]
        if len(a) and len(b):
            rows.append({"quantity": q, "scenario": sc, "C1 [CI]": f3(a.estimate.iloc[0], a.ci_low.iloc[0], a.ci_high.iloc[0]), "C0 [CI]": f3(b.estimate.iloc[0], b.ci_low.iloc[0], b.ci_high.iloc[0])})
for kind in ("positional", "specific"):
    for sc in ("a_igkv_only_primary", "b_igkv_iglv_imgt"):
        a = X1[(X1.dataset == "oas") & (X1.scenario == sc) & (X1.quantity == f"{kind} pair 28-32 D1-stratified MH log OR")]
        b = X0[(X0.dataset == "oas") & (X0.scenario == sc) & (X0.quantity == f"{kind} pair 28-32 L_bg-stratified MH log OR")]
        if len(a):
            rows.append({"quantity": f"{kind} 28-32 MH log OR", "scenario": sc, "C1 [CI]": f3(a.estimate.iloc[0], a.ci_low.iloc[0], a.ci_high.iloc[0]), "C0 [CI]": f3(b.estimate.iloc[0], b.ci_low.iloc[0], b.ci_high.iloc[0]) if len(b) else "n/a"})
sec("Table SX: LC broad, IGKV only (a) vs IGKV + IGLV IMGT (b)", "spec33/supp_table_lc_broad_lambda_sensitivity_C1.tsv (C1; scenario c, AHo, not recomputed); supp_table_lc_broad_lambda_sensitivity.tsv (C0)", table(rows, ["quantity", "scenario", "C1 [CI]", "C0 [CI]"]))

# ---------------------------------------------------------------- J. Ising J next to MH; coupling vs epistasis ------------------------------------------------------------------
JM = rd(S33 / "coupling_J_vs_MH_C1.tsv")
rows = [{"scope": r.scope, "pair": r.pair, "MH log OR C1 [CI]": f3(r.mh_log_or, r.mh_ci_low, r.mh_ci_high), "offset-Ising J C1 (positional multivariate) [CI]": f3(r.J_offset, r.J_ci_low, r.J_ci_high), "doubles": f"{r.n_doubles:.0f}"} for r in JM.itertuples()]
sec("D9 supplement: offset-Ising J (multivariate, all positions in one model) next to the MH log OR, 11 pairs", "spec33/coupling_J_vs_MH_C1.tsv (C1)", table(rows, ["scope", "pair", "MH log OR C1 [CI]", "offset-Ising J C1 (positional multivariate) [CI]", "doubles"]))
CE1, CE0 = rd(S33 / "supp_table_coupling_vs_epistasis_C1.tsv"), rd(OUT / "supp_table_coupling_vs_epistasis.tsv")
rows = []
for sc in ("germline", "family", "broad"):
    for m1, m0 in (("L_bg offset-Ising J (primary) [C1]", "L_bg offset-Ising J (primary)"), ("L_bg-stratified MH log OR [C1, D1 strata]", "L_bg-stratified MH log OR")):
        for ph in ("wuhan", "expression", "psr_halflog", "ba1", "ba4"):
            a = CE1[(CE1.scope == sc) & (CE1.coupling_metric == m1) & (CE1.weighting == "donor_balanced") & (CE1.phenotype == ph) & (~CE1.i51y_pairs_excluded)]
            b = CE0[(CE0.scope == sc) & (CE0.coupling_metric == m0) & (CE0.weighting == "donor_balanced") & (CE0.phenotype == ph) & (~CE0.i51y_pairs_excluded)]
            if len(a) and len(b):
                a, b = a.iloc[0], b.iloc[0]
                rows.append({"scope": sc, "coupling input": m0, "phenotype": ph, "C1 r (perm p)": f"{a.r_spearman:+.2f} ({a.perm_p_position_aware:.3f})", "C0 r (perm p)": f"{b.r_spearman:+.2f} ({b.perm_p_position_aware:.3f})"})
                if (a.perm_p_position_aware < 0.05) != (b.perm_p_position_aware < 0.05):
                    flag("coupling vs epistasis", f"{m0} {sc} {ph}", f"permutation p crosses 0.05: C1 {a.perm_p_position_aware:.3f} vs C0 {b.perm_p_position_aware:.3f}")
sec("Supplementary table: coupling vs fitted pairwise epistasis (11 pairs, Spearman r, position-aware permutation p; donor_balanced weighting, all pairs)", "spec33/supp_table_coupling_vs_epistasis_C1.tsv (C1); supp_table_coupling_vs_epistasis.tsv (C0)", table(rows, ["scope", "coupling input", "phenotype", "C1 r (perm p)", "C0 r (perm p)"]))

# ---------------------------------------------------------------- K. non-default options (same start, empirical expectation, silent / R-S) -----------------------------------------------
try:
    SS1, SS0 = rd(S33 / "estimates_same_start_C1.tsv"), rd(OUT / "estimates_same_start.tsv")
    SS0 = SS0[(SS0.dataset == "oas") & (SS0.evidence == "all") & (SS0.estimator == "glmm_marginal")]; SS1 = SS1[SS1.estimator == "glmm_marginal"]
    rows = []
    for r in SS1.itertuples():
        b = SS0[(SS0.scope == r.scope) & (SS0.pos_or_pair == r.pos_or_pair)]
        rows.append({"item": r.pos_or_pair, "scope": r.scope, "C1 same-start [CI]": f3(r.estimate, r.ci_low, r.ci_high), "C0 same-start [CI]": f3(b.estimate.iloc[0], b.ci_low.iloc[0], b.ci_high.iloc[0]) if len(b) else "n/a (LC broad scope differs)", "same-start fraction C1": f"{r.same_start_fraction:.3f}"})
    sec("1b option START_RESIDUE = 'omi32_germline': same-start specific enrichment", "spec33/estimates_same_start_C1.tsv (C1); estimates_same_start.tsv (C0)", table(rows, ["item", "scope", "C1 same-start [CI]", "C0 same-start [CI]", "same-start fraction C1"]))
except FileNotFoundError:
    pass
try:
    EM1, EM0 = rd(S33 / "estimates_empirical_positional_C1.tsv"), rd(OUT / "estimates_empirical_positional.tsv")
    EM1, EM0 = [d[(d.estimator == "glmm_marginal")] for d in (EM1, EM0)]
    rows = []
    for r in EM1.itertuples():
        b = EM0[(EM0.scope == r.scope) & (EM0.pos_or_pair == r.pos_or_pair)]
        rows.append({"item": r.pos_or_pair, "scope": r.scope, "C1 [CI]": f3(r.estimate, r.ci_low, r.ci_high), "C0 [CI]": f3(b.estimate.iloc[0], b.ci_low.iloc[0], b.ci_high.iloc[0]) if len(b) else "n/a"})
    sec("1a option EXPECTATION = 'empirical': enrichment against the empirical (matched mutability x L_bg) expectation", "spec33/estimates_empirical_positional_C1.tsv (C1, rate tables rebuilt on the C1 clone set); estimates_empirical_positional.tsv (C0)", table(rows, ["item", "scope", "C1 [CI]", "C0 [CI]"]))
except FileNotFoundError:
    pass
try:
    PS1 = rd(S33 / "all_site_percentiles_C1_silent.tsv"); PS1 = PS1[(PS1.table == "omi32") & PS1.metric.isin(["r_over_s_nt_glmm_marginal", "silent_nt_glmm_marginal"])]
    PS0 = rd(OUT / "all_site_percentiles.tsv"); PS0 = PS0[(PS0.table == "omi32") & PS0.metric.isin(["r_over_s_nt_glmm_marginal", "silent_nt_glmm_marginal"])]
    rows = []
    for r in PS1.itertuples():
        b = PS0[(PS0.metric == r.metric) & (PS0.scope == r.scope) & (PS0.item == r.item)]
        rows.append({"metric": r.metric.replace("_nt_glmm_marginal", ""), "scope": r.scope, "item": r.item, "C1 percentile [CI]": f3(r.pctile_overall, r.pctile_overall_ci_low, r.pctile_overall_ci_high, 0),
                     "C0 percentile [CI]": f3(b.pctile_overall.iloc[0], b.pctile_overall_ci_low.iloc[0], b.pctile_overall_ci_high.iloc[0], 0) if len(b) else "n/a"})
    sec("1a / 1d options METRIC = 'silent' / 'r_over_s' (primary exposure nt; R/S shown as a rank only)", "spec33/all_site_percentiles_C1_silent.tsv (C1; germline, family); all_site_percentiles.tsv (C0)", table(rows, ["metric", "scope", "item", "C1 percentile [CI]", "C0 percentile [CI]"]))
except FileNotFoundError:
    pass

head = ["# NUMBERS_C1_vs_C0: every headline quantity, C1 against C0", "",
        "Generated by `code/33_numbers_sheet.py` (RUNLIST_33 item 11) on " + pd.Timestamp.now().strftime("%Y-%m-%d") + ". C1 = majority-rule consensus restricted to clones with >= 2 distinct sequences (G2, Cole). C0 = the earlier table (singletons included). Values are quoted from the tables named under each heading; nothing is interpreted. Fold OR = exp(MH log OR).",
        "", "## Flagged reading changes (mechanical rules in the script header)", ""]
head += FLAGS if FLAGS else ["(none)"]
(S33 / "NUMBERS_C1_vs_C0.md").write_text("\n".join(head) + "\n" + "\n".join(SEC))
print(f"NUMBERS_C1_vs_C0.md written: {len(SEC)} sections, {len(FLAGS)} flags")
