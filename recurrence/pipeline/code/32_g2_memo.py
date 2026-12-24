"""
32_g2_memo.py -- composes qc/full_depth/spec30_31_32/G2_DECISION_MEMO.md (numbers and tables only) from the SPEC_30 / 31 / 32 pre-G2 outputs.  Run 31_compare.py first.
Reports the pre-specified criteria T1-T5 (RUNLIST phase 4); it does not decide.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg

OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SP30, SP31, SP32 = OUT, OUT, OUT / "spec32"
WORK = QCD
DEFS = ["C0", "C1", "C1s", "C2", "C3", "C4", "W"]
LADDER = ["C1", "C2", "C3", "C4"]
FOC = ["HC51-55", "HC51-58", "HC55-58", "LC28-32"]


def rd(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)


def md(df, fmt=3):
    d = df.copy()
    for c in d.columns:
        if d[c].dtype.kind == "f":
            d[c] = d[c].map(lambda x: "" if pd.isna(x) else (f"{x:,.0f}" if abs(x) >= 1000 else f"{x:.{fmt}f}"))
    return "| " + " | ".join(map(str, d.columns)) + " |\n|" + "---|" * len(d.columns) + "\n" + "\n".join("| " + " | ".join(str(v) for v in r) + " |" for r in d.itertuples(index=False)) + "\n"


def main():
    nums = json.load(open(WORK / "g2_numbers.json"))
    S = rd(SP32 / "calldef_summary.tsv")
    Fm = rd(WORK / "g2_coupling_focal.tsv")
    SS = rd(WORK / "g2_single_site_focal.tsv")
    PP = rd(WORK / "g2_percentile_shifts.tsv")
    CR = rd(SP31 / "compare_sites_calldef.tsv")
    LS = rd(SP30 / "landscape_summary30.tsv").rename(columns={"C3_flag_gt_0.05": "C3_flag"})
    o = ["# G2 decision memo: one mutation-call definition for all panels\n",
         "Numbers only; OAS; germline scope unless stated (family tables: `qc/full_depth/spec30_31_32/g2_*.tsv`). CIs: donor bootstrap B = 200 (pre-G2). W has no GLMM: its single-site values are clone_pooled / donor_balanced. "
         "Definitions: C0 current calls; C1 = current `strict` (n >= 2); C1s = C1 + all singletons with redundancy >= 2 + singletons of confirmed single-cell/UMI studies (Jaffe_2022 only, see SUMMARY_32 section 4); "
         "C2 / C3 / C4 = >= 2 carriers at any fraction / >= 25% / > 75%; W = sequence-weighted. Discordant clones leave the pair table; the union rule brackets it.\n"]
    # ------------------------------------------------------------------ top block (runlist: C5 first)
    c5all = Fm[Fm.focal & (Fm.C5_shift_over_current_hw.abs() > 1)]
    c2 = LS[(LS.calldef == "C2") & (LS.scope == "germline")]
    o.append("## Read first\n")
    o.append(f"- **SPEC_30 C5 (any focal coupling shifted by more than 1 CI half-width vs the current `landscape_mh_omi32_pairs`): {len(c5all)} of {int(Fm.focal.sum())} focal cells** (list in (b)). Flagged before any figure is rendered.\n"
             f"- **W trigger (T1): {'FIRES' if (nums.get('T1_single_max_shift_over_C0_hw', 0) > 1 or nums.get('T1_coupling_max_shift_over_C0_hw', 0) > 1 or nums.get('T1_single_max_pct_shift', 0) > 10 or nums.get('T1_coupling_max_pct_shift', 0) > 10) else 'does not fire'}** "
             f"(max single-site shift {nums.get('T1_single_max_shift_over_C0_hw', float('nan')):.2f} C0 half-widths, coupling {nums.get('T1_coupling_max_shift_over_C0_hw', float('nan')):.2f}; max percentile shift single-site {nums.get('T1_single_max_pct_shift', float('nan')):.1f} points, coupling {nums.get('T1_coupling_max_pct_shift', float('nan')):.1f}). "
             "The coupling percentile shift is driven by C2; the single-site shifts are the C0 -> n >= 2 step (C1, C1s, C3, C4, W move together; C2 does not).\n"
             "- **C2 behaves differently from C1/C3/C4 in the pair tables:** it calls every token carried by >= 2 sequences, so large clones carry long, mostly non-co-carried token lists. Germline L cap HC / LC = "
             + "/".join(str(int(c2[c2.chain == ch].L_cap.iloc[0])) for ch in ("HC", "LC")) + " (C1: 17 / 15) and discordant clones removed from pair tables = "
             + "/".join(f"{c2[c2.chain == ch].n_discordant_total.iloc[0]:,.0f}" for ch in ("HC", "LC")) + " summed over pairs (C1: 1,088 / 2,984); LC 28-32 under C2 is -0.01 [-0.10, 0.04] (union rule 0.126). Reported, not tuned.\n"
             "- **Breslow-Day for W is not available** (weighted fractional counts; statsmodels returns NaN for 18 of 22 rows). All C-definitions reject a common odds ratio (p underflow to 0 for every focal pair).\n"
             "- **Study rule:** only Jaffe_2022 passes the fixed C1s singleton rule (UMI studies Kim_2020 and Galson_2020 fail the empirical cold/hot check, R 1.38 and 1.58). This memo is longer than the 3-page target; the full tables are in the `g2_*.tsv` files.\n")
    # ------------------------------------------------------------------ (a)
    o.append("## (a) Composition (germline; `calldef_summary.tsv`)\n")
    a = S[S.scope == "germline"].copy()
    a["calldef"] = pd.Categorical(a.calldef, DEFS)
    a = a.sort_values(["chain", "calldef"])
    cols = ["chain", "calldef", "clones", "donors", "studies", "L_median", "share_size_1", "share_size_2", "share_size_3-4", "share_size_5-9", "share_size_10+"]
    ev = [c for c in ["events_pos_HC51", "events_pos_HC55", "events_pos_HC58", "events_pos_LC28", "events_pos_LC32"] if c in a.columns]
    o.append(md(a[cols + ev]))
    fam = S[S.scope == "family"].copy()
    fam["calldef"] = pd.Categorical(fam.calldef, DEFS)
    o.append("\nFamily scope (clones / donors / studies): " + "; ".join(f"{r.chain} {r.calldef} {r.clones:,.0f}/{r.donors}/{r.studies}" for r in fam.sort_values(["chain", "calldef"]).itertuples()) + "\n")
    # ------------------------------------------------------------------ (b)
    o.append("\n## (b) Coupling: focal MH log OR [CI], percentile among distance-matched pairs (D4)\n")
    b = Fm[(Fm.scope == "germline") & Fm.pair.isin(FOC)].copy()
    b["calldef"] = pd.Categorical(b.calldef, DEFS)
    b = b.sort_values(["pair", "calldef"])
    b["MH [CI]"] = [f"{r.mh_log_or:.3f} [{r.ci_low:.3f}, {r.ci_high:.3f}]" for r in b.itertuples()]
    b["union"] = b.get("mh_log_or_union")
    o.append(md(b[["pair", "calldef", "MH [CI]", "pct_short", "pct_window2", "pct_all", "mh_log_or_Lbg3", "pct_short_Lbg3", "breslow_day_p", "share_weight_Lbg02", "n_both", "n_discordant", "union", "C5_shift_over_current_hw"]]))
    o.append("\nShare of MH weight in L_bg <= 2 strata = `share_weight_Lbg02`; Breslow-Day p = 0.0 is an underflow (< 1e-300). C5 = (value - current `landscape_mh_omi32_pairs`) / current CI half-width.\n")
    c3 = LS[LS.scope == "germline"][["calldef", "chain", "n_pairs_E_ge_20", "n_pairs_dropped_E_lt_20", "n_pairs_E_ge_100", "C3_cold_minus_hot_E100", "C3_flag", "L_cap", "n_discordant_total"]]
    o.append("\n**C3 cold-pair diagnostic (cold-cold minus hot-hot median log OR, E >= 100 pairs; flag > 0.05; nothing tuned) and pair counts, germline:**\n\n" + md(c3.assign(calldef=pd.Categorical(c3.calldef, DEFS)).sort_values(["chain", "calldef"])))
    c3f = LS[LS.scope == "family"][["calldef", "chain", "C3_cold_minus_hot_E100", "C3_flag"]]
    o.append("\nFamily: " + "; ".join(f"{r.chain} {r.calldef} {r.C3_cold_minus_hot_E100:.3f}{'*' if r.C3_flag else ''}" for r in c3f.itertuples()) + "  (* = flagged)\n")
    c5 = Fm[Fm.focal & (Fm.C5_shift_over_current_hw.abs() > 1)]
    o.append(f"\n**C5 (shift vs current > 1 CI half-width), to be flagged before any figure:** {'none' if not len(c5) else '; '.join(f'{r.calldef} {r.scope} {r.pair} {r.C5_shift_over_current_hw:+.2f}' for r in c5.itertuples())}\n")
    # ------------------------------------------------------------------ (c)
    o.append("\n## (c) Single-site (OAS, glmm_marginal; W: clone_pooled)\n")
    ss = SS[(SS.scope == "germline")].copy()
    ss = ss[((ss.estimator == "glmm_marginal") & (ss.calldef != "W")) | ((ss.estimator == "clone_pooled") & (ss.calldef == "W"))]
    ss["cell"] = [f"{r.value:.2f}" if r.calldef == "C0" else f"{r.value:.2f} ({r.shift_over_C0_hw:+.2f})" for r in ss.itertuples()]
    piv = ss.pivot_table(index=["chain", "metric", "quantity"], columns="calldef", values="cell", aggfunc="first")[[d for d in DEFS if d in ss.calldef.unique()]].reset_index()
    o.append("Cell = value (shift vs C0 in C0 CI half-widths). C0 CI = see `g2_single_site_focal.tsv`.\n\n" + md(piv))
    pc = PP[(PP.scope == "germline") & PP.metric.str.contains("positional|specific|crp")]
    pc = pc[pc.item.isin(["HC31", "HC51", "HC55", "HC58", "HC84", "LC28", "LC32", "S31N", "S55G", "Y58F", "A84V", "V28I", "Y32F"])]
    mx = pc.groupby(["calldef", "metric"])[["d_overall", "d_class_imgt", "d_class_kabat", "d_region_imgt", "d_region_kabat"]].agg(lambda x: x.abs().max()).reset_index()
    mx = mx[mx.calldef != "C0"]
    o.append("\n**Maximum absolute percentile shift vs C0 (points; Omi-32 items; overall / within class / within region, IMGT and Kabat; germline):**\n\n" + md(mx))
    cs = CR[(CR.scope == "germline") & CR.b.isin(["C0"]) & CR.table.isin(["positional", "specific"])]
    o.append("\n**Spearman across sites vs C0 (germline; positional and specific):** " + "; ".join(f"{r.a} {r.table} {r.chain} {r.spearman:.3f} (n={r.n_sites})" for r in cs.itertuples()) + "\n")
    nb = CR[(CR.scope == "germline") & ~CR.b.isin(["C0"]) & CR.table.isin(["positional"])]
    o.append("\n**Neighbouring thresholds / other pairs (positional, germline):** " + "; ".join(f"{r.a}-{r.b} {r.chain} {r.spearman:.3f}" for r in nb.itertuples()) + "\n")
    po = rd(WORK / "g2_pooled_positional.tsv")
    o.append("\n**Pooled positional enrichment over all sites (neutral-reference check):** " + "; ".join(f"{r.calldef} {r.chain} {r.scope} {r.pooled_positional:.3f}" for r in po.itertuples()) + "\n")
    o.append("\n**Pooled CRP (must be 1):** focal max |1 - x| per definition " + json.dumps({k: v for k, v in nums.get("pooled_crp_allsite_max_abs_dev", {}).items()}) + "\n")
    # error floor
    fl = {}
    for d in DEFS:
        f = SP31 / f"error_floor_allsite_{d}.tsv"
        if f.exists():
            fl[d] = rd(f)
    if "C0" in fl:
        key = ["chain", "scope", "imgt_pos", "dest_aa", "kind"]
        c0 = fl["C0"]
        c0f = c0[c0.flag_lt_10x & (c0.n_events > 0)]
        sp = rd(SP31 / "all_site_specific_C0.tsv")
        po_ = rd(SP31 / "all_site_positional_C0.tsv")
        tail = []
        for r in c0f.itertuples():
            if r.kind == "positional":
                d_ = po_[(po_.chain == r.chain) & (po_.scope == r.scope)]
                v, col = d_[d_.imgt_pos == r.imgt_pos].enr_R_glmm_marginal, d_.enr_R_glmm_marginal
            else:
                d_ = sp[(sp.chain == r.chain) & (sp.scope == r.scope)]
                v, col = d_[(d_.imgt_pos == r.imgt_pos) & (d_.dest_aa == r.dest_aa)].enr_glmm_marginal, d_.enr_glmm_marginal
            pct = float((col < v.iloc[0]).mean() * 100) if len(v) and np.isfinite(v.iloc[0]) else np.nan
            tail.append("upper(>=90)" if pct >= 90 else "lower(<=10)" if pct <= 10 else "middle" if np.isfinite(pct) else "NA")
        c0f = c0f.assign(tailpos=tail)
        o.append(f"\n**Error floor at every site (SPEC_31 E).** Sites with overall/floor < 10 under C0 (OAS, germline + family): {len(c0f)} of {len(c0)} (position / destination x scope). "
                 f"Position in the C0 enrichment histograms: {c0f.tailpos.value_counts().to_dict()}. Still flagged under each other definition (of those {len(c0f)}): ")
        parts = []
        for d, f in fl.items():
            if d == "C0":
                continue
            m = c0f.merge(f[key + ["flag_lt_10x", "n_events"]], on=key, how="left", suffixes=("", "_d"))
            parts.append(f"{d} {int(((m.flag_lt_10x_d == True)).sum())} (total flagged under {d}: {int((f.flag_lt_10x & (f.n_events > 0)).sum())})")
        o.append("; ".join(parts) + "\n")
        om = c0[c0.omi32.fillna("").astype(str) != ""]
        o.append("\nFocal sites (overall / floor) per definition (germline): " + "; ".join(f"{d} " + ",".join(f"{r.omi32 or r.imgt_pos}:{r.overall_over_floor:.0f}" for r in f[(f.scope == 'germline') & (f.omi32.fillna('').astype(str) != '')].itertuples()) for d, f in fl.items()) + "\n")
    # ------------------------------------------------------------------ (d)
    o.append("\n## (d) Pre-specified criteria (reported, not decided)\n")
    t1 = {k: v for k, v in nums.items() if k.startswith("T1")}
    o.append("**T1** maximum over C1-C4 (both scopes, all focal quantities): " + "; ".join(f"{k.replace('T1_', '')} = {v:.3f}" for k, v in t1.items()) + "\n")
    fire = (t1.get("T1_single_max_shift_over_C0_hw", 0) > 1) or (t1.get("T1_coupling_max_shift_over_C0_hw", 0) > 1) or (t1.get("T1_single_max_pct_shift", 0) > 10) or (t1.get("T1_coupling_max_pct_shift", 0) > 10)
    o.append(f"\nW trigger (any focal shift > 1 C0 CI half-width or any percentile shift > 10 points): **{'FIRES' if fire else 'does not fire'}**.\n")
    # T2
    g1 = SS[(SS.scope == "germline") & (SS.estimator == "glmm_marginal")]
    a = g1[g1.calldef == "C1"].set_index(["chain", "metric", "quantity"])
    b = g1[g1.calldef == "C1s"].set_index(["chain", "metric", "quantity"])
    d12 = (b.value - a.value).dropna()
    hw_c1 = (a.ci_high - a.ci_low) / 2
    t2s = ((b.value - a.value) / hw_c1).abs().max()
    cc = Fm[(Fm.scope == "germline") & Fm.focal]
    x = cc[cc.calldef == "C1"].set_index("pair")
    y = cc[cc.calldef == "C1s"].set_index("pair")
    t2c = ((y.mh_log_or - x.mh_log_or) / ((x.ci_high - x.ci_low) / 2)).abs()
    sp12 = CR[(CR.a == "C1") & (CR.b == "C1s") & (CR.scope == "germline")]
    o.append(f"\n**T2 (C1 vs C1s; singleton inclusion), germline:** single-site max |shift| = {t2s:.2f} C1 CI half-widths; coupling max |shift| = {t2c.max():.2f} half-widths ({', '.join(f'{k} {v:.2f}' for k, v in t2c.items())}); "
             f"site Spearman C1-C1s {', '.join(f'{r.table} {r.chain} {r.spearman:.3f}' for r in sp12.itertuples())}; coupling percentile shift (pct_short) {', '.join(f'{k} {y.pct_short[k] - x.pct_short[k]:+.1f}' for k in y.index)}.\n")
    # T3
    w = SS[(SS.scope == "germline") & (SS.estimator == "clone_pooled")]
    env = w[w.calldef.isin(LADDER)].groupby(["chain", "metric", "quantity"]).value.agg(["min", "max"])
    wv = w[w.calldef == "W"].set_index(["chain", "metric", "quantity"]).value
    ee = env.reindex(wv.index)
    inside = ((wv >= ee["min"]) & (wv <= ee["max"])).mean() if len(wv) else np.nan
    nearest = {}
    for k in wv.index:
        dd = w[(w.chain == k[0]) & (w.metric == k[1]) & (w.quantity == k[2]) & w.calldef.isin(["C1", "C2", "C3", "C4"])].set_index("calldef").value
        nearest[dd.sub(wv[k]).abs().idxmin()] = nearest.get(dd.sub(wv[k]).abs().idxmin(), 0) + 1
    wc = Fm[(Fm.scope == "germline") & Fm.focal]
    wr = wc[wc.calldef == "W"].set_index("pair").mh_log_or
    envc = wc[wc.calldef.isin(LADDER)].groupby("pair").mh_log_or.agg(["min", "max"])
    o.append(f"\n**T3 (W vs the C ladder), germline:** single-site W clone_pooled inside the C1-C4 range for {inside:.0%} of quantities; nearest C-definition counts {nearest}; "
             f"coupling W vs C1-C4 range: " + "; ".join(f"{k} W {wr[k]:.3f} in [{envc.loc[k, 'min']:.3f}, {envc.loc[k, 'max']:.3f}]" for k in wr.index if k in envc.index) + "\n")
    # T4
    o.append("\n**T4 (cold-pair excess, C3 diagnostic) per definition:** " + "; ".join(f"{r.calldef} {r.chain} {r.scope} {r.C3_cold_minus_hot_E100:+.3f}{'*' if r.C3_flag else ''}" for r in LS.sort_values(["scope", "chain", "calldef"]).itertuples()) + "\n")
    # T5
    p5 = SS[(SS.estimator == "glmm_marginal") & (SS.calldef != "W")].groupby(["calldef", "scope"]).ci_width_ratio_vs_C0.agg(["median", "max"]).reset_index()
    c5w = Fm[Fm.focal].groupby(["calldef", "scope"]).ci_width_ratio_vs_C0.agg(["median", "max"]).reset_index()
    o.append("\n**T5 (power: CI width / C0 CI width):**\n\nSingle-site (glmm_marginal):\n\n" + md(p5.rename(columns={"median": "median_ratio", "max": "max_ratio"})) + "\nCoupling (focal pairs):\n\n" + md(c5w.rename(columns={"median": "median_ratio", "max": "max_ratio"})))
    # ------------------------------------------------------------------ (e)
    o.append("\n## (e) Decision requested\n")
    o.append("One call definition for ALL panels (coupling, enrichment, specific, CRP, residue usage, I51Y). "
             + ("The W trigger fires, so **W is the candidate primary**; compare its T2-T5 values above." if fire else
                "The W trigger does not fire. Present **C1** (closest to current) versus **C2** (simplest rule that keeps subclonal mutations) side by side using the T2-T5 values above (C1s and the study-level singleton rule are in T2).")
             + "\n\nAlso for decision: (i) which studies' singletons enter C1s (`study_error_class.tsv`; the fixed rule admits Jaffe_2022 only); (ii) the singleton co-carriage interpretation in C1s (SUMMARY_32 section 2).\n")
    (WORK / "G2_DECISION_MEMO.md").write_text("\n".join(o))
    print("written G2_DECISION_MEMO.md", len("\n".join(o)))


if __name__ == "__main__":
    main()
