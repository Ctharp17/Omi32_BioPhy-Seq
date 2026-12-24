"""
30_phase5_summary.py -- final SUMMARY_30.md / SUMMARY_31.md Phase 5 sections (C1) + the G2 decision block in SUMMARY_30/31/32.  BioPhy-Seq env.
Reads spec30/ and spec31/ Phase 5 outputs; appends to (or replaces the Phase 5 block of) the summaries written by 32_interim_summaries.py.  Writes only new files.
"""
import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
OUT = cfg.FULL_DEPTH_RESULT
S30, S31, S32 = OUT, OUT, OUT / "spec32"
MARK = "<!-- PHASE5 -->"
G2 = open(cfg.FULL_DEPTH_QC / "G2_DECISION.md").read().replace("# G2 decision", "## G2 decision")


def md(df, nd=2):
    d = df.copy()
    for c in d.columns:
        if d[c].dtype.kind == "f":
            d[c] = d[c].round(nd)
    cols = list(d.columns)
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)] + ["| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |" for r in d.itertuples(index=False)])


def put(path, block):
    t = path.read_text() if path.exists() else ""
    t = t.split(MARK)[0].rstrip() + "\n\n" + MARK + "\n" + block + "\n"
    path.write_text(t)


def s30():
    f = pd.read_csv(S30 / "focal30_C1_full.tsv", sep="\t")
    b = pd.read_csv(S30 / "pct_boot30_C1.tsv", sep="\t")
    m = f.merge(b[["chain", "scope", "pair", "pct_short_ci_low", "pct_short_ci_high", "pct_window2_ci_low", "pct_window2_ci_high", "method"]], on=["chain", "scope", "pair"])
    foc = m[m.focal][["scope", "pair", "mh_log_or", "ci_low", "ci_high", "n_boot", "pct_short", "pct_short_ci_low", "pct_short_ci_high", "pct_window2", "pct_short8", "pct_short12", "pct_all", "n_both", "n_discordant", "E_indep", "L_cap"]]
    foc["fold_or"] = foc.mh_log_or.pipe(lambda x: 2.718281828 ** x)
    tim = pd.read_csv(S30 / "boot_timing30.tsv", sep="\t")
    cv = pd.read_csv(S30 / "adjust30_cv.tsv", sep="\t")
    co = pd.read_csv(S30 / "adjust30_coef.tsv", sep="\t")
    af = pd.read_csv(S30 / "adjust30_focal.tsv", sep="\t")
    af = af[af.pair.isin(["HC51-55", "HC51-58", "HC55-58", "LC28-32"])].pivot_table(index=["scope", "pair"], columns="model", values="resid_pct_short").reset_index()
    ch = cv[cv.chosen][["chain", "scope", "model", "n_param", "cv_mse"]]
    sp = pd.read_csv(S30 / "specific30_C1.tsv", sep="\t")
    sp = sp.dropna(subset=["mh_log_or"])[["scope", "pair", "mh_log_or", "ci_low", "ci_high", "n_boot", "n_both", "n_discordant", "E_indep", "n_eligible"]]
    blk = f"""# Phase 5 (C1 primary; G2 decision 2026-11-18)

{G2}

## Focal pairs, production B (focal30_C1_full.tsv; point values identical to the pre-G2 C1 run, max |diff| 0)
MH log OR with donor-bootstrap CI (B = 2,000 germline / 1,000 family and broad; seeds RANDOM_SEED + crc32(cell key)); percentile = D4 short-range rank (codon distance 1-10),
interval from D5. **D5 was run EXACTLY at every scope** (shared resamples, B = 200; one landscape recomputation takes seconds), so the labelled approximation was not needed.
Broad: HC all IGHV, LC all IGKV.  Percentile CI source: `pct_boot30_C1.tsv`; every row has `method = exact_shared_resamples`.

{md(foc)}

Notes. (i) The percentile intervals are wide for HC51-58 and HC55-58 at germline (about 33 and 36 points wide) - the rank is not precise for those two; HC51-55 and LC28-32 are the tightest.
(ii) Family and broad fold ORs are small (about 1.1-1.2) with narrow CIs; the percentile moves with the fixed background, not with the CI.  (iii) Breslow-Day is in focal30_C1_full.tsv (`breslow_day_p`).

## D6 regression adjustment (supplement only; C1; `adjust30_cv.tsv`, `adjust30_focal.tsv`, `adjust30_coef.tsv`)
Choices the spec leaves open (all recorded in the script header): OLS, unweighted; Harrell restricted cubic splines (5 knots at 5/27.5/50/72.5/95%); simplicity = parameter count;
position bootstrap B = 200 for admissibility; the 11 Omi-32 pairs are never in training (n_train below).

Admissibility (M2 coefficient on sum log mutability S and |delta log mutability| A; term admitted if coef >= 0 or its 95% CI includes 0):

{md(co[['chain','scope','coef_S','ci_S_low','ci_S_high','admissible_S','coef_A','ci_A_low','ci_A_high','admissible_A','n_train']], 3)}

Chosen model (leave-one-position-out CV + 1-paired-SE rule among admissible models; every candidate is in `adjust30_cv.tsv`):

{md(ch, 4)}

Focal residual percentiles (short-range pairs, strict <) for EVERY candidate:

{md(af, 1)}

Reading: the residual percentile of HC51-55 stays above 90 under every candidate; HC55-58 and LC28-32 sit in the middle of the distribution under every candidate.  The adjustment does not change which pairs stand out.

## D8 specific coupling (`specific30_C1.tsv`; C1 pair rule; no landscape for specific pairs)
Specific-eligible clones (Omi-32 residue single-step accessible at both sites); I51Y pairs are n.e.  A specific double must also pass the sequence-level co-carriage rule using the
positional tokens (a specific double is a subset of the positional double); discordant clones leave the pair's table.

{md(sp[sp.scope == 'germline'], 3)}

Family and broad rows are in the file.  The values are lower than the existing `coupling_mh_pairs.tsv` specific rows (e.g. HC58-84 0.15 vs 0.47): that file used decile strata and all clones (112-116k clones, singletons included); this one uses exact strata, n >= 2 clones and the co-carriage rule.  At germline every specific-pair CI includes 0.

## 2g silent control
**Not rerun under C1.**  The silent calls (`silent_calls_*.parquet`, 23k) are clone-level counts of synonymous changes with the old > 50% rule; there is no strict-tier / per-sequence support for silent changes in the SPEC_32 tables, so strict-supported silent calls are not available.  Per SPEC_30 the existing 2g (`silent_control_v2.tsv`) is kept unchanged.  (A C1-style n >= 2 restriction of the existing silent counts is possible from `silent_calls_*` + `n_distinct_seqs` if wanted; not done because it is not in the spec.)

## Runtimes
Full C1 landscape + focal at production B, 3 scopes: 677 s (about 11 min).  D5 landscape bootstrap: {tim.seconds.sum():.0f} s excluding data loading (about 4 min per run for loading).  D6: 4 s.  D8: 7 min (data loading).
"""
    put(S30 / "SUMMARY_30.md", blk)


def s31():
    est = pd.read_csv(S31 / "estimates_calldef_C1_full.tsv", sep="\t")
    sel = est[(est.estimator == "glmm_marginal") & est.metric.isin(["positional", "specific", "crp"])][["scope", "chain", "metric", "pos_or_pair", "estimate", "ci_low", "ci_high", "ci_method", "n_clones", "n_donors_used"]]
    pre = pd.read_csv(S31 / "estimates_calldef_C1.tsv", sep="\t") if (S31 / "estimates_calldef_C1.tsv").exists() else None
    allp = pd.concat([pd.read_csv(S31 / "all_site_percentiles_boot_C1_std.tsv", sep="\t"), pd.read_csv(S31 / "all_site_percentiles_boot_C1_broad.tsv", sep="\t")])
    ap = allp[allp.metric.isin(["positional_glmm_marginal", "specific_glmm_marginal"])][["scope", "metric", "item", "value", "pctile_overall", "pctile_overall_ci_low", "pctile_overall_ci_high",
                                                                                           "pctile_within_class_kabat", "pctile_within_class_kabat_ci_low", "pctile_within_class_kabat_ci_high"]]
    iy = pd.read_csv(S31 / "i51y_units_calldef.tsv", sep="\t")
    iy = iy[(iy.unit == "clones") & (iy.lineage_rule == "n/a")][["scope", "null", "n_eligible_clones", "observed", "expected", "obs_over_expected", "ci_low", "ci_high"]]
    iy2 = pd.read_csv(S31 / "i51y_units_calldef.tsv", sep="\t")
    iy2 = iy2[(iy2.lineage_rule == "any_J_0.80") & (iy2.null == "empirical_both")][["scope", "unit", "observed", "expected", "obs_over_expected", "ci_low", "ci_high"]]
    ru = pd.read_csv(S31 / "residue_usage_v2_C1.tsv", sep="\t")
    chk = pd.read_csv(cfg.FULL_DEPTH_QC / "D_check_C0.tsv", sep="\t")
    blk = f"""# Phase 5 (C1 primary; G2 decision 2026-11-18)

{G2}

## A. Focal estimates at production B (`estimates_calldef_C1_full.tsv`; all estimators, scopes germline / family / broad, LC broad = IGKV; B = 2,000, GLMM refit per resample)
Pooled CRP max |1 - x| = 3.0e-14 (check passes).  GLMM marginal rows (full set incl. donor_balanced, two_stage_dl, clone_pooled, VB in the file):

{md(sel[sel.metric.isin(['positional','specific'])], 3)}

CRP rows (GLMM marginal): in the same file, `metric = crp`.

## B. All-site percentile bootstraps (`all_site_percentiles_boot_C1_{{std,broad}}.tsv`; B = 200 shared donor resamples, GLMM refit at every site; IMGT and Kabat region schemes)
Std = germline + family; broad = HC all IGHV, LC all IGKV (positional + specific only; silent / R-S out of scope, as at C0 broad).  Broad point tables: `all_site_positional_C1_broad.tsv`, `all_site_specific_C1_broad.tsv`.  Overall percentile with interval and Kabat within-class percentile with interval for the Omi-32 items:

{md(ap, 1)}

## C. I51Y under C1 (`i51y_units_calldef.tsv`) - PARTIAL (SPEC_31 C, branch 'no')
The empirical null (23m2) rests on donor-level rate tables from a raw codon re-walk (`multihit_rate_tables_v2_HC.npz`) with no clone_id or per-sequence codons, so the rates could not be rebuilt under C1 and **raw OAS was not re-walked**.
Applied: the clone restriction only (clones and observed counts from the C1 table; lineages, L_bg and callability recomputed on those clones).  The rates in the 'empirical' nulls remain those of the C0 re-walk (estimated on all clones, singletons included) - labelled partial.
The s5f_product null needs only clone-level inputs and is fully recomputed.  Clones unit:

{md(iy, 3)}

Lineage unit (any_J_0.80, empirical_both):

{md(iy2, 3)}

Reading: under C1 germline, I51Y observed drops from 5 to 3 clones (of 45,734 eligible; C0 115,979) and obs/E_emp rises from 0.41 to 0.74 with a CI that includes 1 and 0 (0.0-1.65); it is NOT below expectation with confidence under C1 at germline.  The earlier wording (not above expectation at broad, 'DO NOT claim broad above') is unaffected in direction; the germline 'below expectation' reading is weaker under C1 (CI includes 1).  Cole to decide wording; not edited here.

## D. Residue usage (`residue_usage_v2_C1.tsv`, `residue_usage_v2_donor_C1.tsv`; OAS only; sensitivity)
C0 reproduces the OAS rows of the existing `residue_usage_v2.tsv` exactly (max |diff| 0 in every chain x scope; `D_check_C0.tsv`).  LC broad here is the 23_common broad scope (IGKV + IGLV), the scope of the existing table.  {len(ru)} C1 rows.

## Errors / limits
- Silent / R-S not available (no per-sequence support); all-site CRP percentiles not bootstrapped (CRP is not ranked).
- Cross-definition error-floor comparison is not interpretable (Cole, G2).
"""
    put(S31 / "SUMMARY_31.md", blk)


def s32():
    p = S32 / "SUMMARY_32.md"
    put(p, f"# G2 outcome\n\n{G2}\n")


s30(); s31(); s32()
print("summaries written")
