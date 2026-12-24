"""32_interim_summaries.py -- writes the INTERIM sections of result/full_depth/spec30/SUMMARY_30.md and result/full_depth/spec31/SUMMARY_31.md (pre-G2). Any env with pandas."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SP30, SP31, WORK = OUT, OUT, QCD
rd = lambda p: pd.read_csv(p, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
def md(df, fmt=3):
    d = df.copy()
    for c in d.columns:
        if d[c].dtype.kind == "f":
            d[c] = d[c].map(lambda x: "" if pd.isna(x) else (f"{x:,.0f}" if abs(x) >= 1000 else f"{x:.{fmt}f}"))
    return "| " + " | ".join(map(str, d.columns)) + " |\n|" + "---|" * len(d.columns) + "\n" + "\n".join("| " + " | ".join(str(v) for v in r) + " |" for r in d.itertuples(index=False)) + "\n"

F, S, LS = rd(SP30 / "focal30.tsv"), rd(SP30 / "sensitivity30.tsv"), rd(SP30 / "landscape_summary30.tsv")
o = ["# SUMMARY_30 (INTERIM, pre-G2): fair coupling landscape under the candidate call definitions\n",
     "Code `code/30_fair_landscape.py`; tables `result/full_depth/spec30/` (`landscape30_{chain}_{scope}_{calldef}.tsv`, `focal30.tsv`, `sensitivity30.tsv`, `cold_diag30.tsv`, `lowload30.tsv`, `landscape_summary30.tsv`). OAS germline + family, every definition. "
     "Final sections (broad scope, D5 percentile intervals, production-B CIs, D6, D8, silent control, methods wording) follow after G2 for the chosen definition only.\n",
     "## Checks\n",
     "| check | status |\n|---|---|\n| C1 reproduction (deciles, C0, no strata) | PASS, max abs diff 0.0 (HC 2,850 and LC 3,321 pairs; existing table and spec32 C0) |\n"
     "| C2 line = point | PASS: asserted for every focal pair x definition x scope in the run (exact equality) |\n"]
c3 = LS.rename(columns={"C3_flag_gt_0.05": "C3_flag"})
o.append("| C3 cold-pair diagnostic (cold-cold minus hot-hot, E >= 100) | reported, flags: " + (", ".join(f"{r.calldef} {r.chain} {r.scope}" for r in c3[c3.C3_flag].itertuples()) or "none") + " (only the current calls C0 HC family exceed 0.05; nothing tuned) |\n")
# C4
S2 = S[(S.E_min == 20)].copy()
base = S2[S2.variant == "exact"].set_index(["calldef", "chain", "scope", "pair"])
F2 = F.set_index(["calldef", "chain", "scope", "pair"])
S2["shift_hw"] = [(r.mh_log_or - base.loc[(r.calldef, r.chain, r.scope, r.pair), "mh_log_or"]) / ((F2.loc[(r.calldef, r.chain, r.scope, r.pair), "ci_high"] - F2.loc[(r.calldef, r.chain, r.scope, r.pair), "ci_low"]) / 2) for r in S2.itertuples()]
c4 = S2[S2.focal & (S2.variant != "exact")].groupby(["variant"]).shift_hw.apply(lambda x: x.abs().max()).reset_index()
o.append("| C4 strata sensitivity | Spearman across rank-set pairs and max focal shift / CI half-width below |\n")
o.append("| C5 change vs current | " + str(int((F[F.focal].merge(rd(OUT / 'landscape_mh_omi32_pairs.tsv')[lambda d: d.focal & d.scope.isin(['germline', 'family'])][['chain', 'scope', 'pair', 'mh_log_or', 'ci_low', 'ci_high']].rename(columns={'mh_log_or': 'c', 'ci_low': 'cl', 'ci_high': 'ch'}), on=['chain', 'scope', 'pair']).eval('abs((mh_log_or - c) / ((ch - cl) / 2)) > 1')).sum())) + " focal cells exceed 1 current CI half-width (list in the G2 memo (b)) |\n")
o.append("| C6 power | doubles per focal pair and CI widening in `focal30.tsv` (`n_both`, `ci_*`) and the G2 memo T5 |\n| C7 composition | SUMMARY_32 sections 3, 5, 6 |\n| C8 load heterogeneity | `breslow_day_p`, `mh_log_or_Lbg02`, `mh_log_or_Lbg3`, `share_weight_Lbg02` in `focal30.tsv`; `lowload30.tsv` by distance bin. Breslow-Day = 0 (underflow) for every focal pair under every C-definition; not available for W (weighted counts) |\n")
o.append("\n### C4: Spearman (rank-set pairs) between the primary strata and each variant, and max focal shift / CI half-width\n")
sp = LS[["calldef", "chain", "scope"] + [c for c in LS.columns if c.startswith("spearman_exact_vs_")]]
o.append(md(sp))
o.append("\nMax |focal shift| / CI half-width over the 11 pairs x definitions x scopes, per variant: " + "; ".join(f"{r.variant} {r.shift_hw:.2f}" for r in c4.itertuples()) + "\n")
o.append("\n## Focal values and percentiles per definition: see `focal30.tsv` and the G2 memo (b).\n")
o.append("## Interpretations / deviations to confirm\n- Singleton clones under C1s count as co-carried (one sequence).\n- Discordant clones leave the pair table (all cells, N, E); the union rule is the bracketing sensitivity (`mh_log_or_union`, `pct_short_union`).\n- L cap = 99th percentile of L per definition x chain x scope (recorded as `L_cap`).\n- Rank-set E_indep from the primary strata is reused for every strata variant.\n- Pre-G2 focal CIs: donor bootstrap B = 200 with shared resamples per chain x scope x definition; percentile intervals (D5) and production B after G2.\n- Wu / Cao focal MH are not run pre-G2 (their calls are identical under every definition).\n")
(SP30 / "SUMMARY_30.md").write_text("\n".join(o))

# ---- SUMMARY_31
E = pd.concat([rd(SP31 / f"estimates_calldef_{d}.tsv") for d in ["C0", "C1", "C1s", "C2", "C3", "C4", "W"]])
p = ["# SUMMARY_31 (INTERIM, pre-G2): single-site enrichments under the candidate call definitions\n",
     "Code `code/31_focal_evidence.py`, `code/31_allsite_evidence.py`, `code/31_compare.py`; tables `result/full_depth/spec31/`: `estimates_calldef_{def}.tsv` (focal positional, specific, CRP; B = 200), `all_site_{positional,specific,percentiles}_{def}.tsv`, `error_floor_allsite_{def}.tsv`, `compare_sites_calldef.tsv`; per-quantity comparison tables `qc/full_depth/spec30_31_32/g2_*.tsv`. OAS germline + family; the existing machinery runs unchanged on the derived tables (input path swapped in memory; `evidence = all`).\n",
     "## Checks\n| check | status |\n|---|---|\n"
     "| S2 C1 vs existing `strict` | PASS on the SPEC_32 4b criterion: clone_pooled 8.9e-16, glmm_marginal / conditional 4.4e-16 vs the stored rows; donor_balanced and two_stage_dl 0.0 on matched donor sets. Against the stored rows themselves donor_balanced differs by <= 0.32 and two_stage_dl by <= 0.031 (definitional: the old strict path kept unmutated singletons in donor counts and donor set; stored strict rows are a hybrid, not comparable for these two estimators) |\n"
     "| B0 C0 vs existing all-site tables | PASS, every column <= 1e-9 (germline + family: 260 positional, 2,042 specific rows) |\n"
     "| pooled CRP = 1 | PASS: focal max |1 - CRP| <= 6.2e-14; all-site per-position pooled CRP max deviation <= 7.3e-14 (every C-definition) |\n"
     "| S3(b) W-majority == C1 clone_pooled | PASS, 4.9e-14 |\n"
     "| md5 of pre-existing files | unchanged (`md5_now.txt` vs `md5_before.txt`) |\n"
     "\n## Scope notes\n- Silent / R-S are out of scope (the silent calls come from a raw re-walk with no per-sequence support).\n- W: weighted clone_pooled and donor_balanced with the donor bootstrap, no GLMM, no two_stage_dl; all-site percentiles on donor_balanced; **CRP for W exists at the focal level only** (the all-site CRP would need per-sequence multi-destination estimator code that is not written); percentiles for W are therefore not comparable position-for-position with the GLMM percentiles of C-definitions.\n"
     "- C2-C4 multi-destination positions: masks / screen per called token; specific = any non-bad called target token; CRP excludes ties (counts in `n_multidest_tie_excluded`).\n"
     "- Error floor at every site: SPEC_31 E tables `error_floor_allsite_{def}.tsv`; summary in the G2 memo (c).\n- Before G2 the all-site percentiles are POINT percentiles (overall / within class / within region, IMGT and Kabat); bootstrap intervals, broad mode, I51Y (C) and residue usage (D) follow after G2.\n"
     "\n## Draft methods text per definition (for Cole to edit METHODS after G2)\nSee SUMMARY_32 section 2 for the call rules; for each definition the clone table is `oas_clones_{chain}_{def}.parquet` and every estimator is the existing one (clone_pooled, donor_balanced, GLMM marginal, two-stage DL) with window-normalized S5F expectations, conditional partner masks and the allele screen applied per called token.\n"]
(SP31 / "SUMMARY_31.md").write_text("\n".join(p))
print("written")
