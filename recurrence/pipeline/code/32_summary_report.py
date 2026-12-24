"""
32_summary_report.py -- writes result/full_depth/spec32/SUMMARY_32.md (composition, checks, amendments, study classes, per-study retention, lost donors).  Any env with pandas / pyarrow.
Run after 32_call_definitions.py derive / check / summary / studies.
"""
import sys
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg

OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SP = OUT / "spec32"
WORK = QCD
DEFS = ["C0", "C1", "C1s", "C2", "C3", "C4"]


def md(df, floatfmt=3):
    d = df.copy()
    for c in d.columns:
        if d[c].dtype.kind == "f":
            d[c] = d[c].map(lambda x: "" if pd.isna(x) else (f"{x:,.0f}" if abs(x) >= 1000 else f"{x:.{floatfmt}f}"))
    h = "| " + " | ".join(map(str, d.columns)) + " |\n|" + "---|" * len(d.columns) + "\n"
    return h + "\n".join("| " + " | ".join(str(v) for v in r) + " |" for r in d.itertuples(index=False)) + "\n"


def main():
    S = pd.read_csv(SP / "calldef_summary.tsv", sep="\t")
    ST = pd.read_csv(SP / "study_error_class.tsv", sep="\t")
    out = ["# SUMMARY_32: clone mutation-call definitions (C0, C1, C1s, C2, C3, C4, W)\n",
           "Built by `code/32_call_definitions.py` (build, derive, studies, summary, check) from `result/full_depth/oas_seqs_{HC,LC}/` (no raw OAS re-walk). Definitions, amendments and checks follow SPEC_32 sections 2-4b. Nothing existing was edited.\n"]
    out.append("## 1. Checks\n")
    out.append("| check | result |\n|---|---|\n"
               "| S1 C0 == existing `oas_clones_{chain}.parquet` (primary), all compared columns, exact, **after the reorder** | PASS: HC 3,175,280 clones, LC 1,728,968 clones |\n"
               "| S3 weights sum to 1 in every clone | PASS: max abs deviation 1.1e-16 |\n"
               "| S3(b) W with majority tokens and weight 1 per clone == C1 clone_pooled focal estimates | PASS: max abs diff 4.9e-14 (38 rows) |\n"
               "| S4 runtime | PASS: full build 122 s (HC) + 148 s (LC), derive + reorder about 100 s + 65 s |\n"
               "| S2 (SPEC_32 4b criterion): clone_pooled and GLMM vs the stored `strict` rows | PASS: clone_pooled 8.9e-16, glmm_marginal 4.4e-16, glmm_conditional 4.4e-16 (266 rows) |\n"
               "| S2: donor_balanced and two_stage_dl on matched donor sets (existing strict path restricted to n >= 2 vs C1) | PASS: 0.0 (both) |\n"
               "| S2b donor-level (n, O, E) sums, strict n >= 2 vs C1 table | PASS: max abs diff 0.0 over 28 metrics |\n"
               "| B0 C0 wrapper vs existing all-site positional / specific tables (germline + family) | PASS: every column <= 1e-9 (counts 0.0; E and clone_pooled <= 1e-10) |\n"
               "| SPEC_30 C1 deciles + C0 calls reproduce `landscape_mh_{HC,LC}_germline.tsv` | PASS: max abs diff 0.0 (existing table and spec32 C0, HC and LC; the stored TSV is read with `float_precision=\"round_trip\"`) |\n")
    out.append("**Definitional, not a failure (record for the G2 memo).** The stored `evidence = strict` rows are a hybrid: the old path kept unmutated singletons in the donor clone counts and the donor set. "
               "Against those stored rows donor_balanced differs by up to 0.32 and two_stage_dl by up to 0.031 (singleton-only donors enter with theta = 0; n_d includes singletons); "
               "the two estimators are not comparable with C1 against the stored rows and are checked on matched donor sets instead. The variational-Bayes GLMM columns (`glmm_*_vb`, comparison only) are order-sensitive at 3e-2 and are not part of any criterion.\n")
    out.append("## 2. Amendments applied after G1\n")
    out.append("- **Row order.** All derived tables (C0-C4, C1s, W) are in the clone_id order of the existing `oas_clones_{chain}.parquet`; subsets keep the relative order. This removed the GLMM residual of the first attempt (up to 5.8e-4 in B0, 2e-6 in S2).\n"
               "- **C1s** = C1 plus every singleton with max_redundancy >= 2 (mutated or not) plus every singleton of a confirmed single-cell / UMI study (section 4); the extra singletons' tokens are called and tiered `supported`.\n"
               "- **Discordant clones** (called at both i and j, not co-carried by >= 2 sequences) are removed from the pair's table (N, n_i, n_j, all cells, E_indep). Their count is a column (`n_discordant`) of every landscape and focal table. The union rule (counted as doubles) is run as a bracketing sensitivity (`mh_log_or_union`, `pct_short_union`). "
               "One interpretation to confirm: a singleton clone (C1s) carries its tokens on one sequence by construction, so it counts as co-carried (the >= 2 sequences rule would otherwise drop every singleton from every pair).\n"
               "- **Masks and the allele screen are applied per called token.** Token-level flags (`masked`, `screened`) are computed per (allele, position, residue, donor) in `clone_token_support`. At a position with several called tokens (C2-C4), `{p}_cons_mut_aa` is the non-bad token with the largest n_with (alphabetical on ties); a clone whose called tokens at p are all bad keeps a bad token there and is ineligible at p, exactly like a single masked call. `{p}_has_target` counts non-bad target tokens only. The landscape (`token_events`) and the all-site wrapper (`patch_multidest`) evaluate masks per token as well. C0, C1, C1s have at most one called residue per position, so nothing changes for them (S1, S2, B0 unchanged).\n"
               "- **L cap** (the 99th percentile of the full clone load L within chain x scope, applied to L_bg) is computed per definition (weighted for W) inside each `Scope`; recorded per row as `L_cap` (HC germline: C0 18, C1 17).\n"
               "- **W donor_balanced weight** and the **D3 rank set reuse** (E_indep from the primary strata for all strata variants) are implemented as written (accepted).\n")
    out.append("## 3. Composition per definition (OAS; clones or distinct sequences, donors, studies; `calldef_summary.tsv`)\n")
    t = S[S.scope.isin(["germline", "family"])][["calldef", "chain", "scope", "clones", "donors", "studies", "L_median", "L_mean", "share_size_1", "share_size_2", "share_size_3-4", "share_size_5-9", "share_size_10+"]].copy()
    t["calldef"] = pd.Categorical(t.calldef, DEFS + ["W"])
    out.append("(For W the `clones` column counts distinct clones with n >= 2; L is per sequence and the size shares are weight shares.)\n\n" + md(t.sort_values(["chain", "scope", "calldef"])))
    ev = [c for c in S.columns if c.startswith("events_pos_") or c.startswith("multidest_") or c.startswith("tie_")]
    out.append("\n### Events at the focal positions (callable, positional) and multi-destination counts\n")
    t2 = S[S.scope == "germline"][["calldef", "chain"] + [c for c in ev if S[c].notna().any()]].copy()
    out.append(md(t2))
    out.append("\n## 4. Study-level error class (SPEC_32 4b)\n")
    out.append("Library chemistry from the papers' Methods (OAS metadata has no UMI / single-cell field), then the empirical check R = (singleton-token cold/hot ratio) / (multi-sequence strict-token cold/hot ratio), cold = coldest and hot = hottest S5F mutability quartile of the clone's allele within the load window. "
               "**Rule fixed before the numbers were seen:** a study's singletons enter C1s if its methods class is single-cell or bulk-with-UMI **and** R < 1.10 (assessable: >= 2,000 singleton tokens). The threshold was not adjusted afterwards.\n\n")
    cols = ["study", "methods_class", "chains", "n_clones", "n_donors", "share_singleton_clones", "share_singleton_red2", "n_singleton_tokens", "R_cold_hot_singleton_over_strict", "R_ci_low", "R_ci_high",
            "R_cold_hot_singleton_red1_over_strict", "assessable", "empirical_ok", "c1s_singletons_included"]
    out.append(md(ST[cols]))
    out.append("\nMethods evidence (`study_error_class.tsv`, column `methods_evidence`):\n")
    for r in ST.itertuples():
        out.append(f"- **{r.study}**: {r.methods_class}. {r.methods_evidence}")
    out.append("\n**Reading the result.** Only Jaffe_2022 (single-cell, R = 1.09) passes both tests, so C1s adds only its singletons. Kim_2020 and Galson_2020 are UMI studies by their Methods yet show a cold-site excess of singleton tokens (R 1.38, 1.58), "
               "Mor_2021 is single-cell but R = 1.15 [1.03, 1.26] on 7,737 singleton tokens, and Nielsen_2020 (no UMIs) has R = 1.16, lower than the UMI studies. The metric also reflects real differences between singleton and expanded-clone mutations "
               "(private late mutations versus trunk mutations), so it does not isolate sequencing error; it is reported as specified. Which studies enter C1s is Cole's decision at G2 (`c1s_singletons_included` in `study_error_class.tsv`). Bernardes_2020 and Woodruff_2020 mix single-cell and bulk runs in one OAS study label, are unresolved from the metadata, and are not included. Kuri-Cervantes_2020 and Schultheiss_2020 are not in the analysis (no switched heavy files).\n")
    # per-study retention
    out.append("## 5. Per-study retention (primary clones, all V genes)\n")
    rows = []
    for chain in ("HC", "LC"):
        c = {d: pq.read_table(SP / f"oas_clones_{chain}_{d}.parquet", columns=["study", "donor_id"]).to_pandas() for d in DEFS}
        for st in sorted(c["C0"].study.unique()):
            r = {"chain": chain, "study": st}
            for d in DEFS:
                x = c[d][c[d].study == st]
                r[f"{d}_clones"] = len(x)
                r[f"{d}_donors"] = x.donor_id.nunique()
            rows.append(r)
    R = pd.DataFrame(rows)
    out.append(md(R[["chain", "study"] + [f"{d}_{k}" for d in ("C0", "C1", "C1s") for k in ("clones", "donors")] + ["C1_clones"] if False else ["chain", "study", "C0_clones", "C0_donors", "C1_clones", "C1_donors", "C1s_clones", "C1s_donors"]]))
    out.append("\nRetention C1 / C0 by study (clones): " + "; ".join(f"{r.chain} {r.study} {r.C1_clones / r.C0_clones:.2f}" for r in R.itertuples()) + "\n")
    # lost LC study / donors germline
    out.append("## 6. Studies and donors lost under n >= 2 (germline scope)\n")
    lost = []
    for chain, g in (("LC", "IGKV3-20"), ("HC", "IGHV3-33")):
        c0 = pq.read_table(SP / f"oas_clones_{chain}_C0.parquet", columns=["study", "donor_id", "v_gene"]).to_pandas()
        c1 = pq.read_table(SP / f"oas_clones_{chain}_C1.parquet", columns=["study", "donor_id", "v_gene"]).to_pandas()
        c1s = pq.read_table(SP / f"oas_clones_{chain}_C1s.parquet", columns=["study", "donor_id", "v_gene"]).to_pandas()
        c0, c1, c1s = c0[c0.v_gene == g], c1[c1.v_gene == g], c1s[c1s.v_gene == g]
        for dn in sorted(set(c0.donor_id) - set(c1.donor_id)):
            lost.append(dict(chain=chain, study=c0[c0.donor_id == dn].study.iloc[0], donor=dn, clones_C0=int((c0.donor_id == dn).sum()), in_C1s=bool(dn in set(c1s.donor_id))))
    out.append(md(pd.DataFrame(lost)) if lost else "none\n")
    out.append("\nLC germline loses 5 donors and 1 study under n >= 2: Bernardes_2020 entirely (2 donors, 2 singleton clones) and one donor of Galson_2020 and two of Kim_2020 (all singletons). Bernardes_2020 is classed mixed / unresolved (10x single-cell BCR and bulk amplicon runs share one OAS label), so its singletons are NOT added to C1s; the Galson and Kim donors return in C1s only if redundancy >= 2 (see `in_C1s`).\n")
    out.append("## 7. Output files\n`result/full_depth/spec32/`: `clone_base_*`, `clone_token_support_*`, `seq_tokens_*`, `clone_focal_codons_*`, `oas_clones_{chain}_{C0,C1,C1s,C2,C3,C4}.parquet` (existing schema + `size_class`, `{p}_n_dest`, `{p}_tie`, `{p}_has_target`), `oas_seqs_weighted_{chain}.parquet`, `calldef_summary.tsv`, `study_error_class.tsv`, `study_error_counts_by_donor.tsv`.\n")
    (SP / "SUMMARY_32.md").write_text("\n".join(out) if isinstance(out[0], str) else "")
    print("written", SP / "SUMMARY_32.md")


if __name__ == "__main__":
    main()
