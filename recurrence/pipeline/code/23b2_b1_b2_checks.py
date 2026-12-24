"""
23b2_b1_b2_checks.py -- SPEC_23 checks B1 / B2, the position gate, and the read-filter cost report.

Read filters (Cole 2026-11-12): PRIMARY keeps a read only if win_covered == 1 (it covers the full load
window: window start through the end of FR3, IMGT coordinates per allele) AND v_indel == 0 (no V-region
alignment indel). Adopted for load correctness (partial reads undercount n_mutations and bias the S5F
thinning) and calling integrity, NOT to match ANARCI: B1's premise (ANARCI = truth) fails for partial
reads, which ANARCI mis-numbers.
  * B1 per study: agreement of the translated read aa with OAS ANARCI_numbering aa, before and after filters.
  * Position gate: at the 7 analysis positions after the filters AND the position-specific loop rule,
    disagreement must be < 0.5% at EVERY position, else STOP.
  * Cost: per study x chain, fraction of reads lost to the coverage rule vs to the old '>=10 upstream
    residues' rule (per analysis position), and to the indel rule; V-indel rate per study with outlier flag.
  * B2: per-gene kept counts vs the OAS census (oas_census.py; counts hard-coded below).
Outputs: qc/full_depth/b1_summary.tsv, b1_analysis_positions.tsv, b1_by_{position,region,flags}.tsv,
         read_filter_cost_oas.tsv, v_indel_rate_by_study.tsv, b2_census.tsv
Run: germline_reversion env.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg

QCD, OUT = cfg.FULL_DEPTH_QC, cfg.FULL_DEPTH_RESULT
AN = {"HC": {"36": "H1", "56": "H2", "63": "H2", "66": "H2", "96": None},
      "LC": {"29": "L1", "38": "L1"}}


def study_sample(B, n):
    rng = np.random.default_rng(cfg.RANDOM_SEED)
    keep = []
    for (study, chain), g in B.groupby(["study", "chain"]):
        rows = g[["file", "row_idx"]].drop_duplicates()
        if len(rows) > n:
            rows = rows.iloc[rng.choice(len(rows), n, replace=False)]
        keep.append(g.merge(rows, on=["file", "row_idx"]))
    return pd.concat(keep, ignore_index=True)


def summarize(B, label):
    S = B.groupby(["study", "chain"]).agg(n_reads=("row_idx", lambda x: len(set(zip(B.loc[x.index, "file"], x)))),
                                          n_compared=("mismatch", "size"), n_mismatch=("mismatch", "sum")).reset_index()
    S["agreement"] = 1 - S.n_mismatch / S.n_compared
    S["B1_pass"] = S.agreement >= cfg.B1_MIN_MATCH
    S["filters"] = label
    return S


def main():
    B0 = pd.read_parquet(QCD / "b1_raw_comparisons.parquet")
    B0["own_loop_indel"] = np.where(B0.chain == "HC", (B0.indel_H1 == 1) | (B0.indel_H2 == 1), B0.indel_L1 == 1)
    B0["pos_int"] = B0.label.str.extract(r"(\d+)")[0].astype(int)
    keep = (B0.win_covered == 1) & (B0.v_indel == 0)
    BF = B0[keep]
    print(f"B1 reservoir: {B0[['study','file','row_idx']].drop_duplicates().shape[0]:,} sampled reads; "
          f"{BF[['study','file','row_idx']].drop_duplicates().shape[0]:,} pass the read filters "
          f"({keep.mean():.3f} of comparisons)")
    S0 = summarize(study_sample(B0, cfg.B1_SAMPLE_PER_STUDY), "none")
    S1 = summarize(study_sample(BF, cfg.B1_SAMPLE_PER_STUDY), "coverage+no_V_indel")
    S = pd.concat([S0, S1])
    S.to_csv(QCD / "b1_summary.tsv", sep="\t", index=False)
    print("\nCHECK B1 per study x chain (agreement with ANARCI; the 'filters' column says which reads):")
    print(S.pivot_table(index=["study", "chain"], columns="filters", values=["agreement", "n_compared"]).round(5).to_string())
    for lab, X in (("none", S0), ("coverage+no_V_indel", S1)):
        print(f"  [{lab}] studies passing B1 (>= {cfg.B1_MIN_MATCH}): {int(X.B1_pass.sum())}/{len(X)}; "
              f"pooled agreement {1 - X.n_mismatch.sum() / X.n_compared.sum():.5f}")

    Bs = study_sample(BF, cfg.B1_SAMPLE_PER_STUDY)
    bp = Bs.groupby(["chain", "label"]).mismatch.agg(["size", "sum", "mean"]).reset_index().rename(
        columns={"size": "n", "sum": "n_mismatch", "mean": "rate"})
    bp["pos_int"] = bp.label.str.extract(r"(\d+)")[0].astype(int)
    bp.sort_values(["chain", "pos_int"]).to_csv(QCD / "b1_by_position.tsv", sep="\t", index=False)
    Bs.groupby(["chain", "region"]).mismatch.agg(["size", "sum", "mean"]).reset_index().to_csv(
        QCD / "b1_by_region.tsv", sep="\t", index=False)
    Bs.groupby(["chain", "own_loop_indel"]).mismatch.agg(["size", "sum", "mean"]).reset_index().to_csv(
        QCD / "b1_by_flags.tsv", sep="\t", index=False)
    print("\nafter-filter disagreement by region:")
    print(Bs.groupby(["chain", "region"]).mismatch.agg(["size", "sum", "mean"]).round(5).to_string())
    print("\nafter-filter top disagreeing positions:")
    print(bp.sort_values("rate", ascending=False).head(8).round(5).to_string(index=False))

    # ------------- position gate (all kept comparisons, not just the per-study sample) -------------
    rows = []
    for ck, d in AN.items():
        for ip, loop in d.items():
            sub = BF[(BF.chain == ck) & (BF.label == ip)]
            if loop:
                sub = sub[sub[f"indel_{loop}"] != 1]
            before = B0[(B0.chain == ck) & (B0.label == ip)]
            rows.append({"chain": ck, "imgt_pos": ip, "loop": loop, "n_unfiltered": len(before),
                         "rate_unfiltered": before.mismatch.mean(), "n_filtered": len(sub),
                         "mismatch_filtered": int(sub.mismatch.sum()), "rate_filtered": sub.mismatch.mean()})
    G = pd.DataFrame(rows)
    G.to_csv(QCD / "b1_analysis_positions.tsv", sep="\t", index=False)
    print("\nPOSITION GATE (7 analysis positions; filters + loop rule):")
    print(G.round(5).to_string(index=False))
    worst = G.rate_filtered.max()
    pooled = G.mismatch_filtered.sum() / G.n_filtered.sum()
    ok = worst < 0.005
    print(f"pooled {pooled:.5f}; worst single position {worst:.5f} -> GATE {'PASS' if ok else 'FAIL'} (< 0.5% at every position)")
    per = BF[BF.apply(lambda r: r.label in AN[r.chain], axis=1)].groupby(["study", "chain"]).mismatch.agg(["size", "sum", "mean"])
    print("\nper-study disagreement at the 7 positions after filters (info):")
    print(per.round(5).to_string())

    # ------------- cost report: per study x chain, from the full parquet -------------
    rows = []
    vi_rows = []
    for ck in ("HC", "LC"):
        for f in sorted((OUT / f"oas_seqs_{ck}").glob("*.parquet")):
            t = pq.read_table(f, columns=["first_pos", "win_covered", "v_indel", "n_mutations"]).to_pandas()
            n = len(t)
            r = {"study": f.stem, "chain": ck, "n_reads": n,
                 "lost_coverage_rule": 1 - t.win_covered.mean(),
                 "lost_v_indel": t.v_indel.mean(),
                 "lost_either": 1 - ((t.win_covered == 1) & (t.v_indel == 0)).mean()}
            for ip in AN[ck]:
                r[f"lost_10res_rule_pos{ip}"] = float((t.first_pos > int(ip) - 10).mean())
            r["mean_n_mut_all"] = t.n_mutations.mean()
            kept = t[(t.win_covered == 1) & (t.v_indel == 0)]
            r["mean_n_mut_kept"] = kept.n_mutations.mean()
            rows.append(r)
            vi_rows.append({"study": f.stem, "chain": ck, "n_reads": n, "v_indel_rate": t.v_indel.mean()})
    C = pd.DataFrame(rows)
    C.to_csv(QCD / "read_filter_cost_oas.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print("\nREAD-FILTER COST (fraction of reads lost), coverage rule vs the 10-residue rule at each position:")
    print(C.round(4).to_string(index=False))
    V = pd.DataFrame(vi_rows)
    for ck in ("HC", "LC"):
        m = V[V.chain == ck].v_indel_rate
        med = m.median()
        V.loc[V.chain == ck, "flag_outlier"] = V[V.chain == ck].v_indel_rate > max(3 * med, med + 0.02)
    V.to_csv(QCD / "v_indel_rate_by_study.tsv", sep="\t", index=False)
    print("\nV-region indel rate per study (flag = > max(3 x median, median + 2 pp), likely sequencing-error source):")
    print(V.round(4).to_string(index=False))

    # ------------- B2 -------------
    census = {("HC", "IGHV3-"): 10730581, ("HC", "IGHV3-33"): 721121, ("LC", "IGKV3-"): 4215903, ("LC", "IGKV3-20"): 1936972}
    rows = []
    for ck in ("HC", "LC"):
        cnt = {}
        for f in sorted((OUT / f"oas_seqs_{ck}").glob("*.parquet")):
            t = pq.read_table(f, columns=["v_gene"]).to_pandas()
            for pre in (("IGHV3-", "IGHV3-33") if ck == "HC" else ("IGKV3-", "IGKV3-20")):
                cnt[pre] = cnt.get(pre, 0) + int(t.v_gene.str.startswith(pre).sum() if pre.endswith("-") else (t.v_gene == pre).sum())
        for pre, n in cnt.items():
            rows.append({"chain": ck, "tier": pre, "census": census[(ck, pre)], "full_depth_kept": n,
                         "ratio": n / census[(ck, pre)]})
    B2 = pd.DataFrame(rows)
    B2.to_csv(QCD / "b2_census.tsv", sep="\t", index=False)
    print("\nCHECK B2:"); print(B2.round(4).to_string(index=False))
    if not ok:
        sys.exit(2)


if __name__ == "__main__":
    main()
