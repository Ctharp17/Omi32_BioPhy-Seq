"""23z_summary_tables.py -- headline tables for SUMMARY_23 (reads outputs only)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
AMAP, TARGET = common.AMAP, common.TARGET
pd.set_option("display.width", 250, "display.max_columns", 30)


def fmt(r):
    return f"{r.estimate:.2f} [{r.ci_low:.2f}, {r.ci_high:.2f}]"


def main():
    E = pd.read_csv(OUT / "estimates.tsv", sep="\t", dtype={"kabat_name": str}, keep_default_na=False)
    for c in ("estimate", "ci_low", "ci_high"):
        E[c] = pd.to_numeric(E[c], errors="coerce")
    # ---- 1. focal estimates by estimator (OAS, main, evidence all) ----
    f = E[(E.dataset == "oas") & (E.config == "main") & (E.evidence == "all") & E.metric.isin(["positional", "specific"])
         ]
    f = f[f.kabat_name.isin(["51", "55", "58", "28", "32", "I51Y", "S55G", "Y58F", "V28I", "Y32F"]) |
          f.pos_or_pair.isin(["I51Y", "S55G", "Y58F", "V28I", "Y32F"])]
    f = f.assign(txt=[fmt(r) for r in f.itertuples()])
    T1 = f.pivot_table(index=["chain", "metric", "pos_or_pair", "scope"], columns="estimator", values="txt", aggfunc="first")
    T1.to_csv(QCD / "headline_focal_by_estimator.tsv", sep="\t")
    print("HEADLINE 1: OAS focal single-mutation estimates [95% CI] by estimator (main, evidence=all)")
    print(T1.to_string())

    # ---- 2. I51Y by tier x scope ----
    rows = []
    for chain in ("HC",):
        t = pq.read_table(OUT / "oas_clones_HC.parquet", columns=["variant", "v_gene", "donor_id", "HC51_cons_mut_aa", "HC51_tier",
                                                                   "HC51_germ_aa", "n_distinct_seqs"]).to_pandas()
        t = t[t.variant == "primary"]
        mem = common.scope_members(t, "HC")
        for sc, m in mem.items():
            s = t[m]
            n = len(s)
            y = s[s.HC51_cons_mut_aa == "Y"]
            for tier in ("strict", "supported", "unsupported"):
                k = int((y.HC51_tier == tier).sum())
                lo = stats.beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
                hi = stats.beta.ppf(0.975, k + 1, n - k)
                rows.append({"scope": sc, "tier": tier, "n_clones": n, "k_I51Y_clones": k, "frequency": k / n,
                             "cp_ci_low": lo, "cp_ci_high": hi, "n_donors": int(y[y.HC51_tier == tier].donor_id.nunique())})
            k = len(y)
            rows.append({"scope": sc, "tier": "all", "n_clones": n, "k_I51Y_clones": k, "frequency": k / n,
                         "cp_ci_low": stats.beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0,
                         "cp_ci_high": stats.beta.ppf(0.975, k + 1, n - k), "n_donors": int(y.donor_id.nunique())})
    T2 = pd.DataFrame(rows)
    T2.to_csv(QCD / "headline_I51Y_by_tier_scope.tsv", sep="\t", index=False)
    print("\nHEADLINE 2: I51Y (consensus Tyr at HC 51, any germline start) clones by evidence tier x scope (OAS primary)")
    print(T2.round(6).to_string(index=False))
    w = pd.read_csv(OUT / "rare_events.tsv", sep="\t")
    print("\n   Wu / Cao I51Y clones:", w[(w.substitution == "I51Y") & w.dataset.isin(["wu", "cao"])].groupby("dataset").size().to_dict() or "none")

    # ---- 3. conditional mask counts per gene x position (OAS) ----
    pm = common.partner_residue_map()
    blk = common.load_blanket_masks()
    rows = []
    for chain in ("HC", "LC"):
        cols = ["variant", "v_gene", "v_allele"] + [f"{chain}{kn}_cons_mut_aa" for kn in AMAP[chain]]
        t = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=cols).to_pandas()
        t = t[t.variant == "primary"]
        for kn, ip in AMAP[chain].items():
            cons = t[f"{chain}{kn}_cons_mut_aa"].fillna("").to_numpy(object)
            al = t.v_allele.to_numpy()
            cm = np.array([c != "" and c in pm.get((chain, a, ip), {}) for c, a in zip(cons, al)])
            bm = np.array([ip in blk.get((chain, a), ()) for a in al])
            d = pd.DataFrame({"gene": t.v_gene.to_numpy(), "cm": cm, "bm": bm})
            g = d.groupby("gene").agg(n_clones=("cm", "size"), n_cond_masked=("cm", "sum"), n_blanket_masked=("bm", "sum")).reset_index()
            g["chain"], g["kabat_pos"], g["imgt_pos"] = chain, kn, ip
            rows.append(g[(g.n_cond_masked > 0) | (g.n_blanket_masked > 0)])
    T3 = pd.concat(rows)
    T3["frac_cond"] = T3.n_cond_masked / T3.n_clones
    T3["frac_blanket"] = T3.n_blanket_masked / T3.n_clones
    T3.to_csv(QCD / "conditional_mask_counts_oas.tsv", sep="\t", index=False)
    print("\nHEADLINE 3: OAS conditional vs blanket masking, summed over genes, by position")
    print(T3.groupby(["chain", "kabat_pos"]).agg(clones_cond_masked=("n_cond_masked", "sum"),
                                                 clones_blanket_masked=("n_blanket_masked", "sum"),
                                                 genes_affected=("gene", "nunique")).to_string())
    print("   germline-scope genes:")
    print(T3[T3.gene.isin(["IGHV3-33", "IGKV3-20"])][["gene", "kabat_pos", "n_clones", "n_cond_masked", "frac_cond", "n_blanket_masked", "frac_blanket"]].round(4).to_string(index=False))
    print("   top genes by conditional mask (HC):")
    print(T3[T3.chain == "HC"].sort_values("n_cond_masked", ascending=False).head(10)[["gene", "kabat_pos", "n_clones", "n_cond_masked", "frac_cond"]].round(4).to_string(index=False))

    # ---- 4. sensitivity: mask modes and indel reads ----
    s = E[(E.dataset == "oas") & (E.evidence == "all") & E.metric.isin(["positional", "specific"]) &
          E.estimator.isin(["clone_pooled", "donor_balanced", "glmm_marginal"]) &
          E.kabat_name.isin(["51", "55", "58", "28", "32"]) & E.metric.eq("positional")]
    pv = s.pivot_table(index=["chain", "pos_or_pair", "scope", "estimator"], columns="config", values="estimate")
    pv["blanket/main"] = pv["blanket"] / pv["main"]
    pv["nomask/main"] = pv["nomask"] / pv["main"]
    pv["indelkeep/main"] = pv["indelkeep"] / pv["main"]
    pv.to_csv(QCD / "sensitivity_mask_modes_positional.tsv", sep="\t")
    print("\nHEADLINE 4: focal POSITIONAL enrichment under the sensitivity configurations (ratio to main)")
    print(pv.round(3).to_string())
    sp = E[(E.dataset == "oas") & (E.evidence == "all") & (E.metric == "specific") & E.estimator.isin(["clone_pooled", "glmm_marginal"]) &
           E.pos_or_pair.isin(["S55G", "Y58F", "V28I", "Y32F"])]
    pv2 = sp.pivot_table(index=["chain", "pos_or_pair", "scope", "estimator"], columns="config", values="estimate")
    pv2["blanket/main"] = pv2["blanket"] / pv2["main"]
    pv2["nomask/main"] = pv2["nomask"] / pv2["main"]
    pv2["indelkeep/main"] = pv2["indelkeep"] / pv2["main"]
    pv2.to_csv(QCD / "sensitivity_mask_modes_specific.tsv", sep="\t")
    print("\n   focal SPECIFIC enrichment (ratio to main):")
    print(pv2.round(3).to_string())

    # ---- 5. strict vs all ----
    st = E[(E.dataset == "oas") & (E.config == "main") & E.metric.isin(["positional", "specific"]) & E.estimator.eq("glmm_marginal") &
           E.pos_or_pair.isin(["HC51", "HC55", "HC58", "LC28", "LC32", "S55G", "Y58F", "V28I", "Y32F", "I51Y"])]
    pv3 = st.pivot_table(index=["chain", "pos_or_pair", "scope"], columns="evidence", values="estimate")
    pv3["strict/all"] = pv3["strict"] / pv3["all"]
    print("\nHEADLINE 5: strict-tier vs all-evidence (glmm_marginal)")
    print(pv3.round(3).to_string())
    pv3.to_csv(QCD / "headline_strict_vs_all.tsv", sep="\t")


if __name__ == "__main__":
    main()
