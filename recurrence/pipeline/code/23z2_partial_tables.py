"""23z2_partial_tables.py -- partial-read sensitivity tables (Cole 2026-11-12, item 5) and refreshed headline tables."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
pd.set_option("display.width", 250, "display.max_columns", 30)


def main():
    D = pd.read_parquet(OUT / "donor_stats.parquet")
    D = D[(D.dataset == "oas") & (D.evidence == "all") & D.config.isin(["main", "partial"])]
    D["study"] = D.donor.str.split(":").str[0]
    # donors with at least one eligible clone at the focal metric, per study x chain x scope
    foc = {"HC": "HC51", "LC": "LC28"}
    rows = []
    for (chain, scope, cfgn), g in D[D.metric.isin(foc.values())].groupby(["chain", "scope", "config"]):
        g = g[g.metric == foc[chain]]
        for st, h in g.groupby("study"):
            rows.append({"chain": chain, "scope": scope, "config": cfgn, "study": st, "n_donors": h.donor.nunique(),
                         "n_clones_eligible": int(h.n.sum())})
    T = pd.DataFrame(rows).pivot_table(index=["chain", "scope", "study"], columns="config", values=["n_donors", "n_clones_eligible"], aggfunc="first").fillna(0).astype(int)
    T.columns = [f"{a}_{b}" for a, b in T.columns]
    T["donors_recovered"] = T["n_donors_partial"] - T["n_donors_main"]
    T.to_csv(QCD / "partial_read_donors_recovered.tsv", sep="\t")
    print("DONORS WITH >=1 ELIGIBLE CLONE (HC51 / LC28 metric), main vs partial-read variant:")
    print(T.to_string())
    tot = T.groupby(["chain", "scope"])[["n_donors_main", "n_donors_partial", "n_clones_eligible_main", "n_clones_eligible_partial"]].sum()
    print("\ntotals:"); print(tot.to_string())

    E = pd.read_csv(OUT / "estimates.tsv", sep="\t", dtype={"kabat_name": str}, keep_default_na=False)
    for c in ("estimate", "ci_low", "ci_high"):
        E[c] = pd.to_numeric(E[c], errors="coerce")
    E = E[(E.dataset == "oas") & (E.evidence == "all") & E.config.isin(["main", "partial"]) &
          E.metric.isin(["positional", "specific"]) & E.estimator.isin(["clone_pooled", "donor_balanced", "glmm_marginal"]) &
          E.kabat_name.isin(["51", "55", "58", "28", "32"]) & ~E.pos_or_pair.isin(["I51Y"])]
    pv = E.pivot_table(index=["chain", "metric", "pos_or_pair", "scope", "estimator"], columns="config", values="estimate", aggfunc="first")
    pv["partial/main"] = pv["partial"] / pv["main"]
    pv.to_csv(QCD / "partial_read_estimates.tsv", sep="\t")
    print("\nFOCAL ESTIMATES, partial-read variant vs main (OAS):")
    print(pv.round(3).to_string())
    print("\nmedian |partial/main - 1| by scope:", (pv["partial/main"] - 1).abs().groupby(level="scope").median().round(3).to_dict())


if __name__ == "__main__":
    main()
