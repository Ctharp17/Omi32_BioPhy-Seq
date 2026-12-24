"""
23e3_checks.py -- SPEC_23 checks E1 and E2 (BioPhy-Seq env).

E1: on the k=100 OAS table (the Kabat pipeline's result/standardized_oas.tsv as loaded by 19), the donor-level
    GLMM (this stage's model: O_d ~ Poisson(exp(log E_d + beta + u_d)) on clone-collapsed per-donor sums) must give
    beta and sigma2_donor agreeing with 19's full (donor + clone random effects) fit within 19's reported SE of
    beta, for the focal substitutions S55G / Y58F / V28I / Y32F (germline and family tier, OAS switched,
    confusers not excluded). If not, the gap is reported and 19's numbers stay primary.
E2: at the germline tier the full-depth OAS clone_pooled and glmm_marginal estimates for S55G / Y58F / V28I / Y32F
    must fall within the k300 CIs of result/sensitivity_summary.tsv (analysis k_sensitivity / k300_upward).
    Shifts are printed prominently (they are possible results, not errors).
"""
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

d19 = seqproc._load_module("d19", "19_donor_aware_enrichment.py")
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
FOCAL = [("HC", "55", "S", "G"), ("HC", "58", "Y", "F"), ("LC", "28", "V", "I"), ("LC", "32", "Y", "F")]


def e1():
    pos_lookup, aa_lookup, sub_lookup = d19.load_lookups()
    df = d19.load_datasets()["oas_switched"]["df"]
    ref = pd.read_csv(cfg.RESULT / "enrichment_estimator_comparison.tsv", sep="\t", dtype=str, keep_default_na=False)
    rows = []
    for chain, pos, g_aa, m_aa in FOCAL:
        label = f"{g_aa}{pos}{m_aa}"
        for tier in ("germline", "family"):
            pop = d19.build_substitution_population(df, chain, pos, g_aa, m_aa, tier, False, pos_lookup, aa_lookup,
                                                    sub_lookup, d19.GERMLINE_GENE[chain])
            pop = d19.attach_clustering(pop, True)
            d = pd.DataFrame({"donor": pop["donor"].to_numpy(), "O": (pop["weight"] * pop["y"]).to_numpy(),
                              "E": (pop["weight"] * pop["e_i"]).to_numpy()})
            g = d.groupby("donor").sum().reset_index()
            g = g[g.E > 0]
            fit = d19.fit_glmm(pd.DataFrame({"y": g.O.to_numpy(), "e_i": g.E.to_numpy(), "donor": g.donor.to_numpy(),
                                             "cluster_id": g.donor.to_numpy()}), False, cfg.RANDOM_SEED)
            r19 = ref[(ref.dataset == "oas_switched") & (ref.focal_type == "substitution") & (ref.focal_id == label) &
                      (ref.tier == tier) & (ref.confuser_excluded == "False") & (ref.estimator == "glmm") &
                      (ref.estimand == "conditional")]
            if fit is None or "error" in fit or r19.empty:
                rows.append({"substitution": label, "tier": tier, "note": "no fit / no reference row"})
                continue
            m = re.search(r"beta=([-\d.]+)\+-([\d.]+)", r19.iloc[0]["note"])
            b19, se19 = float(m.group(1)), float(m.group(2))
            v19d, v19c = float(r19.iloc[0]["var_donor"]), float(r19.iloc[0]["var_clone"])
            rows.append({"substitution": label, "tier": tier, "n_donors": len(g),
                         "beta_donor_level": fit["beta"], "se_beta_donor_level": fit["beta_sd"],
                         "sigma2_donor_level": fit["var_clone"], "beta_19": b19, "se_beta_19": se19,
                         "sigma2_donor_19": v19d, "sigma2_clone_19": v19c,
                         "delta_beta": fit["beta"] - b19, "beta_within_19_SE": abs(fit["beta"] - b19) <= se19,
                         "sigma2_donor_gap": fit["var_clone"] - v19d,
                         # 19's beta is conditional on BOTH the donor and the clone effect; the donor-level model
                         # collapses clones, so its beta is conditional on the donor effect only. The like-for-like
                         # comparison marginalises 19's clone effect: beta_19 + sigma2_clone_19 / 2.
                         "beta_19_clone_marginal": b19 + v19c / 2,
                         "delta_beta_vs_clone_marginal": fit["beta"] - (b19 + v19c / 2),
                         "within_19_SE_clone_marginal": abs(fit["beta"] - (b19 + v19c / 2)) <= se19})
    R = pd.DataFrame(rows)
    R.to_csv(QCD / "e1_glmm_check.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(R.round(4).to_string(index=False))
    ok = bool(R["beta_within_19_SE"].fillna(False).all())
    n_cm = int(R["within_19_SE_clone_marginal"].fillna(False).sum())
    print(f"CHECK E1 (as specified: beta vs 19's conditional beta): {'PASS' if ok else 'FAIL'} "
          f"(within 19's SE in {int(R['beta_within_19_SE'].fillna(False).sum())}/{len(R)} cells)")
    print(f"  like-for-like (19's beta marginalised over its clone effect): within 19's SE in {n_cm}/{len(R)} cells; "
          f"median |delta| = {R['delta_beta_vs_clone_marginal'].abs().median():.3f}")
    if not ok:
        print("  -> per spec: gap reported; 19's numbers (result/enrichment_estimator_comparison.tsv) stay primary for the "
              "focal substitutions; E1_gap noted on the matching GLMM rows of estimates.tsv")
        est = pd.read_csv(OUT / "estimates.tsv", sep="\t", dtype={"kabat_name": str}, keep_default_na=False)
        foc = {f"{g}{p}{m}" for _, p, g, m in FOCAL}
        msk = ((est.dataset == "oas") & (est.config == "main") & est.scope.isin(["germline", "family"]) &
               est.pos_or_pair.isin(foc) & est.estimator.str.startswith("glmm") & (est.metric == "specific") &
               ~est.note.astype(str).str.contains("E1_gap"))
        est.loc[msk, "note"] = est.loc[msk, "note"].astype(str) + ";E1_gap_keep_19_primary"
        est.to_csv(OUT / "estimates.tsv", sep="\t", index=False)
        print(f"  tagged {int(msk.sum())} GLMM rows")
    return ok


def e2():
    E = pd.read_csv(OUT / "estimates.tsv", sep="\t", dtype={"kabat_name": str})
    s = pd.read_csv(cfg.RESULT / "sensitivity_summary.tsv", sep="\t")
    k = s[(s.analysis == "k_sensitivity") & (s.condition == "k300_upward") & s.note.str.startswith("germline-tier enrichment")]
    rows = []
    for chain, pos, g_aa, m_aa in FOCAL:
        label = f"{g_aa}{pos}{m_aa}"
        ref = k[k.pair_or_sub == label].iloc[0]
        for est in ("clone_pooled", "glmm_marginal", "donor_balanced"):
            r = E[(E.dataset == "oas") & (E.scope == "germline") & (E.evidence == "all") & (E.config == "main") &
                  (E.estimator == est) & (E.pos_or_pair == label) & (E.ci_method.str.startswith(("donor_bootstrap", "model")))]
            if r.empty:
                continue
            r = r.iloc[0]
            inside = ref.ci_low <= r.estimate <= ref.ci_high
            rows.append({"substitution": label, "estimator": est, "full_depth_estimate": r.estimate,
                         "k300_estimate": ref.estimate, "k300_ci_low": ref.ci_low, "k300_ci_high": ref.ci_high,
                         "inside_k300_CI": bool(inside), "shift_vs_k300": r.estimate / ref.estimate})
    R = pd.DataFrame(rows)
    R.to_csv(QCD / "e2_k300_check.tsv", sep="\t", index=False)
    print(R.round(4).to_string(index=False))
    bad = R[(~R.inside_k300_CI) & R.estimator.isin(["clone_pooled", "glmm_marginal"])]
    print("CHECK E2: " + ("PASS" if bad.empty else f"{len(bad)} of the clone_pooled/glmm_marginal estimates FALL OUTSIDE the k300 CI -- SHIFTS BELOW"))
    if len(bad):
        print("*" * 80)
        print(bad.round(3).to_string(index=False))
        print("*" * 80)


if __name__ == "__main__":
    # The original E1 (naive beta comparison against 19's Kabat pipeline) is superseded by the revised E1 in
    # 23e5_e1_attribution.py (same IMGT k=100 population, three fits). It no longer tags estimates.tsv.
    e2()
