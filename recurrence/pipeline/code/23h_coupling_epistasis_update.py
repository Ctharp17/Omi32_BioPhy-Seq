"""
23h_coupling_epistasis_update.py -- SPEC_23: numbers only, no panel.  BioPhy-Seq env.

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
Outputs: result/full_depth/coupling_epistasis_v2.tsv, focal_pairs_scope_vs_epistasis.tsv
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
AMAP, PAIRS = S.AMAP, S.PAIRS
PANELS = d22b.EPISTASIS_PANELS
SOURCES = [("s5f_positional", "positional", "coupling_s5f"), ("s5f_specific", "specific", "coupling_s5f"),
           ("loadnull_positional", "positional", "coupling_load_null"), ("loadnull_specific", "specific", "coupling_load_null")]


def pair_table():
    J = pd.read_csv(cfg.RESULT / "omi32_pair_juxtaposition.tsv", sep="\t", dtype={"pos_a": str, "pos_b": str})
    L = pd.read_csv(OUT / "coupling_load_null_v2.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
    L = L[L.is_omi32_pair]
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
                    for p in PANELS:
                        r[f"eps_{p}"] = j.get(f"eps_{p}", np.nan)
                    rows.append(r)
    return pd.DataFrame(rows), J


def main():
    t0 = time.time()
    T, J = pair_table()
    rows = []
    for (scope, wname), g in T.groupby(["scope", "weighting"]):
        for sname, _, _ in SOURCES:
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
                    rows.append({"scope": scope, "weighting": wname, "coupling_source": sname, "phenotype": panel,
                                 "i51y_pairs_excluded": excl, "n_pairs": int(valid.sum()), "r_spearman": r_s,
                                 "r_pearson": r_p, "naive_p_spearman": p_s, "naive_p_pearson": p_p,
                                 "perm_p_position_aware": perm_p})
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "coupling_epistasis_v2.tsv", sep="\t", index=False)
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

    # ---- focal pairs x scopes vs epistatic coefficients ----
    E = pd.read_csv(OUT / "estimates.tsv", sep="\t", dtype={"kabat_name": str})
    E = E[(E.dataset == "oas") & (E.config == "main") & (E.evidence == "all") & (E.metric.isin(["pair_positional", "pair_specific"]))]
    L = pd.read_csv(OUT / "coupling_load_null_v2.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
    rows = []
    for chain, a, b in common.FOCAL_PAIRS:
        j = J[(J.chain == chain) & (((J.pos_a == a) & (J.pos_b == b)) | ((J.pos_a == b) & (J.pos_b == a)))].iloc[0]
        nm_pos = f"{chain}{a}-{b}"
        nm_spec = f"{S.SPEC_NAMES[(chain, a)]}-{S.SPEC_NAMES[(chain, b)]}"
        for scope in ("germline", "family", "broad"):
            for est in ("donor_balanced", "glmm_marginal", "clone_pooled"):
                for mkind, nm in (("pair_positional", nm_pos), ("pair_specific", nm_spec)):
                    e = E[(E.scope == scope) & (E.estimator == est) & (E.metric == mkind) & (E.pos_or_pair == nm)]
                    if e.empty:
                        continue
                    # prefer the model-based / donor-bootstrap CI row (first)
                    e = e.iloc[0]
                    ln = L[(L.chain == chain) & (L.scope == scope) & (L.weighting == "donor_balanced") &
                           (L.kind == ("positional" if mkind == "pair_positional" else "specific")) &
                           (((L.pos_i == AMAP[chain][a]) & (L.pos_j == AMAP[chain][b])) | ((L.pos_i == AMAP[chain][b]) & (L.pos_j == AMAP[chain][a])))]
                    row = {"chain": chain, "pair": nm_pos, "coupling_kind": "positional" if mkind == "pair_positional" else "specific",
                           "scope": scope, "estimator": est, "coupling_logratio": e.estimate, "ci_low": e.ci_low,
                           "ci_high": e.ci_high, "ci_method": e.ci_method, "n_donors": e.n_donors, "n_clones": e.n_clones,
                           "load_null_coupling_donor_balanced": float(ln["coupling_load_null"].iloc[0]) if len(ln) else np.nan}
                    for p in PANELS:
                        for suf in ("", "_ci_low", "_ci_high", "_p"):
                            row[f"eps_{p}{suf}"] = j.get(f"eps_{p}{suf}", np.nan)
                    rows.append(row)
    F = pd.DataFrame(rows)
    F.to_csv(OUT / "focal_pairs_scope_vs_epistasis.tsv", sep="\t", index=False)
    print(f"\nfocal_pairs_scope_vs_epistasis.tsv: {len(F)} rows")
    print(F[(F.estimator == "donor_balanced") & (F.coupling_kind == "positional")][
        ["pair", "scope", "coupling_logratio", "ci_low", "ci_high", "load_null_coupling_donor_balanced", "eps_wuhan", "eps_expression", "eps_psr_halflog"]].round(3).to_string(index=False))
    print(f"\n23h wall {time.time() - t0:.0f}s")


def zlib_hash(*a):
    import zlib
    return zlib.crc32("|".join(map(str, a)).encode()) % 100000


if __name__ == "__main__":
    main()
