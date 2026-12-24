"""
33_coupling_epistasis_C1.py -- RUNLIST_33 item 6: coupling vs epistasis (supp_table_coupling_vs_epistasis.tsv, 23h3 / 23s) with the C1 coupling as input (BioPhy-Seq env).
Imports 23h3 (pair_table, PANELS, zlib_hash, d22b.permutation_test; not edited).  Coupling sources replaced for the OAS pairs:
  (a) 'L_bg offset-Ising J (primary)'      <- spec33/coupling_ising_C1.tsv (OAS, positional, multivariate, offset model; item 5)
  (b) 'L_bg-stratified MH log OR [D1]'     <- spec30/focal30_C1_full.tsv mh_log_or (OAS, positional, D1 strata, C1 pair rule; all three scopes)
The epistatic coefficients, the pairs, the weightings, the I51Y-pair exclusion, the permutation scheme (position-aware, cfg.N_PERMUTATIONS) and the seeds
(RANDOM_SEED + zlib_hash(scope, weighting, source column, phenotype, excluded)) are those of 23h3 / 23s.
Usage:  33_coupling_epistasis_C1.py check   C0 inputs (existing tables) through the same loop vs the existing supp table (germline + family rows; broad rows with the IGKV swap of 23s)
        33_coupling_epistasis_C1.py run     C1 -> result/full_depth/spec33/supp_table_coupling_vs_epistasis_C1.tsv
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
H = seqproc._load_module("h3_33", "23h3_coupling_epistasis_J_lbg.py"); sys.modules["h3_33"] = H
OUT, OUT33 = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_RESULT
d22b = H.d22b
LABEL = {"ising_offset_positional": "L_bg offset-Ising J (primary)", "mh_positional": "L_bg-stratified MH log OR"}


def loop(T, cols, labels):
    rows = []
    for (scope, wname), g in T.groupby(["scope", "weighting"]):
        for col in cols:
            for excl in (False, True):
                w = g[~g.touches_51] if excl else g
                for panel in H.PANELS:
                    c = w[col].to_numpy(float); e = w[f"eps_{panel}"].to_numpy(float); chain_arr = w["chain"].to_numpy()
                    valid = ~(np.isnan(c) | np.isnan(e))
                    if valid.sum() < 4:
                        continue
                    r_s, p_s = stats.spearmanr(c[valid], e[valid])
                    rng = np.random.default_rng(cfg.RANDOM_SEED + H.zlib_hash(scope, wname, col, panel, excl))
                    _, perm_p, n = d22b.permutation_test(c, e, chain_arr, cfg.N_PERMUTATIONS, rng)
                    rows.append({"coupling_metric": labels[col], "scope": scope, "weighting": wname, "phenotype": panel, "i51y_pairs_excluded": excl, "n_pairs": int(valid.sum()),
                                 "r_spearman": r_s, "naive_p_spearman": p_s, "perm_p_position_aware": perm_p})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    T, J = H.pair_table()
    if sys.argv[1] == "check":
        # the 23s 'broad' rows use the IGKV-only LC pair values; compare the germline and family rows (the table inputs there are the existing main tables)
        R = loop(T, list(LABEL), LABEL)
        old = pd.read_csv(OUT / "supp_table_coupling_vs_epistasis.tsv", sep="\t")
        k = ["coupling_metric", "scope", "weighting", "phenotype", "i51y_pairs_excluded"]
        m = R[R.scope.isin(["germline", "family"])].merge(old[old.scope.isin(["germline", "family"])], on=k, suffixes=("", "_old"))
        n_expected = int(old.scope.isin(["germline", "family"]).sum())
        d1 = float((m.r_spearman - m.r_spearman_old).abs().max()); d2 = float((m.perm_p_position_aware - m.perm_p_position_aware_old).abs().max())
        print(f"COUPLING-EPISTASIS CHECK (C0 inputs): {len(m)} of {n_expected} germline+family rows matched; max |r diff| {d1:.2e}; max |perm p diff| {d2:.2e}")
        ok = len(m) == n_expected and d1 < 1e-12 and d2 < 1e-12
        print("COUPLING-EPISTASIS CHECK", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 3)
    IS = pd.read_csv(OUT33 / "coupling_ising_C1.tsv", sep="\t", dtype={"pair": str})
    IS = IS[(IS.dataset == "oas") & (IS.kind == "positional") & (IS.design == "multivariate") & (IS.model == "offset")]
    FC = pd.read_csv(OUT / "focal30_C1_full.tsv", sep="\t", float_precision="round_trip")
    FC = FC[(FC.dataset == "oas") & (FC.kind == "positional")]
    T = T.copy()
    ji = {(r.chain, r.scope, r.pair): r.J for r in IS.itertuples()}
    mh = {(r.chain, r.scope, r.pair): r.mh_log_or for r in FC.itertuples()}
    T["ising_offset_positional"] = [ji.get((r.chain, r.scope, f"{r.pos_a}-{r.pos_b}"), ji.get((r.chain, r.scope, f"{r.pos_b}-{r.pos_a}"), np.nan)) for r in T.itertuples()]
    T["mh_positional"] = [mh.get((r.chain, r.scope, f"{r.chain}{r.pos_a}-{r.pos_b}"), mh.get((r.chain, r.scope, f"{r.chain}{r.pos_b}-{r.pos_a}"), np.nan)) for r in T.itertuples()]
    print("pairs with a C1 J:", int(T.ising_offset_positional.notna().sum()), "of", len(T), "; with a C1 MH:", int(T.mh_positional.notna().sum()))
    labels = {"ising_offset_positional": "L_bg offset-Ising J (primary) [C1]", "mh_positional": "L_bg-stratified MH log OR [C1, D1 strata]"}
    R = loop(T, list(labels), labels)
    R.insert(0, "calldef", "C1")
    R.to_csv(OUT33 / "supp_table_coupling_vs_epistasis_C1.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print(R[(R.weighting == "donor_balanced") & (~R.i51y_pairs_excluded) & (R.scope == "germline")].round(3).to_string(index=False))
    print("cells with perm p < 0.05:", int((R.perm_p_position_aware < 0.05).sum()), "of", len(R))
