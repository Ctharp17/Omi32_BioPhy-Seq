"""
23j_distance_matched.py -- optional discriminating test (b) (Cole 2026-11-12): distance-matched background for the coupling landscape.
For every intrachain position pair of the L_bg-stratified MH landscape (23g3; landscape_mh_{chain}_{scope}.tsv) compute the nt distance
between the two codons (3 x difference of codon index in the reference germline: IGHV3-33*01 for HC, IGKV3-20*01 for LC, used for every scope)
and the S5F raw mutability share of each codon (same reference allele, s5f_imgt_position.tsv: hotspot status).  For the 11 Omi-32 pairs report
the percentile of the MH log OR among (i) all pairs, (ii) pairs within +-3 codons of the pair's distance, (iii) (ii) and with the pair's mean
codon-mutability percentile within +-20 percentile points.  Also median MH by distance bin and the Spearman correlation MH vs distance.
Outputs: result/full_depth/landscape_mh_distance.tsv (all pairs, annotated), qc/full_depth/landscape_distance_matched_focal.tsv,
         qc/full_depth/landscape_mh_by_distance.tsv.   Any env with pandas/scipy.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
REF = {"HC": "IGHV3-33*01", "LC": "IGKV3-20*01"}
G = common.germline_imgt()
AMAP = {"HC": {"31": "36", "51": "56", "55": "63", "58": "66", "84": "96"}, "LC": {"28": "29", "32": "38"}}
PAIRS = {"HC": [("31", "51"), ("31", "55"), ("31", "58"), ("31", "84"), ("51", "55"), ("51", "58"), ("51", "84"), ("55", "58"), ("55", "84"), ("58", "84")],
         "LC": [("28", "32")]}
FOCAL = {("HC", "51", "55"), ("HC", "51", "58"), ("HC", "55", "58"), ("LC", "28", "32")}
DIST_TOL, MUT_TOL = 3, 20.0


def main():
    mut = pd.read_csv(OUT / "s5f_imgt_position.tsv", sep="\t", dtype={"imgt_pos": str})
    all_rows, focal_rows, bin_rows = [], [], []
    for chain in ("HC", "LC"):
        g = G[(chain, REF[chain])]
        ci = g["by_label"]
        m = mut[(mut.germline_allele == REF[chain]) & (mut.chain == chain)].set_index("imgt_pos").p_pos_raw_mutability
        mpct = m.rank(pct=True) * 100
        for scope in ("germline", "family", "broad"):
            L = pd.read_csv(OUT / f"landscape_mh_{chain}_{scope}.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
            L["chain"], L["scope"] = chain, scope
            L["codon_distance"] = [abs(ci[a] - ci[b]) if a in ci and b in ci else np.nan for a, b in zip(L.pos_i, L.pos_j)]
            L["nt_distance"] = 3 * L.codon_distance
            L["mut_pct_mean"] = [(mpct.get(a, np.nan) + mpct.get(b, np.nan)) / 2 for a, b in zip(L.pos_i, L.pos_j)]
            L = L[L.n_both >= 1]
            all_rows.append(L)
            ok = L.dropna(subset=["codon_distance"])
            rho = stats.spearmanr(ok.codon_distance, ok.mh_log_or)[0]
            bins = pd.cut(ok.codon_distance, [0, 1, 2, 3, 5, 10, 20, 200], labels=["1", "2", "3", "4-5", "6-10", "11-20", ">20"])
            for b, gg in ok.groupby(bins, observed=True):
                bin_rows.append({"chain": chain, "scope": scope, "codon_distance_bin": b, "n_pairs": len(gg), "median_mh": gg.mh_log_or.median(),
                                 "q25": gg.mh_log_or.quantile(.25), "q75": gg.mh_log_or.quantile(.75), "spearman_all": rho})
            for a, b in PAIRS[chain]:
                ia, ib = AMAP[chain][a], AMAP[chain][b]
                r = L[((L.pos_i == ia) & (L.pos_j == ib)) | ((L.pos_i == ib) & (L.pos_j == ia))]
                if r.empty:
                    continue
                r = r.iloc[0]
                others = ok[~(((ok.pos_i == r.pos_i) & (ok.pos_j == r.pos_j)))]
                near = others[(others.codon_distance - r.codon_distance).abs() <= DIST_TOL]
                hot = near[(near.mut_pct_mean - r.mut_pct_mean).abs() <= MUT_TOL]
                pc = lambda d: float((d.mh_log_or < r.mh_log_or).mean() * 100) if len(d) else np.nan
                focal_rows.append({"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "focal": (chain, a, b) in FOCAL, "mh_log_or": r.mh_log_or,
                                   "codon_distance": r.codon_distance, "nt_distance": r.nt_distance, "mut_pct_mean": r.mut_pct_mean,
                                   "pctile_all_pairs": pc(others), "n_all": len(others),
                                   "pctile_distance_matched": pc(near), "n_distance_matched": len(near),
                                   "pctile_distance_and_hotspot_matched": pc(hot), "n_distance_hotspot_matched": len(hot)})
    A = pd.concat(all_rows)
    A.to_csv(OUT / "landscape_mh_distance.tsv", sep="\t", index=False)
    F = pd.DataFrame(focal_rows)
    F.to_csv(QCD / "landscape_distance_matched_focal.tsv", sep="\t", index=False)
    B = pd.DataFrame(bin_rows)
    B.to_csv(QCD / "landscape_mh_by_distance.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print(B.round(3).to_string(index=False))
    print(F[F.focal].round(1).to_string(index=False))
    print(F[~F.focal & (F.scope == "germline")].round(1).to_string(index=False))


if __name__ == "__main__":
    main()
