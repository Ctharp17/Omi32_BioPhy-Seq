"""
23w_specific_denominator.py -- SPEC_25 item 1: fix the specific-substitution expectation denominator (Cole-approved narrow un-freeze).  BioPhy-Seq env.

THE BUG.  08.compute_propensities builds per_substitution[d] = sum_nt (mu_i / mu_total) * s_ib, mu_total = TOTAL window mutability (replacement + silent + stop outcomes).  That is the probability
that a random nucleotide MUTATION produces residue d.  p_pos_replacement_share is normalized over REPLACEMENT propensity, and the load L = n_mutations counts replacement codons.  Per allele and position
sum_d E_replacement / p_pos_replacement_share = f_R (the nonsynonymous fraction of the window's mutation propensity; constant over positions of an allele).  So E_replacement (-> e_exact in 23_stats) is too
large by 1 / f_R relative to what the replacement-conditional thinning t = 1-(1-E)^L assumes.
THE FIX.  E_replacement <- E_replacement / f_R BEFORE thinning (thinning is non-linear, so e is rescaled, not 1-(1-e)^L).  Applied to both s5f_imgt_per_substitution_E.tsv (v1 shares, used by the
coupling scripts) and s5f_imgt_per_substitution_E_win.tsv (window-normalized, used by the estimators).  f_R is the same in both (the window renormalization divides E and share by the same M_window).
The pre-fix values are kept in the column E_replacement_v2 (= the state after SPEC_23 / 23u).  Refuses to run twice.  f_R per allele -> qc/full_depth/specfix/f_R_by_allele.tsv.
Verification (a): after the fix, sum_dest E = p_pos_replacement_share at every allele x position (max |diff| printed and written).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg

OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SF = QCD / "specfix"
SF.mkdir(exist_ok=True)
KEY = ["chain", "germline_allele", "imgt_pos"]


def fr_table(P, S):
    se = S.groupby(KEY).E_replacement.sum().rename("sumE").reset_index()
    m = P[KEY + ["p_pos_replacement_share"]].merge(se, on=KEY, how="left")
    m = m[m.p_pos_replacement_share > 0].assign(f=lambda d: d.sumE / d.p_pos_replacement_share)
    g = m.groupby(["chain", "germline_allele"]).f.agg(f_R="mean", f_R_sd="std", f_R_min="min", f_R_max="max", n_positions="size").reset_index()
    return g


def main():
    out = {}
    for sfx in ("", "_win"):
        Sp = OUT / f"s5f_imgt_per_substitution_E{sfx}.tsv"
        S = pd.read_csv(Sp, sep="\t", dtype={"imgt_pos": str})
        P = pd.read_csv(OUT / f"s5f_imgt_position{sfx}.tsv", sep="\t", dtype={"imgt_pos": str})
        if "E_replacement_v2" in S.columns:
            sys.exit(f"{Sp.name} already carries E_replacement_v2: the fix was applied; refusing to apply it twice")
        out[sfx] = (Sp, S, P)
    F1 = fr_table(out[""][2], out[""][1])
    F2 = fr_table(out["_win"][2], out["_win"][1])
    chk = F1.merge(F2, on=["chain", "germline_allele"], how="outer", suffixes=("_v1table", "_wintable"))
    chk["abs_diff_v1_vs_win"] = (chk.f_R_v1table - chk.f_R_wintable).abs()
    bad = chk[(chk.f_R_sd_v1table > 1e-9) | (chk.f_R_sd_wintable.fillna(0) > 1e-9)]
    print(f"alleles: {len(chk)}; alleles with f_R sd > 1e-9 across positions: {len(bad)}")
    print(f"max sd (v1 table) {chk.f_R_sd_v1table.max():.2e}; max sd (win table) {chk.f_R_sd_wintable.max():.2e}; max |f_R(v1) - f_R(win)| {chk.abs_diff_v1_vs_win.max():.2e}")
    if len(bad):
        print(bad.to_string())
        sys.exit("f_R is not constant for some alleles: stop (the spec says report, not silently fix)")
    chk.to_csv(SF / "f_R_by_allele.tsv", sep="\t", index=False)
    print(chk.groupby("chain").f_R_v1table.describe().round(4).to_string())
    fr = chk.set_index(["chain", "germline_allele"]).f_R_v1table
    rep = []
    for sfx, (Sp, S, P) in out.items():
        f = fr.reindex(pd.MultiIndex.from_frame(S[["chain", "germline_allele"]])).to_numpy()
        # alleles with zero S5F mass everywhere (share = 0 and E = 0 at every position; IGHV1-2*03, IGHV4-30-4*05, IGHV4-4*06, IGHV4-59*09 in the v1 table) have no defined f_R; E is already 0 there, so f_R := 1
        nan = np.isnan(f)
        if nan.any():
            assert ((S.E_replacement[nan] == 0) | S.E_replacement[nan].isna()).all(), "alleles without f_R carry non-zero E"
            print(f"{Sp.name}: {len(set(S.germline_allele[nan]))} alleles with all-zero S5F mass left unscaled (E = 0): {sorted(set(S.germline_allele[nan]))}")
            f = np.where(nan, 1.0, f)
        S["E_replacement_v2"] = S.E_replacement
        S["f_R"] = f
        S["E_replacement"] = S.E_replacement_v2 / S.f_R
        se = S.groupby(KEY).E_replacement.sum().rename("sumE_fixed").reset_index()
        m = P[KEY + ["p_pos_replacement_share"]].merge(se, on=KEY, how="left")
        m = m[m.p_pos_replacement_share > 0]
        d = (m.sumE_fixed - m.p_pos_replacement_share).abs()
        rep.append(dict(table=Sp.name, n_allele_positions=len(m), n_missing_E=int(m.sumE_fixed.isna().sum()), max_abs_diff_sumE_minus_share=float(d.max()), max_rel_diff=float((d / m.p_pos_replacement_share).max())))
        S.to_csv(Sp, sep="\t", index=False)
        print(f"wrote {Sp.name}")
    R = pd.DataFrame(rep)
    R.to_csv(SF / "sumE_equals_share_check.tsv", sep="\t", index=False)
    print(R.to_string(index=False))


if __name__ == "__main__":
    main()
