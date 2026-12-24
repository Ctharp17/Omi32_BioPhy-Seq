#!/usr/bin/env python3
"""
23t2_append_broad.py -- append the BROAD all-site rows (23t analyze with ALLSITE_BROAD=1, positional + specific replacement only) to the three all-site tables.  BioPhy-Seq env.
(2026-11-18; narrow extension of a frozen analysis: germline and family rows are never recomputed, only re-written unchanged.)

Stage 'append':
  1. snapshots (qc/full_depth/allsite_broad/v_before/ holds the pre-append tables and md5s; this script does not overwrite them);
  2. current tables WITHOUT the 23v columns (region_imgt / class_imgt / region_kabat / class_kabat, and for the percentiles n_class_* / n_region_* / pctile_within_*_kabat) = the 23v 'before' snapshots;
     asserted value-identical to the existing qc/full_depth/region_scheme/*_before_region_scheme.tsv for germline / family;
  3. broad rows from qc/full_depth/allsite_broad/raw_*_{HC,LC}.tsv appended on the current column set.  NOT computed at broad (left NaN): every silent / R-S column (obs_S, E_S*, enr_S*, r_over_s*, *_nt,
     p_S_over_p_R, flag_low_silent_baseline), every CRP column (crp_*), every *_v1 column (window normalization v1 was never computed at broad).  normalized_specific_ratio_* = norm_* (as in 23y2).
  4. 23u 'finalize' for the all-site tables only (add_v1 merge against winnorm/v1 snapshots; broad has no v1 row -> NaN);
  5. writes the appended tables to result/full_depth/ and (without 23v columns) to qc/full_depth/region_scheme/*_before_region_scheme.tsv; then run `23v_region_scheme.py columns` and `compare`.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
BD, QS = QCD / "allsite_broad", QCD / "region_scheme"
V23 = {"all_site_positional": ["region_imgt", "class_imgt", "region_kabat", "class_kabat"],
       "all_site_specific": ["region_imgt", "class_imgt", "region_kabat", "class_kabat"],
       "all_site_percentiles": ["region_imgt", "class_imgt", "region_kabat", "class_kabat", "n_class_imgt", "n_region_imgt", "n_class_kabat", "n_region_kabat", "pctile_within_class_kabat", "pctile_within_region_kabat"]}


def rd(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)


def same(a, b, keys, label):
    """value-identical (max |diff| = 0 on numerics, equal strings) on the common columns for the rows of a and b"""
    cols = [c for c in a.columns if c in b.columns]
    a2, b2 = a[cols].copy(), b[cols].copy()
    for d in (a2, b2):
        d["_k"] = d[keys].astype(str).agg("|".join, axis=1)
    a2, b2 = a2.set_index("_k").sort_index(), b2.set_index("_k").sort_index()
    assert list(a2.index) == list(b2.index), f"{label}: row sets differ"
    mx = 0.0
    for c in cols:
        if c in keys:
            continue
        x, y = a2[c], b2[c]
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            xf, yf = x.astype(float), y.astype(float)
            eq = (xf == yf) | (xf.isna() & yf.isna()) | ((xf - yf).abs() <= 1e-12 * xf.abs().clip(lower=1e-300))   # equal incl. matching NaN / +-inf; float round-trip noise <= 1e-12 relative is accepted and reported
            assert eq.all(), f"{label}: column {c} differs"
            d = (xf - yf).abs()
            mx = max(mx, float(d[np.isfinite(d)].max()) if np.isfinite(d).any() else 0.0)
        else:
            assert ((x.astype(str) == y.astype(str))).all(), f"{label}: column {c} differs"
    print(f"  {label}: identical on {len(cols)} columns x {len(a2)} rows (max |diff| = {mx:g})")


def stage_append():
    U23 = seqproc._load_module("u23", "23u_window_norm.py")
    P0, S0, C0 = rd(OUT / "all_site_positional.tsv"), rd(OUT / "all_site_specific.tsv"), rd(OUT / "all_site_percentiles.tsv")
    assert not (P0.scope == "broad").any() and not (S0.scope == "broad").any() and not (C0.scope == "broad").any(), "broad rows already present: restore v_before first"
    newP = pd.concat([rd(BD / "raw_positional_HC.tsv"), rd(BD / "raw_positional_LC.tsv")], ignore_index=True)
    newS = pd.concat([rd(BD / "raw_specific_HC.tsv"), rd(BD / "raw_specific_LC.tsv")], ignore_index=True)
    newC = pd.concat([rd(BD / "raw_percentiles_HC.tsv"), rd(BD / "raw_percentiles_LC.tsv")], ignore_index=True)
    assert set(newP.scope) == set(newS.scope) == set(newC.scope) == {"broad"}
    newS["normalized_specific_ratio_clone_pooled"] = newS["norm_clone_pooled"]
    newS["normalized_specific_ratio_glmm_marginal"] = newS["norm_glmm_marginal"]
    lost = {n: [c for c in new.columns if c not in cur.columns] for n, new, cur in (("positional", newP, P0), ("specific", newS, S0), ("percentiles", newC, C0))}
    print("raw broad columns absent from the current tables (dropped):", lost)
    stripped = {}
    for nm, T, new in (("all_site_positional", P0, newP), ("all_site_specific", S0, newS), ("all_site_percentiles", C0, newC)):
        base = T.drop(columns=[c for c in V23[nm] if c in T.columns])
        snap = rd(QS / f"{nm}_before_region_scheme.tsv")
        keys = {"all_site_positional": ["chain", "scope", "imgt_pos"], "all_site_specific": ["chain", "scope", "imgt_pos", "dest_aa"]}.get(nm)
        if keys:
            same(base, snap, keys, f"{nm} (current minus 23v columns) vs existing 23v snapshot")
        else:
            assert len(base) == len(snap), nm
        comb = pd.concat([base, new.reindex(columns=base.columns)], ignore_index=True)
        stripped[nm] = comb
        comb.to_csv(OUT / f"{nm}.tsv", sep="\t", index=False)
        comb.to_csv(QS / f"{nm}_before_region_scheme.tsv", sep="\t", index=False)
        print(f"  {nm}: {len(T)} rows + {len(new)} broad rows = {len(comb)}")
    # 23u finalize, all-site part only (the other tables are not touched)
    V1 = U23.V1
    pcols = ["E_R", "enr_R_clone_pooled", "enr_R_glmm_marginal", "enr_R_clone_pooled_ci_low", "enr_R_glmm_marginal_ci_low", "enr_R_glmm_marginal_ci_high", "enr_S_Lsil_clone_pooled", "enr_S_Lsil_glmm_marginal", "E_S_Lsil",
             "r_over_s_Lsil_clone_pooled", "r_over_s_Lsil_glmm_marginal", "enr_S_Lrep_clone_pooled", "enr_S_Lrep_glmm_marginal", "E_S_Lrep", "r_over_s_Lrep_clone_pooled", "r_over_s_Lrep_glmm_marginal"]
    print("23u add_v1 positional", U23.add_v1(OUT / "all_site_positional.tsv", V1 / "all_site_positional.tsv", ["chain", "scope", "imgt_pos"], pcols))
    scols = ["E", "enr_clone_pooled", "enr_glmm_marginal", "enr_glmm_marginal_ci_low", "enr_glmm_marginal_ci_high", "norm_clone_pooled", "norm_glmm_marginal", "spec_over_silent_Lsil_glmm_marginal",
             "enr_S_Lsil_glmm_marginal_at_codon", "enr_spec_nt_glmm_marginal", "spec_nt_over_S_nt_glmm_marginal"]
    print("23u add_v1 specific", U23.add_v1(OUT / "all_site_specific.tsv", V1 / "all_site_specific.tsv", ["chain", "scope", "imgt_pos", "dest_aa"], scols))
    pc = rd(OUT / "all_site_percentiles.tsv")
    po = rd(V1 / "all_site_percentiles.tsv")
    kk = ["table", "chain", "scope", "metric", "item", "imgt_pos", "dest_aa"]
    po = po[po.table == "omi32"][kk + ["value", "pctile_overall", "pctile_within_class", "pctile_within_region"]].drop_duplicates(kk).rename(columns={c: c + "_v1" for c in ("value", "pctile_overall", "pctile_within_class", "pctile_within_region")})
    pc = pc.drop(columns=[c for c in pc.columns if c.endswith("_v1")]).merge(po, on=kk, how="left")
    pc.to_csv(OUT / "all_site_percentiles.tsv", sep="\t", index=False)
    # the 23v snapshots must equal the finalized tables without 23v columns
    for nm in V23:
        rd(OUT / f"{nm}.tsv").to_csv(QS / f"{nm}_before_region_scheme.tsv", sep="\t", index=False)
    print("appended; now run: 23v_region_scheme.py columns ; compare")


if __name__ == "__main__":
    {"append": stage_append}[sys.argv[1]]()
