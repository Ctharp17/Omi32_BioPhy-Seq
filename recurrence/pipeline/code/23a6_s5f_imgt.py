"""
23a6_s5f_imgt.py -- SPEC_23 condition 4 (Cole 2026-11-12): S5F tables keyed by IMGT.

Runs 08_targeting_null.compute_propensities UNCHANGED (same S5F model, same nt reference,
same codon/context/normalisation code) for every allele with an IMGT numbering, after
swapping the three Kabat-specific hooks 08 exposes at module level -- get_kabat_ref,
kabat_order, analyzable_window_codons -- for IMGT versions IN MEMORY ONLY (08 on disk is
untouched). The analysis window is IMGT integer position < IMGT_POS_CUTOFF (HC 104 /
LC 103), the same residues as Kabat < 92 / < 87 for a well-numbered allele.
Outputs (result/full_depth/):
    s5f_imgt_position.tsv           allele x IMGT position: p_pos_replacement_share,
                                    p_pos_raw_mutability, germline_aa, codon
    s5f_imgt_per_substitution_E.tsv allele x IMGT position x dest_aa: E_replacement
Regression (qc/full_depth/s5f_imgt_regression.tsv): for every non-Kabat-defective allele
in the old Kabat-keyed tables, values at the 7 positions (and, informationally, at all
tracked positions) compared through the allele's own Kabat<->IMGT crosswalk.
Defective-allele value changes -> qc/full_depth/s5f_imgt_defective_allele_changes.tsv.
Run: germline_reversion env.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
d08 = seqproc._load_module("d08", "08_targeting_null.py")
QCD, OUT = cfg.FULL_DEPTH_QC, cfg.FULL_DEPTH_RESULT
G = common.germline_imgt()
AMAP = {"HC": {"31": "36", "51": "56", "55": "63", "58": "66", "84": "96"}, "LC": {"28": "29", "32": "38"}}


# ------------------------------------------------ in-memory hook swap (08 not edited)
def _imgt_ref(chain):
    return {a: {"labels": g["labels"]} for (c, a), g in G.items() if c == chain}, None


def _imgt_order(row, pos_cols):
    return row["labels"]            # aligned to codon index; None = unnumbered


def _imgt_window(labels, chain):
    cut = cfg.IMGT_POS_CUTOFF[chain]
    return [i for i, l in enumerate(labels) if l is not None and common.imgt_int(l) < cut]


d08.get_kabat_ref = _imgt_ref
d08.kabat_order = _imgt_order
d08.analyzable_window_codons = _imgt_window


def main():
    cfg.ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    pos_rows, sub_rows, n_none = [], [], 0
    for (ck, allele) in sorted(G):
        d = d08.compute_propensities(allele, ck)
        if d is None:
            n_none += 1
            continue
        p = d.drop(columns=["per_substitution"]).rename(columns={"kabat_pos": "imgt_pos"})
        pos_rows.append(p)
        for r in d.itertuples():
            for dest, e in r.per_substitution.items():
                sub_rows.append((allele, ck, r.kabat_pos, r.germline_aa, dest, e))
    P = pd.concat(pos_rows, ignore_index=True)
    S = pd.DataFrame(sub_rows, columns=["germline_allele", "chain", "imgt_pos", "germline_aa", "dest_aa", "E_replacement"])
    P.to_csv(OUT / "s5f_imgt_position.tsv", sep="\t", index=False)
    S.to_csv(OUT / "s5f_imgt_per_substitution_E.tsv", sep="\t", index=False)
    print(f"computed {P.germline_allele.nunique()} alleles ({n_none} returned None) in {time.time() - t0:.0f}s; "
          f"{len(P)} position rows, {len(S)} substitution rows")

    # ---------------- regression vs the old Kabat-keyed tables ----------------
    old_p = pd.concat([pd.read_csv(cfg.RESULT / "shm_targeting_null.tsv", sep="\t", dtype={"kabat_pos": str}),
                       pd.read_csv(cfg.RESULT / "shm_targeting_null_cao_ext.tsv", sep="\t", dtype={"kabat_pos": str})
                       .reindex(columns=pd.read_csv(cfg.RESULT / "shm_targeting_null.tsv", sep="\t", nrows=1).columns)],
                      ignore_index=True)
    old_s = pd.concat([pd.read_csv(cfg.QC / "s5f_per_substitution_E.tsv", sep="\t", dtype={"kabat_pos": str}),
                       pd.read_csv(cfg.QC / "s5f_per_substitution_E_cao_ext.tsv", sep="\t", dtype={"kabat_pos": str})
                       [["germline_allele", "chain", "kabat_pos", "germline_aa", "dest_aa", "E_replacement"]]],
                      ignore_index=True)
    cw = pd.read_csv(QCD / "allele_kabat_imgt_crosswalk.tsv", sep="\t", dtype=str)
    cwm = {(r.chain, r.allele, r.kabat_pos): r.imgt_pos for r in cw.itertuples()}
    defects = pd.read_csv(QCD / "kabat_numbering_defects.tsv", sep="\t", dtype=str)
    bad = set(defects.allele)
    # defective Cao-ext alleles map by the allele named in 'mapped_from' -> skip crosswalk misses

    def to_imgt(df, kcol="kabat_pos"):
        df = df.copy()
        df["imgt_pos"] = [cwm.get((c, a, k)) for c, a, k in zip(df.chain, df.germline_allele, df[kcol])]
        return df

    op, os_ = to_imgt(old_p), to_imgt(old_s)
    npos = P.set_index(["germline_allele", "chain", "imgt_pos"])
    nsub = S.set_index(["germline_allele", "chain", "imgt_pos", "dest_aa"])
    seven = {(ck, kn) for ck, d in AMAP.items() for kn in d}
    rows, n_missing = [], 0
    for r in op.itertuples():
        if r.imgt_pos is None:
            continue
        key = (r.germline_allele, r.chain, r.imgt_pos)
        is7 = (r.chain, r.kabat_pos) in seven
        if key not in npos.index:
            n_missing += 1
            rows.append({"germline_allele": r.germline_allele, "chain": r.chain, "kabat_pos": r.kabat_pos,
                         "imgt_pos": r.imgt_pos, "metric": "position_row", "old": r.p_pos_replacement_share,
                         "new": np.nan, "is_analysis_pos": is7, "defective": r.germline_allele in bad})
            continue
        nr = npos.loc[key]
        for m in ("p_pos_replacement_share", "p_pos_raw_mutability"):
            rows.append({"germline_allele": r.germline_allele, "chain": r.chain, "kabat_pos": r.kabat_pos,
                         "imgt_pos": r.imgt_pos, "metric": m, "old": getattr(r, m), "new": nr[m],
                         "is_analysis_pos": is7, "defective": r.germline_allele in bad})
        if nr["germline_aa"] != r.germline_aa:
            rows.append({"germline_allele": r.germline_allele, "chain": r.chain, "kabat_pos": r.kabat_pos,
                         "imgt_pos": r.imgt_pos, "metric": "germline_aa", "old": np.nan, "new": np.nan,
                         "is_analysis_pos": is7, "defective": r.germline_allele in bad})
    for r in os_.itertuples():
        if r.imgt_pos is None:
            continue
        key = (r.germline_allele, r.chain, r.imgt_pos, r.dest_aa)
        new = nsub.E_replacement.get(key, np.nan) if key in nsub.index else np.nan
        rows.append({"germline_allele": r.germline_allele, "chain": r.chain, "kabat_pos": r.kabat_pos,
                     "imgt_pos": r.imgt_pos, "metric": f"E[{r.germline_aa}->{r.dest_aa}]", "old": r.E_replacement,
                     "new": new, "is_analysis_pos": (r.chain, r.kabat_pos) in seven,
                     "defective": r.germline_allele in bad})
    R = pd.DataFrame(rows)
    R["abs_diff"] = (R["old"] - R["new"]).abs()
    R["differs"] = ~(np.isclose(R["old"], R["new"], rtol=1e-9, atol=1e-15) | (R["old"].isna() & R["new"].isna()))
    R.loc[R.metric.isin(["germline_aa"]), "differs"] = True
    R.to_csv(QCD / "s5f_imgt_regression.tsv", sep="\t", index=False)

    for label, sub in (("non-defective, 7 analysis positions", R[~R.defective & R.is_analysis_pos]),
                       ("non-defective, all tracked positions (info)", R[~R.defective])):
        n_all, n_diff = len(sub), int(sub.differs.sum())
        mx = float(sub.abs_diff.max()) if n_all else float("nan")
        print(f"REGRESSION [{label}]: {n_all} compared values, {n_diff} differ, max |diff| = {mx:.3g} "
              f"({sub.germline_allele.nunique()} alleles)")
    seven_nd = R[~R.defective & R.is_analysis_pos]
    ok = int(seven_nd.differs.sum()) == 0
    print(f"CHECK S5F-IMGT regression at the 7 positions (non-defective alleles): {'PASS' if ok else 'FAIL'}")
    if not ok:
        d = seven_nd[seven_nd.differs]
        print(d.groupby(["germline_allele"]).size().sort_values(ascending=False).head(20).to_string())
        print(d.head(25).to_string(index=False))

    # ---------------- defective alleles: constant IMGT map vs old Kabat-name values ----------------
    chg = []
    for (ck, kn) in seven:
        ip = AMAP[ck][kn]
        for r in old_p[(old_p.chain == ck) & (old_p.kabat_pos == kn) & old_p.germline_allele.isin(bad)].itertuples():
            key = (r.germline_allele, ck, ip)
            nv = npos.loc[key] if key in npos.index else None
            chg.append({"allele": r.germline_allele, "chain": ck, "kabat_name": kn, "imgt_pos": ip,
                        "old_germline_aa": r.germline_aa, "new_germline_aa": None if nv is None else nv["germline_aa"],
                        "old_p_pos_share": r.p_pos_replacement_share,
                        "new_p_pos_share": np.nan if nv is None else nv["p_pos_replacement_share"]})
    C = pd.DataFrame(chg)
    C["changed"] = ~np.isclose(C.old_p_pos_share, C.new_p_pos_share, rtol=1e-9, atol=1e-15) | (C.old_germline_aa != C.new_germline_aa)
    C.to_csv(QCD / "s5f_imgt_defective_allele_changes.tsv", sep="\t", index=False)
    print(f"\ndefective alleles present in the old position table: {C.allele.nunique()}; "
          f"rows that change at the 7 positions: {int(C.changed.sum())} of {len(C)}")
    print(C[C.changed].sort_values(["allele", "chain", "kabat_name"]).round(5).to_string(index=False))


if __name__ == "__main__":
    main()
