"""
23a4_lc28_diff_audit.py -- SPEC_23 A2 follow-up (Cole 2026-11-12, condition 1).

For each of the 18 LC-28 differences inside IGKV3-20 (A2_regression_diffs.tsv):
confirm the antibody's CDR-L1 length differs from IGKV3-20*01's, and print
  dataset, id, antibody CDR-L1 aa, germline CDR-L1 aa, old-Kabat vs new-IMGT labelling
across Kabat 24-34 / IMGT 27-38. Cao BD55-5930 gets the full L1 alignment.
STOP (exit 2) if any of the 18 has NO L1 length change.

CDR-L1 = IMGT 27-38 (IMGT definition), antibody numbering from the cached ANARCI
IMGT runs of 23a; old Kabat labels from the original ANARCI Kabat runs.
Run: germline_reversion env.
"""
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

QCD = cfg.FULL_DEPTH_QC
W = QCD / "_work_23a"


def loop_aa(row, cols, lo, hi):
    """(aa string, [(label, aa)]) over IMGT integer positions lo..hi (non-gap), file order."""
    pairs = [(c, row[c]) for c in cols
             if row.get(c) not in (None, "", "-") and lo <= int(re.match(r"\d+", c).group(0)) <= hi]
    return "".join(a for _, a in pairs), pairs


def main():
    diffs = pd.read_csv(QCD / "A2_regression_diffs.tsv", sep="\t", dtype=str)
    x = diffs[(diffs.kabat_pos == "28") & (diffs.gene == cfg.OMI32_LV)].reset_index(drop=True)
    print(f"{len(x)} LC-28 diffs inside {cfg.OMI32_LV}")

    imgt_wu, imgt_cols = seqproc.load_kabat_csv(W / "wu_imgt_KL.csv")
    imgt_cao, _ = seqproc.load_kabat_csv(W / "cao_LC_imgt_KL.csv")
    kab_wu, kab_cols = seqproc.load_kabat_csv(cfg.ANARCI_AB_L)
    kab_cao, kab_cols_cao = seqproc.load_kabat_csv(cfg.QC / "_cao_work" / "main" / "LC_work" / "anarci_KL.csv")
    germ_imgt, gcols = seqproc.load_kabat_csv(W / "germline_imgt_KL.csv")
    germ_kabat = seqproc.load_germline_refs()
    g_id = "L__IGKV3-20*01"
    g_l1, g_pairs = loop_aa(germ_imgt[g_id], gcols, 27, 38)
    g_k = "".join(germ_kabat["LC"]["IGKV3-20*01"][c] for c in germ_kabat["LC_pos_cols"]
                  if 24 <= int(re.match(r"\d+", c).group(0)) <= 34 and germ_kabat["LC"]["IGKV3-20*01"][c] != "-")
    print(f"germline IGKV3-20*01 CDR-L1: IMGT 27-38 = {g_l1} (len {len(g_l1)}); Kabat 24-34 = {g_k} (len {len(g_k)})")

    def kab_block(row, cols):
        labs = [c for c in cols if 24 <= int(re.match(r"\d+", c).group(0)) <= 34 and row.get(c) not in ("-", "", None)]
        return " ".join(f"{c}{row[c]}" for c in labs)

    out, n_nochange = [], 0
    for r in x.itertuples():
        if r.dataset == "wu":
            im, kb, kcols = imgt_wu[r.id + "__LC"], kab_wu[r.id + "__LC"], kab_cols
        else:
            im, kb, kcols = imgt_cao[r.id], kab_cao[r.id], kab_cols_cao
        a_l1, a_pairs = loop_aa(im, imgt_cols, 27, 38)
        change = len(a_l1) - len(g_l1)
        n_nochange += (change == 0)
        out.append({"dataset": r.dataset, "id": r.id, "antibody_L1_imgt27-38": a_l1, "germline_L1": g_l1,
                    "length_change": change, "old_kabat_call": r.kabat_call, "new_imgt_call": r.imgt_call,
                    "old_kabat_24-34": kab_block(kb, kcols),
                    "new_imgt_27-38": " ".join(f"{c}{a}" for c, a in a_pairs)})
    df = pd.DataFrame(out)
    df.to_csv(QCD / "A2_lc28_audit.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_colwidth", 80)
    print(df[["dataset", "id", "antibody_L1_imgt27-38", "germline_L1", "length_change",
              "old_kabat_call", "new_imgt_call"]].to_string(index=False))
    print("\nlabelling detail (old Kabat 24-34 | new IMGT 27-38):")
    for r in df.itertuples():
        print(f"  {r.dataset} {r.id}\n     Kabat: {r._8}\n     IMGT : {r._9}")
    print(f"\nlength_change distribution: {df.length_change.value_counts().to_dict()}")
    # BD55-5930 full alignment
    b = df[df.id == "BD55-5930"].iloc[0]
    print("\nBD55-5930 full L1 alignment (germline IGKV3-20*01 vs antibody), IMGT 27-38 positions:")
    im = imgt_cao["BD55-5930"]
    print("  IMGT pos : " + " ".join(f"{c:>3}" for c in imgt_cols if 27 <= int(re.match(r"\d+", c).group(0)) <= 38))
    print("  germline : " + " ".join(f"{germ_imgt[g_id].get(c, '-') or '-':>3}" for c in imgt_cols if 27 <= int(re.match(r"\d+", c).group(0)) <= 38))
    print("  antibody : " + " ".join(f"{im.get(c, '-') or '-':>3}" for c in imgt_cols if 27 <= int(re.match(r"\d+", c).group(0)) <= 38))
    if n_nochange:
        print(f"\nSTOP: {n_nochange} of {len(df)} diffs have NO CDR-L1 length change relative to IGKV3-20*01.")
        sys.exit(2)
    print(f"\nOK: all {len(df)} diffs carry a CDR-L1 length change relative to IGKV3-20*01.")


if __name__ == "__main__":
    main()
