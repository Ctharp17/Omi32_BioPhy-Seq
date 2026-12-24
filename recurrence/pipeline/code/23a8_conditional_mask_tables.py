"""
23a8_conditional_mask_tables.py -- SPEC_23 conditional masking (Cole 2026-11-12, decision 2).

Conditional rule: a read's call at a discriminating position is masked ONLY when its observed
residue equals the germline residue of a confusable partner allele (and differs from its own
assigned allele's germline residue); otherwise it is called normally. Applies at ALL confusable
positions. Both confusable sources are kept (>=97% nt identity; labelled Arm-A gene pairs).
Writes qc/full_depth/confusable_partner_residues.tsv (allele x IMGT pos x partner residue) and the
Omi-32-target check: is any target residue (N31 Y51 G55 F58 [V84] I28 F32) the germline residue of
a confusable partner at that position?  -> qc/full_depth/omi32_target_vs_partner.tsv
Run: germline_reversion env.
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
QCD = cfg.FULL_DEPTH_QC
AMAP = {"HC": {"31": "36", "51": "56", "55": "63", "58": "66", "84": "96"}, "LC": {"28": "29", "32": "38"}}
TARGET = {("HC", "31"): "N", ("HC", "51"): "Y", ("HC", "55"): "G", ("HC", "58"): "F", ("HC", "84"): "V",
          ("LC", "28"): "I", ("LC", "32"): "F"}


def main():
    pm = common.partner_residue_map()
    rows = [{"chain": c, "allele": a, "imgt_pos": p, "partner_aa": aa, "partners": ";".join(sorted(set(al)))}
            for (c, a, p), d in pm.items() for aa, al in d.items()]
    R = pd.DataFrame(rows)
    R.to_csv(QCD / "confusable_partner_residues.tsv", sep="\t", index=False)
    print(f"{len(R)} (allele, position, partner residue) rows; {R.allele.nunique()} alleles")
    G = common.germline_imgt()
    out = []
    for (ck, kn), tgt in TARGET.items():
        ip = AMAP[ck][kn]
        sub = R[(R.chain == ck) & (R.imgt_pos == ip) & (R.partner_aa == tgt)]
        for r in sub.itertuples():
            own = G[(ck, r.allele)]
            ci = own["by_label"].get(ip)
            own_aa = own["aa"][ci] if ci is not None else "-"
            out.append({"chain": ck, "kabat_name": kn, "imgt_pos": ip, "target": tgt, "allele": r.allele,
                        "gene": r.allele.split("*")[0], "own_germline_aa": own_aa, "partners_with_target": r.partners})
    T = pd.DataFrame(out)
    T.to_csv(QCD / "omi32_target_vs_partner.tsv", sep="\t", index=False)
    print("\nOmi-32 TARGET residue == germline residue of a confusable partner (allele loses specific-enrichment calls to masking):")
    if not len(T):
        print("  none")
    else:
        g = T.groupby(["chain", "kabat_name", "target"]).agg(n_alleles=("allele", "nunique"),
                                                              genes=("gene", lambda x: ",".join(sorted(set(x))[:12]))).reset_index()
        print(g.to_string(index=False))
        sc = T[T.allele.str.startswith(("IGHV3-33*", "IGKV3-20*"))]
        print("\nINSIDE THE GERMLINE SCOPE (IGHV3-33* / IGKV3-20* alleles):")
        print(sc.to_string(index=False) if len(sc) else "  none")
        fam = T[T.allele.str.startswith(("IGHV3-", "IGKV3-"))]
        print("\nFAMILY scope alleles affected, by position:")
        print(fam.groupby(["chain", "kabat_name", "target"]).allele.nunique().to_string())


if __name__ == "__main__":
    main()
