"""
23a5_loops_and_confusables.py -- SPEC_23 conditions 2 and 3 (Cole 2026-11-12).

(2) Loop lengths per allele (IMGT CDR1 = 27-38, CDR2 = 56-65, both chains; the loops
    HC 31 -> H1, HC 51/55/58 -> H2, LC 28/32 -> L1). A sequence whose own loop length
    differs from its assigned allele's has a loop indel and is excluded from calls at
    positions in THAT loop only (applied downstream in 23a7 / 23b-23e).
    -> qc/full_depth/allele_loop_lengths.tsv
(3) Confusable alleles: pairs of same-chain alleles with >= CONFUSABLE_NT_IDENTITY
    V-region nt identity (over IMGT positions < the CDR3 cutoff that both alleles carry;
    >= CONFUSABLE_MIN_COMPARED_NT nt compared) whose germline aa differ (gap vs residue
    counts) at any IMGT position. Reads assigned to either member are masked at those
    positions. -> qc/full_depth/confusable_alleles.tsv (pairs),
       qc/full_depth/confusable_allele_masks.tsv (per allele: positions to mask)
Run: germline_reversion env.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
QCD = cfg.FULL_DEPTH_QC
NT_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
AMAP = {"HC": {"31": "36", "51": "56", "55": "63", "58": "66", "84": "96"}, "LC": {"28": "29", "32": "38"}}


def label_key(l):
    import re
    m = re.match(r"(\d+)([A-Za-z]*)", l)
    return (int(m.group(1)), m.group(2))


def main():
    cfg.ensure_dirs()
    G = common.germline_imgt()
    print(f"{len(G)} alleles with IMGT numbering + nt")
    # ---------------- sanity: nt translation == numbered aa ----------------
    n_bad = 0
    for (ck, a), g in G.items():
        for i, l in enumerate(g["labels"]):
            if l is None:
                continue
            cod = g["nt"][3 * i:3 * i + 3]
            if common.CODON.get(cod, "X") != g["aa"][i]:
                n_bad += 1
                break
    print(f"alleles whose nt translation disagrees with the numbered aa somewhere: {n_bad}")

    # ---------------- (2) loop lengths ----------------
    rows = []
    for (ck, a), g in sorted(G.items()):
        r = {"chain": ck, "allele": a}
        if ck == "HC":
            r["H1_len"] = common.loop_len_of_labels(g["labels"], "H1")
            r["H2_len"] = common.loop_len_of_labels(g["labels"], "H2")
            r["L1_len"] = np.nan
        else:
            r["H1_len"] = r["H2_len"] = np.nan
            r["L1_len"] = common.loop_len_of_labels(g["labels"], "L1")
        rows.append(r)
    LL = pd.DataFrame(rows)
    LL.to_csv(QCD / "allele_loop_lengths.tsv", sep="\t", index=False)
    for who in ("IGHV3-33*01", "IGKV3-20*01", "IGHV3-73*01", "IGKV3-11*01"):
        print(LL[LL.allele == who].to_string(index=False, header=False))
    print("H1 length distribution (HC alleles):", LL[LL.chain == "HC"].H1_len.value_counts().to_dict())
    print("H2 length distribution (HC alleles):", LL[LL.chain == "HC"].H2_len.value_counts().to_dict())
    print("L1 length distribution (LC alleles):", LL[LL.chain == "LC"].L1_len.value_counts().to_dict())

    # ---------------- (3) confusable alleles ----------------
    pair_rows, mask_rows = [], []
    for ck in ("HC", "LC"):
        cutoff = cfg.IMGT_POS_CUTOFF[ck]
        alleles = sorted(a for (c, a) in G if c == ck)
        labels = sorted({l for a in alleles for l in G[(ck, a)]["labels"]
                         if l is not None and label_key(l)[0] < cutoff}, key=label_key)
        lidx = {l: i for i, l in enumerate(labels)}
        nA, nP = len(alleles), len(labels)
        NT = np.full((nA, nP, 3), -1, dtype=np.int8)
        AA = np.full((nA, nP), "-", dtype="<U1")
        for ai, a in enumerate(alleles):
            g = G[(ck, a)]
            for l, ci in g["by_label"].items():
                if l not in lidx:
                    continue
                cod = g["nt"][3 * ci:3 * ci + 3]
                if len(cod) == 3 and all(c in NT_CODE for c in cod):
                    NT[ai, lidx[l]] = [NT_CODE[c] for c in cod]
                    AA[ai, lidx[l]] = g["aa"][ci]
        present = NT[:, :, 0] >= 0
        masks = {a: set() for a in alleles}
        for i in range(nA):
            both = present[i][None, :] & present                     # (nA, nP)
            eq = (NT[i][None, :, :] == NT).all(axis=2) & both         # codon identical
            eq_nt = ((NT[i][None, :, :] == NT) & both[:, :, None]).sum(axis=(1, 2))
            n_cmp = both.sum(axis=1) * 3
            for j in range(i + 1, nA):
                if n_cmp[j] < cfg.CONFUSABLE_MIN_COMPARED_NT:
                    continue
                ident = eq_nt[j] / n_cmp[j]
                ga_, gb_ = alleles[i].split("*")[0], alleles[j].split("*")[0]
                extra = any({ga_, gb_} == set(gp) for gp in cfg.CONFUSABLE_EXTRA_GENE_PAIRS)
                if ident < cfg.CONFUSABLE_NT_IDENTITY and not extra:
                    continue
                # aa differ (gap vs residue counts) where at least one allele has a residue
                diff = (AA[i] != AA[j]) & (present[i] | present[j])
                dpos = [labels[k] for k in np.where(diff)[0]]
                if not dpos:
                    continue
                masks[alleles[i]].update(dpos)
                masks[alleles[j]].update(dpos)
                at = [f"{kn}:{ip}" for kn, ip in AMAP[ck].items() if ip in dpos]
                pair_rows.append({"chain": ck, "allele_a": alleles[i], "allele_b": alleles[j],
                                  "source": ("nt_identity" if ident >= cfg.CONFUSABLE_NT_IDENTITY else "arm_A_empirical_gene_pair"),
                                  "nt_identity": round(float(ident), 4), "n_compared_nt": int(n_cmp[j]),
                                  "n_diff_positions": len(dpos), "diff_positions_imgt": ",".join(dpos),
                                  "diff_at_analysis_positions": ",".join(at),
                                  "aa_changes": ",".join(f"{AA[i][lidx[p]]}{p}{AA[j][lidx[p]]}" for p in dpos)})
        for a in alleles:
            if masks[a]:
                mask_rows.append({"chain": ck, "allele": a, "n_masked_positions": len(masks[a]),
                                  "masked_positions_imgt": ",".join(sorted(masks[a], key=label_key)),
                                  "masked_analysis_positions": ",".join(
                                      f"{kn}:{ip}" for kn, ip in AMAP[ck].items() if ip in masks[a])})
        print(f"  {ck}: {nA} alleles, {nP} positions")
    P = pd.DataFrame(pair_rows)
    M = pd.DataFrame(mask_rows)
    P.to_csv(QCD / "confusable_alleles.tsv", sep="\t", index=False)
    M.to_csv(QCD / "confusable_allele_masks.tsv", sep="\t", index=False)
    print(f"\nconfusable pairs (>= {cfg.CONFUSABLE_NT_IDENTITY:.0%} nt identity or Arm-A gene pair, aa differ): {len(P)} "
          f"({P.source.value_counts().to_dict()}); "
          f"alleles with >=1 masked position: {len(M)}")
    print(P.groupby("chain").size().to_dict())
    must = P[P.allele_a.str.startswith(("IGHV3-72", "IGHV3-73")) & P.allele_b.str.startswith(("IGHV3-72", "IGHV3-73"))]
    print("\nIGHV3-72/73 pairs:")
    print(must[["allele_a", "allele_b", "source", "nt_identity", "diff_at_analysis_positions", "aa_changes"]].to_string(index=False))
    ok = any(("56" in x and "66" in x) for x in must["diff_at_analysis_positions"].str.replace("HC", "").tolist()) \
        if len(must) else False
    has56 = must.diff_at_analysis_positions.str.contains(":56").any() if len(must) else False
    has66 = must.diff_at_analysis_positions.str.contains(":66").any() if len(must) else False
    print(f"CHECK: IGHV3-72/73 appear in confusable pairs with a difference at IMGT 56: {has56}; at IMGT 66: {has66} "
          f"-> {'PASS' if (has56 and has66) else 'FAIL'}")
    # analysis-position summary
    for ck in ("HC", "LC"):
        for kn, ip in AMAP[ck].items():
            n_al = M[(M.chain == ck) & M.masked_analysis_positions.str.contains(f":{ip}(?:,|$)", regex=True)].allele.nunique()
            print(f"  {ck} {kn} (IMGT {ip}): alleles masked at this position = {n_al}")
    if not (has56 and has66):
        sys.exit(2)


if __name__ == "__main__":
    main()
