"""
23i_codon_paths.py -- SPEC_23 "codon paths for panel 1d".  BioPhy-Seq (or any) env; no ANARCI needed.
For the 7 Omi-32 substitutions on IGHV3-33*01 (HC 31/51/55/58/84) and IGKV3-20*01 (LC 28/32): germline codon, every MINIMAL
nt path (all orderings of the differing nt) to every codon of the Omi-32 residue, the intermediate codon and aa at each step,
the S5F mutability of each step's site (central nt of its 5-mer; germline context, and context after the earlier steps), the
S5F substitution probability germline-context nt -> new nt, and the number of steps.  S5F tables: HH_S5F (HC), HKL_S5F (LC)
as in 08 / 23a6.  Stop-codon intermediates are kept and flagged (a path through a stop is not viable in a productive clone).
Output: result/full_depth/codon_paths.tsv (one row per path step), result/full_depth/codon_paths_summary.tsv (one row per path)
"""
import itertools
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
d08 = seqproc._load_module("d08", "08_targeting_null.py")
CODON = common.CODON
G = common.germline_imgt()
OUT = cfg.FULL_DEPTH_RESULT
SITES = [("HC", "IGHV3-33*01", "31", "36"), ("HC", "IGHV3-33*01", "51", "56"), ("HC", "IGHV3-33*01", "55", "63"),
         ("HC", "IGHV3-33*01", "58", "66"), ("HC", "IGHV3-33*01", "84", "96"),
         ("LC", "IGKV3-20*01", "28", "29"), ("LC", "IGKV3-20*01", "32", "38")]
XW = pd.read_csv(cfg.FULL_DEPTH_QC / "omi32_kabat_imgt_crosswalk.tsv", sep="\t", dtype=str)


def aa_of(c):
    return CODON.get(c, "X")


def main():
    steps, paths = [], []
    for chain, allele, kabat, imgt in SITES:
        g = G[(chain, allele)]
        seq = g["nt"].upper()
        ci = g["by_label"][imgt]
        gcod = seq[ci * 3:ci * 3 + 3]
        x = XW[(XW.chain == chain) & (XW.kabat_pos == kabat)].iloc[0]
        g_aa, o_aa = x.germline_aa, x.omi32_aa
        assert aa_of(gcod) == g_aa, (chain, kabat, gcod, g_aa)
        mut, sub = d08.get_s5f(chain)
        targets = [c for c in CODON if aa_of(c) == o_aa]
        dmin = min(sum(a != b for a, b in zip(gcod, c)) for c in targets)
        for tcod in targets:
            diff = [j for j in range(3) if gcod[j] != tcod[j]]
            if len(diff) != dmin:
                continue
            for order in itertools.permutations(diff):
                cur = list(gcod)
                ctx_seq = list(seq)
                pid = f"{chain}{kabat}_{gcod}>{tcod}_{''.join(str(o + 1) for o in order)}"
                tot_germ = 1.0
                for s, j in enumerate(order, 1):
                    nt_i = ci * 3 + j
                    gctx = d08.ctx5(seq, nt_i)
                    cctx = d08.ctx5("".join(ctx_seq), nt_i)
                    new_nt = tcod[j]
                    prev = "".join(cur)
                    cur[j] = new_nt
                    ctx_seq[nt_i] = new_nt
                    inter = "".join(cur)
                    mg = mut.get(gctx, float("nan"))
                    mc = mut.get(cctx, float("nan"))
                    sg = float(sub.loc[new_nt, gctx]) if gctx in sub.columns and new_nt in sub.index else float("nan")
                    steps.append({"chain": chain, "allele": allele, "kabat_pos": kabat, "imgt_pos": imgt, "germline_aa": g_aa,
                                  "omi32_aa": o_aa, "germline_codon": gcod, "target_codon": tcod, "n_steps": dmin, "path_id": pid,
                                  "step": s, "codon_pos_mutated": j + 1, "nt_from": gcod[j], "nt_to": new_nt,
                                  "codon_before": prev, "codon_after": inter, "aa_after": aa_of(inter),
                                  "intermediate_is_stop": aa_of(inter) == "*" and s < dmin,
                                  "context5_germline": gctx, "S5F_mutability_germline_ctx": mg,
                                  "context5_current": cctx, "S5F_mutability_current_ctx": mc,
                                  "S5F_subst_prob_germline_ctx": sg})
                    tot_germ *= mg * sg
                paths.append({"path_id": pid, "chain": chain, "kabat_pos": kabat, "imgt_pos": imgt, "germline_aa": g_aa, "omi32_aa": o_aa,
                              "germline_codon": gcod, "target_codon": tcod, "n_steps": dmin, "order": "-".join(str(o + 1) for o in order),
                              "intermediate_aas": ">".join(aa_of("".join(c)) for c in
                                                           [[(tcod[k] if k in order[:s] else gcod[k]) for k in range(3)] for s in range(1, dmin)]),
                              "any_stop_intermediate": any(r["intermediate_is_stop"] for r in steps if r["path_id"] == pid),
                              "product_mutability_x_subst_germline_ctx": tot_germ})
    S = pd.DataFrame(steps)
    P = pd.DataFrame(paths)
    S.to_csv(OUT / "codon_paths.tsv", sep="\t", index=False)
    P.to_csv(OUT / "codon_paths_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 20)
    print(P.groupby(["chain", "kabat_pos", "germline_codon", "omi32_aa"]).agg(n_paths=("path_id", "size"), n_steps=("n_steps", "first"),
          target_codons=("target_codon", lambda s: ",".join(sorted(set(s))))).to_string())
    print(f"{len(S)} step rows, {len(P)} paths")


if __name__ == "__main__":
    main()
