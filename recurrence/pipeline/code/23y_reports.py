"""23y_reports.py -- allele-screen summary, target-residue masking counts, germline-scope I51Y clones (Cole 2026-11-12, items 6, 7, 9)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
AMAP, TARGET = common.AMAP, common.TARGET
pd.set_option("display.width", 260, "display.max_columns", 40, "display.max_colwidth", 60)
INV = {ck: {ip: kn for kn, ip in AMAP[ck].items()} for ck in AMAP}


def main():
    flags = pd.read_csv(QCD / "allele_screen_flags.tsv", sep="\t", dtype={"imgt_pos": str})
    scr = set(zip(flags.donor_id, flags.allele, flags.imgt_pos, flags.aa))
    pm = common.partner_residue_map()
    # ------------------------------------------------ item 6
    at7 = flags[flags.apply(lambda r: r.imgt_pos in AMAP[r.chain].values(), axis=1)].copy()
    at7["kabat_name"] = [INV[r.chain][r.imgt_pos] for r in at7.itertuples()]
    at7.to_csv(QCD / "allele_screen_flags_at_7_positions.tsv", sep="\t", index=False)
    print(f"ALLELE SCREEN: {len(flags)} flags ({flags.donor_id.nunique()} donors, {flags.allele.nunique()} alleles); "
          f"{len(at7)} at the 7 analysis positions; by position: {at7.groupby(['chain','kabat_name']).size().to_dict()}")
    rows, tgt_rows = [], []
    for chain in ("HC", "LC"):
        cols = ["variant", "donor_id", "v_allele", "v_gene", "consensus_mutations"] + [f"{chain}{kn}_cons_mut_aa" for kn in AMAP[chain]]
        t = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=cols).to_pandas()
        t = t[t.variant == "primary"].reset_index(drop=True)
        mem = common.scope_members(t, chain)
        al, dn = t.v_allele.to_numpy(), t.donor_id.to_numpy()
        # per analysis position
        scr7 = {}
        for kn, ip in AMAP[chain].items():
            cons = t[f"{chain}{kn}_cons_mut_aa"].fillna("").to_numpy(object)
            scr7[kn] = np.array([c != "" and (d, a, ip, c) in scr for c, a, d in zip(cons, al, dn)])
            # item 7: target-residue masking
            cm = np.array([c != "" and c in pm.get((chain, a, ip), {}) for c, a in zip(cons, al)])
            is_t = cons == TARGET[(chain, kn)]
            for gene_alleles, g in pd.DataFrame({"allele": al[cm & is_t], "gene": t.v_gene.to_numpy()[cm & is_t]}).groupby(["gene", "allele"]):
                tgt_rows.append({"chain": chain, "kabat_pos": kn, "target": TARGET[(chain, kn)], "gene": gene_alleles[0],
                                 "allele": gene_alleles[1], "n_masked_target_calls": len(g)})
        any7 = np.zeros(len(t), bool)
        for kn in scr7:
            any7 |= scr7[kn]
        # any position (landscape)
        tok = t["consensus_mutations"].str.split(",").explode()
        tok = tok[tok.notna() & (tok != "")]
        flag_any = np.zeros(len(t), bool)
        if len(tok):
            hit = np.array([(dn[i], al[i], tk[1:-1], tk[-1]) in scr for i, tk in zip(tok.index.to_numpy(), tok.to_numpy())])
            flag_any[np.unique(tok.index.to_numpy()[hit])] = True
        for scope, m in mem.items():
            n = int(m.sum())
            r = {"chain": chain, "scope": scope, "n_clones": n, "frac_clones_screened_at_7_positions": float((any7 & m).sum() / n),
                 "n_clones_screened_at_7_positions": int((any7 & m).sum()),
                 "frac_clones_screened_any_position": float((flag_any & m).sum() / n)}
            for kn in scr7:
                r[f"frac_screened_{chain}{kn}"] = float((scr7[kn] & m).sum() / n)
            rows.append(r)
    S = pd.DataFrame(rows)
    S.to_csv(QCD / "allele_screen_clone_impact.tsv", sep="\t", index=False)
    print("\nclones removed by the allele screen, per scope x chain (primary clones):")
    print(S.round(5).to_string(index=False))
    print("\nFLAGS AT THE 7 ANALYSIS POSITIONS:")
    print(at7[["donor_id", "chain", "allele", "kabat_name", "imgt_pos", "germline_aa", "aa", "n_clones_allele", "n_carriers",
               "frac", "n_lowshm_clones", "frac_lowshm"]].sort_values(["chain", "kabat_name", "allele"]).round(3).to_string(index=False))
    # ------------------------------------------------ item 7
    T = pd.DataFrame(tgt_rows)
    T.to_csv(QCD / "target_residue_masked_calls.tsv", sep="\t", index=False)
    fam = T[T.gene.str.startswith(("IGHV3-", "IGKV3-"))]
    print("\nTARGET-RESIDUE MASKED CALLS (consensus residue == Omi-32 target AND == a confusable partner's germline residue), OAS primary:")
    print("  family scope (IGHV3- / IGKV3-):")
    print(fam.groupby(["chain", "kabat_pos", "target", "gene"]).n_masked_target_calls.sum().to_string() if len(fam) else "  none")
    print("  broad scope total by position:", T.groupby(["chain", "kabat_pos", "target"]).n_masked_target_calls.sum().to_dict())
    print("  germline scope (IGHV3-33 / IGKV3-20):",
          int(T[T.gene.isin(["IGHV3-33", "IGKV3-20"])].n_masked_target_calls.sum()))
    # ------------------------------------------------ item 9
    R = pd.read_csv(OUT / "rare_events.tsv", sep="\t", dtype={"germline_codon": str})
    g = R[(R.dataset == "oas") & (R.substitution == "I51Y") & R.v_allele.str.startswith("IGHV3-33")].copy()
    g["codon_path"] = g.germline_codon + "->" + g.observed_codon + " (" + g.min_nt_steps.astype(str) + " nt steps)"
    g["flags"] = np.where(g.cond_masked, "cond_masked ", "") + np.where(g.screen_flag, "screen_flag", "")
    cols = ["donor_id", "study", "n_distinct_seqs", "max_redundancy", "evidence_tier", "v_allele", "codon_path",
            "other_mutations", "flags"]
    g[cols].to_csv(QCD / "i51y_germline_scope_clones.tsv", sep="\t", index=False)
    print(f"\nGERMLINE-SCOPE I51Y CLONES ({len(g)}):")
    print(g[cols].to_string(index=False))
    print("shared donors:", g.donor_id.value_counts()[g.donor_id.value_counts() > 1].to_dict() or "none (every clone is from a different donor)")


if __name__ == "__main__":
    main()
