"""
23n_multihit_diagnosis.py -- multi-hit diagnosis (Cole 2026-11-12).  BioPhy-Seq env; needs qc/full_depth/allele_screen_nt.tsv (23m2 extract).
(a) For every focal codon (7 positions) and scope, the nt patterns (germline codon > consensus codon) of positional events with >= 2 nt changes:
    which nt changes are synonymous / nonsynonymous when applied ALONE to the germline codon, n clones, n donors, the largest fraction of any one donor's
    clones (callable, same germline codon, donors with >= 10 such clones) that carry the pattern and that donor's low-SHM (n_mutations <= 2) prevalence,
    and how many of the pattern's clones the nt-level allele screen flags.  -> qc/full_depth/multihit_patterns.tsv
(c) multihit_positional_fractions before / after the nt-level screen (flagged donor x allele x codon x pattern combinations removed from events),
    side by side, and the share of >= 2-nt events explained by screened patterns.  -> result/full_depth/multihit_positional_fractions_v2.tsv
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

M = seqproc._load_module("m23n", "23m_multihit_baseline.py")
S = seqproc._load_module("s23n", "23_stats.py")
E1 = seqproc._load_module("e1n", "23e1_donor_stats.py")
common = M.common
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
HAM, AA, CIDX = M.HAM, M.AA, M.CIDX
SCOPES = M.SCOPES


def describe(g, o):
    parts, nsyn, nns = [], 0, 0
    for j in range(3):
        if g[j] != o[j]:
            alone = g[:j] + o[j] + g[j + 1:]
            a0, a1 = M.CODON.get(g, "?"), M.CODON.get(alone, "?")
            syn = a0 == a1
            nsyn += syn
            nns += (not syn)
            parts.append(f"nt{j + 1} {g[j]}>{o[j]} ({'syn' if syn else 'nonsyn ' + a0 + '>' + a1})")
    return "; ".join(parts), nsyn, nns


def main():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    flags = pd.read_csv(QCD / "allele_screen_nt.tsv", sep="\t")
    pat_rows, frac_rows = [], []
    for chain in ("HC", "LC"):
        df = E1.load("oas", chain, "primary")
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        cols = ["clone_id", "variant"] + [f"{chain}{kn}_{s}" for kn in S.AMAP[chain] for s in ("germ_codon", "obs_codon")]
        ex = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=cols).to_pandas()
        ex = ex[ex.variant == "primary"].set_index("clone_id").reindex(df.clone_id)
        mem = common.scope_members(df, chain)
        donor, al = df.donor_id.to_numpy(), df.v_allele.to_numpy()
        low = df.n_mutations.to_numpy() <= 2
        fl = flags[flags.chain == chain]
        for kn, ip in S.AMAP[chain].items():
            pos = int(ip)
            f = fl[fl.imgt_pos == pos]
            fk = set(zip(f.donor_id, f.allele, f.germline_codon, f.observed_codon))
            g = ex[f"{chain}{kn}_germ_codon"].fillna("").to_numpy()
            o = ex[f"{chain}{kn}_obs_codon"].fillna("").to_numpy()
            ev = A[f"y_pos_{kn}"] > 0
            k = np.array([HAM[CIDX[a], CIDX[b]] if (a in CIDX and b in CIDX) else -1 for a, b in zip(g, o)])
            flagged = np.array([(d, a, gg, oo) in fk for d, a, gg, oo in zip(donor, al, g, o)]) & ev
            call = A[f"ok_pos_{kn}"]
            for sc in SCOPES:
                m = mem[sc]
                sel = ev & m & (k >= 0)
                n = int(sel.sum())
                if not n:
                    continue
                kk = k[sel]
                keep = sel & ~flagged
                kk2 = k[keep]
                ge2, ge3 = int((kk >= 2).sum()), int((kk >= 3).sum())
                ge2a, ge3a = int((kk2 >= 2).sum()), int((kk2 >= 3).sum())
                frac_rows.append({"chain": chain, "position": f"{chain}{kn}", "scope": sc, "n_events_before": n, "frac_ge2nt_before": ge2 / n, "frac_ge3nt_before": ge3 / n,
                                  "n_events_after": int(keep.sum()), "frac_ge2nt_after": ge2a / max(keep.sum(), 1), "frac_ge3nt_after": ge3a / max(keep.sum(), 1),
                                  "n_events_flagged": int((sel & flagged).sum()), "share_events_flagged": float((sel & flagged).sum() / n),
                                  "n_ge2nt_before": ge2, "n_ge2nt_flagged": int(((kk >= 2) & flagged[sel]).sum()),
                                  "share_ge2nt_explained_by_screen": float(((kk >= 2) & flagged[sel]).sum() / max(ge2, 1))})
                # ---- patterns (a) ----
                base = m & call & (g != "")
                bd = pd.DataFrame({"donor": donor[base], "g": g[base], "low": low[base]})
                nb = bd.groupby(["donor", "g"]).size()
                nbl = bd[bd.low].groupby(["donor", "g"]).size()
                ev2 = sel & (k >= 2)
                pdf = pd.DataFrame({"donor": donor[ev2], "g": g[ev2], "o": o[ev2], "low": low[ev2], "flag": flagged[ev2]})
                for (gg, oo), grp in pdf.groupby(["g", "o"]):
                    if len(grp) < 3:
                        continue
                    dn = grp.groupby("donor").size()
                    fr = pd.Series({d: c / nb.get((d, gg), np.nan) for d, c in dn.items() if nb.get((d, gg), 0) >= 10})
                    top = fr.idxmax() if len(fr) else None
                    tl = int(grp[(grp.donor == top) & grp.low].shape[0]) if top is not None else 0
                    desc, nsyn, nns = describe(gg, oo)
                    pat_rows.append({"chain": chain, "position": f"{chain}{kn}", "imgt_pos": pos, "scope": sc, "germline_codon": gg, "observed_codon": oo,
                                     "k_nt": int(HAM[CIDX[gg], CIDX[oo]]), "germline_aa": M.CODON.get(gg), "observed_aa": M.CODON.get(oo), "nt_changes_alone": desc,
                                     "n_syn_changes": nsyn, "n_nonsyn_changes": nns, "n_clones": len(grp), "n_donors": int(dn.shape[0]),
                                     "top_donor": top, "max_donor_fraction": float(fr.max()) if len(fr) else np.nan,
                                     "n_donor_clones_same_germline_codon": int(nb.get((top, gg), 0)) if top is not None else 0,
                                     "top_donor_lowSHM_clones_with_pattern": tl,
                                     "top_donor_lowSHM_prevalence": (tl / nbl.get((top, gg), np.nan)) if top is not None and nbl.get((top, gg), 0) > 0 else np.nan,
                                     "top_donor_lowSHM_clones_total": int(nbl.get((top, gg), 0)) if top is not None else 0,
                                     "n_clones_flagged_nt_screen": int(grp.flag.sum())})
        print(f"  {chain} done", flush=True)
    P = pd.DataFrame(pat_rows)
    P.to_csv(QCD / "multihit_patterns.tsv", sep="\t", index=False)
    F = pd.DataFrame(frac_rows)
    F.to_csv(OUT / "multihit_positional_fractions_v2.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(F.assign(**{c: (F[c] * 100).round(1) for c in F.columns if c.startswith(("frac_", "share_"))}).drop(columns=["chain"]).to_string(index=False))
    print("\nTop >=2-nt patterns, germline scope (by clones):")
    g = P[P.scope == "germline"].sort_values(["position", "n_clones"], ascending=[True, False]).groupby("position").head(4)
    print(g[["position", "germline_codon", "observed_codon", "nt_changes_alone", "n_clones", "n_donors", "max_donor_fraction", "top_donor_lowSHM_prevalence", "n_clones_flagged_nt_screen"]].round(3).to_string(index=False))
    mx = F[(F.scope == "germline") & (F.chain == "HC")]
    print("\nHC germline frac >=2nt after screen:", mx.set_index("position").frac_ge2nt_after.round(3).to_dict(), "-> any > 15%:", bool((mx.frac_ge2nt_after > 0.15).any()))


if __name__ == "__main__":
    main()
