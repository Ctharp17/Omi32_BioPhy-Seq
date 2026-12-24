"""23y2_handcheck.py -- SPEC_26 verification 4: germline-scope CRP clone_pooled recomputed BY HAND (pandas, independent of 23y2's array code) from the clone table.
(a) clones of the single reference allele only (IGHV3-33*01 / IGKV3-20*01): one codon, CRP = (n_d / n_M) / pi_d exactly;  (b) the whole germline scope with each clone's own allele pi (HC31 has alleles with other codons)
compared with the 23y2 estimate (clone_pooled, evidence all, any start).  S5F_WINDOW_NORM=1."""
import os, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
assert os.environ.get("S5F_WINDOW_NORM") == "1"
E1 = seqproc._load_module("e1h", "23e1_donor_stats.py"); S = E1.S; common = S.common
OUT, CP = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC / "condpref"
pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
_, esub = S.s5f_tables()
ES = pd.Series(esub).rename("e").rename_axis(["allele", "chain", "pos", "dest"]).reset_index()
est = pd.read_csv(OUT / "estimates.tsv", sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
est = est[(est.metric == "crp") & (est.estimator == "clone_pooled") & (est.evidence == "all") & (est.scope == "germline")].set_index(["dataset", "chain", "pos_or_pair"]).estimate
REF = {"HC": "IGHV3-33*01", "LC": "IGKV3-20*01"}
rows = []
for ds in ("oas", "wu", "cao"):
    for chain, kns in (("HC", ["31", "55", "58", "84"]), ("LC", ["28", "32"])):
        df = E1.load(ds, chain, "primary")
        mem = common.scope_members(df, chain)["germline"]
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        for kn in kns:
            ip = S.AMAP[chain][kn]; name = S.SPEC_NAMES[(chain, kn)]; tgt = S.TARGET[(chain, kn)]
            e = ES[(ES.chain == chain) & (ES.pos == ip)].copy()
            e["psum"] = e.groupby("allele").e.transform("sum"); e["pi"] = e.e / e.psum
            lut = e.set_index(["allele", "dest"])
            d = pd.DataFrame({"allele": df.v_allele.to_numpy(), "cons": A[f"cons_{kn}"], "ok": A[f"ok_pos_{kn}"], "mem": mem})
            d = d[d.mem & d.ok & (d.cons != "")]
            d["reach"] = [(a, c) in lut.index and lut.e.get((a, c), 0) > 0 for a, c in zip(d.allele, d.cons)]
            M = d[d.reach]
            for tag, sub in (("single_reference_allele", M[M.allele == REF[chain]]), ("whole_germline_scope_per_allele_pi", M)):
                if len(sub) == 0:
                    continue
                n_M, n_d = len(sub), int((sub.cons == tgt).sum())
                pi = np.array([lut.pi.get((a, tgt), 0.0) for a in sub.allele])
                if tag == "single_reference_allele":
                    hand = (n_d / n_M) / pi[0]; est_ref = n_d / pi.sum() if False else None
                else:
                    hand = n_d / pi.sum()
                rows.append(dict(dataset=ds, chain=chain, substitution=name, variant=tag, n_single_step_mutated=n_M, n_d=n_d, hand_crp=hand, estimate_23y2_clone_pooled=(est.get((ds, chain, name), np.nan) if tag.startswith("whole") else np.nan)))
R = pd.DataFrame(rows)
R["abs_diff_vs_estimate"] = (R.hand_crp - R.estimate_23y2_clone_pooled).abs()
R.to_csv(CP / "crp_hand_check.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(R.round(5).to_string(index=False))
w = R[R.variant.str.startswith("whole")]
print(f"whole germline scope, per-allele pi: max |hand - estimator| = {w.abs_diff_vs_estimate.max():.3e} over {len(w)} cells")
