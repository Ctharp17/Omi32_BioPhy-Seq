"""
31_residue_usage_evidence.py -- SPEC_31 item D (1c residue usage, OAS) under a call definition.  BioPhy-Seq env.
Purpose.  Same computation as 23p.stage_residues (own germline aa x consensus aa per callable clone: conditional mask + allele screen; primary read set), run on the derived
          table of the definition (23e1 input path swapped in memory).  OAS only (Wu / Cao calls are identical under every definition and 1c is OAS-only).
          Check: C0 reproduces the OAS rows of the existing residue_usage_v2.tsv / residue_usage_v2_donor.tsv exactly (written to qc/full_depth/spec30_31_32/D_check_C0.tsv).
Scopes.   germline, family, broad as 23_common (LC broad = IGKV + IGLV, the scope of the existing table; the C0 check then reproduces it exactly).
Outputs.  result/full_depth/spec31/residue_usage_v2_{calldef}.tsv, residue_usage_v2_donor_{calldef}.tsv.
Usage.    python code/31_residue_usage_evidence.py C0 C1
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from config_import import cfg
import seqproc
P = seqproc._load_module("p23_31d", "23p_display_tables.py")
sys.modules["p23_31d"] = P
common, S, E1, AMAP, OUT = P.common, P.S, P.E1, P.AMAP, P.OUT
_orig = common.scope_pred


def scope_pred(chain):
    d = dict(_orig(chain))
    if chain == "LC":
        d["broad"] = lambda g: g.startswith("IGKV")
    return d


# common.scope_pred NOT patched: the existing residue_usage_v2.tsv uses the 23_common broad scope (LC broad = IGKV + IGLV); the C0 check needs the same rows


def run(calldef):
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    rows, drows = [], []
    for chain in ("HC", "LC"):
        E1.FILES["oas"][chain] = f"spec32/oas_clones_{chain}_{calldef}.parquet"
        df = E1.load("oas", chain, "primary")
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        mem = common.scope_members(df, chain)
        for kn, ip in AMAP[chain].items():
            tgt = common.TARGET[(chain, kn)]
            germ, cons, ok = A[f"germ_{kn}"], A[f"cons_{kn}"], A[f"ok_pos_{kn}"]
            obs = np.where(cons != "", cons, germ)
            for sc, m in mem.items():
                sel = m & ok & (germ != "") & (obs != "")
                d = pd.DataFrame({"germ": germ[sel], "aa": obs[sel], "donor": A["donor"][sel]})
                tot = len(d)
                for (gg, aa), g in d.groupby(["germ", "aa"]):
                    rows.append({"dataset": "oas", "chain": chain, "scope": sc, "kabat_name": kn, "imgt_pos": ip, "own_germline_aa": gg, "aa": aa,
                                 "mutated": bool(gg != aa), "n_clones": len(g), "n_donors": int(g.donor.nunique()), "n_clones_total": tot, "is_omi32_residue": aa == tgt})
                d["mut"] = d.germ != d.aa
                d["omi"] = d.mut & (d.aa == tgt)
                gd = d.groupby("donor").agg(n_total=("mut", "size"), n_mutated=("mut", "sum"), n_omi32=("omi", "sum")).reset_index()
                gd.insert(0, "dataset", "oas"); gd.insert(1, "chain", chain); gd.insert(2, "scope", sc); gd.insert(3, "kabat_name", kn)
                drows.append(gd)
    R, Dn = pd.DataFrame(rows), pd.concat(drows)
    R.insert(0, "calldef", calldef); Dn.insert(0, "calldef", calldef)
    R.to_csv(P.OUT / f"residue_usage_v2_{calldef}.tsv", sep="\t", index=False)
    Dn.to_csv(P.OUT / f"residue_usage_v2_donor_{calldef}.tsv", sep="\t", index=False)
    return R, Dn


if __name__ == "__main__":
    out = {d: run(d) for d in sys.argv[1:]}
    if "C0" in out:
        old = pd.read_csv(OUT / "residue_usage_v2.tsv", sep="\t", keep_default_na=False)
        old = old[old.dataset == "oas"]
        k = ["chain", "scope", "kabat_name", "own_germline_aa", "aa"]
        new0 = out["C0"][0]
        for df_ in (old, new0):
            for c in k:
                df_[c] = df_[c].astype(str)
        m = old.merge(new0, on=k, how="outer", suffixes=("_old", "_new"), indicator=True)
        diff = (m.n_clones_old - m.n_clones_new).abs()
        by = m.assign(d=diff).groupby(["chain", "scope"]).agg(rows=("d", "size"), max_abs_diff=("d", "max"), only_one_side=("_merge", lambda s: int((s != "both").sum())))
        by.to_csv(cfg.FULL_DEPTH_QC / "D_check_C0.tsv", sep="\t")
        print(by.to_string())
