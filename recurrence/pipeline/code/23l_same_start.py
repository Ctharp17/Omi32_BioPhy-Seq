"""
23l_same_start.py -- specific enrichment restricted to clones whose GERMLINE residue equals Omi-32's germline residue (S31, S55, Y58, A84; V28, Y32),
i.e. the same starting residue as the Omi-32 antibody (Cole 2026-11-12, 1b toggle START_RESIDUE='omi32_germline').  BioPhy-Seq env.
Same eligible set as the specific metric (single-step accessible, callable, scope) intersected with germ_aa == the Omi-32 germline residue;
same estimators and CIs as 23e2 (process_group reused unchanged: clone_pooled, donor_balanced (>= MIN_CLONES_PER_DONOR), two_stage_dl,
glmm_marginal/conditional (quadrature ML, donor bootstrap with refit), VB comparison).  OAS and Wu: evidence all and strict; Cao: all (clone_pooled).
Output: result/full_depth/estimates_same_start.tsv (estimates.tsv columns + start_residue_filter, n_clones_any_start, same_start_fraction)
"""
import sys
import time
import warnings
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

E2 = seqproc._load_module("e2s", "23e2_estimators.py")
E1 = seqproc._load_module("e1s", "23e1_donor_stats.py")
S = E2.S
common = S.common
OUT = cfg.FULL_DEPTH_RESULT
XW = pd.read_csv(cfg.FULL_DEPTH_QC / "omi32_kabat_imgt_crosswalk.tsv", sep="\t", dtype=str)
SUBS = [("HC", "31"), ("HC", "55"), ("HC", "58"), ("HC", "84"), ("LC", "28"), ("LC", "32")]
GERM = {(c, k): XW[(XW.chain == c) & (XW.kabat_pos == k)].germline_aa.iloc[0] for c, k in SUBS}


def run_group(args):
    return E2.process_group(args)


def main():
    t0 = time.time()
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    groups, meta = [], {}
    for ds in ("oas", "wu", "cao"):
        for chain in ("HC", "LC"):
            df = E1.load(ds, chain, "primary")
            if df.empty:
                continue
            mem = common.scope_members(df, chain)
            for ev in (("all", "strict") if ds != "cao" else ("all",)):
                A = S.clone_arrays(df, chain, ev, "conditional", pm, blk, scr)
                for c, kn in [s for s in SUBS if s[0] == chain]:
                    name = S.SPEC_NAMES[(c, kn)]
                    for sc, sm in mem.items():
                        base = S.donor_sums(A, sm, "specific", [kn])
                        same = S.donor_sums(A, sm & (A[f"germ_{kn}"] == GERM[(c, kn)]), "specific", [kn])
                        if len(same) == 0:
                            continue
                        key = (ds, c, sc, ev, "primary", "conditional", "main", "specific", name)
                        groups.append((key, same["O"].to_numpy(float), same["E"].to_numpy(float), same["n"].to_numpy(float), same["nseq"].to_numpy(float)))
                        meta[key] = (int(base["n"].sum()), int(same["n"].sum()))
            print(f"  loaded {ds} {chain}  {time.time() - t0:.0f}s", flush=True)
    print(f"{len(groups)} groups", flush=True)
    rows = []
    with get_context("fork").Pool(4) as pool:
        for r, g in zip(pool.imap(run_group, groups, chunksize=1), groups):
            key = g[0]
            for x in r:
                x["start_residue_filter"] = f"germline_aa={GERM[(key[1], [k for c, k in SUBS if c == key[1] and S.SPEC_NAMES[(c, k)] == key[8]][0])]}"
                x["n_clones_any_start"], x["n_clones"] = meta[key]
                x["same_start_fraction"] = meta[key][1] / meta[key][0] if meta[key][0] else np.nan
            rows.extend(r)
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "estimates_same_start.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 20)
    s = T[(T.estimator.isin(["glmm_marginal", "clone_pooled"])) & (T.evidence == "all") & (T.dataset == "oas")]
    print(s[["scope", "pos_or_pair", "estimator", "estimate", "ci_low", "ci_high", "n_clones", "same_start_fraction"]].round(3).sort_values(["pos_or_pair", "scope", "estimator"]).to_string(index=False))
    print(f"23l wall {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
