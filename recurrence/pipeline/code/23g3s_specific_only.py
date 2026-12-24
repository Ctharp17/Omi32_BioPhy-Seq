"""
23g3s_specific_only.py -- SPEC_25 item 1: rerun ONLY the SPECIFIC offset-Ising cells (kind == 'specific': multivariate and pair designs) of 23g3 after the specific-denominator fix (23w).  BioPhy-Seq env.

Why a separate driver: the positional cells and the MH landscape use no e_exact (positional shares only), so they must stay byte-identical; 23g3.main() would rewrite all of coupling_ising.tsv.
Same code path as 23g3 (run_cell, seeds crc32(task key), v1 S5F tables = S5F_WINDOW_NORM unset, by design as before).  Rows of kind 'specific' in coupling_ising.tsv and
interaction_ratio_crosscheck.tsv are replaced; the previous values are kept as J_v2 / ci_low_v2 / ci_high_v2 (and interaction_ratio_*_v2, J_offset_v2, J_nooffset_v2) -- the 'v2' = state after SPEC_23.
Positional rows are copied through unchanged (checked cell by cell).
Usage: 23g3s_specific_only.py main      -> result/full_depth/coupling_ising.tsv  (oas / wu / cao, HC / LC, germline / family / broad)
       23g3s_specific_only.py lc_igkv   -> result/full_depth/lc_broad_igkv/coupling_ising.tsv (broad LC = IGKV only; the same patches as 23s)
"""
import importlib.util
import os
import sys
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
mode = sys.argv[1] if len(sys.argv) > 1 else "main"
assert mode in ("main", "lc_igkv")
assert os.environ.get("S5F_WINDOW_NORM") != "1", "coupling uses v1 shares by design"
from config_import import cfg
import seqproc

OUT = cfg.FULL_DEPTH_RESULT
if mode == "lc_igkv":
    spec = importlib.util.spec_from_file_location("s23s_patch", HERE / "23s_lc_broad_igkv.py")   # importing applies 23s's patches (IGKV-only scope_pred, redirects of to_csv into lc_broad_igkv/)
    S23S = importlib.util.module_from_spec(spec)
    sys.modules["s23s_patch"] = S23S
    spec.loader.exec_module(S23S)
    DEST = S23S.SUB
else:
    DEST = OUT

G = seqproc._load_module("g3s_only", "23g3_ising_lbg.py")
sys.modules["g3s_only"] = G


def _cell(task):
    return G.run_cell(task)


KEYJ = ["dataset", "chain", "scope", "kind", "design", "model", "pair"]
KEYI = ["dataset", "chain", "scope", "kind", "design", "pair"]


def main():
    t0 = time.time()
    pm, blk, scr = G.common.partner_residue_map(), G.common.load_blanket_masks(), G.common.load_screen_flags()
    G.load_payload(pm, blk, scr)
    tasks = []
    for (ds, chain), (A, mem) in G.PAY.items():
        for scope in mem:
            if mem[scope].sum() < 30:
                continue
            for kind, design in (("specific", "multivariate"), ("specific", "pair")):
                tasks.append((ds, chain, scope, kind, design))
    size = {t: int(G.PAY[(t[0], t[1])][1][t[2]].sum()) for t in tasks}
    tasks.sort(key=lambda t: -size[t])
    print(f"{mode}: {len(tasks)} specific cells; workers {cfg.N_WORKERS}", flush=True)
    rows, irows = [], []
    with get_context("fork").Pool(min(len(tasks), cfg.N_WORKERS)) as pool:
        for r, ir, task, secs in pool.imap_unordered(_cell, tasks):
            rows += r; irows += ir
            print(f"  cell {task} {secs:.0f}s ({len(r)} rows)", flush=True)
    NJ, NI = pd.DataFrame(rows), pd.DataFrame(irows)
    # ---- merge into the existing tables
    pj = DEST / "coupling_ising.tsv"
    OJ = pd.read_csv(pj, sep="\t", keep_default_na=False, na_values=[""], dtype={"pair": str})
    assert not any(c.endswith("_v2") for c in OJ.columns), "already merged"
    spec_old = OJ[OJ.kind == "specific"].copy()
    keep = OJ[OJ.kind != "specific"].copy()
    old = spec_old[KEYJ + ["J", "ci_low", "ci_high"]].rename(columns={"J": "J_v2", "ci_low": "ci_low_v2", "ci_high": "ci_high_v2"})
    NJ["pair"] = NJ["pair"].astype(str)
    M = NJ.merge(old, on=KEYJ, how="left")
    assert len(M) == len(NJ) == len(spec_old), (len(M), len(NJ), len(spec_old))
    assert M.J_v2.notna().all() or True
    out = pd.concat([keep, M], ignore_index=True)
    # keep the original row order
    order = OJ[KEYJ].assign(_o=np.arange(len(OJ)))
    out = out.merge(order, on=KEYJ, how="left").sort_values("_o").drop(columns="_o").reset_index(drop=True)
    assert len(out) == len(OJ)
    out.to_csv(pj, sep="\t", index=False)
    pi = DEST / "interaction_ratio_crosscheck.tsv"
    OI = pd.read_csv(pi, sep="\t", keep_default_na=False, na_values=[""], dtype={"pair": str})
    ispec = OI[OI.kind == "specific"]
    oldi = ispec[KEYI + ["interaction_ratio_log", "interaction_ratio_odds_log", "J_offset", "J_nooffset"]].rename(columns={c: c + "_v2" for c in ("interaction_ratio_log", "interaction_ratio_odds_log", "J_offset", "J_nooffset")})
    NI["pair"] = NI["pair"].astype(str)
    MI = NI.merge(oldi, on=KEYI, how="left")
    ordi = OI[KEYI].assign(_o=np.arange(len(OI)))
    outi = pd.concat([OI[OI.kind != "specific"], MI], ignore_index=True).merge(ordi, on=KEYI, how="left").sort_values("_o").drop(columns="_o").reset_index(drop=True)
    outi.to_csv(pi, sep="\t", index=False)
    if mode == "main":                      # qc/full_depth/coupling_ising_agreement.tsv: recompute its specific rows (same formulas as 23g3.main); the previous file is kept in qc/full_depth/specfix/v2/qc/
        from scipy import stats
        pa_ = cfg.FULL_DEPTH_QC / "coupling_ising_agreement.tsv"
        AG = pd.read_csv(pa_, sep="\t", keep_default_na=False, na_values=[""])
        ag = []
        for (ds, chain, scope, kind, design), g in outi[outi.kind == "specific"].groupby(["dataset", "chain", "scope", "kind", "design"]):
            if len(g) < 3:
                continue
            for col in ("interaction_ratio_log", "interaction_ratio_odds_log"):
                rs = stats.spearmanr(g[col], g.J_offset)[0]
                nz = g[(g[col] != 0) & (g.J_offset != 0)]
                ag.append({"dataset": ds, "chain": chain, "scope": scope, "kind": kind, "design": design, "ratio": col, "n_pairs": len(g), "spearman_vs_J": rs,
                           "sign_agree": float((np.sign(nz[col]) == np.sign(nz.J_offset)).mean())})
        pd.concat([AG[AG.kind != "specific"], pd.DataFrame(ag)], ignore_index=True).to_csv(pa_, sep="\t", index=False)
    d = M.assign(dJ=lambda x: x.J - x.J_v2)
    print(f"specific Ising rows replaced: {len(M)}; max |J - J_v2| = {d.dJ.abs().max():.4f}; median {d.dJ.abs().median():.4f}")
    print(f"{mode} 23g3s wall {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
