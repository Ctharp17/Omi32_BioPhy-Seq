"""
33_ising_C1.py -- RUNLIST_33 item 5: the 23g3 offset-Ising cross-check (D9) on the C1 clone table (BioPhy-Seq env; S5F_WINDOW_NORM must be UNSET: the Ising fits use the v1 S5F shares by design).
Imports 23g3 (run_cell, build_design, fit_set, boot_J, offsets_bg, load_payload logic; not edited): same v1 shares, B rules (200 above 100k clones, else 1000), Firth rule, seeds
(RANDOM_SEED + crc32 of the cell key).  OAS only (Wu / Cao calls do not depend on the definition).  LC broad = IGKV only (as 23s).
Cells: positional multivariate; specific multivariate; specific pair (offset and no-offset models), OAS x HC/LC x germline/family/broad.
Usage:  33_ising_C1.py check   C0 table (spec32 C0), OAS LC germline cells vs the existing coupling_ising.tsv rows (J exact; CI exact given the seeds)
        33_ising_C1.py run     C1 table, all OAS cells -> result/full_depth/spec33/coupling_ising_C1.tsv, interaction_ratio_crosscheck_C1.tsv, coupling_J_vs_MH_C1.tsv
"""
import os, sys, time
from multiprocessing import get_context
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
assert os.environ.get("S5F_WINDOW_NORM") != "1", "coupling uses v1 shares by design"
from config_import import cfg
import seqproc
G = seqproc._load_module("g3_c1", "23g3_ising_lbg.py"); sys.modules["g3_c1"] = G
OUT, OUT33 = G.OUT, G.OUT
S, E1, common = G.S, G.E1, G.common
_orig = common.scope_pred


def scope_pred(chain):
    d = dict(_orig(chain))
    if chain == "LC":
        d["broad"] = lambda g: g.startswith("IGKV")
    return d


common.scope_pred = scope_pred


def load_oas(src):
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    share, _ = S.s5f_tables()
    for chain in ("HC", "LC"):
        E1.FILES["oas"][chain] = f"oas_clones_{chain}.parquet" if src == "C0" else f"spec32/oas_clones_{chain}_{src}.parquet"
        df = E1.load("oas", chain, "primary")
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        al = df["v_allele"].to_numpy()
        for kn, ip in G.AMAP[chain].items():
            A[f"sh_{kn}"] = np.nan_to_num(np.array([share.get((a, chain, ip), np.nan) for a in al]))
        G.PAY[("oas", chain)] = (A, common.scope_members(df, chain))
        print(f"  loaded oas {chain} ({src}): {len(df):,} clones", flush=True)


def run_tasks(tasks):
    size = {t: int(G.PAY[(t[0], t[1])][1][t[2]].sum()) for t in tasks}
    tasks = sorted(tasks, key=lambda t: -size[t])
    rows, irows = [], []
    with get_context("fork").Pool(cfg.N_WORKERS) as pool:
        for r, ir, task, secs in pool.imap_unordered(G.run_cell, tasks):
            rows += r; irows += ir
            print(f"  cell {task} {secs:.0f}s ({len(r)} rows)", flush=True)
    return pd.DataFrame(rows), pd.DataFrame(irows)


if __name__ == "__main__":
    mode = sys.argv[1]; t0 = time.time()
    if mode == "check":
        load_oas("C0")
        tasks = [("oas", "LC", "germline", k, d) for k, d in (("positional", "multivariate"), ("specific", "multivariate"), ("specific", "pair"))]
        J, I = run_tasks(tasks)
        ex = pd.read_csv(OUT / "coupling_ising.tsv", sep="\t", float_precision="round_trip")
        ex = ex[(ex.dataset == "oas") & (ex.chain == "LC") & (ex.scope == "germline")]
        key = ["kind", "design", "model", "pair"]
        m = J.merge(ex, on=key, suffixes=("_n", "_o"))
        worst = {c: float(np.nanmax(np.abs(m[c + "_n"] - m[c + "_o"]))) for c in ("J", "ci_low", "ci_high", "n_doubles")}
        print(f"ISING CHECK (C0, OAS LC germline): {len(m)} of {len(J)} rows matched; max |diff| {worst}", flush=True)
        ok = len(m) == len(J) and worst["J"] <= 1e-9 and worst["n_doubles"] == 0
        print("ISING CHECK", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 3)
    load_oas("C1")
    tasks = [("oas", ch, sc, k, d) for ch in ("HC", "LC") for sc in G.PAY[("oas", ch)][1] if G.PAY[("oas", ch)][1][sc].sum() >= 30
             for k, d in (("positional", "multivariate"), ("specific", "multivariate"), ("specific", "pair"))]
    print(f"{len(tasks)} cells", flush=True)
    J, I = run_tasks(tasks)
    J.insert(0, "calldef", "C1"); I.insert(0, "calldef", "C1")
    for name, d in (("coupling_ising_C1.tsv", J), ("interaction_ratio_crosscheck_C1.tsv", I)):
        d.to_csv(OUT33 / (name + ".tmp"), sep="\t", index=False); (OUT33 / (name + ".tmp")).replace(OUT33 / name)
    # J next to MH for the 11 positional pairs (offset model, positional multivariate) + the specific pairs
    fc = pd.read_csv(OUT / "focal30_C1_full.tsv", sep="\t", float_precision="round_trip")
    fc = fc[(fc.dataset == "oas") & (fc.kind == "positional")][["chain", "scope", "pair", "mh_log_or", "ci_low", "ci_high", "pct_short", "n_both"]].rename(columns={"ci_low": "mh_ci_low", "ci_high": "mh_ci_high", "n_both": "mh_n_both"})
    j = J[(J.kind == "positional") & (J.design == "multivariate") & (J.model == "offset")].copy()
    j["pair"] = j.chain + j.pair
    cmp_ = fc.merge(j[["chain", "scope", "pair", "J", "ci_low", "ci_high", "n_doubles", "firth"]].rename(columns={"ci_low": "J_ci_low", "ci_high": "J_ci_high", "J": "J_offset"}), on=["chain", "scope", "pair"], how="left")
    cmp_.to_csv(OUT33 / "coupling_J_vs_MH_C1.tsv", sep="\t", index=False)
    print(cmp_[cmp_.scope == "germline"].round(3).to_string(index=False))
    print(f"ISING C1 done: {len(J)} rows, {time.time() - t0:.0f}s")
