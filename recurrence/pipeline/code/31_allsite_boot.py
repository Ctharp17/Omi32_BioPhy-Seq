"""
31_allsite_boot.py -- SPEC_31 Phase 5 (C1 only): all-site percentile bootstraps (+ broad mode) for the Omi-32 sites / substitutions.  BioPhy-Seq env.
Purpose.  Same engine as 31_allsite_evidence (23t Chain on the derived C1 table, estimate_tables point estimates) plus the 23t percentile bootstrap:
          B_PCT = 200 SHARED donor resamples, glmm_marginal refit at every site / substitution, 2.5-97.5% percentile CIs of the overall / within-class / within-region
          percentiles (IMGT and Kabat region schemes).  Metrics: positional_glmm_marginal, specific_glmm_marginal, specific_normalized_glmm_marginal.
          (CRP is not ranked/bootstrapped: Cole 2026-11-16, CRP percentiles are unequal across destinations; silent / R-S out of scope.)
Modes.    std   = germline + family (as the default tables);  broad = HC all IGHV, LC all IGKV, positional + specific only (23t ALLSITE_BROAD rules).
Outputs.  result/full_depth/spec31/all_site_percentiles_boot_C1_{std|broad}.tsv, all_site_positional_C1_broad.tsv, all_site_specific_C1_broad.tsv (broad mode only).
Usage.    python code/31_allsite_boot.py std | broad
"""
import os, sys
MODE = sys.argv[1] if len(sys.argv) > 1 else "std"
os.environ["S5F_WINDOW_NORM"] = "1"
if MODE == "broad":
    os.environ["ALLSITE_BROAD"] = "1"
else:
    os.environ.pop("ALLSITE_BROAD", None)
import time, warnings
from multiprocessing import get_context
from pathlib import Path
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

T = seqproc._load_module("t23_31b", "23t_all_site_enrichment.py")
sys.modules["t23_31b"] = T
T.NO_SILENT = True
SC = ("broad",) if MODE == "broad" else ("germline", "family")
T.BROAD = MODE == "broad"
T.SCOPES_RUN = SC
T.SCOPES = SC
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SP31, WORK = OUT, QCD
B_PCT = 200


def log(m):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [31b] {m}"
    print(line, flush=True)
    with open(WORK / "run.log", "a") as fh:
        fh.write(line + "\n")


def labels(rg, ps):
    return {f"{k}_{s}": np.array([rg.loc[p, f"{k}_{s}"] if p in rg.index else "?" for p in ps]) for k in ("region", "class") for s in ("imgt", "kabat")}


def main():
    T.E1.FILES["oas"]
    rg_all = pd.read_csv(OUT / "region_scheme_imgt_to_kabat.tsv", sep="\t", dtype={"imgt_pos": str})
    rmap = {ch: g.assign(p=g.imgt_pos.astype(int)).set_index("p") for ch, g in rg_all.groupby("chain")}
    t0 = time.time()
    rows, Ps_all, Ss_all = [], [], []
    for chain in ("HC", "LC"):
        T.E1.FILES["oas"][chain] = f"spec32/oas_clones_{chain}_C1.parquet"
        C, DATA, kab_of, germ_ref = T.run_chain(chain)
        P, Sb = T.estimate_tables(chain, C, DATA, kab_of, germ_ref)
        Ps_all.append(P); Ss_all.append(Sb)
        rg = rmap[chain]
        for sc in SC:
            D = DATA[sc]
            Ps = P[P.scope == sc].set_index("imgt_pos")
            Ss = Sb[Sb.scope == sc].set_index(["imgt_pos", "dest_aa"])
            pos_list = sorted(p for p in Ps.index if Ps.loc[p, "n_clones"] > 0)
            sub_list = sorted(Ss.index.tolist())
            mats = {"R": ([D["pos"][p][1] for p in pos_list], [D["pos"][p][2] for p in pos_list]),
                    "SP": ([D["sub"][k][1] for k in sub_list], [D["sub"][k][2] for k in sub_list])}
            dmask = np.zeros(C.D, bool)
            for p in pos_list:
                dmask |= D["pos"][p][0] > 0
            didx = np.flatnonzero(dmask)
            rng = np.random.default_rng(cfg.RANDOM_SEED + 77 + (1 if chain == "LC" else 0) + ({"family": 10, "broad": 20}.get(sc, 0)))
            idxs = [didx[rng.integers(0, len(didx), len(didx))] for _ in range(B_PCT)]
            T._BS["mats"], T._BS["idx"] = mats, idxs
            with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
                reps = pool.map(T._boot_rep, [(b,) for b in range(B_PCT)], chunksize=4)
            R_b, SP_b = np.stack([r["R"] for r in reps]), np.stack([r["SP"] for r in reps])
            pidx = {p: i for i, p in enumerate(pos_list)}
            Rb_at_sub = np.stack([R_b[:, pidx[k[0]]] if k[0] in pidx else np.full(B_PCT, np.nan) for k in sub_list], axis=1)
            NORM_b = SP_b / Rb_at_sub
            kept_pos = np.array([Ps.loc[p, "E_R"] >= T.MIN_EXPECTED for p in pos_list])
            kept_sub = np.array([Ss.loc[k, "kept"] for k in sub_list])
            lp, ls = labels(rg, pos_list), labels(rg, [k[0] for k in sub_list])
            specs = [("positional_glmm_marginal", np.array([Ps.loc[p, "enr_R_glmm_marginal"] for p in pos_list]), kept_pos, R_b, "pos", pos_list, lp),
                     ("specific_glmm_marginal", np.array([Ss.loc[k, "enr_glmm_marginal"] for k in sub_list]), kept_sub, SP_b, "sub", sub_list, ls),
                     ("specific_normalized_glmm_marginal", np.array([Ss.loc[k, "norm_glmm_marginal"] for k in sub_list]), kept_sub, NORM_b, "sub", sub_list, ls)]
            for qname, vals, ok, bv, typ, lst, lab in specs:
                for i, k in enumerate(lst):
                    p, d = (k, "") if typ == "pos" else k
                    if typ == "pos":
                        if (chain, p) not in T.OMI_POS: continue
                        name = f"{chain}{T.OMI_POS[(chain, p)]}"
                    else:
                        name = T.OMI_SUB.get((chain, p, d), "")
                        if not name: continue

                    def one(vec):
                        sel = ok & np.isfinite(vec); sel_i = sel.copy(); sel_i[i] = False; x = vec[i]
                        out = [T.pct_rank(vec[sel_i], x)]
                        for s in ("imgt", "kabat"):
                            out.append(T.pct_rank(vec[sel_i & (lab[f"class_{s}"] == lab[f"class_{s}"][i])], x))
                            out.append(T.pct_rank(vec[sel_i & (lab[f"region_{s}"] == lab[f"region_{s}"][i])], x))
                        return out
                    pt = one(vals)
                    bb = np.array([one(bv[b]) for b in range(B_PCT)])
                    names = ["overall", "within_class_imgt", "within_region_imgt", "within_class_kabat", "within_region_kabat"]
                    r = dict(calldef="C1", table="omi32", chain=chain, scope=sc, metric=qname, item=name, imgt_pos=p, dest_aa=d, value=vals[i],
                             rank_set_n=int((ok & np.isfinite(vals)).sum()), item_in_rank_set=bool(ok[i] and np.isfinite(vals[i])), n_boot=B_PCT)
                    for j, nm in enumerate(names):
                        r[f"pctile_{nm}"] = pt[j]
                        good = np.isfinite(bb[:, j])
                        r[f"pctile_{nm}_ci_low"] = float(np.percentile(bb[good, j], 2.5)) if good.sum() >= 50 else np.nan
                        r[f"pctile_{nm}_ci_high"] = float(np.percentile(bb[good, j], 97.5)) if good.sum() >= 50 else np.nan
                    rows.append(r)
            log(f"  all-site boot {MODE} {chain} {sc}: {len(pos_list)} positions, {len(sub_list)} substitutions, B={B_PCT}, {time.time() - t0:.0f}s")
    pd.DataFrame(rows).to_csv(SP31 / f"all_site_percentiles_boot_C1_{MODE}.tsv", sep="\t", index=False)
    if MODE == "broad":
        for df_, nm in ((pd.concat(Ps_all, ignore_index=True), "positional"), (pd.concat(Ss_all, ignore_index=True), "specific")):
            df_.insert(0, "calldef", "C1")
            df_.to_csv(SP31 / f"all_site_{nm}_C1_broad.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
