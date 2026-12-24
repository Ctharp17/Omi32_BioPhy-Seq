"""
23f_depth_analyses.py -- SPEC_23: does depth matter? (BioPhy-Seq env; GLMM fits)

1. RAREFACTION. For each OAS donor, subsample the donor's clones (within the scope) at 50, 100, 300, 1000, 3000
   and all (RAREFACTION_REPS = 20 seeded reps each; 'all' is deterministic). Depth is a CAP: a donor with fewer
   clones than the depth contributes all of them, so the donor set is the same at every depth and the curve
   reflects depth, not donor composition (a design choice -- dropping donors below the depth would change the
   donor set with depth). Recomputes the focal single-mutation estimates (positional + specific at 51/55/58 HC,
   28/32 LC) and the 4 focal positional couplings with donor_balanced and glmm_marginal (deterministic quadrature-ML donor-level
   GLMM, 23_glmm_quad) from per-donor sums. PRIMARY read set, conditional mask, evidence all.
   -> rarefaction.tsv (per rep) and rarefaction_summary.tsv (median, 2.5-97.5% over reps; 'levels off by ~100
   clones per donor' printed from |median(depth 100)/value(all) - 1| and the same at 300).
2. DEPTH TERTILES. Donors split by clone count (per scope, over the scope's clones) into tertiles; estimates
   (donor_balanced, glmm_marginal) within each tertile; repeated WITHIN STUDY for studies with >= 6 donors
   (depth is confounded with study and protocol). Uses result/full_depth/donor_stats.parquet.
   -> depth_tertiles.tsv
"""
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

S = seqproc._load_module("s23", "23_stats.py")
GQ = seqproc._load_module("gq", "23_glmm_quad.py")
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
AMAP = S.AMAP
Z = 1.959963984540054


def focal_metrics(chain):
    return [m for m in S.metric_list(chain)
            if (m[0] in ("positional", "specific") and m[2][0] in S.FOCAL_POS[chain])
            or (m[0] == "pair_positional" and (chain, m[2][0], m[2][1]) in S.common.FOCAL_PAIRS)]


def est_from_sums(O, E, n, log):
    """donor_balanced and glmm_marginal from per-donor sums."""
    out = {}
    kp = n >= cfg.MIN_CLONES_PER_DONOR      # donor_balanced only (Cole 2026-11-12)
    w = 1.0 / n[kp]
    so, se = float((O[kp] * w).sum()), float((E[kp] * w).sum())
    out["donor_balanced"] = (float(np.log((so + 0.5) / (se + 0.5))) if log else (so / se if se > 0 else np.nan)) if kp.sum() >= 2 else np.nan
    fit = GQ.fit(O[E > 0], E[E > 0]) if (E > 0).sum() >= 10 else None
    if fit is None:
        out["glmm_marginal"] = np.nan
    else:
        out["glmm_marginal"] = float(fit["marginal_log"] if log else np.exp(fit["marginal_log"]))
    return out


PAY = {}          # (chain, scope) -> payload; inherited by forked workers (no per-task pickling of big arrays)


def rarefy_task(args):
    chain, scope, depth, rep, seed = args
    rng = np.random.default_rng(seed)
    d_codes, ok_all, y_all, t_all, metrics = PAY[(chain, scope)]            # arrays restricted to the scope
    n = len(d_codes)
    if depth is None:
        keep = np.ones(n, bool)
    else:
        key = rng.random(n)
        order = np.lexsort((key, d_codes))                       # within donor, random order
        dc = d_codes[order]
        start = np.r_[0, np.flatnonzero(np.diff(dc)) + 1]
        rank = np.arange(n) - np.repeat(start, np.diff(np.r_[start, n]))
        keep = np.zeros(n, bool)
        keep[order[rank < depth]] = True
    rows = []
    nd = d_codes.max() + 1
    for mi, (kind, name, parts) in enumerate(metrics):
        m = keep & ok_all[mi]
        if not m.any():
            continue
        cnt = np.bincount(d_codes[m], minlength=nd)
        O = np.bincount(d_codes[m], weights=y_all[mi][m], minlength=nd)
        E = np.bincount(d_codes[m], weights=t_all[mi][m], minlength=nd)
        pos = cnt > 0
        res = est_from_sums(O[pos], E[pos], cnt[pos].astype(float), kind.startswith("pair"))
        for est, v in res.items():
            rows.append({"chain": chain, "scope": scope, "metric": name, "kind": kind,
                         "depth": "all" if depth is None else depth, "rep": rep, "estimator": est,
                         "estimate": v, "n_donors": int(pos.sum()), "n_clones": int(cnt.sum())})
    return rows


def load_scope_arrays():
    pm, blk, scr = S.common.partner_residue_map(), S.common.load_blanket_masks(), S.common.load_screen_flags()
    out = {}
    for chain in ("HC", "LC"):
        cols = ["variant", "donor_id", "v_allele", "v_gene", "n_mutations", "consensus_detail", "n_distinct_seqs"]
        for kn in AMAP[chain]:
            cols += [f"{chain}{kn}_cons_mut_aa", f"{chain}{kn}_tier", f"{chain}{kn}_germ_aa"]
        df = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=cols).to_pandas()
        df = df[df.variant == "primary"].reset_index(drop=True)
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        out[chain] = (df, A)
    return out


def main():
    t0 = time.time()
    data = load_scope_arrays()
    tasks = []
    for chain, (df, A) in data.items():
        mets = focal_metrics(chain)
        members = S.common.scope_members(df, chain)
        for scope, sm in members.items():
            idx = np.flatnonzero(sm)
            codes = pd.factorize(A["donor"][idx])[0]
            ok_all = [S.metric_arrays(A, k, p)[0][idx] for k, nme, p in mets]
            y_all = [S.metric_arrays(A, k, p)[1][idx] for k, nme, p in mets]
            t_all = [S.metric_arrays(A, k, p)[2][idx] for k, nme, p in mets]
            PAY[(chain, scope)] = (codes, ok_all, y_all, t_all, mets)
            for depth in cfg.RAREFACTION_DEPTHS:
                reps = [0] if depth is None else range(cfg.RAREFACTION_REPS)
                for r in reps:
                    tasks.append((chain, scope, depth, r, cfg.RANDOM_SEED + 1000 * (depth or 0) + r))
    print(f"{len(tasks)} rarefaction tasks", flush=True)
    rows = []
    import multiprocessing as mp
    with mp.get_context('fork').Pool(cfg.N_WORKERS) as pool:
        for k, r in enumerate(pool.imap_unordered(rarefy_task, tasks, chunksize=2), 1):
            rows.extend(r)
            if k % 50 == 0 or k == len(tasks):
                print(f"  {k}/{len(tasks)} {time.time() - t0:.0f}s", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "rarefaction.tsv", sep="\t", index=False)
    g = R.groupby(["chain", "scope", "metric", "kind", "depth", "estimator"]).estimate
    Sm = g.agg(median="median", lo=lambda x: x.quantile(0.025), hi=lambda x: x.quantile(0.975), n_reps="size").reset_index()
    ref = Sm[Sm.depth == "all"].set_index(["chain", "scope", "metric", "kind", "estimator"])["median"]
    Sm["median_all_depth"] = [ref.get((r.chain, r.scope, r.metric, r.kind, r.estimator), np.nan) for r in Sm.itertuples()]
    Sm["rel_dev_from_all"] = Sm["median"] / Sm["median_all_depth"] - 1
    Sm.to_csv(OUT / "rarefaction_summary.tsv", sep="\t", index=False)
    print("\nRAREFACTION: relative deviation of the median estimate from the all-clones value (donor_balanced, glmm_marginal)")
    sel = Sm[(Sm.depth.astype(str).isin(["50", "100", "300"])) & (Sm.kind != "pair_positional")]
    piv = sel.pivot_table(index=["chain", "scope", "metric", "estimator"], columns="depth", values="rel_dev_from_all")
    print(piv.round(3).to_string())
    for d in ("100", "300"):
        v = sel[sel.depth.astype(str) == d].rel_dev_from_all.abs()
        print(f"depth {d}: median |rel dev| = {v.median():.3f}; 90th percentile {v.quantile(0.9):.3f}; share within 10% = {(v <= 0.10).mean():.2f}")

    # ---------------- depth tertiles ----------------
    D = pd.read_parquet(OUT / "donor_stats.parquet")
    D = D[(D.dataset == "oas") & (D.config == "main") & (D.evidence == "all")]
    depth_rows = []
    for chain, (df, A) in data.items():
        members = S.common.scope_members(df, chain)
        for scope, sm in members.items():
            cnt = pd.Series(A["donor"][sm]).value_counts()
            terc = pd.qcut(cnt.rank(method="first"), 3, labels=["low", "mid", "high"])
            study = pd.Series({d: d.split(":")[0] for d in cnt.index})
            groups = [("all_studies", "all", terc)]
            for st, ds_ in study.groupby(study):
                if len(ds_) >= 6:
                    sub = cnt[ds_.index]
                    groups.append((st, "within_study", pd.qcut(sub.rank(method="first"), 3, labels=["low", "mid", "high"])))
            for gname, gtype, tmap in groups:
                for tname in ("low", "mid", "high"):
                    donors = set(tmap[tmap == tname].index)
                    for kind, name, parts in focal_metrics(chain):
                        g_ = D[(D.chain == chain) & (D.scope == scope) & (D.metric == name) & D.donor.isin(donors)]
                        if len(g_) < 2:
                            continue
                        res = est_from_sums(g_.O.to_numpy(float), g_.E.to_numpy(float), g_.n.to_numpy(float), kind.startswith("pair"))
                        for est, v in res.items():
                            depth_rows.append({"chain": chain, "scope": scope, "stratum": gname, "stratum_type": gtype,
                                               "tertile": tname, "metric": name, "kind": kind, "estimator": est,
                                               "estimate": v, "n_donors": len(g_),
                                               "median_clones_per_donor": float(cnt[list(donors)].median()),
                                               "n_clones_in_metric": int(g_.n.sum())})
    T = pd.DataFrame(depth_rows)
    T.to_csv(OUT / "depth_tertiles.tsv", sep="\t", index=False)
    print(f"\ndepth_tertiles.tsv: {len(T)} rows")
    print(T[(T.stratum == "all_studies") & (T.estimator == "donor_balanced") & (T.kind.isin(["positional", "specific"])) &
            (T.scope == "family")].pivot_table(index=["chain", "metric"], columns="tertile", values="estimate").round(3).to_string())
    print(f"\n23f wall {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
