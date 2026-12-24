"""
33_depth_C1.py -- RUNLIST_33 item 2: the 23f rarefaction and depth-tertile analyses on the C1 clone table (BioPhy-Seq env; S5F_WINDOW_NORM=1).
Usage:  33_depth_C1.py C0   reproduction: same analysis on the existing C0 table; compared with the existing rarefaction_summary.tsv / depth_tertiles.tsv (qc/full_depth/spec33/)
        33_depth_C1.py C1   spec32/oas_clones_{chain}_C1.parquet -> result/full_depth/spec33/rarefaction_summary_C1.tsv, depth_tertiles_C1.tsv
Imports 23f (functions focal_metrics, est_from_sums, rarefy_task and its PAY dict; not edited) and 23_stats; same seeds (RANDOM_SEED + 1000 * depth + rep), same reps and depths, same GLMM.
Depth tertiles: per-donor O, E, n for each focal metric from 23_stats.donor_sums on the same clone arrays (the 23e1 donor_stats rows for oas / main / all are the C0 version of this; checked by the C0 run).
"""
import sys, time
import multiprocessing as mp
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
M = seqproc._load_module("f23_depth33", "23f_depth_analyses.py")
sys.modules["f23_depth33"] = M
S, OUT, AMAP = M.S, M.OUT, M.AMAP
OUT33 = OUT; QC33 = cfg.FULL_DEPTH_QC


def load(src):
    pm, blk, scr = S.common.partner_residue_map(), S.common.load_blanket_masks(), S.common.load_screen_flags()
    out = {}
    for chain in ("HC", "LC"):
        cols = ["variant", "donor_id", "v_allele", "v_gene", "n_mutations", "consensus_detail", "n_distinct_seqs"]
        for kn in AMAP[chain]:
            cols += [f"{chain}{kn}_cons_mut_aa", f"{chain}{kn}_tier", f"{chain}{kn}_germ_aa"]
        if src == "C0":
            df = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=cols).to_pandas()
        else:
            df = pq.read_table(OUT / "spec32" / f"oas_clones_{chain}_{src}.parquet", columns=cols + ["chain"]).to_pandas()
            df = df[df.chain == chain]
        df = df[df.variant == "primary"].reset_index(drop=True)
        out[chain] = (df, S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr))
        print(f"  {src} {chain}: {len(df):,} clones", flush=True)
    return out


def run(src):
    t0 = time.time()
    data = load(src)
    tasks = []
    for chain, (df, A) in data.items():
        mets = M.focal_metrics(chain)
        members = S.common.scope_members(df, chain)
        for scope, sm in members.items():
            idx = np.flatnonzero(sm)
            codes = pd.factorize(A["donor"][idx])[0]
            arrs = [S.metric_arrays(A, k, p) for k, nme, p in mets]
            M.PAY[(chain, scope)] = (codes, [a[0][idx] for a in arrs], [a[1][idx] for a in arrs], [a[2][idx] for a in arrs], mets)
            for depth in cfg.RAREFACTION_DEPTHS:
                for r in ([0] if depth is None else range(cfg.RAREFACTION_REPS)):
                    tasks.append((chain, scope, depth, r, cfg.RANDOM_SEED + 1000 * (depth or 0) + r))
    print(f"{len(tasks)} rarefaction tasks", flush=True)
    rows = []
    with mp.get_context("fork").Pool(cfg.N_WORKERS) as pool:
        for k, r in enumerate(pool.imap_unordered(M.rarefy_task, tasks, chunksize=2), 1):
            rows.extend(r)
            if k % 100 == 0 or k == len(tasks):
                print(f"  {k}/{len(tasks)} {time.time() - t0:.0f}s", flush=True)
    R = pd.DataFrame(rows)
    g = R.groupby(["chain", "scope", "metric", "kind", "depth", "estimator"]).estimate
    Sm = g.agg(median="median", lo=lambda x: x.quantile(0.025), hi=lambda x: x.quantile(0.975), n_reps="size").reset_index()
    ref = Sm[Sm.depth == "all"].set_index(["chain", "scope", "metric", "kind", "estimator"])["median"]
    Sm["median_all_depth"] = [ref.get((r.chain, r.scope, r.metric, r.kind, r.estimator), np.nan) for r in Sm.itertuples()]
    Sm["rel_dev_from_all"] = Sm["median"] / Sm["median_all_depth"] - 1
    # ---- depth tertiles
    depth_rows = []
    for chain, (df, A) in data.items():
        members = S.common.scope_members(df, chain)
        mets = M.focal_metrics(chain)
        for scope, sm in members.items():
            cnt = pd.Series(A["donor"][sm]).value_counts()
            terc = pd.qcut(cnt.rank(method="first"), 3, labels=["low", "mid", "high"])
            study = pd.Series({d: d.split(":")[0] for d in cnt.index})
            groups = [("all_studies", "all", terc)]
            for st, ds_ in study.groupby(study):
                if len(ds_) >= 6:
                    sub = cnt[ds_.index]
                    groups.append((st, "within_study", pd.qcut(sub.rank(method="first"), 3, labels=["low", "mid", "high"])))
            dsum = {name: S.donor_sums(A, sm, kind, parts) for kind, name, parts in mets}
            for gname, gtype, tmap in groups:
                for tname in ("low", "mid", "high"):
                    donors = set(tmap[tmap == tname].index)
                    for kind, name, parts in mets:
                        g_ = dsum[name]; g_ = g_[g_.donor.isin(donors)]
                        if len(g_) < 2:
                            continue
                        res = M.est_from_sums(g_.O.to_numpy(float), g_.E.to_numpy(float), g_.n.to_numpy(float), kind.startswith("pair"))
                        for est, v in res.items():
                            depth_rows.append({"chain": chain, "scope": scope, "stratum": gname, "stratum_type": gtype, "tertile": tname, "metric": name, "kind": kind, "estimator": est,
                                               "estimate": v, "n_donors": len(g_), "median_clones_per_donor": float(cnt[list(donors)].median()), "n_clones_in_metric": int(g_.n.sum())})
    T = pd.DataFrame(depth_rows)
    print(f"{src}: rarefaction summary {len(Sm)} rows, tertiles {len(T)} rows, {time.time() - t0:.0f}s", flush=True)
    return Sm, T


def compare(new, old, keys, label):
    new = new.copy(); old = old.copy()
    for c in ("depth",):
        if c in new: new[c] = new[c].astype(str); old[c] = old[c].astype(str)
    m = new.merge(old, on=keys, how="outer", suffixes=("_n", "_o"), indicator=True)
    miss = int((m._merge != "both").sum())
    num = [c[:-2] for c in m.columns if c.endswith("_n") and c[:-2] + "_o" in m.columns and pd.api.types.is_numeric_dtype(m[c])]
    mx = max(float(np.nanmax(np.abs(m[c + "_n"].to_numpy(float) - m[c + "_o"].to_numpy(float)))) for c in num) if num else 0.0
    nanmis = sum(int((m[c + "_n"].isna() != m[c + "_o"].isna()).sum()) for c in num)
    print(f"CHECK {label}: rows new {len(new)} old {len(old)}, unmatched {miss}, NaN-pattern mismatches {nanmis}, max |diff| {mx:.3e}", flush=True)
    return miss, nanmis, mx


if __name__ == "__main__":
    src = sys.argv[1]
    Sm, T = run(src)
    if src == "C0":
        Sm.to_csv(QC33 / "rarefaction_summary_C0repro.tsv", sep="\t", index=False); T.to_csv(QC33 / "depth_tertiles_C0repro.tsv", sep="\t", index=False)
        old_s = pd.read_csv(OUT / "rarefaction_summary.tsv", sep="\t", float_precision="round_trip"); old_t = pd.read_csv(OUT / "depth_tertiles.tsv", sep="\t", float_precision="round_trip")
        a = compare(Sm, old_s, ["chain", "scope", "metric", "kind", "depth", "estimator"], "rarefaction_summary")
        b = compare(T, old_t, ["chain", "scope", "stratum", "tertile", "metric", "estimator"], "depth_tertiles")
        ok = a[0] == 0 and b[0] == 0 and a[2] <= 1e-9 and b[2] <= 1e-9
        print("C0 REPRODUCTION:", "PASS" if ok else "FAIL")
        sys.exit(0 if ok else 3)
    else:
        for name, d in (("rarefaction_summary_C1.tsv", Sm), ("depth_tertiles_C1.tsv", T)):
            d.to_csv(OUT33 / (name + ".tmp"), sep="\t", index=False); (OUT33 / (name + ".tmp")).replace(OUT33 / name)
        print("C1 written")
