"""
23c_clonotype_and_consensus.py -- SPEC_23 Part A: scalable clonotyping + mutation evidence tiers.

1. CLONOTYPES. Same rule as 06d._compute_clonotype_within_donor: within donor x chain x V gene, same J
   gene, same CDR3 length, >= CLONO_ID (0.90) position-wise CDR3 aa identity, greedy leader assignment in
   row order (first matching leader wins). Vectorised: bins (donor, chain, v_gene, j_gene, cdr3_len);
   exact CDR3 duplicates are collapsed first (a duplicate always joins its first occurrence's clone);
   leader clustering on the unique CDR3s as int8 matrices (numpy row comparisons). For CDR3 shorter than
   10 aa, >= 0.90 identity means identical, so those bins need no comparison. Rows with an empty CDR3 are
   singletons. Row order = (file, row_idx), made deterministic.
   CHECK C1: on the k=100 table (result/standardized_oas.tsv, as loaded by 06d.load_oas_standardized_table)
   the new partition must reproduce the existing `clonotype` column: adjusted Rand index >= C1_MIN_ARI.
2. CLONE CONSENSUS. A mutation token is called in a clone if carried by more than CLONE_CONSENSUS_FRAC of the
   clone's distinct sequences (a singleton's single sequence counts: 1 > 0.5). Records n_distinct_seqs,
   n_seqs_with_mut, max_redundancy.
3. EVIDENCE TIER per clone x mutation: strict (>= 2 distinct sequences carry it), supported (a single
   carrier with Redundancy >= 2), unsupported (a singleton with Redundancy 1). Wu / Cao are cloned
   monoclonal antibodies: every call there is strict.
Two read sets from ONE partition (Cole 2026-11-12): variant 'primary' = win_covered & no V-region indel;
variant 'indelkeep' = win_covered only (sensitivity). A clone appears in a variant only if it has member reads
there.
Outputs: result/full_depth/oas_clones_{HC,LC}.parquet, wu_clones.parquet, cao_clones.parquet,
qc/full_depth/c1_clonotype_check.tsv, qc/full_depth/clone_counts.tsv
Run: germline_reversion env.
"""
import sys
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
b23 = seqproc._load_module("b23", "23b_oas_full_extract.py")
d06 = seqproc._load_module("d06", "06d_coupling.py")
QCD, OUT = cfg.FULL_DEPTH_QC, cfg.FULL_DEPTH_RESULT
AMAP = {"HC": {"31": "36", "51": "56", "55": "63", "58": "66", "84": "96"}, "LC": {"28": "29", "32": "38"}}
PCOLS = {ck: [f"{ck}{kn}" for kn in AMAP[ck]] for ck in AMAP}
FRAC = cfg.CLONE_CONSENSUS_FRAC


# ============================================================ clonotyping ==

def max_mismatch(L):
    m = 0
    while L > 0 and (L - (m + 1)) / L >= cfg.CLONO_ID:
        m += 1
    return m


def leader_labels(unique_cdr3):
    """Greedy leader clustering of unique same-length CDR3s (first-occurrence order).
    Returns an int array of leader indices (cluster id = order of leader creation)."""
    U = len(unique_cdr3)
    L = len(unique_cdr3[0])
    mm = max_mismatch(L)
    if mm == 0 or U == 1:
        return np.arange(U)
    M = np.frombuffer("".join(unique_cdr3).encode(), dtype=np.uint8).reshape(U, L)
    leaders = np.empty((U, L), dtype=np.uint8)
    lab = np.empty(U, dtype=np.int64)
    nl = 0
    for i in range(U):
        if nl:
            d = np.count_nonzero(leaders[:nl] != M[i], axis=1)
            ok = np.flatnonzero(d <= mm)
            if ok.size:
                lab[i] = ok[0]
                continue
        leaders[nl] = M[i]
        lab[i] = nl
        nl += 1
    return lab


def cluster_rows(donor, chain, vgene, jgene, cdr3):
    """arrays (same length, in row order) -> clone key strings. Bins by (donor, chain, vgene, jgene, len);
    empty CDR3 -> singleton keys."""
    n = len(cdr3)
    keys = np.empty(n, dtype=object)
    df = pd.DataFrame({"d": donor, "c": chain, "v": vgene, "j": jgene, "s": cdr3, "i": np.arange(n)})
    df["L"] = df.s.str.len()
    empty = df.s.isna() | (df.s == "")
    for i in df.index[empty]:
        keys[i] = f"{df.at[i, 'd']}|{df.at[i, 'c']}|{df.at[i, 'v']}|single{i}"
    for (d, c, v, j, L), g in df[~empty].groupby(["d", "c", "v", "j", "L"], sort=False):
        first = g.drop_duplicates("s", keep="first")
        lab = leader_labels(first.s.tolist())
        m = dict(zip(first.s, lab))
        base = f"{d}|{c}|{v}|{j}|{L}|c"
        keys[g.i.to_numpy()] = [base + str(m[s]) for s in g.s]
    return keys


def ari(a, b):
    ct = pd.crosstab(pd.Series(a), pd.Series(b)).to_numpy().astype(np.int64)
    comb = lambda x: x * (x - 1) / 2
    s_ij = comb(ct).sum()
    s_a, s_b = comb(ct.sum(1)).sum(), comb(ct.sum(0)).sum()
    n = ct.sum()
    exp = s_a * s_b / comb(n)
    mx = (s_a + s_b) / 2
    return (s_ij - exp) / (mx - exp) if mx != exp else 1.0


def check_c1():
    rows = []
    for pop in ("switched", "unswitched"):
        df = d06.load_oas_standardized_table(pop)           # has the original `clonotype` column
        df = df.reset_index(drop=True)
        new = np.empty(len(df), dtype=object)
        for (donor, chain), g in df.groupby(["donor", "chain"], sort=False):
            for vgene, vg in g.groupby("germline_gene", sort=False):
                k = cluster_rows(vg["donor"].to_numpy(), vg["chain"].to_numpy(), vg["germline_gene"].to_numpy(),
                                 vg["j_gene_raw"].to_numpy(), vg["cdr3_aa"].to_numpy())
                new[vg.index.to_numpy()] = k
        # the old `clonotype` labels are numbered per (donor, chain, V gene) and repeat across donors;
        # the pipeline's cluster id is donor::clonotype (06d.assign_cluster_id 'donor_clonotype')
        old = (df["donor"].astype(str) + "::" + df["clonotype"].astype(str)).to_numpy()
        score = ari(old, new)
        n_old, n_new = pd.Series(old).nunique(), pd.Series(new).nunique()
        # disagreements: rows whose old-cluster -> new-cluster mapping is not 1:1
        ct = pd.crosstab(pd.Series(old, index=df.index), pd.Series(new, index=df.index))
        split_old = int((ct.gt(0).sum(axis=1) > 1).sum())
        merged_new = int((ct.gt(0).sum(axis=0) > 1).sum())
        rows.append({"population": pop, "n_rows": len(df), "n_clones_old": n_old, "n_clones_new": n_new, "ARI": score,
                     "old_clusters_split": split_old, "new_clusters_merging_old": merged_new})
        print(f"  C1 [{pop}] n={len(df)}: clones old {n_old} vs new {n_new}, ARI = {score:.6f}; "
              f"old clusters split {split_old}, new clusters merging old {merged_new}")
    R = pd.DataFrame(rows)
    R.to_csv(QCD / "c1_clonotype_check.tsv", sep="\t", index=False)
    ok = bool((R.ARI >= cfg.C1_MIN_ARI).all())
    print(f"CHECK C1: {'PASS' if ok else 'FAIL'} (ARI >= {cfg.C1_MIN_ARI})")
    return ok


# ======================================================== clone aggregation ==

def modal(df, key, col):
    """most frequent value of `col` per `key` (ties: first seen) as a Series indexed by key."""
    df = df[df[col].astype(str) != ""]
    t = df.groupby([key, col], sort=False).size().reset_index(name="_n")
    t = t.sort_values("_n", ascending=False, kind="stable").drop_duplicates(key)
    return t.set_index(key)[col]


def aggregate(df, chain, variant, tier_all_strict=False):
    """df: rows of ONE donor x chain (any scope), columns: clone, donor_id, study, v_allele, v_gene, j_gene,
    cdr3_aa, redundancy, mutations, and per-position {P}_gaa/{P}_gcod/{P}_ocod/{P}_oaa. Returns clone table."""
    n_clone = df.groupby("clone").size()
    ok = df
    g = ok.groupby("clone", sort=False)
    out = pd.DataFrame({"n_distinct_seqs": g.size()})
    out["sum_redundancy"] = g["redundancy"].sum()
    out["max_redundancy"] = g["redundancy"].max()
    for c in ("donor_id", "study", "v_gene", "j_gene", "cdr3_aa"):
        out[c] = g[c].first()
    out["v_allele"] = modal(ok, "clone", "v_allele")
    out["chain"] = chain
    out["variant"] = variant
    if "cov_lo" in ok.columns:
        out["cov_lo"] = g["cov_lo"].min()           # union of the member reads' covered window (IMGT ints)
        out["cov_hi"] = g["cov_hi"].max()
    # ---- tokens ----
    tok = ok[["clone", "mutations", "redundancy"]].copy()
    tok["tok"] = tok["mutations"].str.split(",")
    tok = tok.explode("tok")
    tok = tok[tok["tok"].notna() & (tok["tok"] != "")]
    tg = tok.groupby(["clone", "tok"], sort=False).agg(n_with=("redundancy", "size"), max_red=("redundancy", "max")).reset_index()
    tg["n_clone"] = tg["clone"].map(out["n_distinct_seqs"])
    cons = tg[tg["n_with"] > FRAC * tg["n_clone"]].copy()
    if tier_all_strict:
        cons["tier"] = "strict"
    else:
        cons["tier"] = np.where(cons["n_with"] >= 2, "strict", np.where(cons["max_red"] >= 2, "supported", "unsupported"))
    cons["pos"] = cons["tok"].str[1:-1]
    cons["detail"] = cons["tok"] + ":" + cons["n_with"].astype(str) + ":" + cons["max_red"].astype(str) + ":" + cons["tier"]
    cg = cons.groupby("clone", sort=False)
    out["consensus_mutations"] = cg["tok"].agg(",".join)
    out["consensus_detail"] = cg["detail"].agg(";".join)
    out["n_mutations"] = cg.size()
    out["consensus_mutations"] = out["consensus_mutations"].fillna("")
    out["consensus_detail"] = out["consensus_detail"].fillna("")
    out["n_mutations"] = out["n_mutations"].fillna(0).astype(int)
    # ---- the analysis positions ----
    for kn, ip in AMAP[chain].items():
        p = f"{chain}{kn}"
        c_p = cons[cons.pos == ip].set_index("clone")
        out[f"{p}_germ_aa"] = modal(ok, "clone", f"{p}_gaa").reindex(out.index).fillna("")
        out[f"{p}_germ_codon"] = (modal(ok, "clone", f"{p}_gcod").reindex(out.index).fillna("")
                                  if f"{p}_gcod" in ok.columns else "")
        out[f"{p}_cons_mut_aa"] = c_p["tok"].str[-1].reindex(out.index).fillna("")
        out[f"{p}_tier"] = c_p["tier"].reindex(out.index).fillna("")
        out[f"{p}_n_carriers"] = c_p["n_with"].reindex(out.index).fillna(0).astype(int)
        # modal observed codon among the reads that carry the consensus aa
        if f"{p}_ocod" in ok.columns:
            carr = ok[ok[f"{p}_oaa"] != ""].merge(out[[f"{p}_cons_mut_aa"]], left_on="clone", right_index=True)
            carr = carr[carr[f"{p}_oaa"] == carr[f"{p}_cons_mut_aa"]]
            mc = modal(carr, "clone", f"{p}_ocod") if len(carr) else pd.Series(dtype=object)
            out[f"{p}_obs_codon"] = mc.reindex(out.index).fillna("")
    return out.reset_index().rename(columns={"clone": "clone_id"})


# ------------------------------------------------------------------- OAS jobs ==

def read_cols(chain):
    cols = ["donor_id", "study", "file", "row_idx", "v_allele", "v_gene", "j_gene", "cdr3_aa", "redundancy",
            "mutations", "win_covered", "v_indel", "cov_lo", "cov_hi"]
    for p in PCOLS[chain]:
        cols += [f"{p}_gaa", f"{p}_gcod", f"{p}_ocod", f"{p}_oaa"]
    return cols


def donor_jobs(chain):
    jobs = {}
    for f in sorted((OUT / f"oas_seqs_{chain}").glob("*.parquet")):
        pf = pq.ParquetFile(f)
        ci = pf.schema_arrow.get_field_index("donor_id")
        for rg in range(pf.num_row_groups):
            st = pf.metadata.row_group(rg).column(ci).statistics
            if st is None or st.min != st.max:
                raise RuntimeError(f"{f.name} row group {rg}: donor_id statistics not single-valued")
            jobs.setdefault((str(f), st.min), []).append(rg)
    return [(path, donor, rgs, chain) for (path, donor), rgs in jobs.items()]


def process_donor(args):
    path, donor, rgs, chain = args
    t0 = time.time()
    df = pq.ParquetFile(path).read_row_groups(rgs, columns=read_cols(chain)).to_pandas()
    n_in = len(df)
    df_all = df
    df = df[df.win_covered == 1].sort_values(["file", "row_idx"]).reset_index(drop=True)
    df["clone"] = cluster_rows(df["donor_id"].to_numpy(), np.full(len(df), chain), df["v_gene"].to_numpy(),
                               df["j_gene"].to_numpy(), df["cdr3_aa"].to_numpy())
    res = []
    # 'partial' sensitivity (Cole 2026-11-12): keep reads that fail the coverage rule (any window coverage, no
    # V-indel). Own clone partition over those reads, so the primary / indelkeep clones are unchanged.
    part = df_all[(df_all.v_indel == 0) & (df_all.cov_lo >= 0)].sort_values(["file", "row_idx"]).reset_index(drop=True)
    if len(part):
        part["clone"] = cluster_rows(part["donor_id"].to_numpy(), np.full(len(part), chain), part["v_gene"].to_numpy(),
                                     part["j_gene"].to_numpy(), part["cdr3_aa"].to_numpy())
        res.append(aggregate(part, chain, "partial"))
    for variant, m in (("primary", df.v_indel == 0), ("indelkeep", np.ones(len(df), bool))):
        sub = df[m]
        if len(sub):
            res.append(aggregate(sub, chain, variant))
    out = pd.concat(res, ignore_index=True) if res else pd.DataFrame()
    return {"donor": donor, "chain": chain, "n_in": n_in, "n_cov": len(df), "clones": out,
            "secs": time.time() - t0}


def run_oas():
    for chain in ("HC", "LC"):
        jobs = donor_jobs(chain)
        jobs.sort(key=lambda j: -Path(j[0]).stat().st_size)
        print(f"OAS {chain}: {len(jobs)} donor jobs", flush=True)
        writer, schema = None, None
        t0 = time.time()
        n_cl = Counter()
        with Pool(cfg.N_WORKERS) as pool:
            for k, r in enumerate(pool.imap_unordered(process_donor, jobs), 1):
                cl = r["clones"]
                if len(cl):
                    tab = pa.Table.from_pandas(cl, preserve_index=False)
                    if writer is None:
                        schema = tab.schema
                        writer = pq.ParquetWriter(OUT / f"oas_clones_{chain}.parquet", schema)
                    else:
                        tab = tab.cast(schema, safe=False)
                    writer.write_table(tab)
                    for v, g in cl.groupby("variant"):
                        n_cl[v] += len(g)
                if k % 10 == 0 or k == len(jobs):
                    print(f"  {chain} {k}/{len(jobs)} donors, {time.time() - t0:.0f}s, clones {dict(n_cl)}", flush=True)
        if writer:
            writer.close()
        print(f"OAS {chain} done in {time.time() - t0:.0f}s: clones {dict(n_cl)}")


# ----------------------------------------------------------------- Wu / Cao ==

def run_wu_cao():
    out_tabs = {}
    for ds in ("wu", "cao"):
        df = pd.read_csv(OUT / f"standardized_{ds}_imgt_flagged.tsv", sep="\t", dtype=str, keep_default_na=False)
        for c in ("win_covered", "v_indel", "keep_primary", "keep_indelkeep"):
            df[c] = df[c] == "True"
        idc = "ID" if ds == "wu" else "id"
        if ds == "wu":
            # same clonotype definition as 06d.load_wu_standardized_table (CDRH3 cluster by antibody ID, fallback recomputed)
            cl = pd.read_csv(cfg.WULAB / "result" / "CDRH3_cluster.tsv", sep="\t", dtype=str)
            df["clonotype"] = df["ID"].map(dict(zip(cl["ID"], cl["cluster"])))
            miss = df.loc[df.clonotype.isna() | (df.clonotype == ""), "ID"].unique()
            if len(miss):
                fb = d06._recompute_clonotype_fallback(df, miss)
                msk = df.clonotype.isna() | (df.clonotype == "")
                df.loc[msk, "clonotype"] = df.loc[msk, "ID"].map(fb)
            print(f"  Wu: {len(miss)} antibodies without a CDRH3 cluster (fallback recomputed)")
            df["donor_id"] = df["donor"]
            df["clone"] = df["donor"] + "::" + df["clonotype"].astype(str) + "|" + df["chain"]
        else:
            df["donor_id"] = "cao"
            df["clone"] = df["clonotype"].astype(str)
        df["study"] = ds
        df["v_gene"] = df["germline_gene"]
        df["v_allele"] = df["germline_allele"]
        df["j_gene"] = df.get("j_gene_raw", "")
        df["redundancy"] = 1
        if "cdr3_aa" not in df.columns:
            df["cdr3_aa"] = ""
        tabs = []
        for chain in ("HC", "LC"):
            sub = df[df.chain == chain].copy()
            b23.init_globals()
            cut = cfg.IMGT_POS_CUTOFF[chain]

            def window_tokens(m, al):
                lo_ = b23._WIN.get((chain, al), 36 if chain == "HC" else 24)
                return ",".join(t for t in m.split(",") if t and lo_ <= common.imgt_int(t[1:-1]) < cut)
            sub["mutations"] = [window_tokens(m, a) for m, a in zip(sub["mutations"], sub["germline_allele"])]
            for kn in AMAP[chain]:
                p = f"{chain}{kn}"
                sub[f"{p}_gaa"] = sub[f"germ_aa_{p}"]
                sub[f"{p}_oaa"] = sub[f"obs_aa_{p}"]
            for variant, m in (("primary", sub.keep_primary), ("indelkeep", sub.keep_indelkeep)):
                x = sub[m]
                if len(x):
                    # clones are built per (donor, chain) group by their existing clonotype label
                    pieces = [aggregate(g, chain, variant, tier_all_strict=True) for _, g in x.groupby("donor_id")]
                    tabs.append(pd.concat(pieces, ignore_index=True))
        T = pd.concat(tabs, ignore_index=True)
        T.to_parquet(OUT / f"{ds}_clones.parquet", index=False)
        out_tabs[ds] = T
        print(f"  {ds}: {T.groupby(['chain','variant']).size().to_dict()} clones")
    return out_tabs


def main():
    cfg.ensure_dirs()
    t0 = time.time()
    if "--skip-c1" in sys.argv:
        print("C1 skipped (PASS recorded in qc/full_depth/c1_clonotype_check.tsv)")
    else:
        print("CHECK C1 (vectorised clonotyping vs the existing rule on the k=100 table):")
        if not check_c1():
            print("STOP: C1 failed")
            sys.exit(2)
        print(f"C1 took {time.time() - t0:.0f}s\n")
    run_wu_cao()
    run_oas()
    rows = []
    for ds, path in (("oas_HC", OUT / "oas_clones_HC.parquet"), ("oas_LC", OUT / "oas_clones_LC.parquet"),
                     ("wu", OUT / "wu_clones.parquet"), ("cao", OUT / "cao_clones.parquet")):
        t = pq.read_table(path, columns=["variant", "chain", "v_gene", "donor_id", "n_distinct_seqs"]).to_pandas()
        for ck in t.chain.unique():
            for sc, pred in cfg_scopes(ck).items():
                s = t[(t.chain == ck) & t.v_gene.apply(pred)]
                for v, g in s.groupby("variant"):
                    rows.append({"dataset": ds.split("_")[0], "chain": ck, "scope": sc, "variant": v,
                                 "n_donors": g.donor_id.nunique(), "n_clones": len(g), "n_seqs": int(g.n_distinct_seqs.sum())})
    pd.DataFrame(rows).to_csv(QCD / "clone_counts.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    print(f"\n23c wall time {time.time() - t0:.0f}s")


def cfg_scopes(chain):
    if chain == "HC":
        return {"germline": lambda g: g == "IGHV3-33", "family": lambda g: g.startswith("IGHV3-"), "broad": lambda g: g.startswith("IGHV")}
    return {"germline": lambda g: g == "IGKV3-20", "family": lambda g: g.startswith("IGKV3-"),
            "broad": lambda g: g.startswith(("IGKV", "IGLV"))}


if __name__ == "__main__":
    main()
