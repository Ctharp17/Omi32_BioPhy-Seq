"""
32_call_definitions.py -- SPEC_32: candidate clone mutation-call definitions (C0, C1, C1s, C2, C3, C4, W).  BioPhy-Seq env.

Stages (argv):  test | build | derive | summary | check
  test     build + derive on ONE study per chain into a scratch folder (qc/full_depth/spec30_31_32/test32/); times it and
           writes the runtime extrapolation for the full build to qc/full_depth/spec30_31_32/run.log (S4).
  build    ONE pass over result/full_depth/oas_seqs_{HC,LC}/*.parquet.  The 23c clone partition is re-created with 23c's own
           functions (cluster_rows, aggregate: imported, not re-implemented), primary read set (win_covered, no V-region indel),
           exactly as 23c.process_donor / 23x.job.  Writes (one parquet row group per donor job, same order in every file):
             clone_base_{chain}.parquet           23c.aggregate output (the C0 clone table; template for every definition)
             clone_token_support_{chain}.parquet  clone_id, donor_id, v_allele, v_gene, j_gene, n_distinct_seqs, token, imgt_pos,
                                                  aa, n_with, max_red, masked (conditional partner mask), screened (23d flags);
                                                  rows in 23c token order (first appearance), so C0 reproduces the 23c strings
             seq_tokens_{chain}.parquet           multi-sequence clones only: clone_id, seq_idx, weight = 1/n, tokens (the
                                                  tokens of that distinct sequence whose clone-level n_with >= 2, ';' separated),
                                                  n_tokens, tokens_nw (clone-level n_with of each token, ';' separated, same
                                                  order) and tokens_bad (1 = masked or screened, same order); the last two feed the
                                                  SPEC_32 pair co-carriage rule (SPEC_30) without a join
             clone_focal_codons_{chain}.parquet   clone_id, kn, aa, obs_codon (modal observed codon among the reads carrying aa;
                                                  needed to recompute the {p}_obs_codon column under a definition)
  derive   per definition C0, C1, C1s, C2, C3, C4: oas_clones_{chain}_{def}.parquet, SAME schema as oas_clones_{chain}.parquet plus
           size_class and, per focal position, {p}_n_dest / {p}_tie / {p}_has_target (extra columns for the multi-destination rule).
           W: oas_seqs_weighted_{chain}.parquet (one row per distinct sequence of a multi-sequence clone).
  summary  calldef_summary.tsv + calldef_events.tsv.
  check    S1 (C0 == existing oas_clones_{chain}.parquet, primary) and S3 (W sanity: weights sum to 1).

Definitions (SPEC_32 section 2).  n = n_distinct_seqs; n_with = distinct sequences carrying the token; max_red = max read redundancy.
  C0  n_with > 0.5 n                                          all clones
  C1  n_with >= 2 and n_with > 0.5 n                          n >= 2
  C1s C1, plus singleton tokens with max_red >= 2             n >= 2, plus singletons with >= 1 supported token
  C2  n_with >= 2                                             n >= 2
  C3  n_with >= 2 and n_with >= 0.25 n                        n >= 2
  C4  n_with >= 2 and n_with > 0.75 n                         n >= 2
  W   sequence level, weight 1/n, a token counts if its clone-level n_with >= 2     n >= 2
L under a definition = number of tokens called in the load window (masked / screened tokens included).
Multi-destination positions (C2-C4 only; C0, C1, C1s have at most one called residue per position): {p}_cons_mut_aa = the residue
with the largest n_with; a tie takes the alphabetically first residue and sets {p}_tie = True (CRP excludes ties);
{p}_has_target = a called token with the Omi-32 residue exists at the position (specific events).
"""
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

C23 = seqproc._load_module("c23_32", "23c_clonotype_and_consensus.py")
common = C23.common
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SPEC = OUT / "spec32"
WORK = QCD
AMAP = C23.AMAP
TARGET = common.TARGET
DEFS = ["C0", "C1", "C1s", "C2", "C3", "C4"]
SIZE_LABELS = ["1", "2", "3-4", "5-9", "10+"]
FOCAL = ["31", "51", "55", "58", "84"], ["28", "32"]
KN = {"HC": FOCAL[0], "LC": FOCAL[1]}


def size_class(n):
    n = np.asarray(n)
    return np.select([n == 1, n == 2, n <= 4, n <= 9], SIZE_LABELS[:4], default=SIZE_LABELS[4])


def log(msg):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [32] {msg}"
    print(line, flush=True)
    WORK.mkdir(parents=True, exist_ok=True)
    with open(WORK / "run.log", "a") as fh:
        fh.write(line + "\n")


# ===================================================================== build ==
_PM = None
_SCREEN = None


def _init():
    global _PM, _SCREEN
    _PM = common.partner_residue_map()
    _SCREEN = common.load_screen_flags()


def umi_studies():
    """studies whose singletons count as supported under C1s (SPEC_32 4b): confirmed single-cell / UMI studies from spec32/study_error_class.tsv."""
    f = SPEC / "study_error_class.tsv"
    if not f.exists():
        return frozenset()
    t = pd.read_csv(f, sep="\t")
    return frozenset(t.loc[t["c1s_singletons_included"].astype(str) == "True", "study"])


def tier_of(n_with, max_red):
    return np.where(n_with >= 2, "strict", np.where(max_red >= 2, "supported", "unsupported"))


def build_job(args):
    path, donor, rgs, chain = args
    t0 = time.time()
    df = pq.ParquetFile(path).read_row_groups(rgs, columns=C23.read_cols(chain)).to_pandas()
    df = df[df.win_covered == 1].sort_values(["file", "row_idx"]).reset_index(drop=True)
    df["clone"] = C23.cluster_rows(df["donor_id"].to_numpy(), np.full(len(df), chain), df["v_gene"].to_numpy(),
                                   df["j_gene"].to_numpy(), df["cdr3_aa"].to_numpy())
    sub = df[df.v_indel == 0].reset_index(drop=True)          # PRIMARY read set (23c.process_donor)
    if not len(sub):
        return None
    base = C23.aggregate(sub, chain, "primary")               # the C0 clone table; clone_id column
    nmap = base.set_index("clone_id")["n_distinct_seqs"]
    allele = base.set_index("clone_id")["v_allele"]
    # ---- token support (23c.aggregate token code path, same order) ----
    tok = sub[["clone", "mutations", "redundancy"]].copy()
    tok["tok"] = tok["mutations"].str.split(",")
    tok = tok.explode("tok")
    tok = tok[tok["tok"].notna() & (tok["tok"] != "")]
    tg = tok.groupby(["clone", "tok"], sort=False).agg(n_with=("redundancy", "size"), max_red=("redundancy", "max")).reset_index()
    tg["n_distinct_seqs"] = tg["clone"].map(nmap).astype("int64")
    tg["v_allele"] = tg["clone"].map(allele)
    tg["imgt_pos"] = tg["tok"].str[1:-1]
    tg["aa"] = tg["tok"].str[-1]
    combos = tg[["v_allele", "imgt_pos", "aa"]].drop_duplicates()
    sset = {(a, p, c) for (d, a, p, c) in _SCREEN if d == donor}
    combos["masked"] = [c in _PM.get((chain, a, p), {}) for a, p, c in zip(combos.v_allele, combos.imgt_pos, combos.aa)]
    combos["screened"] = [(a, p, c) in sset for a, p, c in zip(combos.v_allele, combos.imgt_pos, combos.aa)]
    tg = tg.merge(combos, on=["v_allele", "imgt_pos", "aa"], how="left")
    meta = base.set_index("clone_id")[["donor_id", "v_gene", "j_gene"]]
    tg["donor_id"] = tg["clone"].map(meta["donor_id"])
    tg["v_gene"] = tg["clone"].map(meta["v_gene"])
    tg["j_gene"] = tg["clone"].map(meta["j_gene"])
    tgo = tg.rename(columns={"clone": "clone_id", "tok": "token"})[
        ["clone_id", "donor_id", "v_allele", "v_gene", "j_gene", "n_distinct_seqs", "token", "imgt_pos", "aa", "n_with",
         "max_red", "masked", "screened"]]
    # ---- per-sequence counted tokens (multi-sequence clones) ----
    sub["_ridx"] = np.arange(len(sub))
    sub["_n"] = sub["clone"].map(nmap)
    sub["seq_idx"] = sub.groupby("clone", sort=False).cumcount()
    ms = sub[sub["_n"] >= 2]
    t2 = tok[tok.index.isin(ms.index)].copy()
    t2["_ridx"] = sub.loc[t2.index, "_ridx"].to_numpy()
    t2 = t2.merge(tg[["clone", "tok", "n_with"]], on=["clone", "tok"], how="left")
    t2 = t2[t2["n_with"] >= 2]
    t2 = t2.merge(tg[["clone", "tok", "masked", "screened"]], on=["clone", "tok"], how="left")
    t2["_nw"] = t2["n_with"].astype(str)
    t2["_bad"] = (t2["masked"] | t2["screened"]).astype(int).astype(str)
    sj = t2.groupby("_ridx", sort=False)["tok"].agg(";".join)
    snw = t2.groupby("_ridx", sort=False)["_nw"].agg(";".join)
    sbad = t2.groupby("_ridx", sort=False)["_bad"].agg(";".join)
    sn = t2.groupby("_ridx", sort=False).size()
    st = pd.DataFrame({"clone_id": ms["clone"].to_numpy(), "seq_idx": ms["seq_idx"].to_numpy(),
                       "weight": 1.0 / ms["_n"].to_numpy(dtype=float)})
    st["tokens"] = ms["_ridx"].map(sj).fillna("").to_numpy()
    st["n_tokens"] = ms["_ridx"].map(sn).fillna(0).astype("int64").to_numpy()
    st["tokens_nw"] = ms["_ridx"].map(snw).fillna("").to_numpy()
    st["tokens_bad"] = ms["_ridx"].map(sbad).fillna("").to_numpy()
    # ---- modal observed codon per (clone, position, observed aa) ----
    fc = []
    for kn in AMAP[chain]:
        p = f"{chain}{kn}"
        if f"{p}_ocod" not in sub.columns:
            continue
        x = sub[sub[f"{p}_oaa"] != ""][["clone", f"{p}_oaa", f"{p}_ocod"]]
        x = x[x[f"{p}_ocod"].astype(str) != ""]
        if not len(x):
            continue
        t = x.groupby(["clone", f"{p}_oaa", f"{p}_ocod"], sort=False).size().reset_index(name="_n")
        t = t.sort_values("_n", ascending=False, kind="stable").drop_duplicates(["clone", f"{p}_oaa"])
        fc.append(pd.DataFrame({"clone_id": t["clone"].to_numpy(), "kn": kn, "aa": t[f"{p}_oaa"].to_numpy(),
                                "obs_codon": t[f"{p}_ocod"].to_numpy()}))
    fco = pd.concat(fc, ignore_index=True) if fc else pd.DataFrame({"clone_id": [], "kn": [], "aa": [], "obs_codon": []})
    return {"base": base, "tokens": tgo, "seqs": st, "codons": fco, "donor": donor, "n_reads": len(sub),
            "secs": time.time() - t0}


def build_schemas(chain):
    ls = pa.large_string()
    return {"base": template_schema(chain),
            "tokens": pa.schema([("clone_id", ls), ("donor_id", ls), ("v_allele", ls), ("v_gene", ls), ("j_gene", ls),
                                 ("n_distinct_seqs", pa.int64()), ("token", ls), ("imgt_pos", ls), ("aa", ls),
                                 ("n_with", pa.int64()), ("max_red", pa.int64()), ("masked", pa.bool_()), ("screened", pa.bool_())]),
            "seqs": pa.schema([("clone_id", ls), ("seq_idx", pa.int64()), ("weight", pa.float64()), ("tokens", ls), ("n_tokens", pa.int64()),
                                 ("tokens_nw", ls), ("tokens_bad", ls)]),
            "codons": pa.schema([("clone_id", ls), ("kn", ls), ("aa", ls), ("obs_codon", ls)])}


def run_build(chain, outdir, studies=None):
    jobs = C23.donor_jobs(chain)
    if studies:
        jobs = [j for j in jobs if Path(j[0]).stem in studies]
    jobs.sort(key=lambda j: -Path(j[0]).stat().st_size)
    log(f"build {chain}: {len(jobs)} donor jobs -> {outdir}")
    outdir.mkdir(parents=True, exist_ok=True)
    names = {"base": f"clone_base_{chain}.parquet", "tokens": f"clone_token_support_{chain}.parquet",
             "seqs": f"seq_tokens_{chain}.parquet", "codons": f"clone_focal_codons_{chain}.parquet"}
    schemas = build_schemas(chain)
    writers = {k: pq.ParquetWriter(outdir / names[k], schemas[k]) for k in names}
    t0 = time.time()
    nreads = 0
    with Pool(cfg.N_WORKERS, initializer=_init) as pool:
        for k, r in enumerate(pool.imap_unordered(build_job, jobs), 1):
            if r is None:
                continue
            nreads += r["n_reads"]
            for key in names:
                df_ = r[key]
                if key == "base":
                    df_ = df_[[f.name for f in schemas[key]]]
                # ONE row group per donor job in every file (derive pairs row group k across the four files)
                writers[key].write_table(pa.Table.from_pandas(df_, schema=schemas[key], preserve_index=False), row_group_size=max(len(df_), 1))
            if k % 10 == 0 or k == len(jobs):
                print(f"  {chain} {k}/{len(jobs)} donor jobs, {time.time() - t0:.0f}s", flush=True)
    for w in writers.values():
        w.close()
    secs = time.time() - t0
    log(f"build {chain} done in {secs:.0f}s ({nreads:,} primary reads, {nreads / max(secs, 1e-9) / 1e6:.2f} M reads/s on {cfg.N_WORKERS} workers)")
    return secs, nreads


# ==================================================================== derive ==
_TMPL = {}


def template_schema(chain):
    if chain not in _TMPL:
        _TMPL[chain] = pq.ParquetFile(OUT / f"oas_clones_{chain}.parquet").schema_arrow
    return _TMPL[chain]


def call_mask(tok, d, umi=None):
    """boolean array: token row called under definition d (clone-level rules; singletons handled for C1s).  umi: boolean array (singleton from a confirmed single-cell / UMI study), C1s only."""
    nw, n, mr = tok["n_with"].to_numpy(), tok["n_distinct_seqs"].to_numpy(), tok["max_red"].to_numpy()
    if d == "C0":
        return nw > 0.5 * n
    if d == "C1":
        return (n >= 2) & (nw >= 2) & (nw > 0.5 * n)
    if d == "C1s":
        sup = (n == 1) & ((mr >= 2) | (umi if umi is not None else False))
        return ((n >= 2) & (nw >= 2) & (nw > 0.5 * n)) | sup
    if d == "C2":
        return (n >= 2) & (nw >= 2)
    if d == "C3":
        return (n >= 2) & (nw >= 2) & (nw >= 0.25 * n)
    if d == "C4":
        return (n >= 2) & (nw >= 2) & (nw > 0.75 * n)
    raise ValueError(d)


def clone_filter(base, d, umi_set=frozenset()):
    """boolean array over base rows: clone enters under d.  C1s (amended after G1): n >= 2, plus EVERY singleton with max_redundancy >= 2 (mutated or not),
    plus every singleton of a confirmed single-cell / UMI study."""
    n = base["n_distinct_seqs"].to_numpy()
    if d == "C0":
        return np.ones(len(base), bool)
    if d == "C1s":
        return (n >= 2) | ((n == 1) & ((base["max_redundancy"].to_numpy() >= 2) | base["study"].isin(umi_set).to_numpy()))
    return n >= 2


def derive_table(base, tok, codons, d, chain, umi_set=frozenset()):
    """base: 23c clone table (C0) of one donor job; tok: token support; codons: focal codon table."""
    umi = tok["clone_id"].map(base.set_index("clone_id")["study"]).isin(umi_set).to_numpy() if d == "C1s" else None
    called = tok[call_mask(tok, d, umi)].copy()
    called["_umi"] = umi[call_mask(tok, d, umi)] if umi is not None else False
    enter = clone_filter(base, d, umi_set)
    out = base[enter].copy().reset_index(drop=True)
    called["tier"] = np.where(called["_umi"].to_numpy() & (called["n_with"].to_numpy() < 2), "supported", tier_of(called["n_with"].to_numpy(), called["max_red"].to_numpy()))
    called["detail"] = called["token"] + ":" + called["n_with"].astype(str) + ":" + called["max_red"].astype(str) + ":" + called["tier"]
    called = called[called["clone_id"].isin(set(out["clone_id"]))]
    cg = called.groupby("clone_id", sort=False)
    cm = cg["token"].agg(",".join)
    cd = cg["detail"].agg(";".join)
    nm = cg.size()
    out["consensus_mutations"] = out["clone_id"].map(cm).fillna("")
    out["consensus_detail"] = out["clone_id"].map(cd).fillna("")
    out["n_mutations"] = out["clone_id"].map(nm).fillna(0).astype("int64")
    cod = codons.set_index(["clone_id", "kn", "aa"])["obs_codon"] if len(codons) else None
    for kn, ip in AMAP[chain].items():
        p = f"{chain}{kn}"
        c_p = called[called["imgt_pos"] == ip].copy()
        # masks / screen are applied PER CALLED TOKEN (SPEC_32 4b): tokens that are not masked / screened are preferred, then the largest n_with,
        # then the alphabetically first residue (tie flag set only among tokens of the chosen class).  A clone whose called tokens at p are all bad keeps a bad
        # token in {p}_cons_mut_aa (the machinery then treats the clone as ineligible at p, exactly as for a single masked call).
        c_p["_bad"] = (c_p["masked"] | c_p["screened"]).astype(int)
        c_p = c_p.sort_values(["clone_id", "_bad", "n_with", "aa"], ascending=[True, True, False, True], kind="stable")
        top = c_p.drop_duplicates("clone_id", keep="first").set_index("clone_id")
        nd = c_p.groupby("clone_id").size()
        same_cls = c_p["_bad"] == c_p["clone_id"].map(top["_bad"])
        mx = c_p["clone_id"].map(top["n_with"])
        ntie = ((c_p["n_with"] == mx) & same_cls).groupby(c_p["clone_id"]).sum()
        has_t = c_p[(c_p["aa"] == TARGET[(chain, kn)]) & (c_p["_bad"] == 0)].groupby("clone_id").size()
        idx = out["clone_id"]
        out[f"{p}_cons_mut_aa"] = idx.map(top["aa"]).fillna("")
        out[f"{p}_tier"] = idx.map(top["tier"]).fillna("")
        out[f"{p}_n_carriers"] = idx.map(top["n_with"]).fillna(0).astype("int64")
        out[f"{p}_n_dest"] = idx.map(nd).fillna(0).astype("int64")
        out[f"{p}_tie"] = (idx.map(ntie).fillna(0) > 1).to_numpy()
        out[f"{p}_has_target"] = idx.isin(has_t.index).to_numpy()
        if f"{p}_obs_codon" in out.columns:
            if cod is None:
                out[f"{p}_obs_codon"] = ""
            else:
                keys = list(zip(out["clone_id"], [kn] * len(out), out[f"{p}_cons_mut_aa"]))
                out[f"{p}_obs_codon"] = pd.Series(keys, index=out.index).map(cod.to_dict()).fillna("")
    out["size_class"] = size_class(out["n_distinct_seqs"].to_numpy())
    return out


UMI = frozenset()


def derive_job(args):
    chain, rg, dirpath, umi_set = args
    d = Path(dirpath)
    base = pq.ParquetFile(d / f"clone_base_{chain}.parquet").read_row_group(rg).to_pandas()
    tok = pq.ParquetFile(d / f"clone_token_support_{chain}.parquet").read_row_group(rg).to_pandas()
    cod = pq.ParquetFile(d / f"clone_focal_codons_{chain}.parquet").read_row_group(rg).to_pandas()
    seqs = pq.ParquetFile(d / f"seq_tokens_{chain}.parquet").read_row_group(rg).to_pandas()
    res = {dname: derive_table(base, tok, cod, dname, chain, frozenset(umi_set)) for dname in DEFS}
    meta = base.set_index("clone_id")[["donor_id", "v_allele", "v_gene", "n_distinct_seqs"]]
    w = seqs.copy()
    for c in ("donor_id", "v_allele", "v_gene"):
        w[c] = w["clone_id"].map(meta[c])
    w["L_s"] = w["n_tokens"]
    w["size_class"] = size_class(w["clone_id"].map(meta["n_distinct_seqs"]).to_numpy())
    res["W"] = w[["clone_id", "donor_id", "v_allele", "v_gene", "seq_idx", "weight", "tokens", "L_s", "size_class"]]
    return res


def reorder(chain, outdir):
    """SPEC_32 4b: every derived table in the row order of the existing oas_clones_{chain}.parquet (primary rows); subsets keep the relative order; W by clone then seq_idx."""
    import pyarrow.compute as pc
    old = pq.read_table(OUT / f"oas_clones_{chain}.parquet", columns=["clone_id", "variant"])
    old = old.filter(pc.equal(old["variant"], "primary"))["clone_id"].combine_chunks()
    for dname in DEFS + ["W"]:
        f = outdir / (f"oas_clones_{chain}_{dname}.parquet" if dname != "W" else f"oas_seqs_weighted_{chain}.parquet")
        t = pq.read_table(f)
        pos = pc.index_in(t["clone_id"].combine_chunks(), value_set=old).to_numpy(zero_copy_only=False)
        assert not np.isnan(pos.astype(float)).any(), f"{dname}: clone_id not in the existing table"
        order = np.argsort(pos, kind="stable")
        t = t.take(pa.array(order))
        pq.write_table(t, str(f) + ".tmp", row_group_size=500_000)
        os.replace(str(f) + ".tmp", f)
        log(f"reorder {chain} {dname}: {t.num_rows:,} rows in existing clone order")


def run_derive(chain, srcdir, outdir):
    global UMI
    UMI = umi_studies()
    log(f"derive {chain}: C1s singleton-inclusion studies (confirmed single-cell / UMI): {sorted(UMI)}")
    t0 = time.time()
    n_rg = pq.ParquetFile(srcdir / f"clone_base_{chain}.parquet").num_row_groups
    for f in ("clone_token_support", "seq_tokens", "clone_focal_codons"):
        n_f = pq.ParquetFile(srcdir / f"{f}_{chain}.parquet").num_row_groups
        assert n_f == n_rg, f"row-group misalignment: clone_base {n_rg} vs {f} {n_f}"
    log(f"derive {chain}: {n_rg} row groups -> {outdir}")
    outdir.mkdir(parents=True, exist_ok=True)
    tmpl = template_schema(chain)
    extra = [pa.field("size_class", pa.large_string())]
    for kn in AMAP[chain]:
        p = f"{chain}{kn}"
        extra += [pa.field(f"{p}_n_dest", pa.int64()), pa.field(f"{p}_tie", pa.bool_()), pa.field(f"{p}_has_target", pa.bool_())]
    schema = pa.schema([tmpl.field(i) for i in range(len(tmpl))] + extra)
    cols = [f.name for f in schema]
    ls = pa.large_string()
    wschema = pa.schema([("clone_id", ls), ("donor_id", ls), ("v_allele", ls), ("v_gene", ls), ("seq_idx", pa.int64()),
                         ("weight", pa.float64()), ("tokens", ls), ("L_s", pa.int64()), ("size_class", ls)])
    writers = {"W": pq.ParquetWriter(outdir / f"oas_seqs_weighted_{chain}.parquet", wschema)}
    counts = {}
    with Pool(cfg.N_WORKERS) as pool:
        for k, res in enumerate(pool.imap_unordered(derive_job, [(chain, rg, str(srcdir), sorted(UMI)) for rg in range(n_rg)]), 1):
            for dname, t in res.items():
                if dname == "W":
                    writers["W"].write_table(pa.Table.from_pandas(t, schema=wschema, preserve_index=False))
                else:
                    tab = pa.Table.from_pandas(t[cols], schema=schema, preserve_index=False)
                    if dname not in writers:
                        writers[dname] = pq.ParquetWriter(outdir / f"oas_clones_{chain}_{dname}.parquet", schema)
                    writers[dname].write_table(tab)
                counts[dname] = counts.get(dname, 0) + len(t)
            if k % 20 == 0 or k == n_rg:
                print(f"  {chain} {k}/{n_rg} row groups {time.time() - t0:.0f}s", flush=True)
    for w in writers.values():
        w.close()
    reorder(chain, outdir)
    log(f"derive {chain} done in {time.time() - t0:.0f}s; rows {counts}")
    return counts



# ============================================================ study error class ==
# Library chemistry of every OAS study in the analysis, from the papers' Methods (OAS metadata has no UMI / single-cell field).  Evidence strings are quoted/paraphrased
# from the sources read on 2026-11-18; 'secondary' = not read in the primary paper.
METHODS_CLASS = {
    "Galson_2020": ("bulk_UMI", "Galson et al. Front Immunol 2020 (10.3389/fimmu.2020.605170); deposited data: 'primer regions, including UMIs and sample barcodes ... used to assign molecular groupings'; duplicate count = UMI count (Zenodo/PRJNA638224 data dictionary). Methods section itself not read in full"),
    "Kim_2020": ("bulk_UMI", "Kim et al. Sci Transl Med 2021 (10.1126/scitranslmed.abd6990) Methods: 'unique molecular identifier (UMI) sequences were extracted, and the reads were clustered according to the UMI sequences ... consensus sequence of each subcluster'; bulk PBMC RNA, Illumina MiSeq"),
    "Nielsen_2020": ("bulk_noUMI", "Nielsen et al. Cell Host Microbe 2020 Methods: random-hexamer RT, isotype + IGHJ/FR1-FR2 multiplexed primers, 8-nt sample barcodes, 4 randomized bases on the IGHJ primer (cluster diversity, not molecular tags), AmpliTaq Gold, MiSeq PE300; no UMI or consensus step described"),
    "Montague_2021": ("bulk_noUMI", "Montague et al. Cell Rep 2021 STAR Methods: random-hexamer RT, FR1-specific forward + IgG constant reverse primers, sample barcodes, pRESTO duplicate collapse and similarity-based error correction of low-frequency sequences; no UMIs"),
    "Mor_2021": ("single_cell", "Mor et al. PLoS Pathog 2021 (10.1371/journal.ppat.1009165) Methods: CD19+ B cells on 10x Chromium Next GEM Single Cell V(D)J v1.1, Cell Ranger contig assembly"),
    "Jaffe_2022": ("single_cell", "Jaffe et al. Nature 2022 (10.1038/s41586-022-05371-z): 10x Genomics single-cell paired BCR (naive and memory B cells); authors are 10x employees. Methods not read in full"),
    "Woodruff_2020": ("mixed_unverified", "Woodruff et al. Nat Immunol 2020 (10.1038/s41590-020-00814-z): secondary summary only = 10x single-cell V(D)J on 5,338 cells plus bulk V(D)J of CD138-enriched ASC from two patients; which one SRR12113363-type runs are is not resolved"),
    "Bernardes_2020": ("mixed_unverified", "Bernardes et al. Immunity 2020 (10.1016/j.immuni.2020.11.017): abstract-level source only = 10x scRNA-seq with single-cell BCR profiling AND bulk BCR amplicon sequencing; which SRR runs are which is not resolved"),
}
EMP_R_MAX = 1.10          # fixed a priori: singleton tokens may be at most 10% over-represented at cold vs hot sites relative to multi-sequence (strict) tokens
EMP_MIN_TOKENS = 2000     # minimum singleton tokens (HC + LC pooled) for the empirical check to be assessable


def _quartile_table(chain):
    P = pd.read_csv(OUT / "s5f_imgt_position.tsv", sep="\t", dtype={"imgt_pos": str},
                    usecols=["germline_allele", "chain", "imgt_pos", "p_pos_raw_mutability"])
    P = P[(P.chain == chain) & P.imgt_pos.str.fullmatch(r"\d+")].copy()
    P["p"] = P.imgt_pos.astype(int)
    P = P[(P.p >= {"HC": 36, "LC": 24}[chain]) & (P.p < cfg.IMGT_POS_CUTOFF[chain])]
    P = P.dropna(subset=["p_pos_raw_mutability"])
    r = P.groupby("germline_allele")["p_pos_raw_mutability"].rank(method="first")
    n = P.groupby("germline_allele")["p_pos_raw_mutability"].transform("size")
    P["q"] = np.minimum(((r - 1) * 4 // n).astype(int), 3)
    return P[["germline_allele", "imgt_pos", "q"]].rename(columns={"germline_allele": "v_allele"})


def _study_job(args):
    chain, rg = args
    Q = _QT[chain]
    t = pq.ParquetFile(SPEC / f"clone_token_support_{chain}.parquet").read_row_group(rg, columns=["clone_id", "donor_id", "v_allele", "n_distinct_seqs", "imgt_pos", "n_with", "max_red"]).to_pandas()
    t = t.merge(Q, on=["v_allele", "imgt_pos"], how="inner")
    t["study"] = t["clone_id"].str.split(":").str[0]
    sing = t["n_distinct_seqs"] == 1
    strict = (t["n_distinct_seqs"] >= 2) & (t["n_with"] >= 2) & (t["n_with"] > 0.5 * t["n_distinct_seqs"])
    t["cls"] = np.where(sing & (t["max_red"] >= 2), "singleton_red2", np.where(sing, "singleton_red1", np.where(strict, "strict", "other")))
    g = t[t.cls != "other"].groupby(["study", "donor_id", "cls", "q"]).size().reset_index(name="n")
    return chain, g


def _init_q():
    global _QT
    _QT = {c: _quartile_table(c) for c in ("HC", "LC")}


def run_studies():
    """SPEC_32 4b study-level error correction: methods class + empirical cold/hot singleton check per study -> spec32/study_error_class.tsv"""
    parts = []
    for chain in ("HC", "LC"):
        n_rg = pq.ParquetFile(SPEC / f"clone_token_support_{chain}.parquet").num_row_groups
        with Pool(cfg.N_WORKERS, initializer=_init_q) as pool:
            for ch, g in pool.imap_unordered(_study_job, [(chain, k) for k in range(n_rg)]):
                g["chain"] = ch
                parts.append(g)
    G = pd.concat(parts, ignore_index=True).groupby(["study", "chain", "donor_id", "cls", "q"], as_index=False)["n"].sum()
    G.to_csv(SPEC / "study_error_counts_by_donor.tsv", sep="\t", index=False)
    # clone-level facts per study (primary clone tables)
    cl = []
    for chain in ("HC", "LC"):
        b = pq.read_table(SPEC / f"clone_base_{chain}.parquet", columns=["study", "donor_id", "n_distinct_seqs", "max_redundancy"]).to_pandas()
        b["chain"] = chain
        cl.append(b)
    cl = pd.concat(cl)
    rng = np.random.default_rng(cfg.RANDOM_SEED + 3232)

    def ratio(g):
        """cold / hot token ratio R = (singleton Q0/Q3) / (strict Q0/Q3) from a donor-level table"""
        def cr(c):
            x = g[g.cls.isin(c)]
            a, b = x[x.q == 0].n.sum(), x[x.q == 3].n.sum()
            return a / b if b else np.nan
        return cr(["singleton_red1", "singleton_red2"]) / cr(["strict"]), cr(["singleton_red1"]) / cr(["strict"])
    rows = []
    for study in sorted(set(G.study) | set(cl.study)):
        gs = G[G.study == study]
        c = cl[cl.study == study]
        r = dict(study=study, chains=",".join(sorted(c.chain.unique())), n_clones=len(c), n_donors=c.donor_id.nunique(),
                 share_singleton_clones=float((c.n_distinct_seqs == 1).mean()),
                 share_singleton_red2=float(((c.n_distinct_seqs == 1) & (c.max_redundancy >= 2)).sum() / max((c.n_distinct_seqs == 1).sum(), 1)),
                 n_singleton_tokens=int(gs[gs.cls.str.startswith("singleton")].n.sum()), n_strict_tokens=int(gs[gs.cls == "strict"].n.sum()))
        for ch in ("HC", "LC"):
            x = gs[gs.chain == ch]
            r[f"R_cold_hot_{ch}"] = ratio(x)[0] if len(x) and x[x.cls == "strict"].n.sum() > 0 else np.nan
        R, R1 = ratio(gs) if len(gs) else (np.nan, np.nan)
        r["R_cold_hot_singleton_over_strict"] = R
        r["R_cold_hot_singleton_red1_over_strict"] = R1
        # donor bootstrap of R
        dons = gs.donor_id.unique()
        bs = []
        if len(dons) >= 2 and np.isfinite(R):
            byd = {d: g_ for d, g_ in gs.groupby("donor_id")}
            for _ in range(200):
                pick = rng.choice(dons, len(dons))
                bs.append(ratio(pd.concat([byd[d] for d in pick]))[0])
            bs = np.array(bs)
            bs = bs[np.isfinite(bs)]
        r["R_ci_low"], r["R_ci_high"] = (float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))) if len(bs) >= 50 else (np.nan, np.nan)
        mc = METHODS_CLASS.get(study, ("not_in_analysis", ""))
        r["methods_class"], r["methods_evidence"] = mc
        r["assessable"] = bool(r["n_singleton_tokens"] >= EMP_MIN_TOKENS and np.isfinite(R))
        r["empirical_ok"] = bool(r["assessable"] and R < EMP_R_MAX)
        r["c1s_singletons_included"] = bool(mc[0] in ("single_cell", "bulk_UMI") and r["empirical_ok"])
        rows.append(r)
    T = pd.DataFrame(rows)
    T.to_csv(SPEC / "study_error_class.tsv", sep="\t", index=False)
    log("study_error_class.tsv written:\n" + T[["study", "methods_class", "n_singleton_tokens", "R_cold_hot_singleton_over_strict", "R_ci_low", "R_ci_high", "assessable", "empirical_ok", "c1s_singletons_included"]].round(3).to_string(index=False))
    return T


# ===================================================================== check ==
def check_s1(chain, dirpath, subset=False):
    """S1: oas_clones_{chain}_C0.parquet == existing oas_clones_{chain}.parquet (primary) on every compared column.
    subset=True (test mode): compare only the clones present in the new table."""
    new = pq.read_table(dirpath / f"oas_clones_{chain}_C0.parquet").to_pandas()
    old = pq.read_table(OUT / f"oas_clones_{chain}.parquet").to_pandas()
    old = old[old.variant == "primary"]
    if subset:
        old = old[old.clone_id.isin(set(new.clone_id))]
    old = old.reset_index(drop=True)
    fails = []
    if len(new) != len(old):
        fails.append(f"row count new {len(new)} vs old {len(old)}")
    if new.clone_id.nunique() != len(new) or old.clone_id.nunique() != len(old):
        fails.append("duplicate clone_id")
    new = new.set_index("clone_id")
    old = old.set_index("clone_id")
    if set(new.index) != set(old.index):
        fails.append(f"clone_id sets differ: only new {len(set(new.index) - set(old.index))}, only old {len(set(old.index) - set(new.index))}")
    ids = old.index.intersection(new.index)
    cols = [c for c in old.columns if c != "variant"]
    ndiff = {}
    for c in cols:
        if c not in new.columns:
            fails.append(f"column {c} missing")
            continue
        a, b = new.loc[ids, c], old.loc[ids, c]
        if a.dtype.kind in "fiu" or b.dtype.kind in "fiu":
            bad = ~((a.astype(float) == b.astype(float)) | (a.isna() & b.isna()))
        else:
            bad = ~((a.fillna("").astype(str) == b.fillna("").astype(str)))
        if bad.any():
            ndiff[c] = int(bad.sum())
    if ndiff:
        fails.append(f"column mismatches (rows): {ndiff}")
    return fails, len(old)


def check_s3(chain, dirpath):
    w = pq.read_table(dirpath / f"oas_seqs_weighted_{chain}.parquet", columns=["clone_id", "weight"]).to_pandas()
    s = w.groupby("clone_id")["weight"].sum()
    return float((s - 1).abs().max()), len(s)


# =================================================================== summary ==
def run_summary(dirpath):
    pm = common.partner_residue_map()
    screen = common.load_screen_flags()
    srows, erows = [], []
    for chain in ("HC", "LC"):
        scopes = common.scope_pred(chain)
        for d in DEFS:
            t = pq.read_table(dirpath / f"oas_clones_{chain}_{d}.parquet").to_pandas()
            sm = {sc: t["v_gene"].map(f).to_numpy(dtype=bool) for sc, f in scopes.items()}
            al, dn = t["v_allele"].to_numpy(), t["donor_id"].to_numpy()
            for kn, ip in AMAP[chain].items():
                p = f"{chain}{kn}"
                cons = t[f"{p}_cons_mut_aa"].to_numpy(object)
                bad = np.array([(c != "" and c in pm.get((chain, a, ip), {})) or ((x, a, ip, c) in screen) for c, a, x in zip(cons, al, dn)])
                t[f"{p}_ev"] = (cons != "") & ~bad
                t[f"{p}_sp"] = t[f"{p}_has_target"].to_numpy() & ~bad
            toks = t["consensus_detail"].str.split(";").explode()
            toks = toks[toks.notna() & (toks != "")]
            nw = toks.str.split(":").str[1].astype(int)
            nwb = pd.cut(nw, [0, 1, 2, 4, 9, 10 ** 9], labels=["1", "2", "3-4", "5-9", "10+"])
            for sc in scopes:
                m = sm[sc]
                g = t[m]
                r = {"calldef": d, "chain": chain, "scope": sc, "clones": len(g), "donors": g.donor_id.nunique(),
                     "studies": g.study.nunique(), "seqs": int(g.n_distinct_seqs.sum()), "L_median": float(g.n_mutations.median()) if len(g) else np.nan,
                     "L_mean": float(g.n_mutations.mean()) if len(g) else np.nan}
                for s in SIZE_LABELS:
                    r[f"share_size_{s}"] = float((g.size_class == s).mean()) if len(g) else np.nan
                for kn in AMAP[chain]:
                    r[f"events_pos_{chain}{kn}"] = int(g[f"{chain}{kn}_ev"].sum())
                    r[f"events_spec_{chain}{kn}"] = int(g[f"{chain}{kn}_sp"].sum())
                    r[f"multidest_{chain}{kn}"] = int((g[f"{chain}{kn}_n_dest"] > 1).sum())
                    r[f"tie_{chain}{kn}"] = int(g[f"{chain}{kn}_tie"].sum())
                tk = nwb[g.index.intersection(nwb.index)] if False else None
                inscope = set(g.index)
                tm = toks.index.isin(inscope)
                vc = nwb[tm].value_counts()
                for s in SIZE_LABELS:
                    r[f"tokens_nwith_{s}"] = int(vc.get(s, 0))
                srows.append(r)
        # W
        w = pq.read_table(dirpath / f"oas_seqs_weighted_{chain}.parquet").to_pandas()
        wm = {sc: w["v_gene"].map(f).to_numpy(dtype=bool) for sc, f in scopes.items()}
        cl = pq.read_table(dirpath / f"oas_clones_{chain}_C2.parquet", columns=["clone_id", "study"]).to_pandas().set_index("clone_id")["study"]
        w["study"] = w["clone_id"].map(cl)
        for sc in scopes:
            g = w[wm[sc]]
            r = {"calldef": "W", "chain": chain, "scope": sc, "clones": g.clone_id.nunique(), "donors": g.donor_id.nunique(),
                 "studies": g.study.nunique(), "seqs": len(g), "L_median": float(g.L_s.median()) if len(g) else np.nan,
                 "L_mean": float(g.L_s.mean()) if len(g) else np.nan}
            for s in SIZE_LABELS:
                r[f"share_size_{s}"] = float(g.weight[g.size_class == s].sum() / max(g.weight.sum(), 1e-9)) if len(g) else np.nan
            srows.append(r)
    S = pd.DataFrame(srows)
    S.to_csv(SPEC / "calldef_summary.tsv", sep="\t", index=False)
    log(f"summary written: {len(S)} rows")
    return S


def main():
    stage = sys.argv[1] if len(sys.argv) > 1 else ""
    SPEC.mkdir(parents=True, exist_ok=True)
    if stage == "test":
        td = WORK / "test32"
        studies = {"HC": {"Nielsen_2020"}, "LC": {"Jaffe_2022"}}
        tot_proj = 0.0
        for chain in ("HC", "LC"):
            t0 = time.time()
            secs_b, nr = run_build(chain, td, studies[chain])
            t1 = time.time()
            run_derive(chain, td, td)
            secs_d = time.time() - t1
            # reads in the full set (all studies), win_covered rows ~ rows of the oas_seqs parquet
            tot_rows = sum(pq.ParquetFile(f).metadata.num_rows for f in (OUT / f"oas_seqs_{chain}").glob("*.parquet"))
            test_rows = sum(pq.ParquetFile(f).metadata.num_rows for f in (OUT / f"oas_seqs_{chain}").glob("*.parquet") if f.stem in studies[chain])
            scale = tot_rows / test_rows
            proj_b, proj_d = secs_b * scale, secs_d * scale
            log(f"TEST {chain}: study rows {test_rows:,} of {tot_rows:,} (x{scale:.1f}); build {secs_b:.0f}s, derive {secs_d:.0f}s -> "
                f"projected full build {proj_b / 3600:.2f} h, derive {proj_d / 3600:.2f} h (upper bound: pool start-up amortises)")
            tot_proj += proj_b
            fails, n = check_s1(chain, td, subset=True)
            log(f"TEST S1 {chain} (one study): {'PASS' if not fails else 'FAIL'} ({n:,} clones) {fails}")
        log(f"TEST projected total build (HC+LC) {tot_proj / 3600:.2f} h (S4 stop threshold 6 h)")
        return
    if stage == "build":
        for chain in ("HC", "LC"):
            run_build(chain, SPEC)
    elif stage == "studies":
        run_studies()
    elif stage == "derive":
        for chain in ("HC", "LC"):
            run_derive(chain, SPEC, SPEC)
    elif stage == "summary":
        run_summary(SPEC)
    elif stage == "check":
        d = Path(sys.argv[2]) if len(sys.argv) > 2 else SPEC
        ok = True
        for chain in ("HC", "LC"):
            fails, n = check_s1(chain, d)
            log(f"S1 {chain}: {'PASS' if not fails else 'FAIL'} ({n:,} clones) {fails}")
            ok &= not fails
            dev, nc = check_s3(chain, d)
            log(f"S3(weights) {chain}: max |sum w - 1| = {dev:.2e} over {nc:,} clones")
            ok &= dev < 1e-9
        sys.exit(0 if ok else 2)
    else:
        print(__doc__)


if __name__ == "__main__":
    main()
