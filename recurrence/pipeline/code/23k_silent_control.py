"""
23k_silent_control.py -- optional discriminating test (a) (Cole 2026-11-12): SILENT-mutation control for the coupling.  BioPhy-Seq env.
Co-targeting (a shared AID/pol-eta event, or any mutation process that acts on both codons regardless of the encoded residue) predicts that
SILENT co-occurrence is about as strong as replacement co-occurrence; selection on the encoded residues predicts replacement > silent.
Stage 1 (extract): per OAS clone (the same 'primary' read set and the same 23c clone partition: win_covered, then no V indel; clone key from
  23c.cluster_rows) call a SILENT change at each of the 7 codons when the clone's distinct sequences carrying a synonymous change at that codon
  (observed codon != germline codon, same aa) exceed CLONE_CONSENSUS_FRAC of the clone's distinct sequences (the replacement rule of 23c).
  Also the clone's mean V identity (nt load proxy).  -> result/full_depth/silent_calls_{HC,LC}.parquet
Stage 2 (analyse): per scope (germline, family) and pair (HC 55-58, 51-55, 51-58; LC 28-32) the Mantel-Haenszel log OR, donor-bootstrap CI (2000),
  for  replacement x replacement (the 23g3 definition: consensus replacement at both codons, clones callable at both)  and
       silent x silent (consensus silent codon at both; clones callable at both; codons that also carry a consensus replacement are not silent).
  Strata (primary) = deciles of L_bg = n_mutations (replacement load) minus the clone's replacement mutations at the two sites, as in 23g3;
  sensitivity = deciles of mean nt divergence (1 - v_identity), which also counts silent mutations.  Silent events per codon, donors with silent
  events and the number of double events are reported; a pair x scope is flagged 'sparse' when silent doubles < 10.
  J: not fitted for the silent control -- there are no silent S5F offsets in the pipeline, and the no-offset stratified logistic J equals the MH
  estimate (23g3v equivalence check, max |diff| 0.008).
Outputs: qc/full_depth/silent_control.tsv, qc/full_depth/silent_counts_per_codon.tsv
"""
import sys
import time
import warnings
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

C23 = seqproc._load_module("c23c", "23c_clonotype_and_consensus.py")
G = seqproc._load_module("g3", "23g3_ising_lbg.py")
common, S = G.common, G.S
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
AMAP = C23.AMAP
FRAC = cfg.CLONE_CONSENSUS_FRAC
PAIRS = {"HC": [("55", "58"), ("51", "55"), ("51", "58")], "LC": [("28", "32")]}


def worker(args):
    path, donor, rgs, chain = args
    cols = ["donor_id", "file", "row_idx", "v_gene", "j_gene", "cdr3_aa", "win_covered", "v_indel", "v_identity"]
    for kn in AMAP[chain]:
        p = f"{chain}{kn}"
        cols += [f"{p}_gaa", f"{p}_gcod", f"{p}_ocod", f"{p}_oaa"]
    df = pq.ParquetFile(path).read_row_groups(rgs, columns=cols).to_pandas()
    df = df[df.win_covered == 1].sort_values(["file", "row_idx"]).reset_index(drop=True)
    df["clone"] = C23.cluster_rows(df["donor_id"].to_numpy(), np.full(len(df), chain), df["v_gene"].to_numpy(), df["j_gene"].to_numpy(), df["cdr3_aa"].to_numpy())
    df = df[df.v_indel == 0]
    if df.empty:
        return pd.DataFrame()
    df["div"] = 1.0 - pd.to_numeric(df.v_identity, errors="coerce")
    for kn in AMAP[chain]:
        p = f"{chain}{kn}"
        g, o, ga, oa = (df[f"{p}_gcod"].fillna(""), df[f"{p}_ocod"].fillna(""), df[f"{p}_gaa"].fillna(""), df[f"{p}_oaa"].fillna(""))
        df[f"sil_{kn}"] = ((g != "") & (o != "") & (oa == ga) & (oa != "") & (g != o)).astype(int)
    gr = df.groupby("clone", sort=False)
    out = pd.DataFrame({"n_distinct_seqs": gr.size(), "mean_div": gr["div"].mean()})
    for kn in AMAP[chain]:
        out[f"nsil_{kn}"] = gr[f"sil_{kn}"].sum()
        out[f"silent_{kn}"] = (out[f"nsil_{kn}"] > FRAC * out.n_distinct_seqs).astype(np.int8)
    out["donor_id"] = donor
    return out.reset_index().rename(columns={"clone": "clone_id"})


def extract(chain):
    t0 = time.time()
    jobs = C23.donor_jobs(chain)
    jobs.sort(key=lambda j: -Path(j[0]).stat().st_size)
    parts = []
    with get_context("fork").Pool(cfg.N_WORKERS) as pool:
        for k, r in enumerate(pool.imap_unordered(worker, jobs), 1):
            if len(r):
                parts.append(r)
            if k % 20 == 0 or k == len(jobs):
                print(f"  {chain} {k}/{len(jobs)} {time.time() - t0:.0f}s", flush=True)
    T = pd.concat(parts, ignore_index=True)
    T.to_parquet(OUT / f"silent_calls_{chain}.parquet", index=False)
    print(f"{chain}: {len(T):,} clones with silent calls, {time.time() - t0:.0f}s", flush=True)


def mh_diff(x1, x2, strata, dc, D, B, seed):
    """replacement - silent MH log OR with the SAME donor resamples for both; returns (point diff, ci_low, ci_high)."""
    nb = strata.max() + 1
    key = dc * nb + strata
    def tabs(xi, xj):
        return np.stack([np.bincount(key, weights=v, minlength=D * nb).reshape(D, nb) for v in (xi * xj, xi, xj, np.ones(len(xi)))])
    q1, q2 = tabs(*x1), tabs(*x2)
    def est(q, cnt):
        a, ni, nj, N = np.tensordot(q, cnt, axes=(1, 0))
        return G.mh_log_or(a, ni - a, nj - a, N - ni - nj + a)
    pt = est(q1, np.ones(D)) - est(q2, np.ones(D))
    rng = np.random.default_rng(seed)
    v = np.empty(B)
    for r in range(B):
        cnt = np.bincount(rng.integers(0, D, D), minlength=D).astype(float)
        v[r] = est(q1, cnt) - est(q2, cnt)
    return pt, float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


def analyse():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    share, _ = S.s5f_tables()
    rows, cnts = [], []
    for chain in ("HC", "LC"):
        df = G.E1.load("oas", chain, "primary")
        sc = pd.read_parquet(OUT / f"silent_calls_{chain}.parquet")
        sc = sc.drop(columns=["donor_id", "n_distinct_seqs"]).set_index("clone_id")
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        mem = common.scope_members(df, chain)
        j = df[["clone_id"]].join(sc, on="clone_id")
        print(f"  {chain}: {j.mean_div.notna().mean():.4f} of clones matched to silent calls", flush=True)
        for scope in ("germline", "family"):
            m = mem[scope]
            for kn in AMAP[chain]:
                s = j[f"silent_{kn}"].fillna(0).to_numpy()[m & A[f"ok_pos_{kn}"]]
                ns = j[f"nsil_{kn}"].fillna(0).to_numpy()[m & A[f"ok_pos_{kn}"]]
                rep = A[f"y_pos_{kn}"][m & A[f"ok_pos_{kn}"]]
                don = A["donor"][m & A[f"ok_pos_{kn}"]]
                cnts.append({"chain": chain, "scope": scope, "kabat": kn, "imgt": AMAP[chain][kn], "n_clones_callable": int(len(s)),
                             "n_clones_silent": int(s.sum()), "n_donors_silent": int(pd.Series(don[s > 0]).nunique()),
                             "silent_per_clone": float(s.mean()), "n_clones_replacement": int(rep.sum()),
                             "n_donors_replacement": int(pd.Series(don[rep > 0]).nunique()),
                             "silent_to_replacement_ratio": float(s.sum() / max(rep.sum(), 1))})
            for a, b in PAIRS[chain]:
                mm = m & A[f"ok_pos_{a}"] & A[f"ok_pos_{b}"]
                idx = np.flatnonzero(mm)
                Msum = ((A[f"cons_{a}"][idx] != "").astype(int) + (A[f"cons_{b}"][idx] != "").astype(int))
                Lbg = np.maximum(A["L"][idx] - Msum, 0.0)
                st_L = G.decile_codes(Lbg)
                div = j.mean_div.to_numpy()[idx]
                okdiv = np.isfinite(div)
                dcode, uniq = pd.factorize(A["donor"][idx])
                D = len(uniq)
                xr = [A[f"y_pos_{k}"][idx] for k in (a, b)]
                xs = []
                for k in (a, b):
                    s = j[f"silent_{k}"].fillna(0).to_numpy()[idx]
                    xs.append(((s > 0) & (A[f"y_pos_{k}"][idx] == 0)).astype(float))
                for cls, (xi, xj) in (("replacement", xr), ("silent", xs)):
                    for sname, strata, sel in (("L_bg_deciles", st_L, np.ones(len(idx), bool)), ("nt_divergence_deciles", None, okdiv)):
                        if strata is None:
                            strata = G.decile_codes(div[sel])
                        dc = pd.factorize(dcode[sel])[0]
                        pt, lo, hi = G.mh_pair(xi[sel], xj[sel], strata, dc, dc.max() + 1, 2000, cfg.RANDOM_SEED + 17)
                        dbl = float((xi[sel] * xj[sel]).sum())
                        rows.append({"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "class": cls, "strata": sname,
                                     "mh_log_or": pt, "ci_low": lo, "ci_high": hi, "n_clones": int(sel.sum()), "n_donors": int(dc.max() + 1),
                                     "n_events_i": float(xi[sel].sum()), "n_events_j": float(xj[sel].sum()), "n_doubles": dbl,
                                     "sparse_flag": bool(dbl < 10)})
                dpt, dlo, dhi = mh_diff(tuple(xr), tuple(xs), st_L, dcode, D, 2000, cfg.RANDOM_SEED + 29)
                rows.append({"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "class": "replacement_minus_silent", "strata": "L_bg_deciles",
                             "mh_log_or": dpt, "ci_low": dlo, "ci_high": dhi, "n_clones": len(idx), "n_donors": D,
                             "n_doubles": float((xs[0] * xs[1]).sum()), "sparse_flag": bool((xs[0] * xs[1]).sum() < 10)})
                print(f"  {chain} {scope} {a}-{b} done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(QCD / "silent_control.tsv", sep="\t", index=False)
    C = pd.DataFrame(cnts)
    C.to_csv(QCD / "silent_counts_per_codon.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(C.round(4).to_string(index=False))
    print(R[R.strata == "L_bg_deciles"][["scope","pair","class","mh_log_or","ci_low","ci_high","n_doubles","sparse_flag"]].round(3).to_string(index=False))
    print(R[R.strata != "L_bg_deciles"].round(3).to_string(index=False))


if __name__ == "__main__":
    t0 = time.time()
    if "analyse" not in sys.argv:
        for chain in ("HC", "LC"):
            extract(chain)
    analyse()
    print(f"23k wall {time.time() - t0:.0f}s")
