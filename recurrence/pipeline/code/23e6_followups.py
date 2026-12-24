"""
23e6_followups.py -- SPEC_23 follow-ups (Cole 2026-11-12, after E1 accepted). BioPhy-Seq env.

 1. E1 isolating check (does not gate anything): quadrature donor-level fit on READ-level donor sums (the counting
    unit of 19) for the 8 E1 cells, next to quad-clone and 19.  -> qc/full_depth/e1_read_vs_clone.tsv
 2. Clone-size diagnostic (full depth, OAS, germline + family): mutation rate and S5F-expected rate per clone-size
    bin (distinct sequences 1, 2-3, 4-10, 11-50, >50) for S55G/Y58F/V28I/Y32F (specific) and positional 51/55/58/28/32;
    within-clone frequency (HC_n_carriers / n_distinct_seqs) of each consensus mutation in clones with >= 4 sequences.
    -> result/full_depth/clone_size_diagnostic.tsv (column `section`)
 3. donor_balanced threshold (cfg.MIN_CLONES_PER_DONOR): donors dropped per scope x chain.
    -> qc/full_depth/donor_balanced_dropped.tsv
 4. rare_events.tsv gets donor counts (n_clones_event / n_donors_event per dataset x substitution x chain).
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

S = seqproc._load_module("s23", "23_stats.py")
GQ = seqproc._load_module("gq", "23_glmm_quad.py")
d19 = seqproc._load_module("d19", "19_donor_aware_enrichment.py")
E5 = seqproc._load_module("e5", "23e5_e1_attribution.py")
common = S.common
QCD, OUT = cfg.FULL_DEPTH_QC, cfg.FULL_DEPTH_RESULT
AMAP, TARGET = S.AMAP, S.TARGET
pd.set_option("display.width", 250, "display.max_columns", 40)


# ------------------------------------------------------------------ 1
def read_vs_clone():
    R = pd.read_parquet(QCD / "k100_imgt_reads.parquet")
    prev = pd.read_csv(QCD / "e1_revised.tsv", sep="\t")
    rng = np.random.default_rng(cfg.RANDOM_SEED + 7)
    rows = []
    Rk = R[(R.win_covered == 1) & (R.v_indel == 0)]
    for chain, kn, g_aa, t_aa in E5.CELLS:
        label = f"{g_aa}{kn}{t_aa}"
        for scope in ("germline", "family"):
            xr = E5.read_level(Rk, chain, kn, t_aa, scope)
            xr = xr[xr.clone_primary.notna()]
            xr = xr[xr.e > 0]
            dl = E5.donor_level(xr)
            O, E = dl.O.to_numpy(float), dl.E.to_numpy(float)
            fq, lo, hi = E5.boot_beta(O, E, rng, cfg.N_BOOTSTRAP)
            p = prev[(prev.substitution == label) & (prev.scope == scope)].iloc[0]
            m19 = p.beta_19_clone_marginalised
            rows.append({"substitution": label, "scope": scope, "n_donors": len(dl), "n_reads": int(len(xr)),
                         "beta_quad_read": fq["beta"], "sigma2_quad_read": fq["sigma2"],
                         "quad_read_ci_low": lo, "quad_read_ci_high": hi, "quad_read_halfwidth": (hi - lo) / 2,
                         "beta_quad_clone": p.beta_quad, "beta_19_conditional": p.beta_19_conditional,
                         "beta_19_clone_marginalised": m19, "boot_halfwidth_clone": p.boot_halfwidth,
                         "gap_quadclone_vs_19": abs(p.beta_quad - m19), "gap_quadread_vs_19": abs(fq["beta"] - m19),
                         "gap_quadread_vs_19_conditional": abs(fq["beta"] - p.beta_19_conditional),
                         "quadread_within_halfwidth_of_19": bool(abs(fq["beta"] - m19) <= max((hi - lo) / 2, p.boot_halfwidth))})
    T = pd.DataFrame(rows)
    T.to_csv(QCD / "e1_read_vs_clone.tsv", sep="\t", index=False)
    print("E1 ISOLATING CHECK: quad on READ-level donor sums vs 19 (log scale)")
    print(T[["substitution", "scope", "n_donors", "n_reads", "beta_quad_read", "beta_quad_clone", "beta_19_conditional",
             "beta_19_clone_marginalised", "gap_quadclone_vs_19", "gap_quadread_vs_19", "quad_read_halfwidth",
             "boot_halfwidth_clone"]].round(3).to_string(index=False))
    return T


# ------------------------------------------------------------------ 2
BINS = [("1", 1, 1), ("2-3", 2, 3), ("4-10", 4, 10), ("11-50", 11, 50), (">50", 51, 10 ** 9)]
SPEC_FOCAL = {"HC": ["55", "58"], "LC": ["28", "32"]}
POS_FOCAL = {"HC": ["51", "55", "58"], "LC": ["28", "32"]}


def clone_size_diag():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    rows = []
    for chain in ("HC", "LC"):
        C = pd.read_parquet(OUT / f"oas_clones_{chain}.parquet")
        C = C[C.variant == "primary"].reset_index(drop=True) if "variant" in C.columns and (C.variant == "primary").any() else C
        A = S.clone_arrays(C, chain, "all", "conditional", pm, blk, scr)
        mem = common.scope_members(C, chain)
        nd = C["n_distinct_seqs"].to_numpy()
        metrics = [("specific", S.SPEC_NAMES[(chain, kn)], kn) for kn in SPEC_FOCAL[chain]] + \
                  [("positional", f"{chain}{kn}", kn) for kn in POS_FOCAL[chain]]
        for scope in ("germline", "family"):
            for kind, name, kn in metrics:
                ok, y, t = S.metric_arrays(A, kind, [kn])
                for bn, lo, hi in BINS:
                    m = mem[scope] & ok & (nd >= lo) & (nd <= hi)
                    n = int(m.sum())
                    O, E = float(y[m].sum()), float(t[m].sum())
                    rows.append({"section": "rate_by_clone_size", "dataset": "oas", "chain": chain, "scope": scope,
                                 "metric": kind, "name": name, "clone_size_bin": bn, "n_clones": n,
                                 "n_donors": int(pd.Series(A["donor"][m]).nunique()), "O": O, "E": E,
                                 "obs_rate": O / n if n else np.nan, "expected_rate": E / n if n else np.nan,
                                 "obs_over_exp": O / E if E > 0 else np.nan,
                                 "mean_load": float(A["L"][m].mean()) if n else np.nan})
                # within-clone frequency of the consensus mutation in clones with >= 4 distinct sequences
                carriers = C[f"{chain}{kn}_n_carriers"].to_numpy(float)
                ev = (y > 0) & mem[scope] & ok & (nd >= 4)
                if ev.any():
                    fr = carriers[ev] / nd[ev]
                    rows.append({"section": "within_clone_frequency_clones_ge4seqs", "dataset": "oas", "chain": chain,
                                 "scope": scope, "metric": kind, "name": name, "clone_size_bin": ">=4",
                                 "n_clones": int(ev.sum()), "n_donors": int(pd.Series(A["donor"][ev]).nunique()),
                                 "freq_median": float(np.median(fr)), "freq_q25": float(np.percentile(fr, 25)),
                                 "freq_q75": float(np.percentile(fr, 75)),
                                 "frac_clones_freq_eq_1": float((fr >= 0.999).mean()),
                                 "frac_clones_freq_lt_0.75": float((fr < 0.75).mean())})
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "clone_size_diagnostic.tsv", sep="\t", index=False)
    r = T[T.section == "rate_by_clone_size"]
    print("\nCLONE-SIZE DIAGNOSTIC (obs rate / expected rate per bin; ratio obs/exp)")
    print(r.pivot_table(index=["chain", "scope", "name"], columns="clone_size_bin", values="obs_over_exp")[
        [b[0] for b in BINS]].round(2).to_string())
    print("\nn clones per bin")
    print(r.pivot_table(index=["chain", "scope", "name"], columns="clone_size_bin", values="n_clones")[[b[0] for b in BINS]].to_string())
    print("\nWITHIN-CLONE FREQUENCY (clones with >=4 distinct sequences)")
    print(T[T.section.str.startswith("within")][["chain", "scope", "name", "n_clones", "freq_median", "freq_q25", "freq_q75",
                                                   "frac_clones_freq_eq_1", "frac_clones_freq_lt_0.75"]].round(3).to_string(index=False))
    return T


# ------------------------------------------------------------------ 3
def dropped_table():
    D = pd.read_parquet(OUT / "donor_stats.parquet")
    D = D[(D.dataset == "oas") & (D.evidence == "all") & (D.config.isin(["main", "partial"])) & (D.kind.isin(["positional", "specific"]))]
    rows = []
    for (cf, chain, scope, kind, metric), g in D.groupby(["config", "chain", "scope", "kind", "metric"]):
        low = g[g.n < cfg.MIN_CLONES_PER_DONOR]
        rows.append({"config": cf, "chain": chain, "scope": scope, "kind": kind, "metric": metric, "n_donors": len(g),
                     "n_donors_dropped": len(low), "n_clones_in_dropped": int(low.n.sum()), "n_clones_total": int(g.n.sum()),
                     "dropped_donors": ";".join(sorted(low.donor)) if len(low) <= 40 else f"{len(low)} donors (see donor_stats)"})
    T = pd.DataFrame(rows)
    T.to_csv(QCD / "donor_balanced_dropped.tsv", sep="\t", index=False)
    m = T[(T.config == "main") & T.metric.isin(["HC51", "LC28"])]
    print(f"\nDONOR_BALANCED threshold (>= {cfg.MIN_CLONES_PER_DONOR} eligible clones); donors dropped at HC51 / LC28:")
    print(m[["chain", "scope", "metric", "n_donors", "n_donors_dropped", "n_clones_in_dropped", "n_clones_total"]].to_string(index=False))
    return T


# ------------------------------------------------------------------ 4
def rare_donor_counts():
    p = OUT / "rare_events.tsv"
    R = pd.read_csv(p, sep="\t", keep_default_na=False)
    R = R.drop(columns=[c for c in ("n_clones_event", "n_donors_event") if c in R.columns])
    # per-scope counts: a row belongs to scope s if its V gene is a member of s (scopes listed in scopes_where_rare)
    rows = []
    cols = {"n_clones_event": [], "n_donors_event": []}
    pred = {ch: common.scope_pred(ch) for ch in ("HC", "LC")}
    for (ds, sub, ch), g in R.groupby(["dataset", "substitution", "chain"]):
        genes = g.v_allele.str.split("*").str[0]
        for sc in ("germline", "family", "broad"):
            m = genes.map(pred[ch][sc]).astype(bool).to_numpy()
            if sc not in ",".join(g.scopes_where_rare.unique()) and not m.any():
                continue
            h = g[m]
            if len(h):
                rows.append({"dataset": ds, "substitution": sub, "chain": ch, "scope": sc,
                             "rare_in_scope": any(sc in x.split(",") for x in g.scopes_where_rare),
                             "n_clones_event": h.clone_id.nunique(), "n_donors_event": h.donor_id.nunique(),
                             "donors": ";".join(sorted(h.donor_id.unique())) if h.donor_id.nunique() <= 8 else ""})
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "rare_event_counts.tsv", sep="\t", index=False)
    g = R.groupby(["dataset", "substitution", "chain"]).agg(n_clones_event=("clone_id", "nunique"), n_donors_event=("donor_id", "nunique")).reset_index()
    R = R.merge(g, on=["dataset", "substitution", "chain"], how="left")
    R.to_csv(p, sep="\t", index=False)
    print("\nRARE EVENTS: clones / donors per dataset x substitution x chain x scope (rows where the event is rare in that scope)")
    print(T[T.rare_in_scope].drop(columns="donors").to_string(index=False))
    print(T[(T.substitution == "I51Y") & (T.dataset == "oas")].to_string(index=False))


def main():
    t0 = time.time()
    which = sys.argv[1:] or ["read", "size", "drop", "rare"]
    if "read" in which:
        read_vs_clone()
    if "size" in which:
        clone_size_diag()
    if "drop" in which:
        dropped_table()
    if "rare" in which:
        rare_donor_counts()
    print(f"\nwall {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
