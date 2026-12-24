"""
23e1_donor_stats.py -- SPEC_23 23e, stage 1 (germline_reversion env): per-donor sufficient statistics.

For every dataset x chain x scope x evidence x read-variant x mask-mode and every metric (7 positional,
7 specific, 11 pair-positional, 11 pair-specific; definitions in 23_stats.py), the per-donor (n, O, E) sums.
Every estimator and every donor bootstrap in 23e2 works from these tables only, so cost does not grow with
the number of sequences. Also here (they need clone-level data):
  * residue usage (within-position aa composition)                 -> residue_usage.tsv
  * starting-residue breakdown of each specific event              -> starting_residue.tsv
  * multi-step (single-step-inaccessible) specific events: raw counts, Clopper-Pearson CI on frequency and an
    APPROXIMATE e_multistep (product of per-step S5F probabilities along every minimal codon path, germline
    5-mer contexts, paths through a stop excluded, summed over minimal paths, thinned by L). Never merged into
    the single-step ratio.                                          -> multistep_specific.tsv
Configurations (datasets: oas, wu, cao; Cao 'donor' = the clone, no donor estimators downstream):
  main           variant=primary   mask=conditional  evidence=all, strict(OAS)
  indelkeep      variant=indelkeep mask=conditional  evidence=all      (sensitivity: indel reads kept)
  blanket        variant=primary   mask=blanket      evidence=all      (sensitivity: blanket mask)
  nomask         variant=primary   mask=none         evidence=all      (sensitivity: size of masking bias)
Output: result/full_depth/donor_stats.parquet
"""
import itertools
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
S = seqproc._load_module("s23", "23_stats.py")
OUT = cfg.FULL_DEPTH_RESULT
AMAP, TARGET, PAIRS, SPEC_NAMES = S.AMAP, S.TARGET, S.PAIRS, S.SPEC_NAMES
OMI_GERM = {("HC", "31"): "S", ("HC", "51"): "I", ("HC", "55"): "S", ("HC", "58"): "Y", ("HC", "84"): "A",
            ("LC", "28"): "V", ("LC", "32"): "Y"}

CONFIGS = [("main", "primary", "conditional", "all"), ("main", "primary", "conditional", "strict"),
           ("indelkeep", "indelkeep", "conditional", "all"), ("blanket", "primary", "blanket", "all"),
           ("nomask", "primary", "none", "all"), ("partial", "partial", "conditional", "all")]
FILES = {"oas": {"HC": "oas_clones_HC.parquet", "LC": "oas_clones_LC.parquet"},
         "wu": {"HC": "wu_clones.parquet", "LC": "wu_clones.parquet"},
         "cao": {"HC": "cao_clones.parquet", "LC": "cao_clones.parquet"}}
_MS = None
_B23W = None


def load(ds, chain, variant):
    cols = ["clone_id", "variant", "chain", "donor_id", "v_allele", "v_gene", "n_mutations", "consensus_detail", "n_distinct_seqs"]
    for kn in AMAP[chain]:
        cols += [f"{chain}{kn}_cons_mut_aa", f"{chain}{kn}_tier", f"{chain}{kn}_germ_aa"]
    if ds == "oas":
        cols += ["cov_lo", "cov_hi"]
    t = pq.read_table(OUT / FILES[ds][chain], columns=cols).to_pandas()
    t = t[(t.chain == chain) & (t.variant == variant)].reset_index(drop=True)
    if ds == "cao":
        t["donor_id"] = t["clone_id"]               # no donor: each clone is its own unit
    return t


# ----------------------------------------------------------- multi-step E ----

def get_ms():
    global _MS
    if _MS is None:
        s6 = seqproc._load_module("s23a6", "23a6_s5f_imgt.py")     # patches 08's Kabat hooks to IMGT, in memory only
        _MS = s6.d08
    return _MS


def multistep_E(allele, chain, ip, tgt, cache={}):
    key = (allele, chain, ip, tgt)
    if key in cache:
        return cache[key]
    d08 = get_ms()
    g = common.germline_imgt().get((chain, allele))
    val = np.nan
    if g and ip in g["by_label"]:
        ci = g["by_label"][ip]
        seq, labels = g["nt"], g["labels"]
        cod = seq[3 * ci:3 * ci + 3]
        mut, sub = d08.get_s5f(chain)
        win = d08.analyzable_window_codons(labels, chain)
        if os.environ.get("S5F_WINDOW_NORM") == "1":          # 23u: p_i normalized over the allele's own load window [lo, cutoff), as the clone's mutations / L are counted
            global _B23W
            if _B23W is None:
                _B23W = seqproc._load_module("b23e1w", "23b_oas_full_extract.py"); _B23W.init_globals()
            lo_w = _B23W._WIN.get((chain, allele), 36 if chain == "HC" else 24)
            win = [c for c in win if common.imgt_int(labels[c]) >= lo_w]
        mu = {3 * c + k: mut.get(d08.ctx5(seq, 3 * c + k), 0.0) for c in win for k in range(3) if 3 * c + k < len(seq)}
        mu_total = sum(mu.values())
        tcs = [c for c, aa in common.CODON.items() if aa == tgt]
        dmin = min(sum(a != b for a, b in zip(cod, tc)) for tc in tcs)
        if dmin >= 2 and mu_total > 0:
            total = 0.0
            for tc in tcs:
                if sum(a != b for a, b in zip(cod, tc)) != dmin:
                    continue
                sites = [j for j in range(3) if tc[j] != cod[j]]
                for perm in itertools.permutations(sites):
                    cur, prob, valid = list(cod), 1.0, True
                    for step, j in enumerate(perm):
                        ni = 3 * ci + j
                        ctx = d08.ctx5(seq, ni)
                        if ni not in mu or ctx not in sub.columns:
                            valid = False
                            break
                        prob *= (mu[ni] / mu_total) * sub.loc[tc[j], ctx]
                        cur[j] = tc[j]
                        if common.CODON.get("".join(cur)) == "*" and step < len(perm) - 1:
                            valid = False
                            break
                    if valid:
                        total += prob
            val = total
    cache[key] = val
    return val


# --------------------------------------------------------------------- task ----

def run_task(args):
    ds, chain, cfg_name, variant, mask, evidence = args
    t0 = time.time()
    df = load(ds, chain, variant)
    if ds in ("cao", "wu") and variant == "partial":
        return {"stats": pd.DataFrame(), "extra": {}, "args": args, "secs": 0}     # partial-read sensitivity is OAS-only
    if ds == "cao" and evidence == "strict":
        return {"stats": pd.DataFrame(), "extra": {}, "args": args, "secs": 0}
    A = S.clone_arrays(df, chain, evidence=evidence, mask_mode=mask, partial=(variant == "partial"))
    members = common.scope_members(df, chain)
    rows = []
    for scope, sm in members.items():
        for kind, name, parts in S.metric_list(chain):
            g = S.donor_sums(A, sm, kind, parts)
            for r in g.itertuples():
                rows.append((ds, chain, scope, evidence, variant, mask, cfg_name, kind, name, r.donor, r.n, r.O, r.E, r.nseq))
    st = pd.DataFrame(rows, columns=["dataset", "chain", "scope", "evidence", "variant", "mask_mode", "config",
                                     "kind", "metric", "donor", "n", "O", "E", "nseq"])
    extra = {}
    if cfg_name == "main" and evidence == "all":
        ru, sr, ms = [], [], []
        for scope, sm in members.items():
            for kn, ip in AMAP[chain].items():
                tgt, germ_omi = TARGET[(chain, kn)], OMI_GERM[(chain, kn)]
                obs = np.where(A[f"cons_{kn}"] != "", A[f"cons_{kn}"], A[f"germ_{kn}"])
                m = sm & (obs != "")
                d = pd.DataFrame({"aa": obs[m], "donor": A["donor"][m]})
                tot = len(d)
                nd = d.groupby("donor").size()
                for aa, g in d.groupby("aa"):
                    cnt = g.groupby("donor").size()
                    frac_db = float((cnt.reindex(nd.index).fillna(0) / nd).mean())
                    ru.append({"dataset": ds, "chain": chain, "scope": scope, "kabat_name": kn, "imgt_pos": ip,
                               "aa": aa, "n_clones": len(g), "n_clones_total": tot, "fraction_clone_pooled": len(g) / tot,
                               "fraction_donor_balanced": frac_db, "n_donors": int(g.donor.nunique()),
                               "is_omi32_residue": aa == tgt, "is_omi32_germline_residue": aa == germ_omi})
                # starting residue of the specific event (conditional-mask calls)
                ev = sm & (A[f"cons_{kn}"] == tgt) & A[f"ok_pos_{kn}"]
                if ev.any():
                    e = pd.DataFrame({"germ": A[f"germ_{kn}"][ev], "donor": A["donor"][ev], "acc": A[f"E_exact_{kn}"][ev] > 0})
                    for (ga, acc), g in e.groupby(["germ", "acc"]):
                        sr.append({"dataset": ds, "chain": chain, "scope": scope, "substitution": SPEC_NAMES[(chain, kn)],
                                   "starting_residue": ga, "single_step_accessible": bool(acc), "n_clones": len(g),
                                   "n_donors": int(g.donor.nunique())})
                # multi-step: eligible = single-step-INaccessible clones whose germline aa != target
                el = sm & A[f"ok_pos_{kn}"] & (A[f"E_exact_{kn}"] == 0) & (A[f"germ_{kn}"] != tgt) & (A[f"germ_{kn}"] != "")
                if el.any():
                    k = int((el & (A[f"cons_{kn}"] == tgt)).sum())
                    n = int(el.sum())
                    lo, hi = (stats.beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0,
                              stats.beta.ppf(0.975, k + 1, n - k) if k < n else 1.0)
                    alle = df["v_allele"].to_numpy()[el]
                    em = np.array([multistep_E(a, chain, ip, tgt) for a in alle])
                    Ls = A["L"][el]
                    okm = ~np.isnan(em) & (em > 0)
                    Eexp = float((1 - (1 - np.nan_to_num(em)) ** Ls)[okm].sum())
                    Oexp = float(((A[f"cons_{kn}"] == tgt)[el])[okm].sum())
                    ms.append({"dataset": ds, "chain": chain, "scope": scope, "substitution": SPEC_NAMES[(chain, kn)],
                               "n_eligible_clones": n, "n_clones_with_target": k, "frequency": k / n,
                               "cp_ci_low": lo, "cp_ci_high": hi,
                               "n_donors_with_target": int(pd.Series(A["donor"][el & (A[f"cons_{kn}"] == tgt)]).nunique()),
                               "e_multistep_O": Oexp, "e_multistep_E": Eexp,
                               "e_multistep_ratio_APPROX": (Oexp / Eexp if Eexp > 0 else np.nan),
                               "note": "e_multistep is approximate; never merged into the single-step ratio"})
        extra = {"residue_usage": pd.DataFrame(ru), "starting_residue": pd.DataFrame(sr), "multistep": pd.DataFrame(ms)}
    return {"stats": st, "extra": extra, "args": args, "secs": time.time() - t0}


def main():
    t0 = time.time()
    tasks = [(ds, ck, c[0], c[1], c[2], c[3]) for ds in ("oas", "wu", "cao") for ck in ("HC", "LC") for c in CONFIGS]
    tasks.sort(key=lambda a: (a[0] != "oas", a[1]))
    print(f"{len(tasks)} tasks", flush=True)
    stats_all, ru, sr, ms = [], [], [], []
    with Pool(4) as pool:
        for k, r in enumerate(pool.imap_unordered(run_task, tasks), 1):
            if len(r["stats"]):
                stats_all.append(r["stats"])
            for key, lst in (("residue_usage", ru), ("starting_residue", sr), ("multistep", ms)):
                if key in r["extra"] and len(r["extra"][key]):
                    lst.append(r["extra"][key])
            print(f"  {k}/{len(tasks)} {r['args']} {r['secs']:.0f}s rows={len(r['stats'])}", flush=True)
    D = pd.concat(stats_all, ignore_index=True)
    D.to_parquet(OUT / "donor_stats.parquet", index=False)
    pd.concat(ru).to_csv(OUT / "residue_usage.tsv", sep="\t", index=False)
    pd.concat(sr).to_csv(OUT / "starting_residue.tsv", sep="\t", index=False)
    M = pd.concat(ms)
    M.to_csv(OUT / "multistep_specific.tsv", sep="\t", index=False)
    print(f"\ndonor_stats rows: {len(D):,}; wall {time.time() - t0:.0f}s")
    print("\nmulti-step specific events (I51Y expected; approximate e_multistep):")
    print(M[M.dataset == "oas"].round(5).to_string(index=False))


if __name__ == "__main__":
    main()
