"""
23e2_estimators.py -- SPEC_23 23e, stage 2 (BioPhy-Seq env, numpy 1.24: the numpy-2 BLAS hang trap).

Every estimator works from the per-donor sums (n, O, E) in result/full_depth/donor_stats.parquet:
  clone_pooled    each clone weight 1:               ratio  sum O / sum E
  donor_balanced  each clone weight 1/n_donor:       ratio of weighted sums  sum(O_d/n_d) / sum(E_d/n_d)
                  (ratio of sums, NOT the mean of per-donor ratios)
  glmm_marginal / glmm_conditional   DETERMINISTIC donor-level Poisson-lognormal, maximum likelihood by adaptive
                  Gauss-Hermite quadrature (23_glmm_quad.py, 25 nodes, self-tested on simulated nulls):
                  O_d ~ Poisson(E_d exp(beta + u_d)), u_d ~ N(0, sigma2).  marginal = exp(beta + sigma2/2);
                  conditional = exp(beta).  CI = donor bootstrap with a REFIT per resample (N_BOOTSTRAP), not the Hessian.
  glmm_marginal_vb / glmm_conditional_vb   the earlier variational-Bayes fit (19's offset wrapper), model-based CI,
                  kept for comparison only.
  donor_balanced additionally drops donors with < cfg.MIN_CLONES_PER_DONOR eligible clones (that estimator only).
  two_stage_dl    19's DerSimonian-Laird on theta_d = log((O_d+.5)/(E_d+.5)), v_d = 1/(O_d+.5).
CI for the three non-GLMM-model estimators: donor bootstrap (N_BOOTSTRAP reps, RANDOM_SEED), percentile.
Scale: enrichment metrics are on the ratio scale; coupling (pair_*) metrics are LOG ratios
(pooled / balanced use the SPEC_22 pseudocount log((O+.5)/(E+.5)); GLMM / DL give beta(+sigma2/2) / theta on the log scale).
Cao has no donor: each clone is its own unit; only clone_pooled (clone bootstrap) is reported there.
Output: result/full_depth/estimates.tsv
"""
import sys
import time
import warnings
import zlib
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

warnings.filterwarnings("ignore")
OUT = cfg.FULL_DEPTH_RESULT
S = seqproc._load_module("s23", "23_stats.py")
d19 = seqproc._load_module("d19", "19_donor_aware_enrichment.py")
GQ = seqproc._load_module("gq", "23_glmm_quad.py")
AMAP = S.AMAP
FOCAL = set()
for ck, kns in S.FOCAL_POS.items():
    for kn in kns:
        FOCAL.add((ck, f"{ck}{kn}"))
        FOCAL.add((ck, S.SPEC_NAMES[(ck, kn)]))
for ck, a, b in S.common.FOCAL_PAIRS:
    FOCAL.add((ck, f"{ck}{a}-{b}"))
    FOCAL.add((ck, f"{S.SPEC_NAMES[(ck, a)]}-{S.SPEC_NAMES[(ck, b)]}"))
KABAT_OF = {}
for ck in AMAP:
    for kind, name, parts in S.metric_list(ck):
        KABAT_OF[(ck, name)] = "-".join(parts)
Z = 1.959963984540054
N_BOOT = cfg.N_BOOTSTRAP


def seed_of(key):
    return (zlib.crc32("|".join(map(str, key)).encode()) + cfg.RANDOM_SEED) % (2 ** 32)


def point(O, E, w, log):
    so, se = float((O * w).sum()), float((E * w).sum())
    if log:
        return float(np.log((so + 0.5) / (se + 0.5)))
    return so / se if se > 0 else np.nan


def boot_ratio(O, E, w, log, rng, B):
    D = len(O)
    idx = rng.integers(0, D, size=(B, D))
    so = (O * w)[idx].sum(axis=1)
    se = (E * w)[idx].sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        v = np.log((so + 0.5) / (se + 0.5)) if log else so / se
    v = v[np.isfinite(v)]
    return (np.percentile(v, 2.5), np.percentile(v, 97.5)) if len(v) else (np.nan, np.nan)


def glmm_fit(O, E, seed):
    ok = E > 0
    if ok.sum() < 10:
        return None
    pop = pd.DataFrame({"y": O[ok], "e_i": E[ok], "donor": np.arange(ok.sum()).astype(str)})
    pop["cluster_id"] = pop["donor"]
    return d19.fit_glmm(pop, False, seed)


def dl_est(O, E):
    theta = np.log((O + 0.5) / (E + 0.5))
    v = 1.0 / (O + 0.5)
    tp, tau2, Q, D = d19.dl_combine(theta, v)
    return tp, tau2


def process_group(args):
    key, O, E, n, nseq = args
    ds, chain, scope, evidence, variant, mask, cfgn, kind, metric = key
    log = kind.startswith("pair")
    D = len(O)
    rng = np.random.default_rng(seed_of(key))
    base = dict(dataset=ds, scope=scope, evidence=evidence, variant=variant, mask_mode=mask, config=cfgn,
                metric=kind, chain=chain, pos_or_pair=metric, kabat_name=KABAT_OF[(chain, metric)],
                scale="log" if log else "ratio", n_donors=D, n_clones=int(n.sum()), n_seqs=int(nseq.sum()),
                n_events=float(O.sum()), n_event_donors=int((O > 0).sum()), n_donors_used=D)
    rows = []
    sparse = float((O == 0).mean()) > 0.5
    # ---- clone_pooled ----
    ones = np.ones(D)
    est = point(O, E, ones, log)
    lo, hi = boot_ratio(O, E, ones, log, rng, N_BOOT)
    rows.append({**base, "estimator": "clone_pooled", "estimate": est, "ci_low": lo, "ci_high": hi,
                 "ci_method": "unit_bootstrap" if ds == "cao" else "donor_bootstrap", "sigma2_donor": np.nan,
                 "note": f"O={O.sum():.0f},E={E.sum():.3f}" + (";no_donor_unit=clone" if ds == "cao" else "")})
    if ds == "cao":
        return rows
    # ---- donor_balanced ----
    keep = n >= cfg.MIN_CLONES_PER_DONOR
    if keep.sum() >= 2:
        Ob, Eb, wb = O[keep], E[keep], 1.0 / n[keep]
        est = point(Ob, Eb, wb, log)
        lo, hi = boot_ratio(Ob, Eb, wb, log, rng, N_BOOT)
    else:
        est = lo = hi = np.nan
    rows.append({**base, "estimator": "donor_balanced", "estimate": est, "ci_low": lo, "ci_high": hi,
                 "ci_method": "donor_bootstrap", "sigma2_donor": np.nan, "n_donors_used": int(keep.sum()),
                 "note": f"min_clones_per_donor={cfg.MIN_CLONES_PER_DONOR};dropped={int((~keep).sum())}"})
    # ---- two_stage_dl ----
    if D >= 2:
        tp, tau2 = dl_est(O, E)
        bs = []
        idx = rng.integers(0, D, size=(N_BOOT, D))
        theta = np.log((O + 0.5) / (E + 0.5))
        v = 1.0 / (O + 0.5)
        for i in range(N_BOOT):
            bs.append(d19.dl_combine(theta[idx[i]], v[idx[i]])[0])
        bs = np.array(bs)
        f = (lambda x: x) if log else np.exp
        rows.append({**base, "estimator": "two_stage_dl", "estimate": float(f(tp)),
                     "ci_low": float(f(np.percentile(bs, 2.5))), "ci_high": float(f(np.percentile(bs, 97.5))),
                     "ci_method": "donor_bootstrap", "sigma2_donor": float(tau2),
                     "note": "sparse_dl_unreliable" if (sparse or D < cfg.MIN_DONORS) else ""})
    # ---- GLMM: deterministic quadrature ML (glmm_marginal / glmm_conditional) ----
    f = (lambda x: x) if log else np.exp
    ok = E > 0
    Oo, Ee = O[ok], E[ok]
    fq = GQ.fit(Oo, Ee) if len(Oo) >= 10 else None
    if fq is None:
        for est_name in ("glmm_marginal", "glmm_conditional", "glmm_marginal_vb", "glmm_conditional_vb"):
            rows.append({**base, "estimator": est_name, "estimate": np.nan, "ci_low": np.nan, "ci_high": np.nan,
                         "ci_method": "n/a", "sigma2_donor": np.nan, "note": "glmm_not_fit(fewer than 10 donors with E>0)"})
        return rows
    x0 = (fq["beta"], 0.5 * np.log(max(fq["sigma2"], 1e-6)))
    bm, bc = [], []
    for b in range(N_BOOT):
        ib = rng.integers(0, len(Oo), size=len(Oo))
        r2 = GQ.fit(Oo[ib], Ee[ib], x0=x0)
        if r2 is not None:
            bm.append(r2["marginal_log"]); bc.append(r2["beta"])
    note = ("sigma2_at_boundary;" if fq["boundary"] else "") + ("sparse;" if sparse else "")
    for est_name, lg, vals in (("glmm_marginal", fq["marginal_log"], bm), ("glmm_conditional", fq["beta"], bc)):
        lo, hi = (np.percentile(vals, 2.5), np.percentile(vals, 97.5)) if len(vals) >= 50 else (np.nan, np.nan)
        rows.append({**base, "estimator": est_name, "estimate": float(f(lg)), "ci_low": float(f(lo)), "ci_high": float(f(hi)),
                     "ci_method": f"donor_bootstrap(refit,B={len(vals)})", "sigma2_donor": fq["sigma2"],
                     "note": note + f"beta={fq['beta']:.4f};quadrature_ML"})
    # ---- GLMM: the earlier variational-Bayes donor-level fit, kept for comparison only ----
    res = glmm_fit(O, E, seed_of(key) % 100000)
    if res is None or "error" in res:
        for est_name in ("glmm_marginal_vb", "glmm_conditional_vb"):
            rows.append({**base, "estimator": est_name, "estimate": np.nan, "ci_low": np.nan, "ci_high": np.nan,
                         "ci_method": "model_based", "sigma2_donor": np.nan, "note": "vb_not_fit"})
    else:
        beta, sd, s2 = res["beta"], res["beta_sd"], res["var_clone"]
        for est_name, lg in (("glmm_marginal_vb", beta + s2 / 2), ("glmm_conditional_vb", beta)):
            rows.append({**base, "estimator": est_name, "estimate": float(f(lg)), "ci_low": float(f(lg - Z * sd)),
                         "ci_high": float(f(lg + Z * sd)), "ci_method": "model_based(beta SE, sigma2 fixed)",
                         "sigma2_donor": float(s2), "note": ("singular_fit;" if res["singular"] else "") + "variational_bayes"})
    return rows


def init():
    warnings.filterwarnings("ignore")


def main():
    t0 = time.time()
    D = pd.read_parquet(OUT / "donor_stats.parquet")
    keys = ["dataset", "chain", "scope", "evidence", "variant", "mask_mode", "config", "kind", "metric"]
    groups = []
    for key, g in D.groupby(keys, sort=False):
        groups.append((key, g["O"].to_numpy(float), g["E"].to_numpy(float), g["n"].to_numpy(float), g["nseq"].to_numpy(float)))
    print(f"{len(groups)} groups; GLMM_BOOT={cfg.GLMM_BOOT}; workers {cfg.N_WORKERS}", flush=True)
    rows = []
    with Pool(cfg.N_WORKERS, initializer=init) as pool:
        for k, r in enumerate(pool.imap_unordered(process_group, groups, chunksize=4), 1):
            rows.extend(r)
            if k % 100 == 0 or k == len(groups):
                print(f"  {k}/{len(groups)} groups, {time.time() - t0:.0f}s", flush=True)
    E = pd.DataFrame(rows)
    cols = ["dataset", "scope", "evidence", "variant", "mask_mode", "config", "estimator", "metric", "chain",
            "pos_or_pair", "kabat_name", "scale", "estimate", "ci_low", "ci_high", "ci_method", "n_donors",
            "n_clones", "n_seqs", "n_events", "n_event_donors", "n_donors_used", "sigma2_donor", "note"]
    E[cols].to_csv(OUT / "estimates.tsv", sep="\t", index=False)
    print(f"wrote estimates.tsv ({len(E)} rows) in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
