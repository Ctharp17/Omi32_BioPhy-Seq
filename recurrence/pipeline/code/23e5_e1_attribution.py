"""
23e5_e1_attribution.py -- SPEC_23: revised Check E1 and the germline-scope attribution table (BioPhy-Seq env).

REVISED E1 (Cole 2026-11-12). On the SAME k=100 population, recalled in IMGT with the current filters
(coverage + no V-indel; 23e4), for the 8 cells S55G / Y58F (HC) and V28I / Y32F (LC) x germline / family:
  quad   deterministic donor-level Poisson-lognormal ML (23_glmm_quad) on clone-collapsed donor sums
  vb     the variational donor-level fit (19's offset wrapper, donor as the one random effect), same sums
  m19    19's donor + clone model (d19.fit_glmm, has_donor=True) on the READ-level population, clone effect
         marginalised: beta + sigma2_clone/2
All three are on the log scale and donor-conditional (beta), so they are directly comparable.
PASS iff every pairwise gap is within the half-width of the DONOR-BOOTSTRAP CI (N_BOOTSTRAP refits) of the quadrature
estimate. The full 8-cell table with log-scale gaps is printed and written (e1_revised.tsv); exit 2 if it fails.

ATTRIBUTION (germline scope; S55G, Y58F, V28I, Y32F), one row per step and estimator:
  (a) old k=100 Kabat pipeline (19's table)           (b) same reads, IMGT calls (read level, no filters)
  (c) + coverage / V-indel filters (read level)       (d) + clone consensus and conditional masking (k=100 clones)
  (e) full depth (23e)                                (f) each estimator at full depth
Outputs: qc/full_depth/e1_revised.tsv, result/full_depth/attribution_germline.tsv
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
common = S.common
QCD, OUT = cfg.FULL_DEPTH_QC, cfg.FULL_DEPTH_RESULT
AMAP, TARGET = S.AMAP, S.TARGET
CELLS = [("HC", "55", "S", "G"), ("HC", "58", "Y", "F"), ("LC", "28", "V", "I"), ("LC", "32", "Y", "F")]
N_BOOT = cfg.N_BOOTSTRAP
_share, _esub = S.s5f_tables()


def boot_beta(O, E, rng, B):
    fq = GQ.fit(O, E)
    x0 = (fq["beta"], 0.5 * np.log(max(fq["sigma2"], 1e-6)))
    vals = []
    for _ in range(B):
        ib = rng.integers(0, len(O), len(O))
        r = GQ.fit(O[ib], E[ib], x0=x0)
        if r is not None:
            vals.append(r["beta"])
    return fq, float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def vb_fit(O, E):
    ok = E > 0
    pop = pd.DataFrame({"y": O[ok], "e_i": E[ok], "donor": np.arange(ok.sum()).astype(str)})
    pop["cluster_id"] = pop["donor"]
    r = d19.fit_glmm(pop, False, cfg.RANDOM_SEED)
    return None if r is None or "error" in r else r


def read_level(R, chain, kn, tgt, scope, mask=True):
    """read-level y and e_i = L x E_exact (19's form) for reads in the scope; accessible alleles only."""
    ip = AMAP[chain][kn]
    x = R[R.chain == chain]
    g = common.scope_pred(chain)[scope]
    x = x[x.v_gene.map(g)]
    E = np.array([_esub.get((a, chain, ip, tgt), 0.0) for a in x.v_allele])
    obs = x[f"{chain}{kn}_oaa"].to_numpy()
    germ = x[f"{chain}{kn}_gaa"].to_numpy()
    keep = (E > 0) & (obs != "")
    if mask:
        pm = common.partner_residue_map()
        keep &= ~np.array([o != gg and o in pm.get((chain, a, ip), {}) for o, gg, a in zip(obs, germ, x.v_allele)])
    y = (obs == tgt).astype(float)
    x = x.assign(y=y, e=x.n_mutations.to_numpy(float) * E)[keep]
    return x


def donor_level(x):
    g = x.groupby("donor_id").agg(O=("y", "sum"), E=("e", "sum"), n=("y", "size")).reset_index()
    return g[g.E > 0]


def main():
    t0 = time.time()
    R = pd.read_parquet(QCD / "k100_imgt_reads.parquet")
    C = pd.read_parquet(QCD / "k100_imgt_clones.parquet")
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    rng = np.random.default_rng(cfg.RANDOM_SEED)
    rows, attr = [], []
    est = pd.read_csv(OUT / "estimates.tsv", sep="\t", dtype={"kabat_name": str}, keep_default_na=False) \
        if (OUT / "estimates.tsv").exists() else None
    ref19 = pd.read_csv(cfg.RESULT / "enrichment_estimator_comparison.tsv", sep="\t", dtype=str, keep_default_na=False)
    for chain, kn, g_aa, t_aa in CELLS:
        label = f"{g_aa}{kn}{t_aa}"
        ip = AMAP[chain][kn]
        Ac = S.clone_arrays(C[C.chain == chain].reset_index(drop=True), chain, "all", "conditional", pm, blk, scr)
        Cc = C[C.chain == chain].reset_index(drop=True)
        mem = common.scope_members(Cc, chain)
        for scope in ("germline", "family"):
            # ---- clone-level donor sums (step d) ----
            ds = S.donor_sums(Ac, mem[scope], "specific", [kn])
            O, E = ds.O.to_numpy(float), ds.E.to_numpy(float)
            fq, lo, hi = boot_beta(O, E, rng, N_BOOT)
            vb = vb_fit(O, E)
            # ---- 19's donor + clone model on the read level, same filters ----
            Rk = R[(R.win_covered == 1) & (R.v_indel == 0)]
            xr = read_level(Rk, chain, kn, t_aa, scope)
            xr = xr[xr.clone_primary.notna()]
            pop = pd.DataFrame({"y": xr.y.to_numpy(), "e_i": xr.e.to_numpy(), "donor": xr.donor_id.to_numpy(),
                                "cluster_id": xr.clone_primary.to_numpy()})
            pop = pop[pop.e_i > 0]
            m19 = d19.fit_glmm(pop, True, cfg.RANDOM_SEED)
            b19 = m19["beta"] if m19 and "error" not in m19 else np.nan
            s19c = m19["var_clone"] if m19 and "error" not in m19 else np.nan
            s19d = m19["var_donor"] if m19 and "error" not in m19 else np.nan
            q, v, m = fq["beta"], (vb["beta"] if vb else np.nan), b19 + s19c / 2
            half = (hi - lo) / 2
            gaps = {"quad_vs_vb": abs(q - v), "quad_vs_19m": abs(q - m), "vb_vs_19m": abs(v - m)}
            rows.append({"substitution": label, "scope": scope, "n_donors": len(ds), "n_clones": int(ds.n.sum()),
                         "n_reads_19model": len(pop), "beta_quad": q, "sigma2_quad": fq["sigma2"], "quad_boot_ci_low": lo,
                         "quad_boot_ci_high": hi, "boot_halfwidth": half, "beta_vb": v,
                         "sigma2_vb": vb["var_clone"] if vb else np.nan, "beta_19_conditional": b19,
                         "sigma2_clone_19": s19c, "sigma2_donor_19": s19d, "beta_19_clone_marginalised": m,
                         **{f"gap_{k}": val for k, val in gaps.items()},
                         "all_gaps_within_halfwidth": bool(all(val <= half for val in gaps.values()))})
            # ---------------- attribution (germline only) ----------------
            if scope != "germline":
                continue
            r19 = ref19[(ref19.dataset == "oas_switched") & (ref19.focal_type == "substitution") & (ref19.focal_id == label) &
                        (ref19.tier == "germline") & (ref19.confuser_excluded == "False")]
            for _, r in r19.iterrows():
                if r.estimator in ("pooled", "clone_collapsed") or (r.estimator in ("two_stage_dl", "glmm") and r.estimand == "marginal"):
                    attr.append({"substitution": label, "step": "a_old_k100_kabat", "estimator": r.estimator,
                                 "estimate": float(r.estimate), "ci_low": float(r.ci_low) if r.ci_low not in ("", "nan") else np.nan,
                                 "ci_high": float(r.ci_high) if r.ci_high not in ("", "nan") else np.nan,
                                 "n_units": int(float(r.n_antibodies)) if r.n_antibodies else np.nan,
                                 "n_donors": int(float(r.n_donors)) if r.n_donors else np.nan})
            for step, Rsel in (("b_same_reads_IMGT_calls", R[R.in_19_population]),
                               ("c_plus_coverage_indel_filters", R[(R.win_covered == 1) & (R.v_indel == 0) & R.in_19_population]),
                               ("c2_filters_all_k100_reads", R[(R.win_covered == 1) & (R.v_indel == 0)])):
                x = read_level(Rsel, chain, kn, t_aa, "germline", mask=(step != "b_same_reads_IMGT_calls"))
                dl_ = donor_level(x)
                q2 = GQ.fit(dl_.O.to_numpy(float), dl_.E.to_numpy(float))
                attr.append({"substitution": label, "step": step, "estimator": "pooled_read_level",
                             "estimate": float(x.y.sum() / x.e.sum()), "n_units": len(x), "n_donors": len(dl_)})
                if q2:
                    attr.append({"substitution": label, "step": step, "estimator": "glmm_marginal_quad_readcounts",
                                 "estimate": float(np.exp(q2["marginal_log"])), "n_units": len(x), "n_donors": len(dl_)})
            # (d) clone level k=100
            Od, Ed, nd = ds.O.to_numpy(float), ds.E.to_numpy(float), ds.n.to_numpy(float)
            attr.append({"substitution": label, "step": "d_clone_consensus_masking_k100", "estimator": "clone_pooled",
                         "estimate": float(Od.sum() / Ed.sum()), "n_units": int(nd.sum()), "n_donors": len(ds)})
            attr.append({"substitution": label, "step": "d_clone_consensus_masking_k100", "estimator": "donor_balanced",
                         "estimate": float((Od / nd).sum() / (Ed / nd).sum()), "n_units": int(nd.sum()), "n_donors": len(ds)})
            attr.append({"substitution": label, "step": "d_clone_consensus_masking_k100", "estimator": "glmm_marginal",
                         "estimate": float(np.exp(fq["marginal_log"])), "ci_low": float(np.exp(lo + fq["sigma2"] / 2)),
                         "ci_high": float(np.exp(hi + fq["sigma2"] / 2)), "n_units": int(nd.sum()), "n_donors": len(ds)})
            dlr = d19.dl_combine(np.log((Od + 0.5) / (Ed + 0.5)), 1.0 / (Od + 0.5))
            attr.append({"substitution": label, "step": "d_clone_consensus_masking_k100", "estimator": "two_stage_dl",
                         "estimate": float(np.exp(dlr[0])), "n_units": int(nd.sum()), "n_donors": len(ds)})
            # (e)/(f) full depth
            if est is not None:
                for _, r in est[(est.dataset == "oas") & (est.config == "main") & (est.evidence == "all") & (est.scope == "germline") &
                                (est.pos_or_pair == label) & (est.metric == "specific")].iterrows():
                    attr.append({"substitution": label, "step": "e_f_full_depth", "estimator": r.estimator,
                                 "estimate": float(r.estimate), "ci_low": float(r.ci_low) if r.ci_low != "" else np.nan,
                                 "ci_high": float(r.ci_high) if r.ci_high != "" else np.nan,
                                 "n_units": int(r.n_clones), "n_donors": int(r.n_donors)})
    Rv = pd.DataFrame(rows)
    Rv.to_csv(QCD / "e1_revised.tsv", sep="\t", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 40)
    print("REVISED E1 (log scale, donor-conditional beta; gaps vs the donor-bootstrap half-width of the quadrature estimate)")
    print(Rv[["substitution", "scope", "n_donors", "n_clones", "beta_quad", "beta_vb", "beta_19_conditional", "sigma2_clone_19",
              "beta_19_clone_marginalised", "gap_quad_vs_vb", "gap_quad_vs_19m", "gap_vb_vs_19m", "boot_halfwidth",
              "all_gaps_within_halfwidth"]].round(4).to_string(index=False))
    ok = bool(Rv.all_gaps_within_halfwidth.all())
    print(f"\nCHECK E1 (revised): {'PASS' if ok else 'FAIL'} -- {int(Rv.all_gaps_within_halfwidth.sum())}/{len(Rv)} cells have every pairwise gap within the bootstrap half-width")
    A = pd.DataFrame(attr)
    A.to_csv(OUT / "attribution_germline.tsv", sep="\t", index=False)
    print("\nATTRIBUTION (germline scope):")
    print(A.round(3).to_string(index=False))
    print(f"\nwall {time.time() - t0:.0f}s")
    if not ok:
        sys.exit(2)


if __name__ == "__main__":
    main()
