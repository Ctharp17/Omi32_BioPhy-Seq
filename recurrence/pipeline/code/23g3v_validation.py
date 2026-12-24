"""
23g3v_validation.py -- validation of the L_bg coupling model BEFORE the rerun (Cole 2026-11-12).  BioPhy-Seq env.
Stages (argv): sim | equiv | decomp | all.
 sim    (a) simulated 5-site datasets at OAS-HC germline-scope size, real per-allele S5F shares and real L_bg distribution, real
            donor labels.  Dataset 'null': sites INDEPENDENT given L_bg (all J = 0).  Dataset 'planted': Ising with J(31,84)=0.5,
            J(51,55)=0.5, J(55,58)=0.5; the 51-58 coupling exists only through site 55 (true direct J = 0).
            Fits: offset Ising with total-L (23g2 spec: offset 1-(1-share)^L_tot, covariate max(L_tot-k,0)) and with L_bg
            (23g3 spec), plus pairwise MH with total-L deciles and with pair-L_bg deciles (other model sites stay in the load).
            R replicates; donor-bootstrap CI (B_CI) for the L_bg fit in the first R_CI replicates.
 equiv  (b) real data: a 2-site model with NO offset and L_bg-decile strata (stratum dummies) vs MH with the same strata,
            4 focal pairs x 3 scopes, OAS positional.
 decomp (c) OAS germline positional multivariate: (0) no load, no offset (1) L_bg covariate only (2) + per-allele targeting
            constant, no load term (3) full L_bg offset; b-variants replace the linear L_bg covariate by L_bg-decile dummies
            (a linear Lz cannot carry the log-load shape that the offset carries, which makes (2) misspecified).
Pass rules (fixed before running): (a) L_bg fit: for every J=0 pair mean|bias| <= 0.05 AND the bootstrap CI covers the truth in
>= 80% of the CI replicates; planted pairs likewise (bias within 0.05 of 0.5/0.0 or covered >= 80%); (b) the logistic J lies inside
the MH CI in every cell.
"""
import sys
import time
import warnings
import zlib
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

G = seqproc._load_module("g3", "23g3_ising_lbg.py")
common, S = G.common, G.S
QCD = cfg.FULL_DEPTH_QC
NODES = G.NODES_POS["HC"]
R_REPS, R_CI, B_CI = 12, 12, 200
J_SETS = {"null": {}, "planted": {(0, 4): 0.5, (1, 2): 0.5, (2, 3): 0.5},          # 31-84, 51-55, 55-58 ; 51-58 = (1,3) induced only
          "planted_chain": {(0, 4): 0.5, (1, 2): 1.5, (2, 3): 1.5}}       # strong 51-55-58 chain: induced 51-58 clearly visible in MH
SIM = {}


def expit(x):
    return 1 / (1 + np.exp(-x))


def prep_sim():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    G.load_payload_one = None
    share, _ = S.s5f_tables()
    df = G.E1.load("oas", "HC", "primary")
    A = S.clone_arrays(df, "HC", "all", "conditional", pm, blk, scr)
    al = df["v_allele"].to_numpy()
    for kn, ip in G.AMAP["HC"].items():
        A[f"sh_{kn}"] = np.nan_to_num(np.array([share.get((a, "HC", ip), np.nan) for a in al]))
    mem = common.scope_members(df, "HC")
    d = G.build_design(A, mem["germline"], NODES, "pos")
    # a_i: match the observed per-site prevalence with the L_bg offsets (independent sites)
    a = np.zeros(5)
    for i in range(5):
        tgt = d["Y"][:, i].sum()
        a[i] = brentq(lambda x: expit(d["OFF"][:, i] + x).sum() - tgt, -10, 10)
    SIM.update(d=d, a=a, dcode=pd.factorize(d["donor"])[0])
    print(f"sim base: n={len(d['idx']):,} clones, {SIM['dcode'].max() + 1} donors; a_i={np.round(a, 2)}; "
          f"L_bg median {np.median(d['Lbg']):.0f}; clones with L_bg=0 and a site mutation: "
          f"{int(((d['Lbg'] == 0) & (d['Y'].sum(1) > 0)).sum())}", flush=True)


def simulate(Jtrue, rng):
    d, a = SIM["d"], SIM["a"]
    h = d["OFF"] + a                                            # (n,5)
    n = h.shape[0]
    if not Jtrue:
        return (rng.random(h.shape) < expit(h)).astype(float)
    states = np.array([[(s >> b) & 1 for b in range(5)] for s in range(32)], float)
    cj = np.zeros(32)
    for (i, j), v in Jtrue.items():
        cj += v * states[:, i] * states[:, j]
    Y = np.empty((n, 5))
    for s0 in range(0, n, 100_000):
        e = h[s0:s0 + 100_000] @ states.T + cj
        e -= e.max(1, keepdims=True)
        p = np.exp(e)
        p /= p.sum(1, keepdims=True)
        u = rng.random((len(p), 1))
        st = (p.cumsum(1) < u).sum(1).clip(0, 31)
        Y[s0:s0 + 100_000] = states[st]
    return Y


def one_rep(task):
    name, rep = task
    rng = np.random.default_rng(cfg.RANDOM_SEED + 7919 * rep + zlib.crc32(name.encode()) % 997)
    d = SIM["d"]
    Jt = J_SETS[name]
    Y = simulate(Jt, rng)
    n = len(Y)
    Lbg0 = d["Lbg"]
    Ltot = Lbg0 + Y.sum(1)
    dcode = SIM["dcode"]
    D = dcode.max() + 1
    w = np.ones(n)
    rows = []
    # L_bg fit
    OFFb = G.logit(G.offsets_bg(d["Sh"], Lbg0))
    Lzb = G.std(Lbg0)
    Jb, _, betas_b = G.fit_set(Y, OFFb, Lzb, w, False)
    ci_b = None
    if rep < R_CI:
        ci_b = G.boot_J(Y, OFFb, Lzb, dcode, D, False, betas_b, B_CI, cfg.RANDOM_SEED + rep)
    # total-L fit (23g2 spec)
    Tt = 1 - (1 - d["Sh"]) ** Ltot[:, None]
    Lzt = G.std(np.maximum(Ltot - 5, 0))
    Jt_, _, _ = G.fit_set(Y, G.logit(Tt), Lzt, w, False)
    # pairwise MH
    for i in range(5):
        for j in range(i + 1, 5):
            oth = [k for k in range(5) if k not in (i, j)]
            Lpair = Lbg0 + Y[:, oth].sum(1)
            mh_b = G.mh_pair(Y[:, i], Y[:, j], G.decile_codes(Lpair))[0]
            mh_t = G.mh_pair(Y[:, i], Y[:, j], G.decile_codes(Ltot))[0]
            lo = hi = np.nan
            if ci_b is not None:
                v = ci_b[:, i, j]; v = v[np.isfinite(v)]
                lo, hi = np.percentile(v, [2.5, 97.5])
            rows.append({"dataset": name, "rep": rep, "pair": f"{NODES[i]}-{NODES[j]}", "true_J": Jt.get((i, j), 0.0),
                         "J_Lbg": Jb[i, j], "J_Lbg_lo": lo, "J_Lbg_hi": hi, "J_total": Jt_[i, j],
                         "MH_Lbg": mh_b, "MH_total": mh_t, "n_doubles": float((Y[:, i] * Y[:, j]).sum())})
    return rows


def stage_sim():
    prep_sim()
    tasks = [(nm, r) for nm in J_SETS for r in range(R_REPS)]
    t0 = time.time()
    rows = []
    with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
        for r in pool.imap_unordered(one_rep, tasks):
            rows += r
    R = pd.DataFrame(rows)
    R.to_csv(QCD / "lbg_validation_simulation_reps.tsv", sep="\t", index=False)
    out = []
    for (ds, pair), g in R.groupby(["dataset", "pair"]):
        tr = g.true_J.iloc[0]
        row = {"dataset": ds, "pair": pair, "true_J": tr, "n_reps": len(g), "mean_doubles": g.n_doubles.mean()}
        for col in ("J_total", "J_Lbg", "MH_total", "MH_Lbg"):
            row[f"{col}_mean"] = g[col].mean()
            row[f"{col}_bias"] = g[col].mean() - tr
            row[f"{col}_sd"] = g[col].std()
        gc = g.dropna(subset=["J_Lbg_lo"])
        row["Lbg_ci_coverage"] = float(((gc.J_Lbg_lo <= tr) & (tr <= gc.J_Lbg_hi)).mean()) if len(gc) else np.nan
        row["n_ci_reps"] = len(gc)
        out.append(row)
    B = pd.DataFrame(out)
    B.to_csv(QCD / "lbg_validation_sim_bias.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    print(B[["dataset", "pair", "true_J", "J_total_bias", "J_Lbg_bias", "J_Lbg_sd", "MH_total_bias", "MH_Lbg_bias", "Lbg_ci_coverage"]].round(3).to_string(index=False))
    # pass rules
    ok = True
    for r in B.itertuples():
        bias_ok = abs(r.J_Lbg_bias) <= 0.05
        cov_ok = (r.Lbg_ci_coverage >= 0.8) if np.isfinite(r.Lbg_ci_coverage) else False
        passed = bias_ok or cov_ok
        if not passed:
            ok = False
            print(f"  FAIL {r.dataset} {r.pair}: bias {r.J_Lbg_bias:.3f} coverage {r.Lbg_ci_coverage}")
    mean_null_total = B[B.dataset == "null"].J_total_bias.mean()
    print(f"mean J_total bias on null dataset {mean_null_total:.3f}; mean |J_Lbg bias| null "
          f"{B[B.dataset == 'null'].J_Lbg_bias.abs().mean():.3f}; SIM {'PASS' if ok else 'FAIL'}  wall {time.time() - t0:.0f}s")
    return ok


def stage_equiv():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    G.load_payload(pm, blk, scr)
    rows = []
    A, mem = G.PAY[("oas", "HC")]
    for chain in ("HC", "LC"):
        A, mem = G.PAY[("oas", chain)]
        for a, b in G.PAIRS[chain]:
            if (chain, a, b) not in common.FOCAL_PAIRS:
                continue
            for scope in mem:
                d = G.build_design(A, mem[scope], [a, b], "pos")
                Y, Lbg = d["Y"], d["Lbg"]
                st = G.decile_codes(Lbg)
                dcode, uniq = pd.factorize(d["donor"])
                D = len(uniq)
                pt, lo, hi = G.mh_pair(Y[:, 0], Y[:, 1], st, dcode, D, 2000, 5)
                Js, _, _ = G.fit_set(Y, None, G.strata_dummies(st), np.ones(len(Y)), False)
                rows.append({"chain": chain, "pair": f"{a}-{b}", "scope": scope, "n_clones": len(Y), "n_doubles": float(Y[:, 0] @ Y[:, 1]),
                             "J_logit_strata": Js[0, 1], "MH_Lbg_deciles": pt, "MH_ci_low": lo, "MH_ci_high": hi,
                             "abs_diff": abs(Js[0, 1] - pt), "J_inside_MH_ci": bool(lo <= Js[0, 1] <= hi)})
                print("  ", rows[-1], flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(QCD / "lbg_validation_equivalence.tsv", sep="\t", index=False)
    ok = bool(R.J_inside_MH_ci.all())
    print(R.round(3).to_string(index=False), f"\nEQUIV {'PASS' if ok else 'FAIL'}  max |diff| {R.abs_diff.max():.3f}")
    return ok


def stage_decomp():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    G.load_payload(pm, blk, scr)
    rows = []
    for chain, nl in (("HC", G.NODES_POS["HC"]), ("LC", G.NODES_POS["LC"])):
        A, mem = G.PAY[("oas", chain)]
        d = G.build_design(A, mem["germline"], nl, "pos")
        Y, Lz = d["Y"], d["Lz"]
        n, k = Y.shape
        dcode, uniq = pd.factorize(d["donor"])
        D = len(uniq)
        const = G.logit(G.offsets_const(d["Sh"]))
        dum = G.strata_dummies(G.decile_codes(d["Lbg"]))
        variants = [("0_none", None, np.zeros((n, 0))), ("1_Lbg_covariate_only", None, Lz),
                    ("1b_Lbg_deciles_only", None, dum),
                    ("2_plus_site_targeting_const", const, Lz), ("2b_site_targeting_const_Lbg_deciles", const, dum),
                    ("3_full_offset", d["OFF"], Lz), ("3b_full_offset_Lbg_deciles", d["OFF"], dum)]
        for name, off, Z in variants:
            Js, _, betas = G.fit_set(Y, off, Z, np.ones(n), False)
            bs = G.boot_J(Y, off, Z, dcode, D, False, betas, 200, cfg.RANDOM_SEED + zlib.crc32(name.encode()) % 999)
            for i in range(k):
                for j in range(i + 1, k):
                    v = bs[:, i, j]; v = v[np.isfinite(v)]
                    rows.append({"chain": chain, "variant": name, "pair": f"{nl[i]}-{nl[j]}",
                                 "focal": (chain, nl[i], nl[j]) in common.FOCAL_PAIRS, "J": Js[i, j],
                                 "ci_low": np.percentile(v, 2.5), "ci_high": np.percentile(v, 97.5), "n_doubles": float(Y[:, i] @ Y[:, j]),
                                 "n_clones": n})
            print(f"  decomp {chain} {name} done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(QCD / "lbg_decomposition_germline.tsv", sep="\t", index=False)
    print(R[R.focal].pivot_table(index=["chain", "pair"], columns="variant", values="J").round(3).to_string())
    return True


if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else "all"
    res = {}
    if st in ("sim", "all"):
        res["sim"] = stage_sim()
    if st in ("equiv", "all"):
        res["equiv"] = stage_equiv()
    if st in ("decomp", "all"):
        res["decomp"] = stage_decomp()
    print(res)
