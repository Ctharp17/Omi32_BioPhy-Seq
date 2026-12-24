"""
23g3w_checks.py -- two sign-off checks on the L_bg coupling (Cole 2026-11-12).  BioPhy-Seq env.  Stages: cotarget | exponent | all
 cotarget: OAS-HC germline-size 5-site simulation, ALL true J = 0, plus a shared targeting event that sets sites A and B
           to 1 together in a fraction f of clones (A,B = 55,58 and, separately, 51,55).  f is solved so the raw A-B
           co-occurrence equals the real germline co-occurrence (n_doubles / n_clones of the positional design); also f/2.
           L_bg offset-Ising fit, 20 replicates, point estimates.  Reported next to the observed germline J.
 exponent: germline OAS positional multivariate J with offset exponent L_bg+1 (reference), L_bg+0.5, and bare L_bg with
           clones with L_bg = 0 excluded (bootstrap CIs, B=200).
Outputs: qc/full_depth/lbg_cotarget_check.tsv, lbg_exponent_sensitivity.tsv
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
BASE = {}
R_REPS = 20


def expit(x):
    return 1 / (1 + np.exp(-x))


def load(chain):
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    share, _ = S.s5f_tables()
    df = G.E1.load("oas", chain, "primary")
    A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
    al = df["v_allele"].to_numpy()
    for kn, ip in G.AMAP[chain].items():
        A[f"sh_{kn}"] = np.nan_to_num(np.array([share.get((a, chain, ip), np.nan) for a in al]))
    return A, common.scope_members(df, chain)


def one_rep(task):
    pair, frac, rep = task
    d, a, dcode = BASE["d"], BASE["a"], BASE["dcode"]
    rng = np.random.default_rng(cfg.RANDOM_SEED + 104729 * rep + zlib.crc32(f"{pair}{frac}".encode()) % 997)
    h = d["OFF"] + a
    Y = (rng.random(h.shape) < expit(h)).astype(float)
    i, j = [NODES.index(x) for x in pair]
    if frac > 0:
        ev = rng.random(len(Y)) < frac
        Y[ev, i] = 1.0
        Y[ev, j] = 1.0
    Js, _, _ = G.fit_set(Y, G.logit(G.offsets_bg(d["Sh"], d["Lbg"])), d["Lz"], np.ones(len(Y)), False)
    return {"pair": f"{pair[0]}-{pair[1]}", "f": frac, "rep": rep, "J_spurious": Js[i, j],
            "raw_cooccurrence": float((Y[:, i] * Y[:, j]).mean()),
            "J_other_pairs_mean": float(np.mean([Js[p, q] for p in range(5) for q in range(p + 1, 5) if (p, q) != (i, j)]))}


def stage_cotarget(A, mem):
    d = G.build_design(A, mem["germline"], NODES, "pos")
    n = len(d["idx"])
    a = np.zeros(5)
    for i in range(5):
        tgt = d["Y"][:, i].sum()
        a[i] = brentq(lambda x: expit(d["OFF"][:, i] + x).sum() - tgt, -10, 10)
    BASE.update(d=d, a=a, dcode=pd.factorize(d["donor"])[0])
    P = expit(d["OFF"] + a)
    Jreal = {}
    cj = pd.read_csv(cfg.FULL_DEPTH_RESULT / "coupling_ising.tsv", sep="\t", dtype={"pair": str})
    cj = cj[(cj.dataset == "oas") & (cj.chain == "HC") & (cj.scope == "germline") & (cj.kind == "positional") &
            (cj.design == "multivariate") & (cj.model == "offset")].set_index("pair")
    tasks, meta = [], []
    for pair in (("55", "58"), ("51", "55")):
        i, j = NODES.index(pair[0]), NODES.index(pair[1])
        real_co = float(d["Y"][:, i] @ d["Y"][:, j]) / n
        indep = float((P[:, i] * P[:, j]).mean())
        f = (real_co - indep) / (1 - indep)               # E[both] = f + (1-f) indep
        meta.append((pair, real_co, indep, f))
        for fr in (f, f / 2):
            tasks += [(pair, fr, r) for r in range(R_REPS)]
    print(f"n={n:,}", flush=True)
    for pair, rc, ind, f in meta:
        print(f"  {pair}: real co-occurrence {rc:.4f}, independent expectation {ind:.4f}, solved f = {f:.4f}", flush=True)
    with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
        R = pd.DataFrame(pool.map(one_rep, tasks))
    rows = []
    for (pair, fr), g in R.groupby(["pair", "f"]):
        a_, b_ = pair.split("-")
        mm = [m for m in meta if m[0] == (a_, b_)][0]
        rows.append({"pair": pair, "f": fr, "f_label": "f" if abs(fr - mm[3]) < 1e-12 else "f/2", "n_reps": len(g),
                     "raw_cooccurrence_sim": g.raw_cooccurrence.mean(), "raw_cooccurrence_real": mm[1],
                     "J_spurious_mean": g.J_spurious.mean(), "J_spurious_sd": g.J_spurious.std(),
                     "J_spurious_min": g.J_spurious.min(), "J_spurious_max": g.J_spurious.max(),
                     "J_other_pairs_mean": g.J_other_pairs_mean.mean(),
                     "J_observed_germline": float(cj.loc[pair, "J"]), "J_obs_ci": f"{cj.loc[pair, 'ci_low']:.2f}..{cj.loc[pair, 'ci_high']:.2f}"})
    T = pd.DataFrame(rows)
    T.to_csv(QCD / "lbg_cotarget_check.tsv", sep="\t", index=False)
    print(T.round(3).to_string(index=False))
    # nt distance between the codons (IMGT numbers of Kabat 51/55/58)
    am = G.AMAP["HC"]
    print("IMGT positions:", {k: am[k] for k in ("51", "55", "58")})


def stage_exponent(AH, memH, AL, memL):
    rows = []
    for chain, A, mem, nl in (("HC", AH, memH, NODES), ("LC", AL, memL, G.NODES_POS["LC"])):
        d0 = G.build_design(A, mem["germline"], nl, "pos")
        for name, plus, excl in (("Lbg+1 (reference)", 1.0, False), ("Lbg+0.5", 0.5, False), ("bare Lbg, Lbg=0 clones excluded", 0.0, True)):
            keep = d0["Lbg"] > 0 if excl else np.ones(len(d0["Lbg"]), bool)
            Y, Lbg, Sh, donor = d0["Y"][keep], d0["Lbg"][keep], d0["Sh"][keep], d0["donor"][keep]
            den = np.clip(1.0 - Sh.sum(1, keepdims=True), 1e-6, None)
            r = np.clip(Sh / den, 0, 0.999999)
            OFF = G.logit(1 - (1 - r) ** (Lbg[:, None] + plus))
            Lz = G.std(Lbg)
            n, k = Y.shape
            dcode, uniq = pd.factorize(donor)
            Js, _, betas = G.fit_set(Y, OFF, Lz, np.ones(n), False)
            bs = G.boot_J(Y, OFF, Lz, dcode, len(uniq), False, betas, 200, cfg.RANDOM_SEED + zlib.crc32(name.encode()) % 999)
            for i in range(k):
                for j in range(i + 1, k):
                    v = bs[:, i, j]; v = v[np.isfinite(v)]
                    rows.append({"chain": chain, "variant": name, "pair": f"{nl[i]}-{nl[j]}", "focal": (chain, nl[i], nl[j]) in common.FOCAL_PAIRS,
                                 "J": Js[i, j], "ci_low": np.percentile(v, 2.5), "ci_high": np.percentile(v, 97.5), "n_clones": n,
                                 "n_doubles": float(Y[:, i] @ Y[:, j])})
            print("  done", chain, name, flush=True)
    T = pd.DataFrame(rows)
    T.to_csv(QCD / "lbg_exponent_sensitivity.tsv", sep="\t", index=False)
    f = T[T.focal].assign(txt=lambda x: [f"{a:.2f} [{b:.2f},{c:.2f}]" for a, b, c in zip(x.J, x.ci_low, x.ci_high)])
    print(f.pivot_table(index=["chain", "pair"], columns="variant", values="txt", aggfunc="first").to_string())
    print(T[T.variant.str.startswith("bare")].n_clones.iloc[0], "clones kept (HC) with Lbg>0 vs", T[T.variant.str.startswith("Lbg+1")].n_clones.iloc[0])


if __name__ == "__main__":
    t0 = time.time()
    st = sys.argv[1] if len(sys.argv) > 1 else "all"
    AH, memH = load("HC")
    if st in ("cotarget", "all"):
        stage_cotarget(AH, memH)
    if st in ("exponent", "all"):
        AL, memL = load("LC")
        stage_exponent(AH, memH, AL, memL)
    print(f"wall {time.time() - t0:.0f}s")
