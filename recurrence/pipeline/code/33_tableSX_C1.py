"""
33_tableSX_C1.py -- RUNLIST_33 item 4: Table SX (LC-broad lambda sensitivity) under C1 (BioPhy-Seq env; S5F_WINDOW_NORM=1).
Scenarios: a = IGKV only (primary), b = IGKV + IGLV with IMGT numbering.  (c = AHo re-registration of the IGKV+IGLV scope: NOT recomputed, see note in the output; the 23q re-registration
tables have no clone-level support.)  Single-site focal rows (LC28, LC32 positional; V28I, Y32F specific; clone_pooled, donor_balanced, glmm_marginal, two_stage_dl, donor bootstrap)
come from 31_focal_evidence.run_c with the LC scope function overridden in memory (igkv / igkv_iglv); coupling rows (LC28-32 positional and specific, D1 strata, C1 pair rule, donor bootstrap)
use the 30_phase5_specific / 33_wu_cao logic on 30_fair_landscape.Scope with the same override.  Wu and Cao rows are copied unchanged (their calls do not depend on the definition).
Usage:  33_tableSX_C1.py check   C0 run of the single-site rows vs the existing Table SX scenario a/b point estimates (exact / GLMM <= 1e-9) + coupling check vs focal30_C1_full / specific30_C1
        33_tableSX_C1.py run     C1 production -> result/full_depth/spec33/supp_table_lc_broad_lambda_sensitivity_C1.tsv
"""
import sys, time, zlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
F30 = seqproc._load_module("f30_sx", "30_fair_landscape.py"); sys.modules["f30_sx"] = F30
F31 = seqproc._load_module("f31_sx", "31_focal_evidence.py"); sys.modules["f31_sx"] = F31
OUT33 = F30.OUT
SC_NAMES = {"igkv": "a_igkv_only_primary", "igkv_iglv": "b_igkv_iglv_imgt"}


def patch_scopes():
    for mod in (F30.common, F31.common):
        orig = mod.scope_pred
        def sp(chain, _o=orig):
            d = dict(_o(chain))
            if chain == "LC":
                d["igkv"] = lambda g: g.startswith("IGKV"); d["igkv_iglv"] = lambda g: True
            return d
        mod.scope_pred = sp
    F31.SCOPES = ("igkv", "igkv_iglv")


def single_site(calldef, B):
    est, PR = F31.run_c(calldef, B, chains=("LC",))
    est = est[(est.chain == "LC") & est.scope.isin(["igkv", "igkv_iglv"]) & (est.metric.isin(["positional", "specific"]))]
    return est


def pair_mh(S, R, A, a, b, kind, B, key):
    ia, ib = F30.AMAP["LC"][a], F30.AMAP["LC"][b]
    i, j = sorted((R.pidx[ia], R.pidx[ib]))
    idx, cap = S.idx, S.cap
    L = S.L.astype(np.int64)
    gcode = pd.factorize(pd.Series(S.donor).astype(str) + "|" + pd.Series(S.allele).astype(str) + "|" + pd.Series(S.size).astype(str))[0]
    if kind == "positional":
        el = np.ones(len(idx), bool)
        ya = (A[f"y_pos_{a}"][idx] > 0) & A[f"ok_pos_{a}"][idx]; yb = (A[f"y_pos_{b}"][idx] > 0) & A[f"ok_pos_{b}"][idx]
    else:
        el = A[f"ok_spec_{a}"][idx] & A[f"ok_spec_{b}"][idx]
        ya = (A[f"y_spec_{a}"][idx] > 0) & el; yb = (A[f"y_spec_{b}"][idx] > 0) & el
    both0 = np.flatnonzero(el & ya & yb)
    kept = F30.cocarry(S, i, j, both0)
    disc = np.setdiff1d(both0, kept)
    ok = el.copy(); ok[disc] = False
    ya_, yb_ = ya & ok, yb & ok
    Lbg = np.maximum(L - (A[f"cons_{a}"][idx] != "").astype(int) - (A[f"cons_{b}"][idx] != "").astype(int), 0)
    k = gcode[ok] * (cap + 1) + np.minimum(Lbg[ok], cap)
    t = pd.DataFrame({"k": k, "don": S.donor[ok], "ya": ya_[ok].astype(float), "yb": yb_[ok].astype(float)}); t["ab"] = t.ya * t.yb
    g = t.groupby("k").agg(don=("don", "first"), N=("ya", "size"), ni=("ya", "sum"), nj=("yb", "sum"), a=("ab", "sum")).reset_index()
    N = g.N.to_numpy(float); aa = g.a.to_numpy(); bb = (g.ni - g.a).to_numpy(); cc = (g.nj - g.a).to_numpy(); dd = N - g.ni.to_numpy() - g.nj.to_numpy() + aa
    Rd = np.bincount(g.don.to_numpy(), weights=aa * dd / N, minlength=S.D); Sd = np.bincount(g.don.to_numpy(), weights=bb * cc / N, minlength=S.D)
    pt = float(np.log((Rd.sum() + 0.5) / (Sd.sum() + 0.5)))
    rng = np.random.default_rng(cfg.RANDOM_SEED + zlib.crc32(key.encode()) % 9999)
    cnt = np.stack([np.bincount(rng.integers(0, S.D, S.D), minlength=S.D) for _ in range(B)]).astype(float)
    v = np.log((cnt @ Rd + 0.5) / (cnt @ Sd + 0.5))
    return pt, float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)), float(len(kept)), int(ok.sum()), S.D


def coupling(B):
    R = F30.load_clones("LC", "C1"); F30.load_Q(R)
    df = F31.load_def("LC", "C1"); assert (df.clone_id.to_numpy() == R.df.clone_id.to_numpy()).all()
    A = F31.arrays(df, "LC")
    rows = []
    for sc in ("igkv", "igkv_iglv"):
        S = F30.Scope(R, sc, "C1")
        for kind in ("positional", "specific"):
            pt, lo, hi, nb, ne, nd = pair_mh(S, R, A, "28", "32", kind, B, f"oas|LC|{sc}|SX|{kind}")
            rows.append(dict(scope=sc, kind=kind, mh_log_or=pt, ci_low=lo, ci_high=hi, n_both=nb, n_clones=ne, n_donors=nd))
        del S
    return pd.DataFrame(rows)


if __name__ == "__main__":
    mode = sys.argv[1]
    patch_scopes()
    t0 = time.time()
    ex = pd.read_csv(F30.OUT / "supp_table_lc_broad_lambda_sensitivity.tsv", sep="\t", float_precision="round_trip")
    if mode == "check":
        est = single_site("C0", 20)
        worst, nmatch = 0.0, 0
        for r in est.itertuples():
            q = f"{'positional' if r.metric == 'positional' else 'specific'} enrichment {r.pos_or_pair}"
            m = ex[(ex.scenario == SC_NAMES[r.scope]) & (ex.dataset == "oas") & (ex.quantity == q) & (ex.estimator == r.estimator)]
            if len(m) != 1 or not np.isfinite(m.estimate.iloc[0]):
                continue
            nmatch += 1; worst = max(worst, abs(m.estimate.iloc[0] - r.estimate) / max(abs(m.estimate.iloc[0]), 1e-12))
        F30.log(f"SX check (C0 single-site vs existing Table SX a/b): {nmatch} matched rows, max rel diff {worst:.3e}")
        cp = coupling(100)
        fc = pd.read_csv(F30.SP30 / "focal30_C1_full.tsv", sep="\t", float_precision="round_trip"); fs = pd.read_csv(F30.SP30 / "specific30_C1.tsv", sep="\t", float_precision="round_trip")
        a = cp[(cp.scope == "igkv") & (cp.kind == "positional")].mh_log_or.iloc[0]; b = cp[(cp.scope == "igkv") & (cp.kind == "specific")].mh_log_or.iloc[0]
        fa = fc[(fc.chain == "LC") & (fc.scope == "broad") & (fc.kind == "positional") & (fc.pair == "LC28-32")].mh_log_or.iloc[0]
        fb = fs[(fs.chain == "LC") & (fs.scope == "broad") & (fs.pair == "LC28-32")].mh_log_or.iloc[0]
        F30.log(f"SX coupling check vs focal30_C1_full / specific30_C1 (LC28-32 broad = IGKV): positional {abs(a - fa):.2e}, specific {abs(b - fb):.2e}")
        ok = worst <= 1e-9 and abs(a - fa) < 1e-12 and abs(b - fb) < 1e-12
        F30.log("SX CHECK " + ("PASS" if ok else "FAIL")); sys.exit(0 if ok else 3)
    est = single_site("C1", int(cfg.N_BOOTSTRAP))
    cp = coupling(1000)
    rows = []
    for r in est.itertuples():
        rows.append(dict(scenario=SC_NAMES[r.scope], dataset="oas", quantity=f"{'positional' if r.metric == 'positional' else 'specific'} enrichment {r.pos_or_pair}", estimator=r.estimator,
                         estimate=r.estimate, ci_low=r.ci_low, ci_high=r.ci_high, n_clones=r.n_clones, n_donors=r.n_donors, note="C1"))
    for r in cp.itertuples():
        rows.append(dict(scenario=SC_NAMES[r.scope], dataset="oas", quantity=f"{r.kind} pair 28-32 D1-stratified MH log OR", estimator="mh_D1", estimate=r.mh_log_or, ci_low=r.ci_low, ci_high=r.ci_high,
                         n_clones=r.n_clones, n_donors=r.n_donors, note=f"C1; strata donor x allele x size x L_bg; doubles after co-carriage rule = {r.n_both:.0f}"))
    T = pd.DataFrame(rows)
    wc = ex[ex.dataset.isin(["wu", "cao"]) & ex.scenario.isin(SC_NAMES.values())].copy(); wc["note"] = wc.note.fillna("").astype(str) + " | Wu/Cao calls unchanged (copied from the existing table)"
    T = pd.concat([T, wc], ignore_index=True)
    T = pd.concat([T, pd.DataFrame([dict(scenario="c_igkv_iglv_aho", dataset="oas", quantity="(all)", estimator="", note="NOT recomputed under C1: the 23q AHo re-registration tables have no clone-level support; existing C0 rows stay in supp_table_lc_broad_lambda_sensitivity.tsv")])], ignore_index=True)
    T.insert(0, "calldef", np.where(T.dataset == "oas", "C1", "own"))
    T.to_csv(OUT33 / "supp_table_lc_broad_lambda_sensitivity_C1.tsv.tmp", sep="\t", index=False)
    (OUT33 / "supp_table_lc_broad_lambda_sensitivity_C1.tsv.tmp").replace(OUT33 / "supp_table_lc_broad_lambda_sensitivity_C1.tsv")
    F30.log(f"SX C1 written: {len(T)} rows, {time.time() - t0:.0f}s")
