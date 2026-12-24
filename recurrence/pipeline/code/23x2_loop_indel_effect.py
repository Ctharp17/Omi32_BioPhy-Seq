"""
23x2_loop_indel_effect.py -- SPEC_25 item 4, stages 1-2 (flags A-01 / B-04): size the loop-indel rule and measure its effect on the focal estimates WITHOUT touching any primary table.  BioPhy-Seq env.

Rule (rationale s4): a clone whose CDR-H1 / CDR-H2 / CDR-L1 length differs from its assigned germline is excluded from calls at positions INSIDE THAT LOOP ONLY (HC31 -> H1; HC51/55/58 -> H2; LC28/32 -> L1;
HC84 in no loop), and kept for load (L, L_bg) and for out-of-loop positions.  Clone flag = majority of its distinct sequences carry the mismatch (23x_loop_indel_flags.py); 'any' (>= 1 read) is the upper bound.
Implemented by AND-ing ~flag into A['ok_pos_*'] / A['ok_spec_*'] of the clone arrays, so every downstream function (donor sums, GLMM, design builders) is the unchanged primary code.

Modes (python 23x2_loop_indel_effect.py <mode>):
  size   : clones affected per scope x position, and the events (positional, specific) among them                          -> qc/full_depth/specfix/loop_indel_size.tsv
  est    : (S5F_WINDOW_NORM=1) glmm_marginal and clone_pooled POINT estimates, 7 positional + 6 specific, scopes germline / family / broad (LC broad = IGKV), baseline vs excluded; shift / CI half-width
           of the stored primary CI                                                                                         -> loop_indel_est.tsv
  coupling: (v1 shares, as the primary coupling) offset-Ising J (positional multivariate; specific multivariate) and MH log OR (pair design) POINT estimates for the 11 intra-chain pairs (HC 10, LC 1)
           x 3 scopes, baseline vs excluded; shift / CI half-width of the stored primary CI                                  -> loop_indel_coupling.tsv
Point estimates only (no bootstrap): the baseline CIs are the stored primary ones.  A recomputed baseline must equal the stored estimate (printed check).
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

G = seqproc._load_module("g3x", "23g3_ising_lbg.py")
S, E1, common, E2 = G.S, G.E1, G.common, seqproc._load_module("e2x", "23e2_estimators.py")
GQ = E2.GQ
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SF = QCD / "specfix"
AMAP, PAIRS, SPEC_NAMES = S.AMAP, S.PAIRS, S.SPEC_NAMES
LOOP_OF = {("HC", "31"): "H1", ("HC", "51"): "H2", ("HC", "55"): "H2", ("HC", "58"): "H2", ("HC", "84"): None, ("LC", "28"): "L1", ("LC", "32"): "L1"}
SCOPES = ("germline", "family", "broad")


def payload(chain):
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    df = E1.load("oas", chain, "primary")
    A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
    share, _ = S.s5f_tables()
    al = df["v_allele"].to_numpy()
    for kn, ip in AMAP[chain].items():
        A[f"sh_{kn}"] = np.nan_to_num(np.array([share.get((a, chain, ip), np.nan) for a in al]))
    mem = common.scope_members(df, chain)
    if chain == "LC":                                              # LC broad = all IGKV (kappa only; the primary choice)
        mem = dict(mem); mem["broad"] = np.array([a.startswith("IGKV") for a in al])
    F = pd.read_parquet(SF / f"clone_loop_flags_{chain}.parquet").set_index("clone_id")
    cid = df["clone_id"].to_numpy()
    flags = {}
    for l in ({"HC": ("H1", "H2"), "LC": ("L1",)}[chain]):
        for rule in ("majority", "any"):
            flags[(l, rule)] = F[f"{rule}_{l}"].reindex(cid).fillna(False).to_numpy(bool)
    return df, A, mem, flags


def masked(A, chain, flags, rule):
    """copy of A with the loop-indel exclusion applied at in-loop positions only"""
    B = dict(A)
    for kn in AMAP[chain]:
        l = LOOP_OF[(chain, kn)]
        if l is None:
            continue
        ex = flags[(l, rule)]
        for w in ("pos", "spec"):
            B[f"ok_{w}_{kn}"] = A[f"ok_{w}_{kn}"] & ~ex
    return B


def stage_size():
    rows = []
    for chain in ("HC", "LC"):
        df, A, mem, flags = payload(chain)
        for sc in SCOPES:
            m = mem[sc]
            for kn in AMAP[chain]:
                l = LOOP_OF[(chain, kn)]
                tgt = common.TARGET[(chain, kn)]
                ok = m & A[f"ok_pos_{kn}"]
                evp = ok & (A[f"cons_{kn}"] != "")
                oks = m & A[f"ok_spec_{kn}"]
                evs = oks & (A[f"cons_{kn}"] == tgt)
                r = dict(chain=chain, scope=sc, position=f"{chain}{kn}", loop=l or "none", n_callable_clones=int(ok.sum()), positional_events=int(evp.sum()), specific_eligible=int(oks.sum()), specific_events=int(evs.sum()))
                for rule in ("majority", "any"):
                    if l is None:
                        fl = np.zeros(len(m), bool)
                    else:
                        fl = flags[(l, rule)]
                    r[f"clones_flagged_{rule}"] = int((ok & fl).sum())
                    r[f"frac_clones_flagged_{rule}"] = float((ok & fl).sum() / max(ok.sum(), 1))
                    r[f"positional_events_in_flagged_{rule}"] = int((evp & fl).sum())
                    r[f"specific_events_in_flagged_{rule}"] = int((evs & fl).sum())
                    r[f"frac_positional_events_flagged_{rule}"] = float((evp & fl).sum() / max(evp.sum(), 1))
                    r[f"frac_specific_events_flagged_{rule}"] = float((evs & fl).sum() / max(evs.sum(), 1))
                rows.append(r)
        print(f"{chain} sized", flush=True)
    T = pd.DataFrame(rows)
    T.to_csv(SF / "loop_indel_size.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(T[["chain", "scope", "position", "loop", "n_callable_clones", "positional_events", "specific_events", "clones_flagged_majority", "positional_events_in_flagged_majority", "specific_events_in_flagged_majority",
             "clones_flagged_any", "positional_events_in_flagged_any", "specific_events_in_flagged_any"]].to_string(index=False))


def est_point(A, m, kind, parts):
    d = S.donor_sums(A, m, kind, parts)
    if not len(d):
        return np.nan, np.nan, 0.0, 0.0
    cp = float(d.O.sum() / d.E.sum()) if d.E.sum() > 0 else np.nan
    ok = d.E.to_numpy() > 0
    fq = GQ.fit(d.O.to_numpy()[ok], d.E.to_numpy()[ok]) if ok.sum() >= 10 else None
    return (float(np.exp(fq["marginal_log"])) if fq else np.nan), cp, float(d.O.sum()), float(d.E.sum())


def stage_est():
    import os
    assert os.environ.get("S5F_WINDOW_NORM") == "1", "estimates are on the window-normalized scale: run with S5F_WINDOW_NORM=1"
    ES = pd.read_csv(OUT / "estimates.tsv", sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    EL = pd.read_csv(OUT / "lc_broad_igkv" / "estimates.tsv", sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    rows = []
    for chain in ("HC", "LC"):
        df, A, mem, flags = payload(chain)
        Bm, Ba = masked(A, chain, flags, "majority"), masked(A, chain, flags, "any")
        for sc in SCOPES:
            T = (EL if (chain == "LC" and sc == "broad") else ES)
            for kind, names in (("positional", [f"{chain}{kn}" for kn in AMAP[chain]]), ("specific", [SPEC_NAMES[(chain, kn)] for kn in AMAP[chain] if (chain, kn) not in (("HC", "51"),)])):
                for nm in names:
                    kn = nm[2:] if kind == "positional" else [k for k in AMAP[chain] if SPEC_NAMES[(chain, k)] == nm][0]
                    parts = [kn]
                    b = est_point(A, mem[sc], kind, parts)
                    m1 = est_point(Bm, mem[sc], kind, parts)
                    m2 = est_point(Ba, mem[sc], kind, parts)
                    sel = T[(T.dataset == "oas") & (T.scope == sc) & (T.chain == chain) & (T.metric == kind) & (T.pos_or_pair == nm) & (T.config == "main") & (T.evidence == "all") & (T.variant == "primary") & (T.estimator == "glmm_marginal")]
                    st = sel.iloc[0] if len(sel) else None
                    hw = float((st.ci_high - st.ci_low) / 2) if st is not None else np.nan
                    rows.append(dict(chain=chain, scope=sc, kind=kind, item=nm, stored_glmm_marginal=(float(st.estimate) if st is not None else np.nan), stored_ci_low=(float(st.ci_low) if st is not None else np.nan),
                                     stored_ci_high=(float(st.ci_high) if st is not None else np.nan), ci_half_width=hw, recomputed_baseline_glmm=b[0], baseline_matches_stored=bool(st is not None and np.isfinite(b[0]) and abs(b[0] - st.estimate) < 1e-6 * max(1, abs(st.estimate))),
                                     loop_excl_majority_glmm=m1[0], shift_majority=m1[0] - b[0], shift_over_halfwidth_majority=(m1[0] - b[0]) / hw if hw else np.nan,
                                     loop_excl_any_glmm=m2[0], shift_any=m2[0] - b[0], shift_over_halfwidth_any=(m2[0] - b[0]) / hw if hw else np.nan,
                                     baseline_clone_pooled=b[1], loop_excl_majority_clone_pooled=m1[1], loop_excl_any_clone_pooled=m2[1], O_baseline=b[2], O_majority=m1[2], E_baseline=b[3], E_majority=m1[3]))
            print(f"  {chain} {sc} done", flush=True)
    T = pd.DataFrame(rows)
    T.to_csv(SF / "loop_indel_est.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(T[["chain", "scope", "item", "stored_glmm_marginal", "recomputed_baseline_glmm", "baseline_matches_stored", "ci_half_width", "loop_excl_majority_glmm", "shift_over_halfwidth_majority", "shift_over_halfwidth_any"]].round(4).to_string(index=False))
    print("baseline recomputation matches stored:", int(T.baseline_matches_stored.sum()), "of", len(T))
    print("max |shift / half-width|: majority", T.shift_over_halfwidth_majority.abs().max(), " any", T.shift_over_halfwidth_any.abs().max())


def stage_coupling():
    import os
    assert os.environ.get("S5F_WINDOW_NORM") != "1", "coupling uses v1 shares by design"
    IS = pd.read_csv(OUT / "coupling_ising.tsv", sep="\t", keep_default_na=False, na_values=[""], dtype={"pair": str})
    IL = pd.read_csv(OUT / "lc_broad_igkv" / "coupling_ising.tsv", sep="\t", keep_default_na=False, na_values=[""], dtype={"pair": str})
    MS = pd.read_csv(OUT / "coupling_mh_pairs.tsv", sep="\t", keep_default_na=False, na_values=[""], dtype={"pair": str})
    ML = pd.read_csv(OUT / "lc_broad_igkv" / "coupling_mh_pairs.tsv", sep="\t", keep_default_na=False, na_values=[""], dtype={"pair": str})
    rows = []
    for chain in ("HC", "LC"):
        df, A, mem, flags = payload(chain)
        Bm, Ba = masked(A, chain, flags, "majority"), masked(A, chain, flags, "any")
        for sc in SCOPES:
            lc_b = chain == "LC" and sc == "broad"
            J, M = (IL, ML) if lc_b else (IS, MS)
            for kind in ("positional", "specific"):
                which = "pos" if kind == "positional" else "spec"
                nodes = G.NODES_POS[chain] if kind == "positional" else G.NODES_SPEC[chain]
                res = {}
                for tag, AA in (("base", A), ("majority", Bm), ("any", Ba)):
                    d = G.build_design(AA, mem[sc], nodes, which)
                    Y, OFF, Lz = d["Y"], d["OFF"], d["Lz"]
                    k = len(nodes)
                    npair = {(i, j): float((Y[:, i] * Y[:, j]).sum()) for i in range(k) for j in range(i + 1, k)}
                    firth = min(npair.values()) < G.MIN_DOUBLES
                    Js, Jr, betas = G.fit_set(Y, OFF, Lz, np.ones(len(Y)), firth)
                    for i in range(k):
                        for j in range(i + 1, k):
                            res[(tag, f"{nodes[i]}-{nodes[j]}")] = (float(Js[i, j]), len(d["idx"]))
                    if kind == "positional":                     # MH, pair design (as 23p.stage_mhpairs)
                        for a, b in PAIRS[chain]:
                            mm = mem[sc] & AA[f"ok_{which}_{a}"] & AA[f"ok_{which}_{b}"]
                            idx = np.flatnonzero(mm)
                            xi, xj = AA[f"y_{which}_{a}"][idx].astype(float), AA[f"y_{which}_{b}"][idx].astype(float)
                            Msum = (AA[f"cons_{a}"][idx] != "").astype(int) + (AA[f"cons_{b}"][idx] != "").astype(int)
                            Lbg = np.maximum(AA["L"][idx] - Msum, 0.0)
                            pt, _, _ = G.mh_pair(xi, xj, G.decile_codes(Lbg))
                            res[(tag, f"MH{a}-{b}")] = (float(pt), len(idx))
                for a, b in PAIRS[chain]:
                    for metric, key, T_ in (("offset_ising_J", f"{a}-{b}", J), ("mh_log_or", f"MH{a}-{b}", M)):
                        if kind == "specific" and metric == "mh_log_or":
                            continue
                        if kind == "specific" and (a not in nodes or b not in nodes):
                            continue
                        if metric == "offset_ising_J":
                            q = T_[(T_.dataset == "oas") & (T_.chain == chain) & (T_.scope == sc) & (T_.kind == kind) & (T_.design == "multivariate") & (T_.model == "offset") & (T_.pair == f"{a}-{b}")]
                            val, lo, hi = (q.iloc[0].J, q.iloc[0].ci_low, q.iloc[0].ci_high) if len(q) else (np.nan,) * 3
                        else:
                            q = T_[(T_.dataset == "oas") & (T_.chain == chain) & (T_.scope == sc) & (T_.kind == kind) & (T_.design == "pair") & (T_.pair == f"{a}-{b}")]
                            val, lo, hi = (q.iloc[0].mh_log_or, q.iloc[0].ci_low, q.iloc[0].ci_high) if len(q) else (np.nan,) * 3
                        hw = (hi - lo) / 2 if np.isfinite(hi) and np.isfinite(lo) else np.nan
                        b0, m0, a0 = res[("base", key)][0], res[("majority", key)][0], res[("any", key)][0]
                        rows.append(dict(chain=chain, scope=sc, kind=kind, metric=metric, pair=f"{a}-{b}", focal=(chain, a, b) in common.FOCAL_PAIRS, stored=float(val), stored_ci_low=float(lo), stored_ci_high=float(hi), ci_half_width=hw,
                                         recomputed_baseline=b0, baseline_matches_stored=bool(np.isfinite(val) and abs(b0 - val) < 1e-3), loop_excl_majority=m0, shift_majority=m0 - b0, shift_over_halfwidth_majority=(m0 - b0) / hw if hw else np.nan,
                                         loop_excl_any=a0, shift_any=a0 - b0, shift_over_halfwidth_any=(a0 - b0) / hw if hw else np.nan, n_clones_base=res[("base", key)][1], n_clones_majority=res[("majority", key)][1]))
            print(f"  {chain} {sc} done", flush=True)
    T = pd.DataFrame(rows)
    T.to_csv(SF / "loop_indel_coupling.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(T[["chain", "scope", "kind", "metric", "pair", "focal", "stored", "recomputed_baseline", "baseline_matches_stored", "ci_half_width", "shift_majority", "shift_over_halfwidth_majority", "shift_over_halfwidth_any"]].round(4).to_string(index=False))
    print("baseline recomputation matches stored (|diff| < 1e-3):", int(T.baseline_matches_stored.sum()), "of", len(T))
    print("max |shift / half-width|: majority", T.shift_over_halfwidth_majority.abs().max(), " any", T.shift_over_halfwidth_any.abs().max())


if __name__ == "__main__":
    t0 = time.time()
    {"size": stage_size, "est": stage_est, "coupling": stage_coupling}[sys.argv[1]]()
    print(f"23x2 {sys.argv[1]} wall {time.time() - t0:.0f}s")
