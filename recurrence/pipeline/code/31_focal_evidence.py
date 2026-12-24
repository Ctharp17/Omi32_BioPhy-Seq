"""
31_focal_evidence.py -- SPEC_31 item A: focal single-site enrichments (positional, specific, CRP; panels 1a, 1b left axis) under a SPEC_32 call definition.  BioPhy-Seq env.

Runs the EXISTING machinery (23e1 / 23_stats / 23e2 / 23y2, imported, not edited) on the derived clone table of one definition by swapping the input path in memory
(E1.FILES), keeping the machinery's own `evidence` argument at 'all' (the definition lives in the table).  S5F_WINDOW_NORM=1 is set before anything is imported.
W: weighted clone_pooled and donor_balanced ratio estimators on distinct sequences (weight 1/n per sequence), donor bootstrap, NO GLMM, no two_stage_dl.
Multi-destination positions (C2-C4): positional events = any called token; specific events = a called token with the Omi-32 residue (has_target); CRP takes the destination with
the largest n_with, ties excluded and counted (n_multidest_tie_excluded) -- columns written by 32_call_definitions.derive.
Scopes pre-G2: germline, family.  B_FOCAL = 200 donor-bootstrap resamples (GLMM refit per resample), as the runlist says.
Outputs: result/full_depth/spec31/estimates_calldef.tsv (columns of estimates.tsv + calldef + the tie / multidest counts) plus checks in qc/full_depth/spec30_31_32/.
Usage:  python code/31_focal_evidence.py run <calldef> [B]        (calldef in C0 C1 C1s C2 C3 C4 W)
        python code/31_focal_evidence.py s2                       S2: C1 reproduces the existing 'strict' rows; s2b: strict restricted to n >= 2 (exact machinery check)
        python code/31_focal_evidence.py s3b                      S3(b): W with majority tokens and weight 1 per clone reproduces C1 clone_pooled
"""
import os

os.environ["S5F_WINDOW_NORM"] = "1"
import sys
import time
import warnings
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

E2 = seqproc._load_module("e2_31", "23e2_estimators.py")
E1 = seqproc._load_module("e1_31", "23e1_donor_stats.py")
Y2 = seqproc._load_module("y2_31", "23y2_crp.py")
S = E2.S
common = S.common
AMAP, TARGET, SPEC_NAMES = S.AMAP, S.TARGET, S.SPEC_NAMES
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SP31 = OUT
WORK = QCD
SCOPES = ("germline", "family")
B_FOCAL = 200
MIN_CL = cfg.MIN_CLONES_PER_DONOR


def log(msg):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [31] {msg}"
    print(line, flush=True)
    with open(WORK / "run.log", "a") as fh:
        fh.write(line + "\n")


# ------------------------------------------------------------------- C-definitions
def load_def(chain, d):
    """derived clone table of definition d (via the existing 23e1.load, input path swapped in memory) + the multi-destination columns."""
    rel = f"spec32/oas_clones_{chain}_{d}.parquet"
    E1.FILES["oas"][chain] = rel
    df = E1.load("oas", chain, "primary")
    extra = []
    for kn in AMAP[chain]:
        extra += [f"{chain}{kn}_tie", f"{chain}{kn}_has_target", f"{chain}{kn}_n_dest"]
    ex = pq.read_table(OUT / rel, columns=["clone_id", "variant", "chain"] + extra).to_pandas()
    ex = ex[(ex.chain == chain) & (ex.variant == "primary")].reset_index(drop=True)
    assert (ex.clone_id.to_numpy() == df.clone_id.to_numpy()).all()
    for c in extra:
        df[c] = ex[c].to_numpy()
    return df


def arrays(df, chain, evidence="all"):
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    A = S.clone_arrays(df, chain, evidence, "conditional", pm, blk, scr)
    if evidence == "all":
        for kn in AMAP[chain]:                                  # multi-destination: specific event = any called token with the Omi-32 residue
            if f"{chain}{kn}_has_target" in df.columns:
                A[f"y_spec_{kn}"] = (df[f"{chain}{kn}_has_target"].to_numpy() & A[f"ok_spec_{kn}"]).astype(float)
    return A


def donor_tables(A, members, chain):
    """{(scope, kind, name): DataFrame(donor, n, O, E, nseq)} for the 7 positional and 7 specific metrics."""
    out = {}
    for sc, sm in members.items():
        if sc not in SCOPES:
            continue
        for kn in AMAP[chain]:
            for kind, name in (("positional", f"{chain}{kn}"), ("specific", SPEC_NAMES[(chain, kn)])):
                out[(sc, kind, name)] = S.donor_sums(A, sm, kind, [kn])
    return out


def crp_groups(df, A, chain, members, calldef):
    """port of 23y2.stage_focal (OAS, evidence all): CRP groups for the 6 substitutions, ties excluded from CRP; returns (groups, info, pooled rows)."""
    _, esub = S.s5f_tables()
    dests_at = {}
    for (a, ch, ip, d) in esub:
        dests_at.setdefault((ch, ip), set()).add(d)
    al = df["v_allele"].to_numpy()
    acode, ua = pd.factorize(al)
    dcodes, udon = pd.factorize(df["donor_id"].to_numpy())
    nD = len(udon)
    nseq = A["nseq"]
    groups, info, pooled = [], {}, []
    for kn, ip in AMAP[chain].items():
        p = f"{chain}{kn}"
        tie = df[f"{p}_tie"].to_numpy() if f"{p}_tie" in df.columns else np.zeros(len(df), bool)
        cons = A[f"cons_{kn}"]
        ok = A[f"ok_pos_{kn}"] & ~tie
        Evecs = {d: np.array([esub.get((a, chain, ip, d), 0.0) for a in ua]) for d in dests_at[(chain, ip)]}
        dests, Emat, psum, ci, M, excl = Y2.crp_core(acode, Evecs, cons, ok)
        psum_a = psum[acode]
        name = SPEC_NAMES.get((chain, kn))
        for sc, sm in members.items():
            if sc not in SCOPES:
                continue
            m = sm & M
            if m.any():
                sO = sE = 0.0
                for j, d in enumerate(dests):
                    n_, O_, E_, _ = Y2.donor_sums_crp(dcodes, nD, m, Emat[acode, j], psum_a, ci, j)
                    sO += O_.sum()
                    sE += E_.sum()
                pooled.append(dict(calldef=calldef, chain=chain, scope=sc, position=p, n_single_step_mutated=int(m.sum()), sum_O=sO, sum_E=sE,
                                   pooled_crp=sO / sE, n_multidest_tie_excluded=int((sm & A[f"ok_pos_{kn}"] & tie).sum())))
            if name is None or (chain, kn) == ("HC", "51"):
                continue
            tgt = TARGET[(chain, kn)]
            if tgt not in dests:
                continue
            j = dests.index(tgt)
            nsel, Osel, Esel, nsq = Y2.donor_sums_crp(dcodes, nD, m, Emat[acode, j], psum_a, ci, j, nseq)
            present = nsel > 0
            if not present.any():
                continue
            key = ("oas", chain, sc, "all", "primary", "conditional", "main", "crp", name)
            groups.append((key, Osel[present], Esel[present], nsel[present], nsq[present]))
            info[key] = dict(n_multistep_mutated_excluded=int((sm & excl).sum()), n_single_step_mutated=int(m.sum()),
                             n_multidest_tie_excluded=int((sm & A[f"ok_pos_{kn}"] & tie).sum()))
    return groups, info, pooled


def run_group(g):
    return E2.process_group(g)


def run_c(calldef, B=B_FOCAL, chains=("HC", "LC")):
    t0 = time.time()
    E2.N_BOOT = B
    groups, info, pooled, rows_n = [], {}, [], []
    for chain in chains:
        df = load_def(chain, calldef)
        A = arrays(df, chain)
        members = common.scope_members(df, chain)
        for (sc, kind, name), g in donor_tables(A, members, chain).items():
            if not len(g):
                continue
            key = ("oas", chain, sc, "all", "primary", "conditional", "main", kind, name)
            groups.append((key, g["O"].to_numpy(float), g["E"].to_numpy(float), g["n"].to_numpy(float), g["nseq"].to_numpy(float)))
            info[key] = {}
        cg, ci_, pr = crp_groups(df, A, chain, members, calldef)
        groups += cg
        info.update(ci_)
        pooled += pr
        for sc in SCOPES:
            sm = members[sc]
            rows_n.append(dict(calldef=calldef, chain=chain, scope=sc, n_clones=int(sm.sum()), n_donors=int(df.donor_id[sm].nunique()),
                               n_seqs=int(df.n_distinct_seqs[sm].sum())))
        log(f"  {calldef} {chain}: arrays + {len(groups)} groups so far {time.time() - t0:.0f}s")
    with get_context("fork").Pool(cfg.N_WORKERS) as pool:
        res = pool.map(run_group, groups, chunksize=1)
    rows = []
    for g, r in zip(groups, res):
        for x in r:
            x.update(info.get(g[0], {}))
            x["calldef"] = calldef
            rows.append(x)
    est = pd.DataFrame(rows)
    PR = pd.DataFrame(pooled)
    log(f"{calldef}: {len(est)} estimate rows, B={B}, {time.time() - t0:.0f}s; pooled CRP max |1-x| = {abs(PR.pooled_crp - 1).max():.2e}")
    return est, PR


# ------------------------------------------------------------------- W (sequence level)
def seq_arrays(R, chain, scopes=SCOPES):
    """R: DataFrame of distinct sequences (clone_id, donor_id, v_allele, v_gene, weight, tokens ';', L_s).  Returns per-position arrays like S.clone_arrays (weighted)."""
    share, esub = S.s5f_tables()
    pm, screen = common.partner_residue_map(), common.load_screen_flags()
    al, dn = R["v_allele"].to_numpy(), R["donor_id"].to_numpy()
    L = R["L_s"].to_numpy(float)
    A = {"L": L, "donor": dn, "w": R["weight"].to_numpy(float), "n": len(R), "clone": R["clone_id"].to_numpy()}
    for kn, ip in AMAP[chain].items():
        res = R["tokens"].str.extract(rf"(?:^|;)[A-Z]{ip}([A-Z*])(?:;|$)")[0].fillna("").to_numpy(object)
        key = pd.DataFrame({"a": al, "c": res, "d": dn})
        codes = key.groupby(["a", "c", "d"], sort=False).ngroup().to_numpy()
        first = np.unique(codes, return_index=True)[1]
        ub = np.zeros(codes.max() + 1, bool)
        for k in first:
            a_, c_, d_ = al[k], res[k], dn[k]
            ub[codes[k]] = c_ != "" and ((c_ in pm.get((chain, a_, ip), {})) or ((d_, a_, ip, c_) in screen))
        bad = ub[codes]
        sh = np.array([share.get((a, chain, ip), np.nan) for a in pd.unique(al)])
        shmap = dict(zip(pd.unique(al), sh))
        shv = pd.Series(al).map(shmap).to_numpy(float)
        ok = ~np.isnan(shv) & ~bad
        tgt = TARGET[(chain, kn)]
        em = {a: esub.get((a, chain, ip, tgt), 0.0) for a in pd.unique(al)}
        E = pd.Series(al).map(em).to_numpy(float)
        acc = E > 0
        A[f"cons_{kn}"] = res
        A[f"ok_pos_{kn}"] = ok
        A[f"y_pos_{kn}"] = ((res != "") & ok).astype(float)
        A[f"t_pos_{kn}"] = 1 - (1 - np.nan_to_num(shv)) ** L
        A[f"ok_spec_{kn}"] = ok & acc
        A[f"y_spec_{kn}"] = ((res == tgt) & ok & acc).astype(float)
        A[f"t_spec_{kn}"] = 1 - (1 - E) ** L
    return A


def w_donor_sums(A, sm, kind, kn):
    which = "pos" if kind == "positional" else "spec"
    m = sm & A[f"ok_{which}_{kn}"]
    d = pd.DataFrame({"donor": A["donor"][m], "clone": A["clone"][m], "w": A["w"][m],
                      "O": A["w"][m] * A[f"y_{which}_{kn}"][m], "E": A["w"][m] * A[f"t_{which}_{kn}"][m]})
    g = d.groupby("donor", sort=False).agg(O=("O", "sum"), E=("E", "sum"), ncl=("clone", "nunique"), nseq=("w", "size")).reset_index()
    return g


def w_estimates(R, chain, B, label, tag="W"):
    """weighted clone_pooled + donor_balanced (SPEC_32 estimators), donor bootstrap, for the 7 positional and 7 specific metrics (+ weighted CRP) at SCOPES."""
    E2.N_BOOT = B
    A = seq_arrays(R, chain)
    members = {sc: R["v_gene"].map(f).to_numpy(dtype=bool) for sc, f in common.scope_pred(chain).items()}
    rows = []
    for sc in SCOPES:
        sm = members[sc]
        for kn in AMAP[chain]:
            for kind, name in (("positional", f"{chain}{kn}"), ("specific", SPEC_NAMES[(chain, kn)])):
                g = w_donor_sums(A, sm, kind, kn)
                if not len(g):
                    continue
                rows += _w_rows(g, chain, sc, kind, name, tag, label, B)
        rows += w_crp(A, R, chain, sm, sc, B, tag, label)
    return pd.DataFrame(rows)


def _w_rows(g, chain, sc, kind, name, tag, label, B):
    O, E, ncl = g["O"].to_numpy(float), g["E"].to_numpy(float), g["ncl"].to_numpy(float)
    key = ("oas", chain, sc, tag, kind, name)
    rng = np.random.default_rng(E2.seed_of(key))
    base = dict(dataset="oas", scope=sc, evidence="all", variant="primary", mask_mode="conditional", config="main", metric=kind, chain=chain,
                pos_or_pair=name, kabat_name=E2.KABAT_OF[(chain, name)] if (chain, name) in E2.KABAT_OF else "", scale="ratio", n_donors=len(O),
                n_clones=int(ncl.sum()), n_seqs=int(g["nseq"].sum()), n_events=float(O.sum()), n_event_donors=int((O > 0).sum()), calldef=tag, sigma2_donor=np.nan, note=label)
    ones = np.ones(len(O))
    est = E2.point(O, E, ones, False)
    lo, hi = E2.boot_ratio(O, E, ones, False, rng, B)
    out = [{**base, "estimator": "clone_pooled", "estimate": est, "ci_low": lo, "ci_high": hi, "ci_method": "donor_bootstrap", "n_donors_used": len(O)}]
    keep = ncl >= MIN_CL
    if keep.sum() >= 2:
        w = 1.0 / ncl[keep]
        est2 = E2.point(O[keep], E[keep], w, False)
        lo2, hi2 = E2.boot_ratio(O[keep], E[keep], w, False, rng, B)
    else:
        est2 = lo2 = hi2 = np.nan
    out.append({**base, "estimator": "donor_balanced", "estimate": est2, "ci_low": lo2, "ci_high": hi2, "ci_method": "donor_bootstrap", "n_donors_used": int(keep.sum())})
    return out


def w_crp(A, R, chain, sm, sc, B, tag, label):
    """weighted CRP (per sequence one residue; no multi-destination problem): O = sum w y_d, E = sum w M pi_d."""
    _, esub = S.s5f_tables()
    al = R["v_allele"].to_numpy()
    ua = pd.unique(al)
    rows = []
    dests_at = {}
    for (a, ch, ip, d) in esub:
        dests_at.setdefault((ch, ip), set()).add(d)
    for kn, ip in AMAP[chain].items():
        name = SPEC_NAMES.get((chain, kn))
        if name is None or (chain, kn) == ("HC", "51"):
            continue
        cons, ok = A[f"cons_{kn}"], A[f"ok_pos_{kn}"]
        tgt = TARGET[(chain, kn)]
        Ev = {d: pd.Series(al).map({a: esub.get((a, chain, ip, d), 0.0) for a in ua}).to_numpy(float) for d in dests_at[(chain, ip)]}
        tot = sum(Ev.values())
        Et = Ev.get(tgt)
        if Et is None:
            continue
        consE = np.zeros(len(cons))
        for d, e in Ev.items():
            consE = np.where(cons == d, e, consE)
        M = sm & ok & (cons != "") & (consE > 0)
        if not M.any():
            continue
        pi = np.where(tot > 0, Et / np.where(tot > 0, tot, 1.0), 0.0)
        w = A["w"]
        d_ = pd.DataFrame({"donor": A["donor"][M], "clone": A["clone"][M], "O": (w * (cons == tgt))[M], "E": (w * pi)[M]})
        g = d_.groupby("donor", sort=False).agg(O=("O", "sum"), E=("E", "sum"), ncl=("clone", "nunique"), nseq=("O", "size")).reset_index()
        if g.E.sum() > 0:
            rows += _w_rows(g, chain, sc, "crp", name, tag, label, B)
    return rows


def load_weighted(chain, scope_prefix=None):
    t = pq.read_table(OUT / "spec32" / f"oas_seqs_weighted_{chain}.parquet").to_pandas()
    return t


def run_w(B=B_FOCAL, chains=("HC", "LC")):
    t0 = time.time()
    parts = []
    for chain in chains:
        R = load_weighted(chain)
        parts.append(w_estimates(R, chain, B, "weighted, no GLMM"))
        log(f"  W {chain} {time.time() - t0:.0f}s")
    return pd.concat(parts, ignore_index=True)


# ------------------------------------------------------------------- checks
def s2_compare(est_c1):
    """S2: C1 reproduces the existing evidence = strict OAS rows (point estimates)."""
    old = pd.read_csv(OUT / "estimates.tsv", sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    old = old[(old.dataset == "oas") & (old.evidence == "strict") & (old.config == "main") & (old.variant == "primary") & (old.mask_mode == "conditional")
              & old.scope.isin(SCOPES) & old.metric.isin(["positional", "specific", "crp"])]
    k = ["chain", "scope", "metric", "pos_or_pair", "estimator"]
    m = est_c1.merge(old, on=k, suffixes=("_new", "_old"))
    m["abs_diff"] = (m.estimate_new - m.estimate_old).abs()
    both_nan = m.estimate_new.isna() & m.estimate_old.isna()
    m.loc[both_nan, "abs_diff"] = 0.0
    m["n_clones_diff"] = m.n_clones_new - m.n_clones_old
    summ = m.groupby("estimator").agg(rows=("abs_diff", "size"), max_abs_diff=("abs_diff", "max"), n_over_1e9=("abs_diff", lambda s: int((s > 1e-9).sum())),
                                       n_clones_diff_min=("n_clones_diff", "min"), n_clones_diff_max=("n_clones_diff", "max")).reset_index()
    return m, summ, len(old)


def s2b():
    """S2b: the existing 'strict' machinery restricted to n >= 2 clones must give the same donor sums as the C1 table path (exact)."""
    out = []
    for chain in ("HC", "LC"):
        E1.FILES["oas"][chain] = f"oas_clones_{chain}.parquet"
        old = E1.load("oas", chain, "primary")
        old = old[old.n_distinct_seqs >= 2].reset_index(drop=True)
        Ao = S.clone_arrays(old, chain, "strict", "conditional", None, None, None)
        mo = common.scope_members(old, chain)
        To = donor_tables(Ao, mo, chain)
        df = load_def(chain, "C1")
        An = arrays(df, chain)
        Tn = donor_tables(An, common.scope_members(df, chain), chain)
        for k in To:
            a, b = To[k].set_index("donor").sort_index(), Tn[k].set_index("donor").sort_index()
            ja = a.join(b, rsuffix="_n", how="outer").fillna(0)
            out.append(dict(chain=chain, scope=k[0], kind=k[1], metric=k[2], donors=len(ja), max_abs_diff=max(float((ja[c] - ja[c + "_n"]).abs().max()) for c in ("n", "O", "E"))))
    D = pd.DataFrame(out)
    return D


def _rg(g):
    return E2.process_group(g)


def s2c(B=10):
    """S2c (SPEC_32 4b): estimators on matched donor sets: existing strict machinery restricted to n >= 2 clones vs the C1 table path."""
    E2.N_BOOT = B
    go, gn = [], []
    for chain in ("HC", "LC"):
        E1.FILES["oas"][chain] = f"oas_clones_{chain}.parquet"
        old = E1.load("oas", chain, "primary")
        old = old[old.n_distinct_seqs >= 2].reset_index(drop=True)
        Ao = S.clone_arrays(old, chain, "strict", "conditional", None, None, None)
        To = donor_tables(Ao, common.scope_members(old, chain), chain)
        df = load_def(chain, "C1")
        Tn = donor_tables(arrays(df, chain), common.scope_members(df, chain), chain)
        for k in To:
            for T, G in ((To, go), (Tn, gn)):
                g = T[k]
                if len(g):
                    G.append((("oas", chain, k[0], "all", "primary", "conditional", "main", k[1], k[2]), g.O.to_numpy(float), g.E.to_numpy(float), g.n.to_numpy(float), g.nseq.to_numpy(float)))
    with get_context("fork").Pool(cfg.N_WORKERS) as pool:
        ro, rn = pool.map(_rg, go, chunksize=1), pool.map(_rg, gn, chunksize=1)
    rows = []
    for a, b in zip(ro, rn):
        for x, y in zip(a, b):
            d = abs(x["estimate"] - y["estimate"]) if np.isfinite(x["estimate"]) else 0.0
            rows.append((x["estimator"], d))
    return pd.DataFrame(rows, columns=["estimator", "abs_diff"]).groupby("estimator").abs_diff.max().reset_index()


def s3b():
    """S3(b): sequence-level rows whose tokens are the clone's C1 majority tokens (weight 1/n per sequence = 1 per clone) must reproduce the C1 clone_pooled focal estimates."""
    rows = []
    for chain in ("HC", "LC"):
        R = load_weighted(chain)
        c1 = pq.read_table(OUT / "spec32" / f"oas_clones_{chain}_C1.parquet", columns=["clone_id", "consensus_mutations", "n_mutations"]).to_pandas().set_index("clone_id")
        R = R.assign(tokens=R.clone_id.map(c1["consensus_mutations"]).fillna("").str.replace(",", ";"), L_s=R.clone_id.map(c1["n_mutations"]).to_numpy())
        wm = w_estimates(R, chain, 20, "S3b W-majority")
        wm = wm[wm.estimator == "clone_pooled"]
        rows.append(wm)
    Wm = pd.concat(rows)
    return Wm


def main():
    SP31.mkdir(parents=True, exist_ok=True)
    stage = sys.argv[1] if len(sys.argv) > 1 else ""
    if stage == "run":
        d = sys.argv[2]
        B = int(sys.argv[3]) if len(sys.argv) > 3 else B_FOCAL
        if d == "W":
            est = run_w(B)
            PR = pd.DataFrame()
        else:
            est, PR = run_c(d, B)
        est.to_csv(SP31 / f"estimates_calldef_{d}.tsv", sep="\t", index=False)
        if len(PR):
            PR.to_csv(SP31 / f"pooled_crp_{d}.tsv", sep="\t", index=False)
    elif stage == "s2":
        est, PR = run_c("C1", 20)
        m, summ, nold = s2_compare(est)
        m.to_csv(WORK / "G1_S2_rows.tsv", sep="\t", index=False)
        summ.to_csv(WORK / "G1_S2_summary.tsv", sep="\t", index=False)
        print(summ.to_string())
        D = s2b()
        D.to_csv(WORK / "G1_S2b.tsv", sep="\t", index=False)
        log(f"S2: compared {len(m)} of {nold} existing strict rows; per-estimator max|diff|: " + "; ".join(f"{r.estimator} {r.max_abs_diff:.2e}" for r in summ.itertuples()))
        log(f"S2b (strict restricted to n>=2 vs C1 table path): max |donor-sum diff| = {D.max_abs_diff.max():.2e} over {len(D)} metrics")
        C = s2c()
        C.to_csv(WORK / "G1_S2c.tsv", sep="\t", index=False)
        log("S2c (matched donor sets, existing strict restricted to n>=2 vs C1): " + "; ".join(f"{r.estimator} {r.abs_diff:.2e}" for r in C.itertuples()))
    elif stage == "s3b":
        est, PR = run_c("C1", 20)
        Wm = s3b()
        c1 = est[(est.estimator == "clone_pooled") & est.metric.isin(["positional", "specific", "crp"])]
        k = ["chain", "scope", "metric", "pos_or_pair"]
        m = c1.merge(Wm, on=k, suffixes=("_c1", "_w"))
        m["abs_diff"] = (m.estimate_c1 - m.estimate_w).abs()
        m.to_csv(WORK / "G0_S3b_rows.tsv", sep="\t", index=False)
        log(f"S3b: {len(m)} clone_pooled focal rows compared; max |W-majority - C1| = {m.abs_diff.max():.2e}")
    else:
        print(__doc__)


if __name__ == "__main__":
    main()
