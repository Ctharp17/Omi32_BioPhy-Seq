"""
23_stats.py -- shared per-clone arrays and donor sufficient statistics for 23e-23h (load with seqproc._load_module).

Per clone and analysis position p (IMGT-keyed S5F tables from 23a6, no Kabat keys anywhere):
  call_p      the call is usable:  not masked (mode: conditional | blanket | none), not allele-screen flagged
              (23d), not NaN-expectation, and, for evidence='strict', the clone's consensus substitution
              at p (if any) is strict-tier.  Masked/ineligible clones leave BOTH numerator and expectation.
  y_pos_p     consensus substitution at p (any residue)         t_pos_p  1-(1-share)^L   (08.s5f_thinned_prob form)
  y_spec_p    consensus substitution TO the Omi-32 residue      t_spec_p 1-(1-E_exact)^L  (22a.specific_thinned_prob form)
              restricted to single-step-accessible alleles (E_exact > 0, as fixed in 18); all else -> not eligible
L = consensus load (n_mutations, or the count of strict-tier consensus mutations for evidence='strict').
Pair metrics: both positions eligible; y = y_i*y_j; t = t_i*t_j (SPEC_22 definition; coupling = log((obs+.5)/(exp+.5))).
Donor sums per (metric): n (eligible clones), O = sum y, E = sum t.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
AMAP, TARGET, PAIRS = common.AMAP, common.TARGET, common.PAIRS
SPEC_NAMES = {("HC", "31"): "S31N", ("HC", "51"): "I51Y", ("HC", "55"): "S55G", ("HC", "58"): "Y58F",
              ("HC", "84"): "A84V", ("LC", "28"): "V28I", ("LC", "32"): "Y32F"}
FOCAL_POS = {"HC": ["51", "55", "58"], "LC": ["28", "32"]}
_S5F = None


_S5F_WIN = None


def s5f_tables():
    """(share, esub) dicts.  Default = v1 (08 / 23a6 normalization over all positions below the cutoff; keeps every coupling script numerically unchanged).
    Environment variable S5F_WINDOW_NORM=1 = window-normalized (23u): each allele's shares / per-substitution E renormalized over its own load window [lo, cutoff), positions outside the
    window absent (NaN -> not eligible).  Cached separately."""
    global _S5F, _S5F_WIN
    import os
    win = os.environ.get("S5F_WINDOW_NORM") == "1"
    if (_S5F_WIN if win else _S5F) is None:
        sfx = "_win" if win else ""
        P = pd.read_csv(cfg.FULL_DEPTH_RESULT / f"s5f_imgt_position{sfx}.tsv", sep="\t", dtype={"imgt_pos": str},
                        usecols=["germline_allele", "chain", "imgt_pos", "p_pos_replacement_share", "germline_aa"])
        S = pd.read_csv(cfg.FULL_DEPTH_RESULT / f"s5f_imgt_per_substitution_E{sfx}.tsv", sep="\t", dtype={"imgt_pos": str}, usecols=["germline_allele", "chain", "imgt_pos", "dest_aa", "E_replacement"])
        share = {(r.germline_allele, r.chain, r.imgt_pos): r.p_pos_replacement_share for r in P.itertuples()}
        esub = {(r.germline_allele, r.chain, r.imgt_pos, r.dest_aa): r.E_replacement for r in S.itertuples()}
        if win:
            _S5F_WIN = (share, esub)
        else:
            _S5F = (share, esub)
    return _S5F_WIN if win else _S5F


_CUM = {}


def window_cum(chain):
    """{allele: (sorted IMGT ints in the load window, cumulative position share)} for the partial-read expectation."""
    if chain in _CUM:
        return _CUM[chain]
    b23 = seqproc._load_module("b23s", "23b_oas_full_extract.py")
    b23.init_globals()
    P = pd.read_csv(cfg.FULL_DEPTH_RESULT / "s5f_imgt_position.tsv", sep="\t", dtype={"imgt_pos": str},
                    usecols=["germline_allele", "chain", "imgt_pos", "p_pos_replacement_share"])
    P = P[P.chain == chain]
    cut = cfg.IMGT_POS_CUTOFF[chain]
    out = {}
    for a, g in P.groupby("germline_allele"):
        lo = b23._WIN.get((chain, a), 36 if chain == "HC" else 24)
        ints = g.imgt_pos.map(common.imgt_int).to_numpy()
        m = (ints >= lo) & (ints < cut)
        order = np.argsort(ints[m], kind="stable")
        sh = g.p_pos_replacement_share.to_numpy()[m][order]
        out[a] = (ints[m][order], np.cumsum(sh), lo)
    _CUM[chain] = out
    return out


def partial_scale(df, chain):
    """per clone: (covered window [cov_lo, cov_hi], factor f = S_window / S_covered >= 1). A clone that covers the
    whole window has f = 1 (identical to the primary expectation)."""
    cum = window_cum(chain)
    n = len(df)
    f = np.ones(n)
    lo_c, hi_c = df["cov_lo"].to_numpy(), df["cov_hi"].to_numpy()
    al = df["v_allele"].to_numpy()
    codes, uniq = pd.factorize(al)
    for k, a in enumerate(uniq):
        if a not in cum:
            f[codes == k] = np.nan
            continue
        ints, cs, lo = cum[a]
        m = codes == k
        tot = cs[-1] if len(cs) else 0.0
        i0 = np.searchsorted(ints, lo_c[m], side="left")
        i1 = np.searchsorted(ints, hi_c[m], side="right")
        c_hi = np.where(i1 > 0, cs[np.clip(i1 - 1, 0, len(cs) - 1)], 0.0)
        c_lo = np.where(i0 > 0, cs[np.clip(i0 - 1, 0, len(cs) - 1)], 0.0)
        cov = c_hi - c_lo
        f[m] = np.where(cov > 0, tot / np.where(cov > 0, cov, 1), np.nan)
    return lo_c, hi_c, f


def n_strict(detail):
    return detail.str.count(":strict")


def clone_arrays(df, chain, evidence="all", mask_mode="conditional", pm=None, blk=None, screen=None, partial=False):
    share, esub = s5f_tables()
    pm = pm if pm is not None else common.partner_residue_map()
    blk = blk if blk is not None else common.load_blanket_masks()
    screen = screen if screen is not None else common.load_screen_flags()
    n = len(df)
    alleles = df["v_allele"].to_numpy()
    donors = df["donor_id"].to_numpy()
    L = (df["n_mutations"].to_numpy(dtype=float) if evidence == "all"
         else n_strict(df["consensus_detail"].fillna("")).to_numpy(dtype=float))
    if partial:
        cov_lo, cov_hi, fscale = partial_scale(df, chain)
    A = {"L": L, "donor": donors, "v_gene": df["v_gene"].to_numpy(), "n": n,
         "nseq": df["n_distinct_seqs"].to_numpy(dtype=float)}
    for kn, ip in AMAP[chain].items():
        p = f"{chain}{kn}"
        cons = df[f"{p}_cons_mut_aa"].fillna("").to_numpy(object)
        tier = df[f"{p}_tier"].fillna("").to_numpy(object)
        if mask_mode == "conditional":
            ok = np.array([not (c != "" and c in pm.get((chain, a, ip), {})) for c, a in zip(cons, alleles)])
        elif mask_mode == "blanket":
            ok = np.array([ip not in blk.get((chain, a), ()) for a in alleles])
        else:
            ok = np.ones(n, bool)
        ok &= np.array([(d, a, ip, c) not in screen for d, a, c in zip(donors, alleles, cons)]) if screen else True
        if evidence == "strict":
            ok &= ~((cons != "") & (tier != "strict"))
        sh = np.array([share.get((a, chain, ip), np.nan) for a in alleles])
        if partial:
            ipi = common.imgt_int(ip)
            ok &= (cov_lo <= ipi) & (ipi <= cov_hi) & ~np.isnan(fscale)
            sh = np.minimum(sh * np.nan_to_num(fscale, nan=1.0), 0.999999)
        ok &= ~np.isnan(sh)
        sh = np.nan_to_num(sh)
        tgt = TARGET[(chain, kn)]
        E = np.array([esub.get((a, chain, ip, tgt), 0.0) for a in alleles])
        acc = E > 0
        if partial:
            E = np.minimum(E * np.nan_to_num(fscale, nan=1.0), 0.999999)
        A[f"ok_pos_{kn}"] = ok
        A[f"y_pos_{kn}"] = ((cons != "") & ok).astype(float)
        A[f"t_pos_{kn}"] = 1 - (1 - sh) ** L
        A[f"ok_spec_{kn}"] = ok & acc
        A[f"y_spec_{kn}"] = ((cons == tgt) & ok & acc).astype(float)
        A[f"t_spec_{kn}"] = 1 - (1 - E) ** L
        A[f"cons_{kn}"] = cons
        A[f"germ_{kn}"] = df[f"{p}_germ_aa"].fillna("").to_numpy(object)
        A[f"E_exact_{kn}"] = E
    return A


def metric_list(chain):
    """[(kind, name, parts)] -- parts = list of kabat names whose arrays combine (1 for single, 2 for pairs)."""
    out = []
    for kn in AMAP[chain]:
        out.append(("positional", f"{chain}{kn}", [kn]))
        out.append(("specific", SPEC_NAMES[(chain, kn)], [kn]))
    for a, b in PAIRS[chain]:
        out.append(("pair_positional", f"{chain}{a}-{b}", [a, b]))
        out.append(("pair_specific", f"{SPEC_NAMES[(chain, a)]}-{SPEC_NAMES[(chain, b)]}", [a, b]))
    return out


def metric_arrays(A, kind, parts):
    which = "pos" if kind.endswith("positional") else "spec"
    ok = np.ones(A["n"], bool)
    y = np.ones(A["n"])
    t = np.ones(A["n"])
    for kn in parts:
        ok &= A[f"ok_{which}_{kn}"]
        y = y * A[f"y_{which}_{kn}"]
        t = t * A[f"t_{which}_{kn}"]
    return ok, y, t


def donor_sums(A, scope_mask, kind, parts):
    """DataFrame donor, n, O, E for one metric within a scope."""
    ok, y, t = metric_arrays(A, kind, parts)
    m = scope_mask & ok
    if not m.any():
        return pd.DataFrame(columns=["donor", "n", "O", "E", "nseq"])
    d = pd.DataFrame({"donor": A["donor"][m], "O": y[m], "E": t[m], "nseq": A["nseq"][m]})
    g = d.groupby("donor", sort=False).agg(n=("O", "size"), O=("O", "sum"), E=("E", "sum"),
                                           nseq=("nseq", "sum")).reset_index()
    return g
