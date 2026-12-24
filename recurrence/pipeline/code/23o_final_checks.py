"""
23o_final_checks.py -- final consolidated checks (Cole 2026-11-13), BioPhy-Seq env.  Stages (argv): 5a | 5bmh | 5b2g | 5bJ
 5a   MH log OR for the 11 Omi-32 pairs x 3 scopes (OAS, the 23g3 landscape population, per-pair L_bg) with strata = deciles (reference), exact integer L_bg
      (top capped at 40+) and 20 quantile bins.                                    -> qc/full_depth/final_check_5a_strata.tsv
 5bmh MH with donor x L_bg-decile strata (within-donor comparison only) + donor-bootstrap CI next to the pooled-strata value.  -> final_check_5b_mh_donor.tsv
 5b2g the 2g silent / replacement comparison (germline, family) with donor x L_bg-decile strata and the paired bootstrap difference.  -> final_check_5b_silent_donor.tsv
 5bJ  offset-Ising J (L_bg offsets, positional multivariate) with DONOR-SPECIFIC site fields (a donor intercept per node instead of one intercept; Schur-complement IRLS),
      OAS germline and family, point estimates next to the pooled J and its CI.   -> final_check_5b_J_donor_fields.tsv
Stop rule: a focal pair (HC 51-55, 55-58, 51-58; LC 28-32) that moves by more than its pooled CI half-width in 5a or 5b (any scope) is reported before panel defaults change.
"""
import sys
import time
import warnings
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

G = seqproc._load_module("g3o", "23g3_ising_lbg.py")
common, S, L23, E1 = G.common, G.S, G.L23, G.E1
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
AMAP, PAIRS = S.AMAP, S.PAIRS
FOCAL = set(common.FOCAL_PAIRS)


def pair_arrays(chain, pm, scr):
    df, labels, pidx, Y, Bad, Sh_, a_of, L, donor = L23.build_events(chain, pm, scr)
    mem = common.scope_members(df, chain)
    return df, pidx, Y.tocsc(), (Y + Bad).tocsc(), L.astype(np.int64), donor, mem


def stage_5a_5bmh():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    ref = pd.read_csv(OUT / "landscape_mh_omi32_pairs.tsv", sep="\t")
    r5a, r5b = [], []
    for chain in ("HC", "LC"):
        df, pidx, Yc, Mc, L, donor, mem = pair_arrays(chain, pm, scr)
        for scope, sm in mem.items():
            idx = np.flatnonzero(sm)
            Ls = L[idx]
            dcode, uniq = pd.factorize(donor[idx])
            D = len(uniq)
            for a, b in PAIRS[chain]:
                ia, ib = AMAP[chain][a], AMAP[chain][b]
                xi = np.asarray(Yc[:, pidx[ia]].todense()).ravel()[idx].astype(float)
                xj = np.asarray(Yc[:, pidx[ib]].todense()).ravel()[idx].astype(float)
                mi = np.asarray(Mc[:, pidx[ia]].todense()).ravel()[idx]
                mj = np.asarray(Mc[:, pidx[ib]].todense()).ravel()[idx]
                Lbg = np.maximum(Ls - mi - mj, 0)
                dec = G.decile_codes(Lbg)
                r = ref[(ref.chain == chain) & (ref.scope == scope) & (ref.pair == f"{chain}{a}-{b}")].iloc[0]
                row = {"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "focal": (chain, a, b) in FOCAL, "n_both": float(xi @ xj),
                       "pooled_deciles": G.mh_pair(xi, xj, dec)[0], "pooled_ci_low": r.ci_low, "pooled_ci_high": r.ci_high}
                row["pooled_half_width"] = (r.ci_high - r.ci_low) / 2
                row["exact_integer_cap40"] = G.mh_pair(xi, xj, np.minimum(Lbg, 40).astype(int))[0]
                row["bins20"] = G.mh_pair(xi, xj, G.decile_codes(Lbg, 20))[0]
                for k in ("exact_integer_cap40", "bins20"):
                    row[f"shift_{k}"] = row[k] - row["pooled_deciles"]
                r5a.append(row)
                nbd = dec.max() + 1
                st = dcode.astype(np.int64) * nbd + dec
                pt, lo, hi = G.mh_pair(xi, xj, st, dcode, D, 1000, cfg.RANDOM_SEED + zlib.crc32(f"{chain}{scope}{a}{b}".encode()) % 999)
                r5b.append({"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "focal": (chain, a, b) in FOCAL, "pooled_deciles": row["pooled_deciles"],
                            "pooled_ci_low": r.ci_low, "pooled_ci_high": r.ci_high, "pooled_half_width": row["pooled_half_width"],
                            "within_donor_x_decile": pt, "within_donor_ci_low": lo, "within_donor_ci_high": hi, "shift": pt - row["pooled_deciles"],
                            "n_donors": D, "n_both": row["n_both"]})
            print(f"  {chain} {scope} done", flush=True)
    A5 = pd.DataFrame(r5a); B5 = pd.DataFrame(r5b)
    A5.to_csv(QCD / "final_check_5a_strata.tsv", sep="\t", index=False)
    B5.to_csv(QCD / "final_check_5b_mh_donor.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(A5.round(3).to_string(index=False)); print(B5.round(3).to_string(index=False))


def stage_5b2g():
    K = seqproc._load_module("k23o", "23k_silent_control.py")
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    rows = []
    for chain in ("HC", "LC"):
        df = E1.load("oas", chain, "primary")
        sc_ = pd.read_parquet(OUT / f"silent_calls_{chain}.parquet").drop(columns=["donor_id", "n_distinct_seqs"]).set_index("clone_id")
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        mem = common.scope_members(df, chain)
        j = df[["clone_id"]].join(sc_, on="clone_id")
        for scope in ("germline", "family"):
            m = mem[scope]
            for a, b in K.PAIRS[chain]:
                mm = m & A[f"ok_pos_{a}"] & A[f"ok_pos_{b}"]
                idx = np.flatnonzero(mm)
                Msum = (A[f"cons_{a}"][idx] != "").astype(int) + (A[f"cons_{b}"][idx] != "").astype(int)
                Lbg = np.maximum(A["L"][idx] - Msum, 0.0)
                dec = G.decile_codes(Lbg)
                dcode, uniq = pd.factorize(A["donor"][idx]); D = len(uniq)
                st = dcode.astype(np.int64) * (dec.max() + 1) + dec
                xr = (A[f"y_pos_{a}"][idx], A[f"y_pos_{b}"][idx])
                xs = tuple(((j[f"silent_{k}"].fillna(0).to_numpy()[idx] > 0) & (A[f"y_pos_{k}"][idx] == 0)).astype(float) for k in (a, b))
                pooled = {}
                for cls, (xi, xj) in (("replacement", xr), ("silent", xs)):
                    pt0 = G.mh_pair(xi, xj, dec)[0]
                    pt, lo, hi = G.mh_pair(xi, xj, st, dcode, D, 1000, cfg.RANDOM_SEED + 5)
                    rows.append({"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "class": cls, "pooled_deciles": pt0, "within_donor_x_decile": pt,
                                 "within_donor_ci_low": lo, "within_donor_ci_high": hi, "n_doubles": float((xi * xj).sum())})
                dpt, dlo, dhi = K.mh_diff(tuple(xr), tuple(xs), st, dcode, D, 1000, cfg.RANDOM_SEED + 6)
                dpt0 = rows[-2]["pooled_deciles"] - rows[-1]["pooled_deciles"]
                rows.append({"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "class": "replacement_minus_silent", "pooled_deciles": dpt0,
                             "within_donor_x_decile": dpt, "within_donor_ci_low": dlo, "within_donor_ci_high": dhi, "n_doubles": rows[-1]["n_doubles"]})
        print(f"  {chain} done", flush=True)
    R = pd.DataFrame(rows)
    ref = pd.read_csv(QCD / "silent_control.tsv", sep="\t", keep_default_na=False, na_values=[""])
    ref = ref[ref.strata == "L_bg_deciles"].rename(columns={"mh_log_or": "pooled_ref", "ci_low": "pooled_ci_low", "ci_high": "pooled_ci_high"})
    R = R.merge(ref[["scope", "pair", "class", "pooled_ref", "pooled_ci_low", "pooled_ci_high"]], on=["scope", "pair", "class"], how="left")
    R["pooled_half_width"] = (R.pooled_ci_high - R.pooled_ci_low) / 2
    R["shift"] = R.within_donor_x_decile - R.pooled_ref
    R.to_csv(QCD / "final_check_5b_silent_donor.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(R.round(3).to_string(index=False))


def irls_donor(y, off, Z, dc, D, iters=40):
    n, q = Z.shape
    a = np.zeros(D); b = np.zeros(q)
    for _ in range(iters):
        eta = off + a[dc] + Z @ b
        p = 1.0 / (1.0 + np.exp(-np.clip(eta, -30, 30)))
        W = p * (1 - p); r = y - p
        ga = np.bincount(dc, weights=r, minlength=D)
        gb = Z.T @ r
        Haa = np.bincount(dc, weights=W, minlength=D) + 1e-6
        Hab = np.stack([np.bincount(dc, weights=W * Z[:, jj], minlength=D) for jj in range(q)], 1)
        Hbb = (Z * W[:, None]).T @ Z + 1e-8 * np.eye(q)
        Sm = Hbb - Hab.T @ (Hab / Haa[:, None])
        db = np.linalg.solve(Sm, gb - Hab.T @ (ga / Haa))
        da = (ga - Hab @ db) / Haa
        db, da = np.clip(db, -3, 3), np.clip(da, -3, 3)
        a += da; b += db
        if max(np.abs(db).max(), np.abs(da[Haa > 1e-3]).max() if (Haa > 1e-3).any() else 0) < 1e-6:
            break
    return b


def stage_5bJ():
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    share, _ = S.s5f_tables()
    pooled = pd.read_csv(OUT / "coupling_ising.tsv", sep="\t", dtype={"pair": str})
    pooled = pooled[(pooled.dataset == "oas") & (pooled.kind == "positional") & (pooled.design == "multivariate") & (pooled.model == "offset")]
    rows = []
    for chain in ("HC", "LC"):
        df = E1.load("oas", chain, "primary")
        A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
        al = df["v_allele"].to_numpy()
        for kn, ip in AMAP[chain].items():
            A[f"sh_{kn}"] = np.nan_to_num(np.array([share.get((a, chain, ip), np.nan) for a in al]))
        mem = common.scope_members(df, chain)
        nl = G.NODES_POS[chain]
        for scope in ("germline", "family"):
            d = G.build_design(A, mem[scope], nl, "pos")
            Y, OFF, Lz = d["Y"], d["OFF"], d["Lz"]
            dc, uniq = pd.factorize(d["donor"]); D = len(uniq)
            k = len(nl)
            Jr = np.zeros((k, k))
            for i in range(k):
                others = [j for j in range(k) if j != i]
                Z = np.column_stack([Lz, Y[:, others]])
                b = irls_donor(Y[:, i], OFF[:, i], Z, dc, D)
                for qq, j in enumerate(others):
                    Jr[i, j] = b[1 + qq]
            Js = (Jr + Jr.T) / 2
            for i in range(k):
                for j in range(i + 1, k):
                    pr = pooled[(pooled.chain == chain) & (pooled.scope == scope) & (pooled.pair == f"{nl[i]}-{nl[j]}")].iloc[0]
                    rows.append({"chain": chain, "scope": scope, "pair": f"{chain}{nl[i]}-{nl[j]}", "focal": (chain, nl[i], nl[j]) in FOCAL,
                                 "pooled_J": pr.J, "pooled_ci_low": pr.ci_low, "pooled_ci_high": pr.ci_high, "pooled_half_width": (pr.ci_high - pr.ci_low) / 2,
                                 "donor_field_J": Js[i, j], "shift": Js[i, j] - pr.J, "n_donors": D, "n_clones": len(Y), "n_doubles": float(Y[:, i] @ Y[:, j])})
            print(f"  {chain} {scope} done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(QCD / "final_check_5b_J_donor_fields.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    t0 = time.time()
    st = sys.argv[1]
    {"5a": stage_5a_5bmh, "5bmh": stage_5a_5bmh, "5b2g": stage_5b2g, "5bJ": stage_5bJ}[st]()
    print(f"23o {st} wall {time.time() - t0:.0f}s")
