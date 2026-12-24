"""
30_phase5_adjust.py -- SPEC_30 D6 (supplement only, C1 only): regression adjustment of the landscape.  BioPhy-Seq env.
Purpose.  Models M0-M4 of the pair-level MH log OR on log codon distance and S5F mutability of the two sites; admissibility of the mutability terms
          (M2 coefficient >= 0 or position-bootstrap 95% CI includes 0); leave-one-position-out CV + 1-paired-SE rule among admissible models;
          focal (Omi-32) pairs never in training; focal residual percentiles reported for EVERY candidate.
Inputs.   result/full_depth/spec30/landscape30_{chain}_{scope}_C1_full.tsv (rank set: E_indep >= 20, codon_distance known).
Outputs.  spec30/adjust30_cv.tsv, adjust30_focal.tsv, adjust30_coef.tsv, adjust30_resid_{chain}_{scope}.tsv (chosen-model residuals of the short-range set).
Choices not fixed by the spec (recorded): OLS unweighted; spline = Harrell restricted cubic spline, 5 knots at the 5/27.5/50/72.5/95% quantiles of the
          training predictor (4 knots if fewer than 5 distinct knots); mutability terms use mut_i, mut_j of the landscape (S5F raw mutability, reference
          allele); simplicity order = number of parameters; position bootstrap B = 200 (resample positions, keep pairs with both ends drawn).
"""
import sys, zlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
F30 = seqproc._load_module("f30_adj", "30_fair_landscape.py")
sys.modules["f30_adj"] = F30
SP30 = F30.SP30
BINS = [0, 1, 2, 3, 5, 8, 15, 30, 1e9]


def rcs(x, knots):
    k = np.asarray(knots, float)
    K = len(k)
    cols = [x]
    t = lambda z: np.maximum(z, 0) ** 3
    for m in range(K - 2):
        cols.append(t(x - k[m]) - t(x - k[K - 2]) * (k[K - 1] - k[m]) / (k[K - 1] - k[K - 2]) + t(x - k[K - 1]) * (k[K - 2] - k[m]) / (k[K - 1] - k[K - 2]))
    return np.column_stack(cols)


def knots_for(x):
    q = np.unique(np.quantile(x, [0.05, 0.275, 0.5, 0.725, 0.95]))
    if len(q) < 5:
        q = np.unique(np.quantile(x, [0.05, 0.35, 0.65, 0.95]))
    return q


class Design:
    """fit on training rows; transform any rows."""
    def __init__(self, model, tr, use_s, use_a):
        self.model, self.use_s, self.use_a = model, use_s, use_a
        self.kd = knots_for(tr["ld"].to_numpy())
        self.ks = knots_for(tr["S"].to_numpy()) if (model in ("M3", "M4") and use_s) else None
        self.ka = knots_for(tr["A"].to_numpy()) if (model in ("M3", "M4") and use_a) else None

    def X(self, d):
        m = self.model
        if m == "M0":
            b = np.digitize(d["dist"].to_numpy(), BINS[1:-1], right=True)
            return np.column_stack([np.ones(len(d))] + [(b == k).astype(float) for k in range(1, len(BINS) - 1)])
        cols = [np.ones(len(d)), rcs(d["ld"].to_numpy(), self.kd)]
        if m == "M1":
            return np.column_stack(cols)
        if m == "M2":
            if self.use_s: cols.append(d["S"].to_numpy()[:, None])
            if self.use_a: cols.append(d["A"].to_numpy()[:, None])
            return np.column_stack(cols)
        if self.use_s: cols.append(rcs(d["S"].to_numpy(), self.ks) if self.ks is not None and len(self.ks) > 2 else d["S"].to_numpy()[:, None])
        if self.use_a: cols.append(rcs(d["A"].to_numpy(), self.ka) if self.ka is not None and len(self.ka) > 2 else d["A"].to_numpy()[:, None])
        if m == "M4" and self.use_s:
            cols.append((d["ld"] * d["S"]).to_numpy()[:, None])
        return np.column_stack(cols)


def fit(model, tr, use_s, use_a):
    D = Design(model, tr, use_s, use_a)
    X = D.X(tr)
    beta = np.linalg.lstsq(X, tr["y"].to_numpy(), rcond=None)[0]
    return D, beta


def predict(D, beta, d):
    return D.X(d) @ beta


def m2_coefs(tr):
    D, beta = fit("M2", tr, True, True)
    nk = rcs(tr["ld"].to_numpy()[:2], D.kd).shape[1]
    return beta[1 + nk], beta[2 + nk]


def admissible(tr, rng, B=200):
    cs, ca = m2_coefs(tr)
    pos = np.unique(np.concatenate([tr.pa.to_numpy(), tr.pb.to_numpy()]))
    bs, ba = [], []
    for _ in range(B):
        pick = rng.choice(pos, len(pos), replace=True)
        mult = pd.Series(pick).value_counts()
        w = tr.pa.map(mult).fillna(0).to_numpy() * tr.pb.map(mult).fillna(0).to_numpy()
        sub = tr.loc[np.repeat(np.arange(len(tr)), w.astype(int))] if w.sum() > 0 else tr
        try:
            s, a = m2_coefs(sub)
        except Exception:
            continue
        bs.append(s); ba.append(a)
    ci = lambda v: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))
    cis, cia = ci(bs), ci(ba)
    ok_s = cs >= 0 or cis[0] <= 0 <= cis[1]
    ok_a = ca >= 0 or cia[0] <= 0 <= cia[1]
    return (bool(ok_s), bool(ok_a)), {"coef_S": cs, "coef_A": ca, "ci_S_low": cis[0], "ci_S_high": cis[1], "ci_A_low": cia[0], "ci_A_high": cia[1]}


def main():
    cv_rows, foc_rows, coef_rows = [], [], []
    for chain in ("HC", "LC"):
        for scope in ("germline", "family", "broad"):
            L = pd.read_csv(SP30 / f"landscape30_{chain}_{scope}_C1_full.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str}, float_precision="round_trip")
            focal = {frozenset((F30.AMAP[chain][a], F30.AMAP[chain][b])): f"{chain}{a}-{b}" for a, b in F30.PAIRS[chain]}
            L["fname"] = [focal.get(frozenset((a, b))) for a, b in zip(L.pos_i, L.pos_j)]
            R = L[L.in_rank_set & L.mh_log_or.notna() & L.mut_i.notna() & L.mut_j.notna() & (L.codon_distance > 0)].copy()
            R["y"], R["dist"], R["ld"] = R.mh_log_or, R.codon_distance, np.log(R.codon_distance)
            R["S"] = np.log(R.mut_i) + np.log(R.mut_j)
            R["A"] = (np.log(R.mut_i) - np.log(R.mut_j)).abs()
            R["pa"], R["pb"] = R.pos_i, R.pos_j
            tr = R[R.fname.isna()].reset_index(drop=True)
            fo = R[R.fname.notna()].reset_index(drop=True)
            rng = np.random.default_rng(cfg.RANDOM_SEED + zlib.crc32(f"{chain}|{scope}|adjust".encode()) % 9999)
            (ok_s, ok_a), cinfo = admissible(tr, rng)
            cinfo.update({"chain": chain, "scope": scope, "admissible_S": ok_s, "admissible_A": ok_a, "n_train": len(tr), "n_focal_in_rank_set": len(fo)})
            coef_rows.append(cinfo)
            models = ["M0", "M1", "M2", "M3", "M4"]
            skip = {m: (m in ("M2", "M3", "M4") and not (ok_s or ok_a)) for m in models}     # collapses to M1 if neither term admissible
            pos = np.unique(np.concatenate([tr.pa, tr.pb]))
            loss = {m: np.full(len(tr), np.nan) for m in models}
            cnt = np.zeros(len(tr))
            acc = {m: np.zeros(len(tr)) for m in models}
            for p in pos:
                te = ((tr.pa == p) | (tr.pb == p)).to_numpy()
                trn = tr[~te]
                for m in models:
                    if skip[m]:
                        continue
                    D, beta = fit(m, trn, ok_s, ok_a)
                    acc[m][te] += (tr[te].y.to_numpy() - predict(D, beta, tr[te])) ** 2
                cnt[te] += 1
            for m in models:
                loss[m] = np.where(cnt > 0, acc[m] / np.maximum(cnt, 1), np.nan)
            nparam = {}
            for m in models:
                if not skip[m]:
                    D, beta = fit(m, tr, ok_s, ok_a)
                    nparam[m] = len(beta)
            valid = [m for m in models if not skip[m]]
            best = min(valid, key=lambda m: np.nanmean(loss[m]))
            # 1 paired SE rule toward the simpler model (fewer parameters)
            chosen = best
            for m in sorted(valid, key=lambda m: nparam[m]):
                dlt = loss[m] - loss[best]
                se = np.nanstd(dlt) / np.sqrt(np.isfinite(dlt).sum())
                if np.nanmean(dlt) <= se:
                    chosen = m
                    break
            for m in models:
                cv_rows.append({"chain": chain, "scope": scope, "model": m, "skipped_inadmissible": skip[m], "n_param": nparam.get(m), "cv_mse": float(np.nanmean(loss[m])) if not skip[m] else np.nan,
                                "best": m == best, "chosen": m == chosen})
            Rs = R[(R.dist >= 1) & (R.dist <= 10)]
            for m in models:
                if skip[m]:
                    continue
                D, beta = fit(m, tr, ok_s, ok_a)
                res_tr = (Rs[Rs.fname.isna()].y.to_numpy() - predict(D, beta, Rs[Rs.fname.isna()]))
                for _, r in fo.iterrows():
                    rr = float(r.y - predict(D, beta, fo.loc[[_]])[0])
                    foc_rows.append({"chain": chain, "scope": scope, "model": m, "chosen": m == chosen, "pair": r.fname, "mh_log_or": r.y, "resid": rr,
                                     "resid_pct_short": float((res_tr < rr).mean() * 100), "n_short_ref": len(res_tr)})
                if m == chosen:
                    pd.DataFrame({"pos_i": Rs.pos_i, "pos_j": Rs.pos_j, "fname": Rs.fname, "resid": Rs.y.to_numpy() - predict(D, beta, Rs)}).to_csv(
                        SP30 / f"adjust30_resid_{chain}_{scope}.tsv", sep="\t", index=False)
            F30.log(f"  D6 {chain} {scope}: train {len(tr)} pairs, admissible S {ok_s} A {ok_a}, chosen {chosen} (best {best})")
    pd.DataFrame(cv_rows).to_csv(SP30 / "adjust30_cv.tsv", sep="\t", index=False)
    pd.DataFrame(foc_rows).to_csv(SP30 / "adjust30_focal.tsv", sep="\t", index=False)
    pd.DataFrame(coef_rows).to_csv(SP30 / "adjust30_coef.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
