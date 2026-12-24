"""
33_wu_cao_coupling.py -- RUNLIST_33 F4: Wu and Cao focal coupling on the SPEC_30 D1 estimator (BioPhy-Seq env; S5F_WINDOW_NORM=1).
Purpose.  Mantel-Haenszel log OR of the 11 positional focal pairs (and the D8 specific pairs) for the Wu and Cao datasets, 3 scopes, in the SPEC_30 D1/D2 form:
          log((sum R + 0.5) / (sum S + 0.5)), R = a d / N, S = b c / N, strata = donor x V allele x size class x L_bg with L_bg = n_mutations minus the consensus
          mutations at the two sites (landscape rule: every scope clone is in N, masked / screened codons are non-carriers).
          Wu: donor x V allele x L_bg (size class is 1 for every antibody: one sequence per clone; calls are identical under every SPEC_32 definition), donor bootstrap.
          Cao: V allele x L_bg (no donor information), clone bootstrap.  L_bg is top-coded at the 99th percentile of L within dataset x chain x scope (as D1).
          Specific: eligible clones = Omi-32 residue single-step accessible at both sites (ok_spec), event = y_spec; N = eligible clones.
          B = 2000 germline / 1000 family and broad; seed = RANDOM_SEED + crc32(cell key).  LC broad = IGKV only.
Check.    the same function on OAS C1 reproduces the 'replacement_no_cocarry_rule' rows of spec30/silent_control30_C1.tsv (germline HC pairs, LC 28-32) to 1e-12.
Output.   result/full_depth/spec33/coupling_wu_cao_D1.tsv
"""
import sys, time, zlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
F30 = seqproc._load_module("f30_wc", "30_fair_landscape.py")
sys.modules["f30_wc"] = F30
F31 = seqproc._load_module("f31_wc", "31_focal_evidence.py")
common = F30.common
OUT33 = F30.OUT
BOOT = {"germline": 2000, "family": 1000, "broad": 1000}
POS_PAIRS = {"HC": [("31", "51"), ("31", "55"), ("31", "58"), ("31", "84"), ("51", "55"), ("51", "58"), ("51", "84"), ("55", "58"), ("55", "84"), ("58", "84")], "LC": [("28", "32")]}
SPEC_PAIRS = {"HC": [("31", "55"), ("31", "58"), ("31", "84"), ("55", "58"), ("55", "84"), ("58", "84")], "LC": [("28", "32")]}


def scope_masks(df, chain):
    mem = common.scope_members(df, chain)
    if chain == "LC":
        mem["broad"] = df["v_gene"].map(lambda g: g.startswith("IGKV")).to_numpy(dtype=bool)
    return mem


def mh_cell(xi, xj, elig, key, unit, nunit, B, seed, point_only=False):
    """xi, xj event indicators; elig = clones in N; key = stratum code; unit = bootstrap unit code (donor for Wu, clone for Cao)."""
    ke = key[elig]; xie, xje = xi[elig].astype(float), xj[elig].astype(float); ue = unit[elig]

    def est(w):
        N = np.bincount(ke, weights=w)
        ni = np.bincount(ke, weights=w * xie, minlength=len(N)); nj = np.bincount(ke, weights=w * xje, minlength=len(N)); a = np.bincount(ke, weights=w * xie * xje, minlength=len(N))
        pos = N > 0
        Nn = np.where(pos, N, 1.0)
        R = np.where(pos, a * (N - ni - nj + a) / Nn, 0.0); S = np.where(pos, (ni - a) * (nj - a) / Nn, 0.0); E = np.where(pos, ni * nj / Nn, 0.0)
        return R.sum(), S.sum(), E.sum(), a.sum()
    R, S, E, a = est(np.ones(len(ke)))
    pt = float(np.log((R + 0.5) / (S + 0.5)))
    if point_only:
        return pt, np.nan, np.nan, a, E
    rng = np.random.default_rng(seed)
    v = np.empty(B)
    for b in range(B):
        cnt = np.bincount(rng.integers(0, nunit, nunit), minlength=nunit).astype(float)
        r, s_, _, _ = est(cnt[ue])
        v[b] = np.log((r + 0.5) / (s_ + 0.5))
    return pt, float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)), a, E


def codes(*arrs):
    code = np.zeros(len(arrs[0]), np.int64)
    for p in arrs:
        f, _ = pd.factorize(p)
        code = code * (f.max() + 2) + f
    return pd.factorize(code)[0]


def cell_inputs(A, df, chain, sel, a, b, kind, ds):
    idx = np.flatnonzero(sel)
    L = A["L"][idx].astype(np.int64)
    ma = (A[f"cons_{a}"][idx] != "").astype(int); mb = (A[f"cons_{b}"][idx] != "").astype(int)
    Lbg = np.maximum(L - ma - mb, 0)
    cap = max(int(np.percentile(L, F30.LCAP_PCT)), 1)
    allele = df["v_allele"].to_numpy()[idx]
    donor = A["donor"][idx]
    if kind == "positional":
        el = np.ones(len(idx), bool)
        xi = (A[f"y_pos_{a}"][idx] > 0) & A[f"ok_pos_{a}"][idx]; xj = (A[f"y_pos_{b}"][idx] > 0) & A[f"ok_pos_{b}"][idx]
    else:
        el = A[f"ok_spec_{a}"][idx] & A[f"ok_spec_{b}"][idx]
        xi = (A[f"y_spec_{a}"][idx] > 0) & el; xj = (A[f"y_spec_{b}"][idx] > 0) & el
    if ds == "wu":
        sk = codes(donor, allele); unit = pd.factorize(donor)[0]
    else:
        sk = codes(allele); unit = np.arange(len(idx))
    key = sk * (cap + 1) + np.minimum(Lbg, cap)
    key = pd.factorize(key)[0]
    return xi, xj, el, key, unit, int(unit.max()) + 1, cap, len(idx)


def main():
    t0 = time.time()
    rows = []
    # ---- check on OAS C1 (no co-carriage rule) against the 2g replacement_no_cocarry_rule rows
    sc = pd.read_csv(F30.SP30 / "silent_control30_C1.tsv", sep="\t", float_precision="round_trip")
    sc = sc[(sc["class"] == "replacement_no_cocarry_rule") & (sc.scope == "germline")].set_index("pair").mh_log_or
    worst = 0.0
    for chain in ("HC", "LC"):
        df = F31.load_def(chain, "C1"); A = F31.arrays(df, chain)
        Rr = F30.load_clones(chain, "C1"); assert (df.clone_id.to_numpy() == Rr.df.clone_id.to_numpy()).all(); size_all = Rr.df["size_class"].to_numpy()
        mem = scope_masks(df, chain)
        for a, b in (("51", "55"), ("51", "58"), ("55", "58")) if chain == "HC" else (("28", "32"),):
            xi, xj, el, key, unit, nu, cap, n = cell_inputs(A, df, chain, mem["germline"], a, b, "positional", "oas")
            # oas strata include size class
            idx = np.flatnonzero(mem["germline"])
            sk = codes(A["donor"][idx], df["v_allele"].to_numpy()[idx], size_all[idx])
            Lbg = np.maximum(A["L"][idx].astype(np.int64) - (A[f"cons_{a}"][idx] != "").astype(int) - (A[f"cons_{b}"][idx] != "").astype(int), 0)
            key2 = pd.factorize(sk * (cap + 1) + np.minimum(Lbg, cap))[0]
            pt = mh_cell(xi, xj, el, key2, unit, nu, 0, 0, point_only=True)[0]
            d = abs(pt - sc[f"{chain}{a}-{b}"]); worst = max(worst, d)
        del A, df
    F30.log(f"F4 check OAS C1 vs 2g replacement_no_cocarry_rule: max |diff| {worst:.2e}")
    assert worst < 1e-12, worst
    for ds in ("wu", "cao"):
        for chain in ("HC", "LC"):
            df = F31.E1.load(ds, chain, "primary")
            if df.empty:
                continue
            A = F31.arrays(df, chain) if False else None
            pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
            A = F31.S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
            for kn in common.AMAP[chain]:
                if f"y_spec_{kn}" not in A:
                    pass
            mem = scope_masks(df, chain)
            for scope in ("germline", "family", "broad"):
                sel = mem[scope]
                if sel.sum() < 30:
                    continue
                for kind, pairs in (("positional", POS_PAIRS[chain]), ("specific", SPEC_PAIRS[chain])):
                    for a, b in pairs:
                        xi, xj, el, key, unit, nu, cap, n = cell_inputs(A, df, chain, sel, a, b, kind, ds)
                        seed = cfg.RANDOM_SEED + zlib.crc32(f"{ds}|{chain}|{scope}|{kind}|{a}-{b}|D1".encode()) % 9999
                        pt, lo, hi, dbl, E = mh_cell(xi, xj, el, key, unit, nu, BOOT[scope], seed)
                        rows.append({"dataset": ds, "chain": chain, "scope": scope, "kind": kind, "pair": f"{chain}{a}-{b}", "mh_log_or": pt, "ci_low": lo, "ci_high": hi, "n_boot": BOOT[scope],
                                     "n_clones_scope": n, "n_eligible": int(el.sum()), "n_doubles": float(dbl), "E_indep": float(E), "n_units": nu, "boot_unit": "donor" if ds == "wu" else "clone",
                                     "strata": "donor x allele x L_bg" if ds == "wu" else "allele x L_bg", "L_cap": cap})
                F30.log(f"  F4 {ds} {chain} {scope}: {sum(1 for r in rows if r['dataset'] == ds and r['chain'] == chain and r['scope'] == scope)} cells, {time.time() - t0:.0f}s")
    T = pd.DataFrame(rows)
    T.to_csv(OUT33 / "coupling_wu_cao_D1.tsv.tmp", sep="\t", index=False)
    (OUT33 / "coupling_wu_cao_D1.tsv.tmp").replace(OUT33 / "coupling_wu_cao_D1.tsv")
    F30.log(f"F4 done: {len(T)} rows, {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
