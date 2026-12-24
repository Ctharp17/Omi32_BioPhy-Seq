"""
23s_lc_broad_igkv.py -- LC broad scope = all IGKV (kappa only)  (Cole 2026-11-13).  BioPhy-Seq env.

Decision: the primary broad light-chain scope is ALL IGKV.  Lambda is excluded because CDR-L1 position equivalence across loci is numbering-dependent (23q AHo
sensitivity).  The IGKV+IGLV (IMGT) outputs and the 23q AHo outputs are KEPT unchanged (supplementary table only).  HC and LC germline/family are untouched.

Nothing existing is modified.  The existing 23e1/23e2/23g3/23p/23j/23h3/23l/23m2/23f machinery is re-run with ONLY the scope definition changed:
`seqproc._load_module` is wrapped so every freshly loaded copy of 23_common.py gets scope_pred -> {HC: {}, LC: {'broad': IGKV prefix}}, every loaded 23e1 copy
returns an empty frame for HC (the scripts skip empty frames), and DataFrame.to_csv / to_parquet writes that target result/full_depth/ or qc/full_depth/ are redirected to
result/full_depth/lc_broad_igkv/ and qc/full_depth/lc_broad_igkv/ (same file names, LC-broad rows only).  Scripts whose chain loops cannot be skipped through the loaders
(23m2 positional, 23f) are executed from a source copy with the chain loop restricted to LC (same code otherwise).

Stages (argv): stats | est | landscape | ising | mhpairs | indep | residues | distance | samestart | empirical | depth | epistasis | table
"""
import sys
import time
import warnings
import zlib
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from config_import import cfg
import seqproc

OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SUB, QSUB = OUT / "lc_broad_igkv", QCD / "lc_broad_igkv"
SUB.mkdir(exist_ok=True); QSUB.mkdir(exist_ok=True)

# ----------------------------------------------------------------------------- patches
_orig_load = seqproc._load_module


def _patched_load(name, relpath):
    mod = _orig_load(name, relpath)
    sys.modules[name] = mod          # lets fork-pool workers pickle functions of this module by reference
    if hasattr(mod, "scope_pred") and hasattr(mod, "scope_members"):
        mod.scope_pred = lambda chain: ({} if chain == "HC" else {"broad": (lambda g: g.startswith("IGKV"))})
    if hasattr(mod, "load") and hasattr(mod, "FILES") and hasattr(mod, "CONFIGS"):
        _l = mod.load
        mod.load = lambda ds, chain, variant, _l=_l: pd.DataFrame() if chain == "HC" else _l(ds, chain, variant)
    return mod


seqproc._load_module = _patched_load

_to_csv, _to_parquet = pd.DataFrame.to_csv, pd.DataFrame.to_parquet


def _redirect(p):
    q = Path(str(p))
    if q.parent == OUT:
        return SUB / q.name
    if q.parent == QCD:
        return QSUB / q.name
    return p


def to_csv(self, path_or_buf=None, *a, **k):
    return _to_csv(self, _redirect(path_or_buf) if path_or_buf is not None else None, *a, **k)


def to_parquet(self, path=None, *a, **k):
    return _to_parquet(self, _redirect(path), *a, **k)


pd.DataFrame.to_csv, pd.DataFrame.to_parquet = to_csv, to_parquet


def load_modified(name, relpath, replacements, extra=None):
    """exec a source copy of an existing script with exact-text replacements (each must match) -- same code, restricted loops"""
    p = HERE / relpath
    src = p.read_text()
    for a, b in replacements:
        assert a in src, f"{relpath}: replacement target not found: {a[:60]}"
        src = src.replace(a, b)
    import types
    mod = types.ModuleType(name)
    mod.__file__ = str(p)
    sys.modules[name] = mod
    if extra:
        mod.__dict__.update(extra)
    exec(compile(src, str(p), "exec"), mod.__dict__)
    return mod


def timed(f):
    def w():
        t0 = time.time()
        f()
        print(f"23s {f.__name__} wall {time.time() - t0:.0f}s", flush=True)
    return w


# ----------------------------------------------------------------------------- stages
_E1 = {}


def _run_task(a):
    return _E1["m"].run_task(a)


@timed
def stats():
    E1 = seqproc._load_module("e1s", "23e1_donor_stats.py")
    _E1["m"] = E1
    tasks = [(ds, "LC", c[0], c[1], c[2], c[3]) for ds in ("oas", "wu", "cao") for c in E1.CONFIGS]
    st, ru, sr, ms = [], [], [], []
    with get_context("fork").Pool(4) as pool:
        for k, r in enumerate(pool.imap_unordered(_run_task, tasks), 1):
            if len(r["stats"]):
                st.append(r["stats"])
            for key, lst in (("residue_usage", ru), ("starting_residue", sr), ("multistep", ms)):
                if key in r["extra"] and len(r["extra"][key]):
                    lst.append(r["extra"][key])
            print(f"  {k}/{len(tasks)} {r['args']} {r['secs']:.0f}s rows={len(r['stats'])}", flush=True)
    D = pd.concat(st, ignore_index=True)
    assert set(D.scope) == {"broad"} and set(D.chain) == {"LC"}
    D.to_parquet(SUB / "donor_stats.parquet", index=False)
    for nm, lst in (("residue_usage", ru), ("starting_residue", sr), ("multistep_specific", ms)):
        pd.concat(lst).to_csv(SUB / f"{nm}.tsv", sep="\t", index=False)
    print("donor_stats rows", len(D))


def _run_group(args):
    return _E2["m"].process_group(args)


_E2 = {}


@timed
def est():
    E2 = seqproc._load_module("e2s", "23e2_estimators.py")
    _E2["m"] = E2
    D = pd.read_parquet(SUB / "donor_stats.parquet")
    keys = ["dataset", "chain", "scope", "evidence", "variant", "mask_mode", "config", "kind", "metric"]
    groups = [(key, g["O"].to_numpy(float), g["E"].to_numpy(float), g["n"].to_numpy(float), g["nseq"].to_numpy(float)) for key, g in D.groupby(keys, sort=False)]
    print(len(groups), "groups", flush=True)
    rows = []
    with get_context("fork").Pool(cfg.N_WORKERS) as pool:
        for k, r in enumerate(pool.imap_unordered(_run_group, groups, chunksize=2), 1):
            rows.extend(r)
            if k % 50 == 0 or k == len(groups):
                print(f"  {k}/{len(groups)}", flush=True)
    cols = ["dataset", "scope", "evidence", "variant", "mask_mode", "config", "estimator", "metric", "chain", "pos_or_pair", "kabat_name", "scale", "estimate", "ci_low", "ci_high",
            "ci_method", "n_donors", "n_clones", "n_seqs", "n_events", "n_event_donors", "n_donors_used", "sigma2_donor", "note"]
    pd.DataFrame(rows)[cols].to_csv(OUT / "estimates.tsv", sep="\t", index=False)         # redirected to lc_broad_igkv/
    print("wrote", SUB / "estimates.tsv")


@timed
def landscape():
    G = seqproc._load_module("g3s", "23g3_ising_lbg.py")
    pm, blk, scr = G.common.partner_residue_map(), G.common.load_blanket_masks(), G.common.load_screen_flags()
    rng = np.random.default_rng(cfg.RANDOM_SEED + 11)
    o = pd.DataFrame(G.landscape("LC", pm, scr, rng))
    o.to_csv(OUT / "landscape_mh_omi32_pairs.tsv", sep="\t", index=False)
    print(o[o.focal].round(3).to_string(index=False))


def _cell(task):
    return _G["m"].run_cell(task)


_G = {}


@timed
def ising():
    G = seqproc._load_module("g3i", "23g3_ising_lbg.py")
    _G["m"] = G
    pm, blk, scr = G.common.partner_residue_map(), G.common.load_blanket_masks(), G.common.load_screen_flags()
    G.load_payload(pm, blk, scr)
    tasks = []
    for (ds, chain), (A, mem) in G.PAY.items():
        for scope in mem:
            if mem[scope].sum() < 30:
                continue
            for kind, design in (("positional", "multivariate"), ("specific", "multivariate"), ("specific", "pair")):
                tasks.append((ds, chain, scope, kind, design))
    print(len(tasks), "cells", tasks, flush=True)
    rows, irows = [], []
    with get_context("fork").Pool(min(len(tasks), cfg.N_WORKERS)) as pool:
        for r, ir, task, secs in pool.imap_unordered(_cell, tasks):
            rows += r; irows += ir
            print(f"  cell {task} {secs:.0f}s ({len(r)} rows)", flush=True)
    pd.DataFrame(rows).to_csv(OUT / "coupling_ising.tsv", sep="\t", index=False)
    pd.DataFrame(irows).to_csv(OUT / "interaction_ratio_crosscheck.tsv", sep="\t", index=False)


@timed
def mhpairs():
    P = seqproc._load_module("p_mh", "23p_display_tables.py")
    P.stage_mhpairs()


_P = {}


def _indep(task):
    return _P["m"].indep_task(task)


@timed
def indep():
    P = seqproc._load_module("p_ind", "23p_display_tables.py")
    _P["m"] = P
    pm, blk, scr = P.common.partner_residue_map(), P.common.load_blanket_masks(), P.common.load_screen_flags()
    r = P.L23.build_events("LC", pm, scr)
    P.EV["LC"] = r + (P.common.scope_members(r[0], "LC"),)
    c, s, om = P.indep_task(("LC", "broad"))
    pd.DataFrame(om).to_csv(OUT / "landscape_obs_over_indep_omi32_pairs.tsv", sep="\t", index=False)
    print(pd.DataFrame(om).round(3).to_string(index=False))


@timed
def residues():
    P = seqproc._load_module("p_res", "23p_display_tables.py")
    P.stage_residues()


@timed
def distance():
    """23j for LC broad, from the IGKV-only landscape (same code path as 23j.main, restricted)"""
    from scipy import stats
    J = load_modified("j23s", "23j_distance_matched.py", [("def main():", "def main_unused():")])
    mut = pd.read_csv(OUT / "s5f_imgt_position.tsv", sep="\t", dtype={"imgt_pos": str})
    chain, scope = "LC", "broad"
    g = J.G[(chain, J.REF[chain])]
    ci = g["by_label"]
    m = mut[(mut.germline_allele == J.REF[chain]) & (mut.chain == chain)].set_index("imgt_pos").p_pos_raw_mutability
    mpct = m.rank(pct=True) * 100
    L = pd.read_csv(SUB / f"landscape_mh_{chain}_{scope}.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
    L["chain"], L["scope"] = chain, scope
    L["codon_distance"] = [abs(ci[a] - ci[b]) if a in ci and b in ci else np.nan for a, b in zip(L.pos_i, L.pos_j)]
    L["nt_distance"] = 3 * L.codon_distance
    L["mut_pct_mean"] = [(mpct.get(a, np.nan) + mpct.get(b, np.nan)) / 2 for a, b in zip(L.pos_i, L.pos_j)]
    L = L[L.n_both >= 1]
    L.to_csv(OUT / "landscape_mh_distance.tsv", sep="\t", index=False)
    ok = L.dropna(subset=["codon_distance"])
    rows = []
    for a, b in J.PAIRS[chain]:
        ia, ib = J.AMAP[chain][a], J.AMAP[chain][b]
        r = L[((L.pos_i == ia) & (L.pos_j == ib)) | ((L.pos_i == ib) & (L.pos_j == ia))]
        if r.empty:
            continue
        r = r.iloc[0]
        others = ok[~((ok.pos_i == r.pos_i) & (ok.pos_j == r.pos_j))]
        near = others[(others.codon_distance - r.codon_distance).abs() <= J.DIST_TOL]
        hot = near[(near.mut_pct_mean - r.mut_pct_mean).abs() <= J.MUT_TOL]
        pc = lambda d: float((d.mh_log_or < r.mh_log_or).mean() * 100) if len(d) else np.nan
        rows.append({"chain": chain, "scope": scope, "pair": f"{chain}{a}-{b}", "focal": (chain, a, b) in J.FOCAL, "mh_log_or": r.mh_log_or, "codon_distance": r.codon_distance,
                     "pctile_all_pairs": pc(others), "pctile_distance_matched": pc(near), "n_distance_matched": len(near), "pctile_distance_and_hotspot_matched": pc(hot)})
    pd.DataFrame(rows).to_csv(QCD / "landscape_distance_matched_focal.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).round(2).to_string(index=False))


@timed
def samestart():
    L = seqproc._load_module("l23s", "23l_same_start.py")
    L2 = {}
    # 23l.run_group uses E2 of the module it loaded (process_group is a plain function; the fork pool inherits it)
    L.main()


@timed
def empirical():
    M = load_modified("m23s", "23m2_multihit_v2.py", [("    for chain in (\"HC\", \"LC\"):\n        M.setup(chain)", "    for chain in (\"LC\",):\n        M.setup(chain)"),
                                                       ("            for si, sc in enumerate(SCOPES):\n                ed = M.EDGES", "            for si, sc in [(i_, s_) for i_, s_ in enumerate(SCOPES) if s_ == \"broad\"]:\n                ed = M.EDGES")])
    M.E2G["m"] = M.seqproc._load_module("e2g", "23e2_estimators.py")
    M.analyse_positional()


@timed
def depth():
    D = load_modified("d23s", "23f_depth_analyses.py", [("    for chain in (\"HC\", \"LC\"):\n        cols = [\"variant\"", "    for chain in (\"LC\",):\n        cols = [\"variant\""),
                                                      ("D = pd.read_parquet(OUT / \"donor_stats.parquet\")", "D = pd.read_parquet(OUT / \"lc_broad_igkv\" / \"donor_stats.parquet\")")]).main()


@timed
def epistasis():
    H = seqproc._load_module("h3s", "23h3_coupling_epistasis_J_lbg.py")
    d22b = H.d22b
    T, J = H.pair_table()
    # IMGT check: reproduce the existing 'broad' rows of the supplementary table, then swap the LC pair's primary coupling for the IGKV-only fit
    IS = pd.read_csv(SUB / "coupling_ising.tsv", sep="\t", dtype={"pair": str})
    new = IS[(IS.dataset == "oas") & (IS.chain == "LC") & (IS.scope == "broad") & (IS.kind == "positional") & (IS.design == "multivariate") & (IS.model == "offset") & (IS.pair == "28-32")].J.iloc[0]
    old = pd.read_csv(OUT / "supp_table_coupling_vs_epistasis.tsv", sep="\t")
    MHs = pd.read_csv(SUB / "landscape_mh_omi32_pairs.tsv", sep="\t", dtype={"pos_i": str, "pos_j": str})
    newmh = MHs[(MHs.chain == "LC") & (MHs.scope == "broad") & (MHs.pair == "LC28-32")].mh_log_or.iloc[0]
    METRICS = [("ising_offset_positional", "L_bg offset-Ising J (primary)", new), ("mh_positional", "L_bg-stratified MH log OR", newmh)]
    from scipy import stats
    rows = []
    for variant in ("igkv_iglv_imgt", "igkv"):
        for col, label, newval in METRICS:
            TT = T if variant == "igkv_iglv_imgt" else T.assign(**{col: np.where((T.chain == "LC") & (T.scope == "broad"), newval, T[col])})
            for (scope, wname), g in TT.groupby(["scope", "weighting"]):
                if scope != "broad":
                    continue
                for excl in (False, True):
                    w = g[~g.touches_51] if excl else g
                    for panel in H.PANELS:
                        c = w[col].to_numpy(float)
                        e = w[f"eps_{panel}"].to_numpy(float)
                        chain_arr = w["chain"].to_numpy()
                        valid = ~(np.isnan(c) | np.isnan(e))
                        if valid.sum() < 4:
                            continue
                        r_s, p_s = stats.spearmanr(c[valid], e[valid])
                        rng = np.random.default_rng(cfg.RANDOM_SEED + H.zlib_hash(scope, wname, col, panel, excl))
                        _, perm_p, n = d22b.permutation_test(c, e, chain_arr, cfg.N_PERMUTATIONS, rng)
                        rows.append({"lc_broad_scope": variant, "coupling_metric": label, "scope": scope, "weighting": wname, "phenotype": panel,
                                     "i51y_pairs_excluded": excl, "n_pairs": int(valid.sum()), "r_spearman": r_s, "naive_p_spearman": p_s, "perm_p_position_aware": perm_p})
    R = pd.DataFrame(rows)
    k = ["coupling_metric", "weighting", "phenotype", "i51y_pairs_excluded"]
    chk = R[R.lc_broad_scope == "igkv_iglv_imgt"].merge(old[old.scope == "broad"], on=k, suffixes=("", "_old"))
    print("reproduction of the existing broad rows (both metrics): max |r diff| =", float((chk.r_spearman - chk.r_spearman_old).abs().max()), " max |perm p diff| =", float((chk.perm_p_position_aware - chk.perm_p_position_aware_old).abs().max()), f"({len(chk)} rows)")
    R[R.lc_broad_scope == "igkv"].drop(columns="lc_broad_scope").to_csv(OUT / "supp_table_coupling_vs_epistasis.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220)
    print(R[(R.weighting == "donor_balanced") & (~R.i51y_pairs_excluded)].round(3).to_string(index=False))


@timed
def table():
    """result/full_depth/supp_table_lc_broad_lambda_sensitivity.tsv: (a) IGKV only [primary], (b) IGKV+IGLV IMGT, (c) IGKV+IGLV AHo"""
    rd = lambda p: pd.read_csv(p, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    rows = []

    def est_rows(E, scen, note=""):
        E = E[(E.chain == "LC") & (E.scope == "broad") & (E.config == "main") & (E.evidence == "all") & (E.variant == "primary") &
              E.estimator.isin(["clone_pooled", "donor_balanced", "glmm_marginal"]) & E.metric.isin(["positional", "specific"]) & E.pos_or_pair.isin(["LC28", "LC32", "V28I", "Y32F"])]
        for r in E.itertuples():
            rows.append(dict(scenario=scen, dataset=r.dataset, quantity=f"{'positional' if r.metric == 'positional' else 'specific'} enrichment {r.pos_or_pair}", estimator=r.estimator,
                             estimate=r.estimate, ci_low=r.ci_low, ci_high=r.ci_high, n_clones=r.n_clones, n_donors=r.n_donors, note=note))

    a_E = rd(SUB / "estimates.tsv"); b_E = rd(OUT / "estimates.tsv")
    est_rows(a_E, "a_igkv_only_primary"); est_rows(b_E, "b_igkv_iglv_imgt")
    aho_E = rd(QCD / "aho_sensitivity_estimates.tsv"); aho_E = aho_E[(aho_E.registration == "AHo") & (aho_E.chain == "LC") & (aho_E.scope == "broad")]
    est_rows(aho_E.assign(config="main", evidence="all", variant="primary"), "c_igkv_iglv_aho", "OAS only; 23q re-registration of affected IGLV/IGKV1-13 alleles")
    # Omi-32 residue share among mutated clones (1c v2 definitions)
    def share_rows(R, D, scen):
        R = R[(R.chain == "LC") & (R.scope == "broad")]
        for (ds, kn), g in R.groupby(["dataset", "kabat_name"]):
            kn = str(kn)
            mut = g[g.mutated]
            nd = np.nan
            if D is not None:
                dd = D[(D.chain == "LC") & (D.scope == "broad") & (D.dataset == ds) & (D.kabat_name.astype(str) == kn)]
                nd = int((dd.n_total > 0).sum())
            rows.append(dict(scenario=scen, dataset=ds, quantity=f"Omi-32 residue share of mutated clones LC{kn}", estimator="clone_pooled",
                             estimate=float(mut[mut.is_omi32_residue].n_clones.sum() / max(mut.n_clones.sum(), 1) * 100), ci_low=np.nan, ci_high=np.nan,
                             n_clones=int(g.n_clones.sum()), n_donors=nd, note=f"percent; n_clones = callable clones; n_mutated = {int(mut.n_clones.sum())}"))
    share_rows(rd(SUB / "residue_usage_v2.tsv"), rd(SUB / "residue_usage_v2_donor.tsv"), "a_igkv_only_primary")
    share_rows(rd(OUT / "residue_usage_v2.tsv"), rd(OUT / "residue_usage_v2_donor.tsv"), "b_igkv_iglv_imgt")
    AR = rd(QCD / "aho_sensitivity_residues.tsv"); AR = AR[(AR.chain == "LC") & (AR.scope == "broad") & (AR.registration == "AHo")]
    for r in AR.itertuples():
        rows.append(dict(scenario="c_igkv_iglv_aho", dataset="oas", quantity=f"Omi-32 residue share of mutated clones {r.position}", estimator="clone_pooled",
                         estimate=r.omi32_share_among_mutated_pct, ci_low=np.nan, ci_high=np.nan, n_clones=r.n_callable, n_donors=np.nan,
                         note=f"percent; n_mutated = {r.n_mutated}; donors not tabulated by 23q"))
    # coupling 28-32
    def coup_rows(J, M, scen, note=""):
        J = J[(J.chain == "LC") & (J.scope == "broad") & (J.model == "offset") & (J.pair.astype(str) == "28-32")]
        for r in J.itertuples():
            rows.append(dict(scenario=scen, dataset=r.dataset, quantity=f"{r.kind} {r.design} 28-32 offset-Ising J (log odds)", estimator="offset_ising_L_bg", estimate=r.J, ci_low=r.ci_low, ci_high=r.ci_high,
                             n_clones=r.n_clones, n_donors=r.n_donors, note=f"n_doubles={r.n_doubles:.0f}" + (";" + note if note else "")))
        M = M[(M.chain == "LC") & (M.scope == "broad") & (M.pair.astype(str) == "28-32")]
        for r in M.itertuples():
            rows.append(dict(scenario=scen, dataset=r.dataset, quantity=f"{r.kind} {r.design} 28-32 L_bg-stratified MH log OR", estimator="mh_L_bg", estimate=r.mh_log_or, ci_low=r.ci_low, ci_high=r.ci_high,
                             n_clones=r.n_clones, n_donors=r.n_donors, note=f"n_doubles={r.n_doubles:.0f}" + (";" + note if note else "")))
    coup_rows(rd(SUB / "coupling_ising.tsv"), rd(SUB / "coupling_mh_pairs.tsv"), "a_igkv_only_primary")
    coup_rows(rd(OUT / "coupling_ising.tsv"), rd(OUT / "coupling_mh_pairs.tsv"), "b_igkv_iglv_imgt")
    AC = rd(QCD / "aho_sensitivity_coupling.tsv"); AC = AC[(AC.chain == "LC") & (AC.scope == "broad") & (AC.registration == "AHo") & (AC.pair.astype(str) == "28-32")].iloc[0]
    rows.append(dict(scenario="c_igkv_iglv_aho", dataset="oas", quantity="positional multivariate 28-32 offset-Ising J (log odds)", estimator="offset_ising_L_bg", estimate=AC.J, ci_low=AC.ci_low, ci_high=AC.ci_high,
                     n_clones=AC.n_clones, n_donors=np.nan, note=f"n_doubles={AC.n_doubles_x:.0f}" if "n_doubles_x" in AC.index else f"n_doubles={AC.n_doubles:.0f}"))
    rows.append(dict(scenario="c_igkv_iglv_aho", dataset="oas", quantity="positional pair 28-32 L_bg-stratified MH log OR", estimator="mh_L_bg", estimate=AC.mh_log_or, ci_low=AC.mh_ci_low, ci_high=AC.mh_ci_high,
                     n_clones=AC.n_clones, n_donors=np.nan, note="23q MH (1000 donor bootstraps), same clones as the AHo J"))
    T = pd.DataFrame(rows)
    # CI overlap with the primary (a) for the same dataset / quantity / estimator
    key = ["dataset", "quantity", "estimator"]
    a = T[T.scenario == "a_igkv_only_primary"].set_index(key)
    ov = []
    for r in T.itertuples():
        if r.scenario == "a_igkv_only_primary" or (r.dataset, r.quantity, r.estimator) not in a.index or not np.isfinite(r.ci_low):
            ov.append(np.nan); continue
        q = a.loc[(r.dataset, r.quantity, r.estimator)]
        q = q.iloc[0] if isinstance(q, pd.DataFrame) else q
        ov.append(bool(max(r.ci_low, q.ci_low) <= min(r.ci_high, q.ci_high)) if np.isfinite(q.ci_low) else np.nan)
    T["ci_overlaps_primary_a"] = ov
    order = {"a_igkv_only_primary": 0, "b_igkv_iglv_imgt": 1, "c_igkv_iglv_aho": 2}
    T = T.assign(_o=T.scenario.map(order)).sort_values(["dataset", "quantity", "estimator", "_o"]).drop(columns="_o")
    _to_csv(T, OUT / "supp_table_lc_broad_lambda_sensitivity.tsv", sep="\t", index=False)      # original to_csv: the redirect would send it to lc_broad_igkv/
    pd.set_option("display.width", 250, "display.max_columns", 20, "display.max_rows", 300)
    print(T[(T.dataset == "oas") & (T.estimator.isin(["glmm_marginal", "clone_pooled", "offset_ising_L_bg", "mh_L_bg"]))].round(3).to_string(index=False))


if __name__ == "__main__":
    for st in sys.argv[1:]:
        {"stats": stats, "est": est, "landscape": landscape, "ising": ising, "mhpairs": mhpairs, "indep": indep, "residues": residues, "distance": distance,
         "samestart": samestart, "empirical": empirical, "depth": depth, "epistasis": epistasis, "table": table}[st]()
