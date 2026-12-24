"""
23q_aho_sensitivity.py -- AHo sensitivity (Cole 2026-11-13, item 7).  BioPhy-Seq env.  No re-extraction: per-allele re-registration of the 7 positions.
AHo-equivalent residue of an Omi-32 position = the residue in the allele's AHo-numbered germline row (qc/germline_igv_aho_num.tsv) at the AHo cell the Omi-32
crosswalk assigns (qc/omi32_aho_crosswalk.tsv: HC 33/58/66/69/98, LC 31/40).  The table's column labels are used only as cell keys; every row is VERIFIED against the
germline amino-acid sequence (the ungapped AHo residues must equal the translated allele starting at seqstart_index; alleles that fail are left on IMGT), and the
IMGT label of the AHo-equivalent residue is read from the allele's own IMGT numbering at that residue index (so the IMGT residue at the fixed position and the AHo
equivalent can be compared like for like).  A node whose AHo cell is a gap is excluded for that allele.
Stages (argv): map | est | coupling
 map      all alleles x 7 positions: AHo cell residue, IMGT label of that residue, fixed-IMGT residue, flag.  -> qc/full_depth/aho_imgt_allele_map.tsv, aho_affected_alleles.tsv
 est      OAS positional + specific enrichment (clone_pooled, glmm_marginal, donor-bootstrap CI) for the affected positions x scopes, IMGT vs AHo registration,
          residue usage ('all' / 'mutated' definitions of 1c v2).     -> qc/full_depth/aho_sensitivity_estimates.tsv, aho_sensitivity_residues.tsv
 coupling positional offset-Ising J (L_bg; B = 200 donor-bootstrap refits as 23g3) for the cells containing affected nodes, and pairwise L_bg-stratified MH for the focal
          pairs touching affected positions, IMGT vs AHo.                    -> qc/full_depth/aho_sensitivity_coupling.tsv
"""
import csv
import re
import sys
import time
import warnings
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

G3 = seqproc._load_module("g3q", "23g3_ising_lbg.py")
E2 = seqproc._load_module("e2q", "23e2_estimators.py")
S, E1, common = G3.S, G3.E1, G3.common
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
AMAP, SPEC, TARGET = S.AMAP, S.SPEC_NAMES, S.TARGET
AHO = {"HC": {"31": "33", "51": "58", "55": "66", "58": "69", "84": "98"}, "LC": {"28": "31", "32": "40"}}
FOCAL = set(common.FOCAL_PAIRS)
GERM = common.germline_imgt()


def build_map():
    rows = list(csv.reader(open(cfg.QC / "germline_igv_aho_num.tsv"), delimiter="\t"))
    labels = rows[0][15:]
    out = []
    for r in rows[1:]:
        ch, al = r[0], r[1]
        if (ch, al) not in GERM:
            continue
        info = GERM[(ch, al)]
        aa, lab, bl = info["aa"], info["labels"], info["by_label"]
        cells = r[15:]
        start = int(r[8])
        resid = [(i, c) for i, c in enumerate(cells) if c not in ("", "-")]
        seq = "".join(c for _, c in resid)
        verified = aa[start:start + len(seq)] == seq
        rank = {i: k for k, (i, _) in enumerate(resid)}
        for kn, ap in AHO[ch].items():
            ip = AMAP[ch][kn]
            im_aa = aa[bl[ip]] if ip in bl else None
            j = labels.index(ap)
            c = cells[j]
            if c in ("", "-"):
                out.append({"chain": ch, "allele": al, "kabat": kn, "aho_cell": ap, "aho_aa": None, "imgt_label_of_aho_residue": None, "imgt_fixed": ip,
                            "imgt_fixed_aa": im_aa, "verified_vs_germline_aa": verified, "status": "aho_gap" if verified else "unverified"})
                continue
            ridx = start + rank[j]
            ip_aho = lab[ridx] if ridx < len(lab) else None
            same = (c == im_aa)
            out.append({"chain": ch, "allele": al, "kabat": kn, "aho_cell": ap, "aho_aa": c, "imgt_label_of_aho_residue": ip_aho, "imgt_fixed": ip, "imgt_fixed_aa": im_aa,
                        "verified_vs_germline_aa": bool(verified and aa[ridx] == c), "status": ("same" if same else "differs") if verified else "unverified"})
    return pd.DataFrame(out)


def stage_map():
    M = build_map()
    M.to_csv(QCD / "aho_imgt_allele_map.tsv", sep="\t", index=False)
    aff = M[M.status.isin(["differs", "aho_gap"])]
    aff.to_csv(QCD / "aho_affected_alleles.tsv", sep="\t", index=False)
    print("alleles verified:", M.groupby("chain").apply(lambda g: g.drop_duplicates("allele").verified_vs_germline_aa.mean()).to_dict())
    print(M.groupby(["chain", "kabat", "status"]).size().unstack(fill_value=0))
    for (ch, kn), g in aff.groupby(["chain", "kabat"]):
        print(ch, kn, "genes:", sorted(set(g.allele.str.split("*").str[0])))
    print("unverified alleles:", sorted(set(M[M.status == "unverified"].allele)))


def affected_map():
    M = pd.read_csv(QCD / "aho_imgt_allele_map.tsv", sep="\t", keep_default_na=False, na_values=[""], dtype=str)
    aff = M[M.status.isin(["differs", "aho_gap"])]
    d = {}
    for r in aff.itertuples():
        d.setdefault((r.chain, r.kabat), {})[r.allele] = (r.imgt_label_of_aho_residue if isinstance(r.imgt_label_of_aho_residue, str) else None, r.aho_aa)
    return d


def register(A, df, chain, amap, pm, scr):
    """copy of the clone-array dict with the affected alleles re-registered to their AHo-equivalent IMGT position"""
    share, esub = S.s5f_tables()
    A2 = dict(A)
    al = df["v_allele"].to_numpy(); donors = df["donor_id"].to_numpy(); L = A["L"]
    nre = {}
    for kn, ip0 in AMAP[chain].items():
        m = amap.get((chain, kn), {})
        keys = [f"{w}_{k}_{kn}" for w in ("ok", "y", "t") for k in ("pos", "spec")] + [f"cons_{kn}", f"germ_{kn}", f"E_exact_{kn}", f"sh_{kn}"]
        for k in keys:
            A2[k] = A[k].copy()
        tgt = TARGET[(chain, kn)]
        n_rows = 0
        for allele, (ip, aho_aa) in m.items():
            rows = np.flatnonzero(al == allele)
            if not len(rows):
                continue
            n_rows += len(rows)
            if ip is None:                                  # AHo cell is a gap in this allele: node excluded
                for k in ("ok_pos", "ok_spec", "y_pos", "y_spec"):
                    A2[f"{k}_{kn}"][rows] = 0 if k.startswith("y") else False
                A2[f"cons_{kn}"][rows] = ""
                continue
            info = GERM[(chain, allele)]
            germ = info["aa"][info["by_label"][ip]]
            det = df["consensus_detail"].iloc[rows].fillna("")
            ex = det.str.extract(rf"(?:^|;)[A-Z]{ip}([A-Z]):\d+:\d+:(\w+)")
            cons = ex[0].fillna("").to_numpy(object)
            ok = np.array([not (c != "" and c in pm.get((chain, allele, ip), {})) for c in cons])
            if scr:
                ok &= np.array([(d, allele, ip, c) not in scr for d, c in zip(donors[rows], cons)])
            sh = share.get((allele, chain, ip), np.nan)
            if np.isnan(sh):
                ok[:] = False
            sh = 0.0 if np.isnan(sh) else sh
            E = esub.get((allele, chain, ip, tgt), 0.0)
            Lr = L[rows]
            A2[f"ok_pos_{kn}"][rows] = ok
            A2[f"y_pos_{kn}"][rows] = ((cons != "") & ok).astype(float)
            A2[f"t_pos_{kn}"][rows] = 1 - (1 - sh) ** Lr
            A2[f"ok_spec_{kn}"][rows] = ok & (E > 0)
            A2[f"y_spec_{kn}"][rows] = ((cons == tgt) & ok & (E > 0)).astype(float)
            A2[f"t_spec_{kn}"][rows] = 1 - (1 - E) ** Lr
            A2[f"cons_{kn}"][rows] = cons
            A2[f"germ_{kn}"][rows] = germ
            A2[f"E_exact_{kn}"][rows] = E
            A2[f"sh_{kn}"][rows] = sh
        nre[kn] = n_rows
    return A2, nre


def load_oas(chain):
    pm, blk, scr = common.partner_residue_map(), common.load_blanket_masks(), common.load_screen_flags()
    share, _ = S.s5f_tables()
    df = E1.load("oas", chain, "primary")
    A = S.clone_arrays(df, chain, "all", "conditional", pm, blk, scr)
    al = df["v_allele"].to_numpy()
    for kn, ip in AMAP[chain].items():
        A[f"sh_{kn}"] = np.nan_to_num(np.array([share.get((a, chain, ip), np.nan) for a in al]))
    return df, A, pm, scr


def run_group(args):
    return E2.process_group(args)


def stage_est():
    amap = affected_map()
    groups, meta, res_rows = [], {}, []
    for chain in ("HC", "LC"):
        df, A, pm, scr = load_oas(chain)
        mem = common.scope_members(df, chain)
        A2, nre = register(A, df, chain, amap, pm, scr)
        print(f"  {chain}: re-registered clones per node {nre}", flush=True)
        al = df["v_allele"].to_numpy()
        for kn in AMAP[chain]:
            m = amap.get((chain, kn), {})
            if not m:
                continue
            aff_mask = np.isin(al, list(m))
            for sc, sm in mem.items():
                if not (sm & aff_mask).any():
                    continue
                for reg, AA in (("IMGT", A), ("AHo", A2)):
                    for kind, nm in (("positional", f"{chain}{kn}"), ("specific", SPEC[(chain, kn)])):
                        g = S.donor_sums(AA, sm, kind, [kn])
                        if len(g) == 0:
                            continue
                        key = ("oas", chain, sc, "all", "primary", "conditional", "main", kind, nm)
                        groups.append((key, g["O"].to_numpy(float), g["E"].to_numpy(float), g["n"].to_numpy(float), g["nseq"].to_numpy(float)))
                        meta[key + (reg,)] = (int((sm & aff_mask).sum()), int(sm.sum()))
                        meta.setdefault("order", []).append((key, reg))
                    # residue usage ('all' / 'mutated'), 1c v2 definitions
                    germ, cons, ok = AA[f"germ_{kn}"], AA[f"cons_{kn}"], AA[f"ok_pos_{kn}"]
                    sel = sm & ok & (germ != "")
                    obs = np.where(cons != "", cons, germ)[sel]
                    gm = germ[sel]
                    tgt = TARGET[(chain, kn)]
                    mut = gm != obs
                    res_rows.append({"chain": chain, "position": f"{chain}{kn}", "scope": sc, "registration": reg, "n_callable": int(sel.sum()),
                                     "pct_mutated": 100 * mut.mean(), "n_mutated": int(mut.sum()), "omi32_share_among_mutated_pct": 100 * (mut & (obs == tgt)).sum() / max(mut.sum(), 1),
                                     "omi32_residue_share_all_pct": 100 * (obs == tgt).mean()})
    order = meta.pop("order")
    print(f"{len(groups)} estimator groups", flush=True)
    rows = []
    with get_context("fork").Pool(6) as pool:
        for r, (key, reg) in zip(pool.imap(run_group, groups, chunksize=1), order):
            for x in r:
                x["registration"] = reg
                x["n_clones_affected_alleles"], x["n_clones_scope"] = meta[key + (reg,)]
            rows += r
    T = pd.DataFrame(rows)
    T = T[T.estimator.isin(["clone_pooled", "glmm_marginal"])]
    T.to_csv(QCD / "aho_sensitivity_estimates.tsv", sep="\t", index=False)
    pd.DataFrame(res_rows).to_csv(QCD / "aho_sensitivity_residues.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 20)
    p = T[T.estimator == "glmm_marginal"].pivot_table(index=["chain", "scope", "metric", "pos_or_pair"], columns="registration", values=["estimate", "ci_low", "ci_high"])
    print(p.round(3).to_string())
    print(pd.DataFrame(res_rows).round(1).to_string(index=False))


def coupling_task(task):
    chain, scope = task
    return G3.run_cell(("oas", chain, scope, "positional", "multivariate"))


def stage_coupling():
    amap = affected_map()
    cells = [("HC", "family"), ("HC", "broad"), ("LC", "broad")]
    PAYS = {}
    for chain in ("HC", "LC"):
        df, A, pm, scr = load_oas(chain)
        mem = common.scope_members(df, chain)
        A2, _ = register(A, df, chain, amap, pm, scr)
        PAYS[chain] = (A, A2, mem)
        G3.PAY[("oas", chain)] = (A2, mem)
    rows, mh_rows = [], []
    with get_context("fork").Pool(3) as pool:
        for r, ir, task, secs in pool.imap_unordered(coupling_task, [("HC", "broad"), ("HC", "family"), ("LC", "broad")]):
            for x in r:
                if x["model"] == "offset":
                    x["registration"] = "AHo"
                    rows.append(x)
            print("  AHo J cell", task, f"{secs:.0f}s", flush=True)
    ref = pd.read_csv(OUT / "coupling_ising.tsv", sep="\t", dtype={"pair": str})
    ref = ref[(ref.dataset == "oas") & (ref.kind == "positional") & (ref.design == "multivariate") & (ref.model == "offset")]
    Jr = pd.DataFrame(rows)
    ref = ref.assign(registration="IMGT")
    cols = ["registration", "chain", "scope", "pair", "J", "ci_low", "ci_high", "n_clones", "n_doubles"]
    J = pd.concat([ref[ref.apply(lambda r: (r.chain, r.scope) in cells, axis=1)][cols], Jr[cols]])
    # MH
    for chain, scope in cells:
        A, A2, mem = PAYS[chain]
        for a, b in G3.PAIRS[chain]:
            if (chain, a, b) not in FOCAL:
                continue
            for reg, AA in (("IMGT", A), ("AHo", A2)):
                idx = np.flatnonzero(mem[scope] & AA[f"ok_pos_{a}"] & AA[f"ok_pos_{b}"])
                xi, xj = AA[f"y_pos_{a}"][idx].astype(float), AA[f"y_pos_{b}"][idx].astype(float)
                Msum = (AA[f"cons_{a}"][idx] != "").astype(int) + (AA[f"cons_{b}"][idx] != "").astype(int)
                st = G3.decile_codes(np.maximum(AA["L"][idx] - Msum, 0.0))
                dc, uq = pd.factorize(AA["donor"][idx])
                pt, lo, hi = G3.mh_pair(xi, xj, st, dc, len(uq), 1000, cfg.RANDOM_SEED + 3)
                mh_rows.append({"registration": reg, "chain": chain, "scope": scope, "pair": f"{a}-{b}", "mh_log_or": pt, "mh_ci_low": lo, "mh_ci_high": hi, "n_doubles": float(xi @ xj)})
    MH = pd.DataFrame(mh_rows)
    Jf = J.merge(MH, on=["registration", "chain", "scope", "pair"], how="outer")
    Jf.to_csv(QCD / "aho_sensitivity_coupling.tsv", sep="\t", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 20)
    foc = Jf[Jf.apply(lambda r: (r.chain, *r.pair.split("-")) in FOCAL, axis=1)]
    print(foc.sort_values(["chain", "scope", "pair", "registration"]).round(3).to_string(index=False))


if __name__ == "__main__":
    t0 = time.time()
    {"map": stage_map, "est": stage_est, "coupling": stage_coupling}[sys.argv[1]]()
    print(f"23q {sys.argv[1]} wall {time.time() - t0:.0f}s")
