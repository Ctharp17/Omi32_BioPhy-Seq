"""
23w2_specfix_compare.py -- SPEC_25 item 1: before / after tables and the verification checks (b), (c).  BioPhy-Seq env.  Read-only on the primary tables; writes qc/full_depth/specfix/*.tsv.
'before' = the copies in qc/full_depth/specfix/v2/ (state after SPEC_23 + 23u, i.e. the SPEC_23-final numbers); 'after' = the current tables.
 1. specific_before_after.tsv        : 6 substitutions x 3 scopes, OAS glmm_marginal [donor-bootstrap CI]: specific and normalized specific (germline/family from all_site_specific; broad = specific / positional,
                                        both glmm_marginal estimates, the same construction as 23t) + Wu / Cao clone_pooled (normalized = specific / positional clone_pooled estimate).
 2. pooled_specific_checks.tsv       : (b) pooled specific and pooled positional enrichment per chain x scope (sum O / sum E over all eligible substitutions / positions of the all-site tables) and pooled
                                        NORMALIZED specific under the S5F residue distribution (should be ~1), before and after.
 3. rank_stability.tsv               : (c) Spearman before vs after for specific, normalized specific (glmm, all sites) and the all-site percentiles; every Omi-32 percentile entry that moves > 2 points.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg

OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
SF = QCD / "specfix"
OLD = SF / "v2" / "result" / "full_depth"
SUBS = [("HC", "S31N"), ("HC", "S55G"), ("HC", "Y58F"), ("HC", "A84V"), ("LC", "V28I"), ("LC", "Y32F")]
POS_OF = {"S31N": "HC31", "S55G": "HC55", "Y58F": "HC58", "A84V": "HC84", "V28I": "LC28", "Y32F": "LC32"}


def rd(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)


def est_tab(d, lcdir):
    E = rd(d / "estimates.tsv")
    L = rd(d / "lc_broad_igkv" / "estimates.tsv")
    E = E[~((E.chain == "LC") & (E.scope == "broad"))]
    return pd.concat([E, L], ignore_index=True)


def pick(E, ds, sc, kind, name, estim):
    q = E[(E.dataset == ds) & (E.scope == sc) & (E.metric == kind) & (E.pos_or_pair == name) & (E.config == "main") & (E.evidence == "all") & (E.variant == "primary") & (E.estimator == estim) & (E.scale == "ratio")]
    return (q.iloc[0].estimate, q.iloc[0].ci_low, q.iloc[0].ci_high) if len(q) else (np.nan,) * 3


def table1():
    rows = []
    for tag, d in (("before", OLD), ("after", OUT)):
        E = est_tab(d, d)
        A = rd(d / "all_site_specific.tsv")
        for ds, estim in (("oas", "glmm_marginal"), ("wu", "clone_pooled"), ("cao", "clone_pooled")):
            for ch, s in SUBS:
                for sc in ("germline", "family", "broad"):
                    sp = pick(E, ds, sc, "specific", s, estim)
                    po = pick(E, ds, sc, "positional", POS_OF[s], estim)
                    nm = np.nan
                    if ds == "oas" and sc in ("germline", "family"):
                        a = A[(A.chain == ch) & (A.scope == sc) & (A.omi32_name == s)]
                        nm = float(a.norm_glmm_marginal.iloc[0]) if len(a) else np.nan
                    elif np.isfinite(sp[0]) and np.isfinite(po[0]):
                        nm = sp[0] / po[0]
                    rows.append(dict(state=tag, dataset=ds, estimator=estim, chain=ch, substitution=s, scope=sc, specific=sp[0], specific_ci_low=sp[1], specific_ci_high=sp[2], positional=po[0],
                                     normalized_specific=nm, normalized_source=("all_site_specific norm_glmm_marginal" if (ds == "oas" and sc in ("germline", "family")) else "specific / positional estimate (derived)")))
    T = pd.DataFrame(rows)
    W = T.pivot_table(index=["dataset", "chain", "substitution", "scope"], columns="state", values=["specific", "specific_ci_low", "specific_ci_high", "normalized_specific"], aggfunc="first")
    W.columns = [f"{a}_{b}" for a, b in W.columns]
    W = W.reset_index()
    W["specific_ratio_after_over_before"] = W.specific_after / W.specific_before
    W["normalized_ratio_after_over_before"] = W.normalized_specific_after / W.normalized_specific_before
    W.to_csv(SF / "specific_before_after.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(W[W.dataset == "oas"].round(3).to_string(index=False))
    print(W[W.dataset != "oas"].round(3).to_string(index=False))


def pooled(d):
    P = rd(d / "all_site_positional.tsv")
    S = rd(d / "all_site_specific.tsv")
    out = []
    for (ch, sc), g in S.groupby(["chain", "scope"]):
        k = g[g.kept.astype(bool)]
        p = P[(P.chain == ch) & (P.scope == sc)]
        p = p[p.E_R >= 5.0]
        # normalized specific under the S5F residue distribution: sum over eligible substitutions of (obs/E) is meaningless; the neutral check is the pooled ratio of
        # [sum_d O_d] / [sum_d E_d] over destinations at positions where all destinations are kept, divided by the pooled positional ratio at the same positions
        pos_keys = set(zip(k.imgt_pos.astype(str), k.scope))
        pp = p[[(str(x), sc) in pos_keys for x in p.imgt_pos]]
        out.append(dict(chain=ch, scope=sc, pooled_specific=float(k.obs.sum() / k.E.sum()), n_specific_kept=len(k), pooled_positional=float(p.obs_R.sum() / p.E_R.sum()),
                        pooled_positional_same_positions=float(pp.obs_R.sum() / pp.E_R.sum()) if len(pp) else np.nan,
                        pooled_normalized_specific=float((k.obs.sum() / k.E.sum()) / (pp.obs_R.sum() / pp.E_R.sum())) if len(pp) else np.nan))
    return pd.DataFrame(out)


def table2():
    b, a = pooled(OLD), pooled(OUT)
    M = b.merge(a, on=["chain", "scope"], suffixes=("_before", "_after"))
    M.to_csv(SF / "pooled_specific_checks.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(M.round(3).to_string(index=False))


def table3():
    rows = []
    Sn, So = rd(OUT / "all_site_specific.tsv"), rd(OLD / "all_site_specific.tsv")
    key = ["chain", "scope", "imgt_pos", "dest_aa"]
    for col, ek in (("enr_glmm_marginal", "E"), ("norm_glmm_marginal", "E"), ("enr_clone_pooled", "E")):
        m = Sn.merge(So[key + [col, "E"]], on=key, suffixes=("", "_old"))
        m = m[(m.E >= 5.0) & m[col].notna() & m[col + "_old"].notna()]
        for (ch, sc), g in m.groupby(["chain", "scope"]):
            rows.append(dict(table="all-site specific", column=col, chain=ch, scope=sc, n=len(g), spearman=spearmanr(g[col], g[col + "_old"])[0], median_ratio_new_over_old=float((g[col] / g[col + "_old"]).median())))
    R = pd.DataFrame(rows)
    R.to_csv(SF / "rank_stability.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(R.round(4).to_string(index=False))
    Cn, Co = rd(OUT / "all_site_percentiles.tsv"), rd(OLD / "all_site_percentiles.tsv")
    kk = ["table", "chain", "scope", "metric", "item", "imgt_pos", "dest_aa"]
    pc = ["pctile_overall", "pctile_within_class", "pctile_within_region"] + [c for c in Cn.columns if c.startswith("pctile_within_") and c not in ("pctile_within_class", "pctile_within_region")]
    pc = [c for c in dict.fromkeys(pc) if c in Co.columns]
    m = Cn[Cn.table == "omi32"].merge(Co[Co.table == "omi32"][kk + pc], on=kk, suffixes=("", "_old"))
    out = []
    for c in pc:
        d = (m[c] - m[c + "_old"])
        for r in m[d.abs() > 2.0].itertuples():
            out.append(dict(metric=r.metric, chain=r.chain, scope=r.scope, item=r.item, column=c, before=getattr(r, c + "_old"), after=getattr(r, c), diff=getattr(r, c) - getattr(r, c + "_old")))
    O = pd.DataFrame(out).sort_values(["metric", "chain", "scope", "item", "column"]) if out else pd.DataFrame(columns=["metric"])
    O.to_csv(SF / "omi32_percentile_moves_gt2.tsv", sep="\t", index=False)
    print(f"Omi-32 percentile entries: {len(m)} rows x {len(pc)} percentile columns; entries moving > 2 points: {len(O)}")
    print(O.round(1).to_string(index=False))
    byM = m.assign(**{f"d_{c}": (m[c] - m[c + '_old']).abs() for c in pc}).groupby("metric")[[f"d_{c}" for c in pc]].max()
    print(byM.round(2).to_string())


if __name__ == "__main__":
    for f in sys.argv[1:] or ["1", "2", "3"]:
        print(f"\n===== table {f}")
        {"1": table1, "2": table2, "3": table3}[f]()
