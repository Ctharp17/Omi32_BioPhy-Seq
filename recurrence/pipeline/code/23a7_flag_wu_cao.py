"""
23a7_flag_wu_cao.py -- read filters and masks for Wu and Cao (Cole 2026-11-12, decisions 1+2).

For each ok row of result/full_depth/standardized_{wu,cao}_imgt.tsv:
  win_covered  every numbered germline residue of the allele with window_start <= IMGT int < cutoff is
               present in the antibody's covered_positions (the same full-load-window rule 23b applies to OAS)
  v_indel      proxy for 'any V-region alignment indel' (there is no alignment for Wu/Cao): the antibody's
               count of numbered residues in the window differs from the allele's, OR any CDR1/CDR2 loop
               length differs from the allele's
  indel_H1/H2/L1  loop-length flags (kept: position-specific loop rule on top of the read filter)
  cond_mask_<pos>   CONDITIONAL mask: observed residue equals the germline residue of a confusable partner
                    (and differs from own germline); call normally otherwise
  blank_mask_<pos>  BLANKET mask (sensitivity): assigned allele has any confusable partner differing here
  call_ok_<pos>     primary = keep_primary & ~cond_mask & ~loop-excluded(pos);  keep_primary = win_covered & ~v_indel
  call_ok_blank_<pos>  same with the blanket mask;  call_ok_indelkeep_<pos>  sensitivity keeping indel reads
Outputs: result/full_depth/standardized_{wu,cao}_imgt_flagged.tsv, qc/full_depth/{read_filter_wu_cao,
loop_indel_rates_wu_cao, mask_counts_wu_cao}.tsv, qc/full_depth/retro_3-72_conditional_mask.tsv
Run: germline_reversion env.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
b23 = seqproc._load_module("b23", "23b_oas_full_extract.py")
b23.init_globals()
QCD, OUT, W = cfg.FULL_DEPTH_QC, cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC / "_work_23a"
AMAP = {"HC": {"31": "36", "51": "56", "55": "63", "58": "66", "84": "96"}, "LC": {"28": "29", "32": "38"}}
POS_LOOP = {("HC", "31"): "H1", ("HC", "51"): "H2", ("HC", "55"): "H2", ("HC", "58"): "H2",
            ("HC", "84"): None, ("LC", "28"): "L1", ("LC", "32"): "L1"}
CHAIN_LOOPS = {"HC": ["H1", "H2"], "LC": ["L1"]}
PM = common.partner_residue_map()


def scope_of(chain, gene):
    out = []
    if gene.startswith("IGHV") if chain == "HC" else gene.startswith(("IGKV", "IGLV")):
        out.append("broad")
    if gene.startswith("IGHV3-") if chain == "HC" else gene.startswith("IGKV3-"):
        out.append("family")
    if gene == (cfg.OMI32_HV if chain == "HC" else cfg.OMI32_LV):
        out.append("germline")
    return out


def loop_len_row(row, cols, loop):
    lo, hi = common.LOOPS[loop]
    return sum(1 for c in cols if row.get(c) not in (None, "", "-") and lo <= common.imgt_int(c) <= hi)


def main():
    LL = pd.read_csv(QCD / "allele_loop_lengths.tsv", sep="\t")
    ll = {(r.chain, r.allele): {"H1": r.H1_len, "H2": r.H2_len, "L1": r.L1_len} for r in LL.itertuples()}
    M = pd.read_csv(QCD / "confusable_allele_masks.tsv", sep="\t", dtype=str, keep_default_na=False)
    blanket = {(r.chain, r.allele): set(r.masked_positions_imgt.split(",")) for r in M.itertuples()}
    rate_rows, mask_rows, filt_rows = [], [], []
    for ds in ("wu", "cao"):
        df = pd.read_csv(OUT / f"standardized_{ds}_imgt.tsv", sep="\t", dtype=str, keep_default_na=False)
        df = df[df.status.isin(["ok", "no_allele_fallback"])].copy().reset_index(drop=True)
        idcol = "ID" if ds == "wu" else "id"
        if ds == "wu":
            tabs = {"HC": seqproc.load_kabat_csv(W / "wu_imgt_H.csv")[0], "LC": seqproc.load_kabat_csv(W / "wu_imgt_KL.csv")[0]}
            key = lambda i, c: i + "__" + c
        else:
            tabs = {"HC": seqproc.load_kabat_csv(W / "cao_HC_imgt_H.csv")[0], "LC": seqproc.load_kabat_csv(W / "cao_LC_imgt_KL.csv")[0]}
            key = lambda i, c: i
        cols = {"HC": seqproc.load_kabat_csv(W / "wu_imgt_H.csv")[1], "LC": seqproc.load_kabat_csv(W / "wu_imgt_KL.csv")[1]}
        n = len(df)
        for loop in ("H1", "H2", "L1"):
            df[f"indel_{loop}"] = np.nan
        win_cov = np.zeros(n, bool)
        v_ind = np.zeros(n, bool)
        for idx in range(n):
            r = df.iloc[idx]
            ck, al = r["chain"], r["germline_allele"]
            row = tabs[ck].get(key(r[idcol], ck))
            g = ll.get((ck, al))
            info = b23._G.get((ck, al))
            if row is None or g is None or info is None:
                continue
            lo, hi = b23._WIN.get((ck, al)), cfg.IMGT_POS_CUTOFF[ck]
            exp = {l for l, li in zip(info["labels"], info["labint"]) if li is not None and lo <= li < hi}
            obs = {c for c in cols[ck] if row.get(c) not in (None, "", "-", "X") and lo <= common.imgt_int(c) < hi}
            if ds == "wu" and ck == "HC":
                # Wu VH fragments end at the Cys (IMGT 104); ANARCI-imgt leaves IMGT 103 unnumbered on every
                # such fragment (Cao's full-length reads do not show this). Not missing sequence: drop 103 here only.
                exp = exp - {"103"}
                obs = obs - {"103"}
            win_cov[idx] = exp <= obs
            loop_flag = False
            for loop in CHAIN_LOOPS[ck]:
                f = float(loop_len_row(row, cols[ck], loop) != g[loop])
                df.at[idx, f"indel_{loop}"] = f
                loop_flag |= bool(f)
            v_ind[idx] = loop_flag or (len(obs) != len(exp))
        df["win_covered"], df["v_indel"] = win_cov, v_ind
        df["keep_primary"] = win_cov & ~v_ind
        df["keep_indelkeep"] = win_cov
        for ck in ("HC", "LC"):
            for kn, ip in AMAP[ck].items():
                loop = POS_LOOP[(ck, kn)]
                is_ck = (df["chain"] == ck).to_numpy()
                obs_aa, germ_aa = df[f"obs_aa_{ck}{kn}"], df[f"germ_aa_{ck}{kn}"]
                cm = np.array([bool(is_ck[i]) and obs_aa[i] != "" and obs_aa[i] != germ_aa[i] and
                               obs_aa[i] in PM.get((ck, df["germline_allele"][i], ip), {})
                               for i in range(n)])
                bm = np.array([bool(is_ck[i]) and (ip in blanket.get((ck, df["germline_allele"][i]), set()))
                               for i in range(n)])
                ex = ((df[f"indel_{loop}"] == 1).to_numpy() & is_ck) if loop else np.zeros(n, bool)
                df[f"cond_mask_{ck}{kn}"], df[f"blank_mask_{ck}{kn}"], df[f"loopexcl_{ck}{kn}"] = cm, bm, ex
                base = is_ck & (obs_aa.to_numpy() != "")
                df[f"call_ok_{ck}{kn}"] = base & df["keep_primary"].to_numpy() & ~cm & ~ex
                df[f"call_ok_blank_{ck}{kn}"] = base & df["keep_primary"].to_numpy() & ~bm & ~ex
                df[f"call_ok_indelkeep_{ck}{kn}"] = base & df["keep_indelkeep"].to_numpy() & ~cm
        df.to_csv(OUT / f"standardized_{ds}_imgt_flagged.tsv", sep="\t", index=False)
        df["_scopes"] = [scope_of(c, g) for c, g in zip(df["chain"], df["germline_gene"])]
        for ck in ("HC", "LC"):
            for sc in ("germline", "family", "broad"):
                sub = df[(df.chain == ck) & df._scopes.apply(lambda s: sc in s)]
                filt_rows.append({"dataset": ds, "scope": sc, "chain": ck, "n_rows": len(sub),
                                  "frac_not_window_covered": 1 - sub.win_covered.mean() if len(sub) else np.nan,
                                  "frac_v_indel": sub.v_indel.mean() if len(sub) else np.nan,
                                  "frac_kept_primary": sub.keep_primary.mean() if len(sub) else np.nan})
                for loop in CHAIN_LOOPS[ck]:
                    v = sub[f"indel_{loop}"].dropna()
                    rate_rows.append({"dataset": ds, "scope": sc, "chain": ck, "loop": loop, "n_evaluable": len(v),
                                      "n_indel": int(v.sum()), "rate": float(v.mean()) if len(v) else np.nan})
                for kn, ip in AMAP[ck].items():
                    mask_rows.append({"dataset": ds, "scope": sc, "chain": ck, "kabat_pos": kn, "imgt_pos": ip,
                                      "n_rows": len(sub), "n_keep_primary": int(sub.keep_primary.sum()),
                                      "n_cond_masked": int(sub[f"cond_mask_{ck}{kn}"].sum()),
                                      "n_blanket_masked": int(sub[f"blank_mask_{ck}{kn}"].sum()),
                                      "n_call_ok": int(sub[f"call_ok_{ck}{kn}"].sum()),
                                      "n_call_ok_blanket": int(sub[f"call_ok_blank_{ck}{kn}"].sum())})
    pd.DataFrame(filt_rows).to_csv(QCD / "read_filter_wu_cao.tsv", sep="\t", index=False)
    pd.DataFrame(rate_rows).to_csv(QCD / "loop_indel_rates_wu_cao.tsv", sep="\t", index=False)
    Mk = pd.DataFrame(mask_rows)
    Mk.to_csv(QCD / "mask_counts_wu_cao.tsv", sep="\t", index=False)
    print("read filters (Wu/Cao):"); print(pd.DataFrame(filt_rows).round(4).to_string(index=False))
    print("\nconditional vs blanket mask counts at the 7 positions:"); print(Mk.to_string(index=False))

    # ---- retrospective 3-72 / 3-73 at IMGT 56: conditional mask ----
    rr = pd.read_csv(QCD / "retro_ighv3_72_73_reads.tsv", sep="\t", dtype=str, keep_default_na=False)
    rr = rr[rr.recovered == "True"]
    out = []
    for gene in ("IGHV3-72", "IGHV3-73"):
        for ip, kn in (("56", "51"), ("63", "55"), ("66", "58")):
            s = rr[(rr.gene == gene) & (rr[f"new_{kn}"] == "True")]
            rows = []
            for r in s.itertuples():
                tok = getattr(r, f"new_{kn}_tok")
                obs = tok[-1]
                masked = obs in PM.get(("HC", r.allele, ip), {})
                rows.append((tok, masked))
            t = pd.DataFrame(rows, columns=["token", "masked"])
            for tok, g in t.groupby("token"):
                out.append({"gene": gene, "imgt_pos": ip, "token": tok, "n": len(g), "conditionally_masked": bool(g.masked.iloc[0])})
    O = pd.DataFrame(out).sort_values(["gene", "imgt_pos", "n"], ascending=[True, True, False])
    O.to_csv(QCD / "retro_3-72_conditional_mask.tsv", sep="\t", index=False)
    for gene in ("IGHV3-72", "IGHV3-73"):
        for ip in ("56", "63", "66"):
            s = O[(O.gene == gene) & (O.imgt_pos == ip)]
            print(f"\n{gene} IMGT {ip}: calls {s.n.sum()}, conditionally masked {int(s[s.conditionally_masked].n.sum())}, "
                  f"retained {int(s[~s.conditionally_masked].n.sum())}; top tokens "
                  f"{ {r.token: (r.n, 'masked' if r.conditionally_masked else 'kept') for r in s.head(5).itertuples()} }")


if __name__ == "__main__":
    main()
