"""
23d_error_floor_and_allele_screen.py -- SPEC_23 Part A.

1. ERROR FLOOR. For every tracked event -- the 7 positional (any consensus substitution at the position),
   the 7 specific (substitution to the Omi-32 residue, any germline start), and the double of each of the 11
   intrachain pairs (positional and specific) -- the clone-level rate among clones with consensus
   n_mutations <= 1 (near-unmutated) next to the overall rate, per dataset x scope. Flag an event whose overall
   rate is < 10x its floor. Calls use the PRIMARY rules (conditional mask + allele-screen flags; clones are the
   primary read set). Denominator = clones where the position is callable.
   -> qc/full_depth/error_floor.tsv
2. UNDOCUMENTED-ALLELE SCREEN. Flag (donor, v_allele, imgt_pos, aa) combinations present in >= ALLELE_SCREEN_FRAC
   of that donor's clones of that allele AND in >= ALLELE_SCREEN_LOWSHM_FRAC of that donor's clones of that allele
   with n_mutations <= 2. Judgment calls (not in the spec, in 00_config): at least SCREEN_MIN_CLONES clones of the
   allele in the donor and SCREEN_MIN_LOWSHM_CLONES low-SHM clones, otherwise one carrier in a handful of clones
   would flag. Runs over ALL IMGT positions (the landscape needs them), OAS only (Wu/Cao have no donor depth).
   Flagged combinations are excluded from every downstream count (common.add_clone_calls p_screen).
   -> qc/full_depth/allele_screen_flags.tsv
3. RARE-EVENT TABLE: one row per clone for every specific Omi-32 substitution with < RARE_EVENT_MAX_CLONES clones
   in a scope (per dataset), and for every clone with Tyr at HC 51 (any germline start): donor, study, clone size,
   distinct sequences, max redundancy, evidence tier, allele, germline codon -> observed codon, minimal nt steps,
   the clone's other mutations, screen flags. -> result/full_depth/rare_events.tsv
Run: germline_reversion env.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

common = seqproc._load_module("c23", "23_common.py")
QCD, OUT = cfg.FULL_DEPTH_QC, cfg.FULL_DEPTH_RESULT
AMAP, TARGET, PAIRS = common.AMAP, common.TARGET, common.PAIRS
SPEC_NAMES = {("HC", "31"): "S31N", ("HC", "51"): "I51Y", ("HC", "55"): "S55G", ("HC", "58"): "Y58F",
              ("HC", "84"): "A84V", ("LC", "28"): "V28I", ("LC", "32"): "Y32F"}


def load_clones(include_all_variants=False):
    """{dataset: DataFrame} primary-variant clone tables (+ chain column), OAS HC/LC concatenated."""
    out = {}
    for ds, files in (("oas", ["oas_clones_HC.parquet", "oas_clones_LC.parquet"]),
                      ("wu", ["wu_clones.parquet"]), ("cao", ["cao_clones.parquet"])):
        parts = []
        for f in files:
            t = pq.read_table(OUT / f).to_pandas()
            parts.append(t if include_all_variants else t[t.variant == "primary"])
        out[ds] = pd.concat(parts, ignore_index=True)
    return out


# ------------------------------------------------------------------ screen ----

def allele_screen(oas):
    rows = []
    for chain in ("HC", "LC"):
        d = oas[oas.chain == chain]
        d = d[d.n_mutations >= 0]
        for (donor, allele), g in d.groupby(["donor_id", "v_allele"], sort=False):
            n = len(g)
            if n < cfg.SCREEN_MIN_CLONES:
                continue
            low = g[g.n_mutations <= 2]
            tok = g["consensus_mutations"].str.split(",").explode()
            tok = tok[tok.notna() & (tok != "")]
            if tok.empty:
                continue
            tdf = pd.DataFrame({"tok": tok.to_numpy()}, index=tok.index)
            cnt = tdf.groupby("tok").size()
            cnt_low = (pd.DataFrame({"tok": low["consensus_mutations"].str.split(",").explode().to_numpy()})
                       .query("tok != '' and tok == tok").groupby("tok").size()) if len(low) else pd.Series(dtype=int)
            cand = cnt[cnt >= cfg.ALLELE_SCREEN_FRAC * n]
            for t, c in cand.items():
                cl = int(cnt_low.get(t, 0))
                if len(low) >= cfg.SCREEN_MIN_LOWSHM_CLONES and cl >= cfg.ALLELE_SCREEN_LOWSHM_FRAC * len(low):
                    rows.append({"donor_id": donor, "chain": chain, "allele": allele, "imgt_pos": t[1:-1],
                                 "aa": t[-1], "germline_aa": t[0], "n_clones_allele": n, "n_carriers": int(c),
                                 "frac": c / n, "n_lowshm_clones": len(low), "n_lowshm_carriers": cl,
                                 "frac_lowshm": cl / len(low)})
    return pd.DataFrame(rows)


# ------------------------------------------------------------- error floor ----

def error_floor(clones_by_ds):
    rows = []
    for ds, T in clones_by_ds.items():
        for chain in ("HC", "LC"):
            C = T[T.chain == chain]
            if C.empty:
                continue
            C = common.add_clone_calls(C.copy(), chain, pm=PM, blanket=BLK, screen=SCREEN)
            mem = common.scope_members(C, chain)
            low = (C["n_mutations"] <= 1).to_numpy()
            events = []                                  # (name, kind, callable-mask, event-mask)
            for kn in AMAP[chain]:
                p = f"{chain}{kn}"
                events.append((f"{chain}{kn} any-substitution", "positional", C[f"{p}_callable"].to_numpy(), C[f"{p}_event"].to_numpy()))
                events.append((f"{SPEC_NAMES[(chain, kn)]}", "specific", C[f"{p}_callable"].to_numpy(), C[f"{p}_spec"].to_numpy()))
            for a, b in PAIRS[chain]:
                pa_, pb_ = f"{chain}{a}", f"{chain}{b}"
                both = C[f"{pa_}_callable"].to_numpy() & C[f"{pb_}_callable"].to_numpy()
                events.append((f"{chain}{a}x{b} double", "positional_pair", both, C[f"{pa_}_event"].to_numpy() & C[f"{pb_}_event"].to_numpy()))
                events.append((f"{SPEC_NAMES[(chain, a)]}x{SPEC_NAMES[(chain, b)]} double", "specific_pair", both,
                               C[f"{pa_}_spec"].to_numpy() & C[f"{pb_}_spec"].to_numpy()))
            for sc, m in mem.items():
                for name, kind, ok, ev in events:
                    den_all = m & ok
                    den_low = m & ok & low
                    n_all, n_low = int(den_all.sum()), int(den_low.sum())
                    k_all, k_low = int((ev & den_all).sum()), int((ev & den_low).sum())
                    r_all = k_all / n_all if n_all else np.nan
                    r_low = k_low / n_low if n_low else np.nan
                    ratio = r_all / r_low if (r_low and r_low > 0) else (np.inf if (r_all and r_all > 0) else np.nan)
                    rows.append({"dataset": ds, "chain": chain, "scope": sc, "event": name, "kind": kind,
                                 "n_clones_callable": n_all, "n_events": k_all, "overall_rate": r_all,
                                 "n_lowSHM_clones": n_low, "n_events_lowSHM": k_low, "floor_rate": r_low,
                                 "overall_over_floor": ratio,
                                 "flag_lt_10x_floor": bool(n_low > 0 and r_low > 0 and r_all < 10 * r_low) if k_all > 0 else False})
    F = pd.DataFrame(rows)
    # Wu / Cao are cloned monoclonal antibodies: an error floor estimated from a few dozen near-unmutated clones is
    # not meaningful (Cole 2026-11-12), so their raw flags are re-labelled rather than reported as failures.
    F["flag_status"] = np.where(F.flag_lt_10x_floor & (F.dataset == "oas"), "FLAG",
                                np.where(F.flag_lt_10x_floor, "not applicable (cloned mAbs; tiny near-unmutated denominator)", ""))
    return F


# --------------------------------------------------------------- rare events ----

def steps(g, o):
    return sum(a != b for a, b in zip(g, o)) if g and o and len(g) == len(o) else -1


def rare_events(clones_by_ds, floor_scope_counts):
    rows = []
    for ds, T in clones_by_ds.items():
        for chain in ("HC", "LC"):
            C = T[T.chain == chain]
            if C.empty:
                continue
            C = common.add_clone_calls(C.copy(), chain, pm=PM, blanket=BLK, screen=SCREEN)
            mem = common.scope_members(C, chain)
            for kn in AMAP[chain]:
                p = f"{chain}{kn}"
                spec = C[f"{p}_cons_mut_aa"].to_numpy() == TARGET[(chain, kn)]
                rare_scopes = [sc for sc, m in mem.items() if int((spec & m).sum()) < cfg.RARE_EVENT_MAX_CLONES]
                in_rare = np.zeros(len(C), bool)
                for sc in rare_scopes:
                    in_rare |= mem[sc]
                sel = spec & in_rare
                if (chain, kn) == ("HC", "51"):
                    sel = sel | (C[f"{p}_cons_mut_aa"].to_numpy() == "Y")
                for i in np.where(sel)[0]:
                    r = C.iloc[i]
                    oc = r.get(f"{p}_obs_codon", "") if f"{p}_obs_codon" in C.columns else ""
                    gc = r.get(f"{p}_germ_codon", "") if f"{p}_germ_codon" in C.columns else ""
                    others = [t for t in r["consensus_mutations"].split(",") if t and t[1:-1] != AMAP[chain][kn]]
                    rows.append({"dataset": ds, "substitution": SPEC_NAMES[(chain, kn)], "chain": chain,
                                 "scopes_where_rare": ",".join(rare_scopes), "clone_id": r["clone_id"],
                                 "donor_id": r["donor_id"], "study": r["study"], "n_distinct_seqs": r["n_distinct_seqs"],
                                 "max_redundancy": r["max_redundancy"], "evidence_tier": r[f"{p}_tier"],
                                 "v_allele": r["v_allele"], "germline_aa": r[f"{p}_germ_aa"], "germline_codon": gc,
                                 "observed_codon": oc, "min_nt_steps": steps(gc, oc),
                                 "cond_masked": bool(r[f"{p}_cond_masked"]), "screen_flag": bool(r[f"{p}_screen"]),
                                 "other_mutations": ",".join(others), "n_mutations": r["n_mutations"]})
    return pd.DataFrame(rows)


def main():
    global PM, BLK, SCREEN
    t0 = time.time()
    PM = common.partner_residue_map()
    BLK = common.load_blanket_masks()
    C = load_clones()
    print({k: len(v) for k, v in C.items()}, "primary clones loaded", flush=True)

    # ---- 2. screen first (so every later count excludes flagged combinations) ----
    S = allele_screen(C["oas"])
    S.to_csv(QCD / "allele_screen_flags.tsv", sep="\t", index=False)
    SCREEN = set(zip(S.donor_id, S.allele, S.imgt_pos, S.aa)) if len(S) else set()
    print(f"allele screen: {len(S)} flagged (donor, allele, position, aa) combinations; "
          f"{S.donor_id.nunique() if len(S) else 0} donors; {time.time() - t0:.0f}s")
    if len(S):
        at7 = S[S.apply(lambda r: r.imgt_pos in AMAP[r.chain].values(), axis=1)]
        print(f"flags at the 7 analysis positions: {len(at7)}")
        print(at7.round(3).to_string(index=False) if len(at7) else "  none")
        print("flags by allele (top 12):", S.groupby("allele").size().sort_values(ascending=False).head(12).to_dict())

    # ---- 1. error floor ----
    F = error_floor(C)
    F.to_csv(QCD / "error_floor.tsv", sep="\t", index=False)
    print(f"\nerror floor: {len(F)} rows; OAS events within 10x of their floor: {int((F.flag_status == 'FLAG').sum())}; "
          f"Wu/Cao raw flags marked not applicable: {int(F.flag_status.str.startswith('not applicable').sum())}; {time.time() - t0:.0f}s")
    pd.set_option("display.width", 250)
    show = F[(F.dataset == "oas") & (F.kind.isin(["positional", "specific"]))]
    print(show[["chain", "scope", "event", "n_clones_callable", "n_events", "overall_rate", "n_lowSHM_clones",
                "n_events_lowSHM", "floor_rate", "overall_over_floor", "flag_lt_10x_floor"]].round(5).to_string(index=False))
    fl = F[F.flag_status == "FLAG"]
    print("\nFLAGGED (OAS, overall < 10x floor):")
    print(fl[["dataset", "chain", "scope", "event", "n_events", "overall_rate", "floor_rate", "overall_over_floor"]].round(5).to_string(index=False) if len(fl) else "  none")

    # ---- 3. rare events ----
    R = rare_events(C, None)
    R.to_csv(OUT / "rare_events.tsv", sep="\t", index=False)
    print(f"\nrare-event table: {len(R)} rows")
    if len(R):
        print(R.groupby(["dataset", "substitution"]).agg(n_clones=("clone_id", "size"),
                                                         n_donors=("donor_id", "nunique")).to_string())
        print("\nI51Y / Tyr-at-51 clones by evidence tier x dataset:")
        print(R[R.substitution == "I51Y"].groupby(["dataset", "evidence_tier"]).size().to_string())
    print(f"\n23d wall time {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
