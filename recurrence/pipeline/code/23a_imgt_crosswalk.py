"""
23a_imgt_crosswalk.py -- SPEC_23 Part A, step 1: IMGT numbering foundation.

1. Number Omi-32 VH/VL with ANARCI scheme='imgt' (and 'kabat', for the
   crosswalk) -> qc/full_depth/omi32_kabat_imgt_crosswalk.tsv (all 13
   substitutions; the 7 analysis positions are asserted to resolve).
2. Per-allele Kabat<->IMGT crosswalk for every IGHV/IGKV/IGLV allele in the
   Wu-lab IMGT reference (the same reference the IgBLAST db was built from),
   by running ANARCI scheme='imgt' on the sequences reconstructed from the
   Kabat reference (same method as 18_aho_scope_pilot.py) and joining on the
   shared linear residue index -> qc/full_depth/allele_kabat_imgt_crosswalk.tsv
   CHECK A1: IGHV3 Kabat 31/51/55/58/84 map to one IMGT position each;
   IGKV3 Kabat-28 Val (3-20) and Kabat-29 Val (3-11/15) share one IMGT position.
3. Re-derive Wu and Cao with scheme='imgt' (seqproc.run_anarci_robust /
   run_anarci, unchanged; 02's classify_and_call / compare_positions reused
   unchanged, with IMGT integer cutoffs from 00_config.IMGT_POS_CUTOFF).
   Wu: Wu-lab peptide fasta (the exact ANARCI input Wu used) + the master
   table. Cao: cached IgBLAST-trimmed aa.fasta / airr.tsv from qc/_cao_work
   (identical input to the Kabat run, no IgBLAST re-run).
   -> result/full_depth/standardized_{wu,cao}_imgt.tsv
   CHECK A2 (regression): at the germline tier, calls at HC 31/51/55/58/84 and
   LC 32 must match the existing Kabat calls 100% per antibody; only LC 28 may
   differ, and only in non-IGKV3-20 chains.

Convention: Kabat NAMES label IMGT positions fixed by the Omi-32 reference
(IGHV3-33 / IGKV3-20). The IMGT position is the same for every allele; the
per-allele table records which Kabat label each allele carries there.

Run under the germline_reversion env (ANARCI via seqproc's conda run).
"""
import difflib
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

m01 = seqproc._load_module("m01", "01_derive_omi32_mutations.py")
shm02 = seqproc.shm02
d06 = seqproc._load_module("d06", "06d_coupling.py")

OUT = cfg.FULL_DEPTH_RESULT
QCD = cfg.FULL_DEPTH_QC
WORK = QCD / "_work_23a"
KABAT_NAMES = {"HC": cfg.SPEC23_POSITIONS["HC"], "LC": cfg.SPEC23_POSITIONS["LC"]}
# Non-functional alleles kept on the constant IMGT map by explicit decision (Cole 2026-11-12).
A1_DOCUMENTED_EXCEPTIONS = {"IGHV3-33-2*01"}
CHECKS = []   # (name, passed, detail)


def record(name, passed, detail):
    CHECKS.append((name, passed, detail))
    print(f"CHECK {name}: {'PASS' if passed else 'FAIL'} -- {detail}")


def tok_at(mut_str, label):
    """(germ_aa, dest_aa) of the token at `label`, or None."""
    if not isinstance(mut_str, str) or not mut_str:
        return None
    for t in mut_str.split(","):
        if t[1:-1] == label:
            return (t[0], t[-1])
    return None


# ================================================================ step 1: Omi-32 =

def ordered_residues(row, pos_cols):
    return [(p, row[p]) for p in pos_cols if row.get(p) not in (None, "", "-")]


def region_imgt(pos, chain):
    n = int(re.match(r"\d+", pos).group(0))
    if 27 <= n <= 38:
        return "CDR1"
    if 56 <= n <= 65:
        return "CDR2"
    if 105 <= n <= 117:
        return "CDR3"
    return "framework"


def omi32_crosswalk():
    WORK.mkdir(parents=True, exist_ok=True)
    seqs = {}
    for chain, g_file, s_file in [("HC", "Omi32_germline_HC.rtf", "Omi32_somatic_HC.rtf"),
                                   ("LC", "Omi32_germline_LC.rtf", "Omi32_somatic_LC.rtf")]:
        g = m01.translate(m01.read_rtf_sequence(cfg.OMI_SEQS / g_file))
        s = m01.translate(m01.read_rtf_sequence(cfg.OMI_SEQS / s_file))
        assert len(g) == len(s)
        seqs[f"germ_{chain}"], seqs[f"somatic_{chain}"] = g, s
    fasta = WORK / "omi32.fasta"
    fasta.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))

    numbered = {}
    for scheme in ("kabat", "imgt"):
        out = seqproc.run_anarci(fasta, WORK / f"omi32_{scheme}", scheme=scheme)
        numbered[scheme] = {}
        for ck in ("HC", "LC"):
            tbl, pos_cols = out[ck]
            for sid, row in tbl.items():
                numbered[scheme][sid] = (int(row["seqstart_index"]), ordered_residues(row, pos_cols))

    rows = []
    for chain in ("HC", "LC"):
        idx_label = {}
        for scheme in ("kabat", "imgt"):
            start, res = numbered[scheme][f"germ_{chain}"]
            idx_label[scheme] = {start + i: lab for i, (lab, _) in enumerate(res)}
            idx_label[scheme + "_aa"] = {start + i: aa for i, (_, aa) in enumerate(res)}
        g, s = seqs[f"germ_{chain}"], seqs[f"somatic_{chain}"]
        for i in range(len(g)):
            if g[i] == s[i]:
                continue
            kp = idx_label["kabat"].get(i, "NA")
            ip = idx_label["imgt"].get(i, "NA")
            rows.append({"chain": chain, "seq_pos": i + 1, "kabat_pos": kp, "imgt_pos": ip,
                         "germline_aa": g[i], "omi32_aa": s[i],
                         "region": m01.classify_region(None if kp == "NA" else kp, chain),
                         "imgt_region": "NA" if ip == "NA" else region_imgt(ip, chain)})
    df = pd.DataFrame(rows)
    df.to_csv(QCD / "omi32_kabat_imgt_crosswalk.tsv", sep="\t", index=False)
    print(df.to_string(index=False))
    ok = True
    for chain, kp, g_aa, m_aa in cfg.SPEC23_SUBS:
        hit = df[(df.chain == chain) & (df.kabat_pos == kp)]
        if len(hit) != 1 or hit.iloc[0].germline_aa != g_aa or hit.iloc[0].omi32_aa != m_aa \
                or hit.iloc[0].imgt_pos == "NA":
            ok = False
            print(f"  UNRESOLVED: {chain} {g_aa}{kp}{m_aa}")
    record("A0 (7 analysis positions resolve in IMGT)", ok and len(df) == 13,
           f"{len(df)} substitutions total; 7 positions asserted")
    ref_imgt = {c: {r.kabat_pos: r.imgt_pos for r in df[df.chain == c].itertuples()} for c in ("HC", "LC")}
    amap = {c: {k: ref_imgt[c][k] for k in KABAT_NAMES[c]} for c in ("HC", "LC")}
    print("analysis-position Kabat->IMGT (Omi-32 reference):", amap)
    return df, amap


# ============================================================ step 2: allele map =

def build_allele_crosswalk(amap):
    ref = seqproc.load_germline_refs()
    fasta = WORK / "germline_alleles.fasta"
    with open(fasta, "w") as fh:
        for ck, pre in (("HC", "H"), ("LC", "L")):
            for aid, row in ref[ck].items():
                seq = "".join(row[p] for p in ref[f"{ck}_pos_cols"] if row.get(p) not in (None, "", "-"))
                if seq:
                    fh.write(f">{pre}__{aid}\n{seq}\n")
    res = seqproc.run_anarci(fasta, WORK / "germline_imgt", scheme="imgt")
    res_k = seqproc.run_anarci(fasta, WORK / "germline_kabat_rerun", scheme="kabat")
    kabat_rerun = {}
    for ck, pre in (("HC", "H"), ("LC", "L")):
        tbl, cols = res_k[ck]
        kabat_rerun[ck] = ({k.split("__", 1)[1]: v for k, v in tbl.items() if k.startswith(pre + "__")}, cols)
    imgt_tbls, imgt_cols = {}, {}
    for ck, pre in (("HC", "H"), ("LC", "L")):
        tbl, cols = res[ck]
        imgt_tbls[ck] = {k.split("__", 1)[1]: v for k, v in tbl.items() if k.startswith(pre + "__")}
        imgt_cols[ck] = cols
        print(f"  IMGT germline numbering: {ck} {len(imgt_tbls[ck])}/{len(ref[ck])} alleles numbered")

    rows, n_mismatch, trimmed = [], 0, []
    for ck in ("HC", "LC"):
        for allele, krow in ref[ck].items():
            if allele not in imgt_tbls[ck]:
                continue
            # Join by aligning the two residue STRINGS (difflib), not by list order or
            # seqstart_index: the two ANARCI runs number slightly different residue sets
            # on some alleles (pseudogenes with stop codons; e.g. IGLV3-31, IGHV3-63), so
            # positional zip misaligns. Only matched residues enter the crosswalk.
            k_res = ordered_residues(krow, ref[f"{ck}_pos_cols"])
            i_res = ordered_residues(imgt_tbls[ck][allele], imgt_cols[ck])
            ks = "".join(x for _, x in k_res)
            is_ = "".join(x for _, x in i_res)
            sm = difflib.SequenceMatcher(None, ks, is_, autojunk=False)
            n_matched = 0
            for blk in sm.get_matching_blocks():
                for o in range(blk.size):
                    (kp, kaa), (ip, _) = k_res[blk.a + o], i_res[blk.b + o]
                    rows.append({"chain": ck, "allele": allele, "kabat_pos": kp, "imgt_pos": ip, "aa": kaa})
                    n_matched += 1
            n_unmatched = max(len(ks), len(is_)) - n_matched
            if n_unmatched:
                trimmed.append((ck, allele, n_unmatched))
    cw = pd.DataFrame(rows)
    cw.to_csv(QCD / "allele_kabat_imgt_crosswalk.tsv", sep="\t", index=False)
    print(f"  wrote allele crosswalk ({len(cw)} rows, {cw.groupby(['chain','allele']).ngroups} alleles)")
    pd.DataFrame(trimmed, columns=["chain", "allele", "n_residues_unmatched"]).to_csv(
        QCD / "allele_numbering_trim_differences.tsv", sep="\t", index=False)
    print(f"  {len(trimmed)} alleles number a different residue set in the two schemes "
          f"({sum(t[2] for t in trimmed)} residues, mostly pseudogenes/ORFs; see "
          f"allele_numbering_trim_differences.tsv)")
    return ref, imgt_tbls, imgt_cols, cw, kabat_rerun


def check_a1(cw, amap):
    # --- HC: IGHV3 alleles ---
    hc = cw[(cw.chain == "HC") & cw.allele.str.startswith("IGHV3-")]
    n_alleles = hc.allele.nunique()
    ok_hc = True
    for kp in KABAT_NAMES["HC"]:
        sub = hc[hc.kabat_pos == kp]
        imgt_set = sorted(sub.imgt_pos.unique(), key=lambda x: int(re.match(r"\d+", x).group(0)))
        absent = n_alleles - sub.allele.nunique()
        print(f"  IGHV3 Kabat {kp}: IMGT {imgt_set} over {sub.allele.nunique()}/{n_alleles} alleles "
              f"(absent in {absent})")
        if len(imgt_set) != 1 or imgt_set[0] != amap["HC"][kp]:
            ok_hc = False
    dev = []
    for kp in KABAT_NAMES["HC"]:
        sub = hc[(hc.kabat_pos == kp) & (hc.imgt_pos != amap["HC"][kp])]
        dev += [{"allele": r.allele, "kabat_pos": kp, "imgt_pos": r.imgt_pos,
                 "expected_imgt_pos": amap["HC"][kp], "aa": r.aa} for r in sub.itertuples()]
    pd.DataFrame(dev).to_csv(QCD / "A1_nonconstant_IGHV3_alleles.tsv", sep="\t", index=False)
    if dev:
        print("  non-constant IGHV3 alleles:\n" + pd.DataFrame(dev).to_string(index=False))
    print(f"INFO A1-HC label-map constancy (superseded by the homology check, see check_a1_homology): "
          f"{'constant' if ok_hc else 'NOT constant (Kabat-label defects, see kabat_numbering_defects.tsv)'}")

    # --- LC: IGKV3 ---
    lc = cw[(cw.chain == "LC") & cw.allele.str.startswith("IGKV3-")]
    p28 = lc[lc.kabat_pos == "28"].set_index("allele")
    p29 = lc[lc.kabat_pos == "29"].set_index("allele")
    print("  IGKV3 per-allele IMGT position of Kabat 28 (and the Kabat-29 residue):")
    tab = []
    for allele in sorted(lc.allele.unique()):
        r28 = p28.loc[allele] if allele in p28.index else None
        r29 = p29.loc[allele] if allele in p29.index else None
        tab.append({"allele": allele,
                    "kabat28_imgt": None if r28 is None else r28.imgt_pos,
                    "kabat28_aa": None if r28 is None else r28.aa,
                    "kabat29_imgt": None if r29 is None else r29.imgt_pos,
                    "kabat29_aa": None if r29 is None else r29.aa})
    tab = pd.DataFrame(tab)
    tab.to_csv(QCD / "igkv3_kabat28_imgt_by_allele.tsv", sep="\t", index=False)
    print(tab.to_string(index=False))
    v20 = tab[tab.allele.str.startswith("IGKV3-20")]
    v1115 = tab[tab.allele.str.match(r"IGKV3-(11|15)\*")]
    imgt_v20 = set(v20[v20.kabat28_aa == "V"].kabat28_imgt)
    imgt_v1115 = set(v1115[v1115.kabat29_aa == "V"].kabat29_imgt)
    print(f"  IGKV3-20 Val@Kabat28 -> IMGT {imgt_v20}; IGKV3-11/15 Val@Kabat29 -> IMGT {imgt_v1115}")
    ok_v = len(imgt_v20) == 1 and imgt_v20 == imgt_v1115 and imgt_v20 == {amap["LC"]["28"]}
    record("A1-LC28 (conserved Val shares one IMGT position)", ok_v,
           f"3-20 Kabat28 Val IMGT {sorted(imgt_v20)}; 3-11/15 Kabat29 Val IMGT {sorted(imgt_v1115)}")
    # Kabat 32 across IGKV3
    s32 = lc[lc.kabat_pos == "32"]
    set32 = sorted(s32.imgt_pos.unique())
    ok32 = set32 == [amap["LC"]["32"]]
    record("A1-LC32 (IGKV3 Kabat 32 -> one IMGT position)", ok32,
           f"IMGT {set32} over {s32.allele.nunique()}/{lc.allele.nunique()} alleles")
    return ok_v and ok32


def write_allele_analysis_positions(cw, amap):
    rows = []
    for (ck, allele), g in cw.groupby(["chain", "allele"]):
        by_imgt = g.set_index("imgt_pos")
        for kp in KABAT_NAMES[ck]:
            ip = amap[ck][kp]
            if ip in by_imgt.index:
                r = by_imgt.loc[ip]
                rows.append({"chain": ck, "allele": allele, "kabat_name": kp, "imgt_pos": ip,
                             "allele_own_kabat_label": r.kabat_pos, "germline_aa": r.aa})
            else:
                rows.append({"chain": ck, "allele": allele, "kabat_name": kp, "imgt_pos": ip,
                             "allele_own_kabat_label": "", "germline_aa": ""})
    out = pd.DataFrame(rows)
    out.to_csv(QCD / "allele_analysis_positions.tsv", sep="\t", index=False)
    return out


# ===================================================== Kabat defect scan + A1 v2 =

def kabat_defects_of(labels, cutoff):
    """labels: ordered non-gap Kabat labels. Insertion labels (with a letter) are
    ignored; among core integer labels below `cutoff` (the analysis window,
    cfg.POS_CUTOFF: HC 92 / LC 87), any skipped integer or any decrease is a
    defect (a valid Kabat numbering has neither). Jumps at/after the cutoff are
    returned separately as tail_jump (germline V fragments end mid-CDR3, and
    ANARCI parks the trailing residues at 96+, so every IGKV shows one: not a
    defect, just recorded)."""
    core = [int(re.match(r"\d+", l).group(0)) for l in labels if re.fullmatch(r"\d+", l)]
    skipped, decreasing, tail = [], [], []
    for a, b in zip(core, core[1:]):
        if a >= cutoff:
            if b != a + 1:
                tail.append(f"{a}->{b}")
        elif b < a:
            decreasing.append(f"{a}->{b}")
        elif b > a + 1:
            skipped += [str(x) for x in range(a + 1, min(b, cutoff + 1)) if x < cutoff]
            if b > cutoff and a + 1 < cutoff:
                pass
    return skipped, decreasing, tail


def kabat_defect_scan(ref, kabat_rerun):
    rows = []
    for ck in ("HC", "LC"):
        for source, tbls, cols in (("wu_ref_csv", ref[ck], ref[f"{ck}_pos_cols"]),
                                   ("anarci_rerun", kabat_rerun[ck][0], kabat_rerun[ck][1])):
            for allele, row in tbls.items():
                labels = [p for p in cols if row.get(p) not in (None, "", "-")]
                sk, dec, tail = kabat_defects_of(labels, cfg.POS_CUTOFF[ck])
                if sk or dec:
                    rows.append({"chain": ck, "allele": allele, "source": source,
                                 "skipped_core_labels": ",".join(sk), "decreasing": ",".join(dec),
                                 "tail_jumps_not_flagged": ",".join(tail),
                                 "last_label": labels[-1] if labels else ""})
    df = pd.DataFrame(rows)
    if len(df):
        src = df.groupby(["chain", "allele"])["source"].apply(lambda x: "both" if len(set(x)) == 2 else x.iloc[0])
        df["defect_in"] = [src[(c, a)] for c, a in zip(df.chain, df.allele)]
    else:
        df = pd.DataFrame(columns=["chain", "allele", "source", "skipped_core_labels", "decreasing",
                                   "tail_jumps_not_flagged", "last_label", "defect_in"])
    df.to_csv(QCD / "kabat_numbering_defects.tsv", sep="\t", index=False)
    print(f"  Kabat-defect scan: {df[['chain','allele']].drop_duplicates().shape[0]} defective alleles "
          f"({df.groupby('source').allele.nunique().to_dict() if len(df) else {}})")
    if len(df):
        d = df.drop_duplicates(["chain", "allele"])
        print("  by chain/defect_in:", d.groupby(["chain", "defect_in"]).size().to_dict())
        fam = d[d.allele.str.startswith(("IGHV3-", "IGKV3-"))]
        print("  defective IGHV3-/IGKV3- alleles:")
        print(fam[["chain", "allele", "defect_in", "skipped_core_labels", "decreasing"]].to_string(index=False))
    return df


def check_a1_homology(imgt_tbls, ref, amap, defects):
    """A1 v2: residue homology under the CONSTANT IMGT map. For each IGHV3 /
    IGKV3 allele, the germline aa at the constant IMGT positions must equal the
    residue at its own Kabat-named position, for every allele whose Kabat
    numbering is not defective. (LC 28: homology = Val at IMGT 29; the
    Kabat-28 label is unstable by construction, see module docstring.)"""
    bad = set(defects["allele"]) if len(defects) else set()
    bad_src = dict(zip(defects.drop_duplicates("allele")["allele"], defects.drop_duplicates("allele")["defect_in"])) if len(defects) else {}
    out, n_fail_nondef = [], 0
    for ck, fam in (("HC", "IGHV3-"), ("LC", "IGKV3-")):
        for allele in sorted(a for a in imgt_tbls[ck] if a.startswith(fam)):
            for kp in KABAT_NAMES[ck]:
                ip = amap[ck][kp]
                im = imgt_tbls[ck][allele].get(ip, "-")
                own = ref[ck][allele].get(kp, "-") if allele in ref[ck] else "-"
                if ck == "LC" and kp == "28":
                    agree = (im == "V")        # homology criterion for the unstable label
                else:
                    agree = (im == own)
                out.append({"chain": ck, "allele": allele, "kabat_name": kp, "imgt_pos": ip,
                            "imgt_aa": im, "own_kabat_named_aa": own, "agree": agree,
                            "kabat_defective": allele in bad, "defect_in": bad_src.get(allele, "")})
    df = pd.DataFrame(out)
    df.to_csv(QCD / "A1_homology_by_allele.tsv", sep="\t", index=False)
    nd = df[~df.kabat_defective]
    fails_all = nd[~nd.agree]
    fails = fails_all[~fails_all.allele.isin(A1_DOCUMENTED_EXCEPTIONS)]
    print("\n  A1 homology: residue at the constant IMGT positions, grouped (non-defective alleles):")
    for ck in ("HC", "LC"):
        sub = nd[nd.chain == ck]
        for kp in KABAT_NAMES[ck]:
            s2 = sub[sub.kabat_name == kp]
            print(f"    {ck} {kp} (IMGT {amap[ck][kp]}): imgt_aa {s2.imgt_aa.value_counts().to_dict()}  "
                  f"disagree-with-own-Kabat {int((~s2.agree).sum())}/{len(s2)}")
    d = df[df.kabat_defective]
    print("\n  Kabat-DEFECTIVE alleles (excluded from the PASS criterion) -- IMGT residues vs own Kabat-named residues:")
    if len(d):
        w = d.pivot_table(index=["chain", "allele", "defect_in"], columns="kabat_name", values="imgt_aa", aggfunc="first")
        w2 = d.pivot_table(index=["chain", "allele", "defect_in"], columns="kabat_name", values="own_kabat_named_aa", aggfunc="first")
        w.columns = [f"imgt_{c}" for c in w.columns]
        w2.columns = [f"kabatown_{c}" for c in w2.columns]
        print(w.join(w2).to_string())
    if len(fails):
        print("\n  NON-defective alleles that DISAGREE:")
        print(fails.to_string(index=False))
    exc = fails_all[fails_all.allele.isin(A1_DOCUMENTED_EXCEPTIONS)]
    if len(exc):
        print(f"\n  DOCUMENTED EXCEPTION (Cole 2026-11-12: keep on the constant map; 23d allele screen covers it):")
        print(exc.to_string(index=False))
    record("A1 (homology under constant IMGT map: HC 36/56/63/66/96, LC 29/38; non-defective-Kabat alleles agree with own Kabat-named residue)",
           len(fails) == 0,
           f"{nd.allele.nunique()} non-defective alleles checked, {fails.allele.nunique()} disagree; "
           f"{d.allele.nunique()} Kabat-defective alleles listed separately; "
           f"{exc.allele.nunique()} documented exception(s): {sorted(exc.allele.unique())} "
           f"(pseudogene with stop codons + 1-aa indel in the CDR-H2 region)")
    return len(fails) == 0


# ======================================================== step 3: Wu + Cao in IMGT =

def imgt_ref(imgt_tbls, imgt_cols):
    return {"HC": imgt_tbls["HC"], "LC": imgt_tbls["LC"],
            "HC_pos_cols": imgt_cols["HC"], "LC_pos_cols": imgt_cols["LC"]}


def add_analysis_columns(df, imgt_tbls, ab_tbls, id_key_fn, amap):
    """germ/obs aa at the 7 IMGT analysis positions + has_<kabat> flags."""
    cols = {}
    for ck in ("HC", "LC"):
        for kp in KABAT_NAMES[ck]:
            cols[f"germ_aa_{ck}{kp}"] = []
            cols[f"obs_aa_{ck}{kp}"] = []
    for r in df.itertuples():
        for ck in ("HC", "LC"):
            for kp in KABAT_NAMES[ck]:
                g = o = ""
                if r.chain == ck and r.status in ("ok", "no_allele_fallback"):
                    ip = amap[ck][kp]
                    g = imgt_tbls[ck].get(r.germline_allele, {}).get(ip, "")
                    o = ab_tbls[ck].get(id_key_fn(r), {}).get(ip, "")
                    g = "" if g == "-" else g
                    o = "" if o in ("-", "X") else o
                cols[f"germ_aa_{ck}{kp}"].append(g)
                cols[f"obs_aa_{ck}{kp}"].append(o)
    for k, v in cols.items():
        df[k] = v
    for ck in ("HC", "LC"):
        for kp in KABAT_NAMES[ck]:
            ip = amap[ck][kp]
            df[f"has_{ck}{kp}"] = [
                (int(tok_at(m, ip) is not None) if (c == ck and s in ("ok", "no_allele_fallback")) else np.nan)
                for m, c, s in zip(df["mutations"], df["chain"], df["status"])]
    return df


def derive_wu(ref_imgt, imgt_tbls, amap):
    recs = seqproc.read_fasta(cfg.WULAB / "Fasta" / "SARS-CoV-2-Ab.pep")
    print(f"  Wu: {len(recs)} peptide records -> ANARCI imgt")
    t0 = time.time()
    dropped = []
    out = seqproc.run_anarci_robust(recs, WORK / "wu_imgt", dropped, scheme="imgt")
    print(f"  Wu ANARCI imgt: {time.time() - t0:.0f}s, dropped {len(dropped)}")
    ab = {"HC": out["HC"][0], "LC": out["LC"][0]}

    master = pd.read_excel(cfg.AB_TABLE)
    master["Patient ID"] = master["Patient ID"].astype(str)
    master["Name"] = master["Name"].astype(str)
    master["ID"] = master["Patient ID"] + "|" + master["Name"]
    rows = []
    for _, row in master.iterrows():
        ID, donor = row["ID"], row["Patient ID"]
        origin = row["Origin"] if pd.notna(row["Origin"]) else ""
        nat, reason, healthy = shm02.natural_somatic_status(origin, donor)
        for ck, gcol, scol in (("HC", "Heavy V Gene", "VH"), ("LC", "Light V Gene", "VL")):
            raw = row[gcol] if pd.notna(row[gcol]) else ""
            res = shm02.classify_and_call(raw, pd.notna(row[scol]), ID + "__" + ck, ab[ck],
                                          ref_imgt[ck], ref_imgt[f"{ck}_pos_cols"], cfg.IMGT_POS_CUTOFF[ck])
            rows.append({"ID": ID, "donor": donor, "is_pooled": donor in cfg.POOLED_DONOR_IDS,
                         "is_natural_somatic": nat, "exclusion_reason": reason,
                         "is_healthy_donor_control": healthy, "chain": ck,
                         "epitope": row["Protein + Epitope"] if pd.notna(row["Protein + Epitope"]) else "",
                         "source": row["Sources"] if pd.notna(row["Sources"]) else "", **res})
    df = pd.DataFrame(rows)
    cl = pd.read_csv(cfg.WULAB / "result" / "CDRH3_cluster.tsv", sep="\t", dtype=str)
    df["clonotype"] = df["ID"].map(dict(zip(cl["ID"], cl["cluster"])))
    df["scheme"] = "imgt"
    df = add_analysis_columns(df, imgt_tbls, ab, lambda r: r.ID + "__" + r.chain, amap)
    df.to_csv(OUT / "standardized_wu_imgt.tsv", sep="\t", index=False)
    print(f"  wrote standardized_wu_imgt.tsv ({len(df)} rows); status counts:\n"
          f"{df.groupby(['chain','status']).size().to_string()}")
    return df


def derive_cao(ref_imgt, imgt_tbls, amap):
    ab, airr_by_chain, recs_all = {}, {}, {}
    for ck in ("HC", "LC"):
        wd = cfg.QC / "_cao_work" / "main" / f"{ck}_work"
        recs = seqproc.read_fasta(wd / "aa.fasta")
        airr_by_chain[ck] = pd.read_csv(wd / "airr.tsv", sep="\t", dtype=str)
        dropped = []
        out = seqproc.run_anarci_robust(recs, WORK / f"cao_{ck}_imgt", dropped, scheme="imgt")
        ab[ck] = out[ck][0]
        print(f"  Cao {ck}: {len(recs)} aa records, {len(ab[ck])} numbered (dropped {len(dropped)})")
    rows = []
    for ck in ("HC", "LC"):
        airr = airr_by_chain[ck]
        ids = list(airr["sequence_id"])
        raw = dict(zip(airr["sequence_id"], airr["v_call"].fillna("")))
        for ab_id in ids:
            res = shm02.classify_and_call(raw.get(ab_id, "") or "", ab_id in ab[ck], ab_id, ab[ck],
                                          ref_imgt[ck], ref_imgt[f"{ck}_pos_cols"], cfg.IMGT_POS_CUTOFF[ck])
            rows.append({"id": ab_id, "chain": ck, **res})
    df = pd.DataFrame(rows)
    # cdr3 / v / j from IgBLAST AIRR (cached), same as cao_adapter
    meta = {}
    for ck in ("HC", "LC"):
        a = airr_by_chain[ck]
        for sid, v, j, c3 in zip(a["sequence_id"], a["v_call"], a["j_call"], a["cdr3_aa"]):
            f = lambda x: x if isinstance(x, str) else ""
            meta[(sid, ck)] = (f(c3), f(v).split(",")[0].split("*")[0], f(j).split(",")[0].split("*")[0])
    keys = list(zip(df["id"], df["chain"]))
    df["cdr3_aa"] = [meta[k][0] for k in keys]
    df["v_gene_raw"] = [meta[k][1] for k in keys]
    df["j_gene_raw"] = [meta[k][2] for k in keys]
    ok = df[df["status"].isin(["ok", "no_allele_fallback"])].reset_index(drop=True)
    ok["clonotype"] = d06._compute_clonotype_no_donor(ok)
    ok["scheme"] = "imgt"
    ok = add_analysis_columns(ok, imgt_tbls, ab, lambda r: r.id, amap)
    ok.to_csv(OUT / "standardized_cao_imgt.tsv", sep="\t", index=False)
    print(f"  wrote standardized_cao_imgt.tsv ({len(ok)} ok rows of {len(df)}); status counts:\n"
          f"{df.groupby(['chain','status']).size().to_string()}")
    return ok


def check_a2(wu_new, cao_new, amap):
    wu_old = pd.read_csv(cfg.RESULT / "shm_calls_full.tsv", sep="\t", dtype=str, keep_default_na=False)
    cao_old = pd.read_csv(cfg.RESULT / "standardized_cao_main_full.tsv", sep="\t", dtype=str, keep_default_na=False)
    pairs = [("wu", wu_old.rename(columns={"ID": "id"}), wu_new.rename(columns={"ID": "id"})),
             ("cao", cao_old, cao_new.astype({"mutations": str}))]
    germ = {"HC": cfg.OMI32_HV, "LC": cfg.OMI32_LV}
    diff_rows, summary = [], []
    germline_bad = 0
    lc28_bad_germline = 0
    for name, old, new in pairs:
        old = old[old["status"].isin(["ok", "no_allele_fallback"])]
        new = new[new["status"].isin(["ok", "no_allele_fallback"])]
        m = old.merge(new, on=["id", "chain"], suffixes=("_old", "_new"))
        n_only_old = len(old) - len(m)
        n_only_new = len(new) - len(m)
        print(f"  {name}: {len(m)} id x chain rows ok in both (only-old {n_only_old}, only-new {n_only_new})")
        for ck in ("HC", "LC"):
            for kp in KABAT_NAMES[ck]:
                ip = amap[ck][kp]
                sub = m[m["chain"] == ck]
                a = [tok_at(x, kp) for x in sub["mutations_old"]]
                b = [tok_at(x, ip) for x in sub["mutations_new"]]
                differ = np.array([x != y for x, y in zip(a, b)])
                gl = (sub["germline_gene_old"] == germ[ck]).to_numpy()
                summary.append({"dataset": name, "chain": ck, "kabat_pos": kp, "imgt_pos": ip,
                                "n": len(sub), "n_diff_all": int(differ.sum()),
                                "n_germline_tier": int(gl.sum()),
                                "n_diff_germline_tier": int((differ & gl).sum())})
                for i in np.where(differ)[0]:
                    r = sub.iloc[i]
                    diff_rows.append({"dataset": name, "id": r["id"], "chain": ck, "kabat_pos": kp,
                                      "gene": r["germline_gene_old"], "allele": r["germline_allele_old"],
                                      "kabat_call": a[i], "imgt_call": b[i], "germline_tier": bool(gl[i])})
                if kp == "28":
                    lc28_bad_germline += int((differ & gl).sum())
                elif ck == "LC" and kp == "32" or ck == "HC":
                    germline_bad += int((differ & gl).sum())
    sm = pd.DataFrame(summary)
    dd = pd.DataFrame(diff_rows)
    sm.to_csv(QCD / "A2_regression_summary.tsv", sep="\t", index=False)
    dd.to_csv(QCD / "A2_regression_diffs.tsv", sep="\t", index=False)
    print("\n  A2 diff table (counts of antibodies whose call at the position differs, Kabat vs IMGT):")
    print(sm.to_string(index=False))
    if len(dd):
        print("\n  differing antibodies by dataset/chain/position/gene (top 25):")
        print(dd.groupby(["dataset", "chain", "kabat_pos", "gene"]).size().sort_values(ascending=False).head(25).to_string())
    # LC 28 differences must be confined to non-IGKV3-20 chains
    lc28_in_3_20 = int(((dd["kabat_pos"] == "28") & (dd["gene"] == cfg.OMI32_LV)).sum()) if len(dd) else 0
    ok = germline_bad == 0 and lc28_in_3_20 == 0
    record("A2 (germline-tier calls: Kabat == IMGT at HC31/51/55/58/84, LC32; LC28 differs only outside IGKV3-20)",
           ok, f"germline-tier diffs at the 6 position-chains = {germline_bad}; "
               f"LC28 diffs in IGKV3-20 = {lc28_in_3_20}")
    return ok


# ================================================================== main ====

def main():
    cfg.ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    QCD.mkdir(parents=True, exist_ok=True)
    WORK.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    print("=" * 70 + "\nStep 1 -- Omi-32 Kabat/IMGT crosswalk")
    omi, amap = omi32_crosswalk()

    print("=" * 70 + "\nStep 2 -- per-allele Kabat<->IMGT crosswalk + CHECK A1")
    ref, imgt_tbls, imgt_cols, cw, kabat_rerun = build_allele_crosswalk(amap)
    a1_lc = check_a1(cw, amap)
    defects = kabat_defect_scan(ref, kabat_rerun)
    a1 = check_a1_homology(imgt_tbls, ref, amap, defects) and a1_lc
    write_allele_analysis_positions(cw, amap)
    # also confirm the Omi-32 germline alleles reproduce the Omi-derived map
    for ck, allele in (("HC", "IGHV3-33*01"), ("LC", "IGKV3-20*01")):
        g = cw[(cw.chain == ck) & (cw.allele == allele)].set_index("kabat_pos")
        ok = all(g.loc[k, "imgt_pos"] == amap[ck][k] for k in KABAT_NAMES[ck])
        record(f"A1-ref ({allele} allele crosswalk == Omi-32 crosswalk)", ok, str({k: g.loc[k, 'imgt_pos'] for k in KABAT_NAMES[ck]}))
    if not a1:
        print("\nSTOP: Check A1 failed -- see above. Not proceeding to Wu/Cao re-derivation.")
        write_checks()
        sys.exit(2)

    print("=" * 70 + "\nStep 3 -- Wu + Cao in IMGT + CHECK A2")
    ref_imgt_dict = imgt_ref(imgt_tbls, imgt_cols)
    wu = derive_wu(ref_imgt_dict, imgt_tbls, amap)
    cao = derive_cao(ref_imgt_dict, imgt_tbls, amap)
    a2 = check_a2(wu, cao, amap)
    write_checks()
    print(f"\n23a wall time: {time.time() - t0:.0f}s")
    if not a2:
        print("\nSTOP: Check A2 failed -- see qc/full_depth/A2_regression_*.tsv")
        sys.exit(3)


def write_checks():
    with open(QCD / "checks_23a.tsv", "w") as fh:
        fh.write("check\tpassed\tdetail\n")
        for n, p, d in CHECKS:
            fh.write(f"{n}\t{'PASS' if p else 'FAIL'}\t{d}\n")


if __name__ == "__main__":
    main()
