"""
23a3_retro_ighv3_72_73.py -- SPEC_23 retrospective (READ-ONLY, report only).

Question (Cole 2026-11-12): the Wu-lab Kabat germline reference for IGHV3-72/73
carries a defective numbering (skips Kabat 15, 35, 66; jumps 94->101), so old
Kabat calls on IGHV3-72/73 reads compare the read's (correct) Kabat residue to a
shifted reference residue. For the same reads, how do old Kabat calls at 51/55/58
compare with calls made from OAS's own AIRR pair (sequence_alignment vs
germline_alignment) at the constant IMGT positions 56/63/66?

Also answers whether this accounts for
  - the 362 'G->I at 51' rows in 08 Part 4c,
  - the 54% flip at 58 (IGHV3-72 vs IGHV3-73) in Arm A,
  - the drop in the both-mutated cell in qc/loose_end_4a_58gene_exclusion.tsv
    (1,086 -> 697).

Nothing existing is modified. Reads are located by the id convention of
oas_adapter.collect_records (study__subject__filestem__row_counter, where
row_counter counts matches = productive & v_call startswith IGHV3- & sequence != ''
in file order, chunk size 20000), re-reading the raw files.

IMGT anchoring of each read: the alignment starts mid-V, so the first full codon is
frame f = (-(v_germline_start-1)) % 3; every codon of sequence_alignment with no gap
character consumes the next key of the read's ANARCI_numbering (IMGT), in order, so
the position of each codon comes from OAS's ANARCI and the germline codon is the one
at the same alignment index in germline_alignment. Agreement of the translated read
codon with ANARCI's aa is reported as the anchor check.

Run: germline_reversion env.
"""
import ast
import gzip
import csv
import json
import sys
import time
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

m01 = seqproc._load_module("m01", "01_derive_omi32_mutations.py")
d06 = seqproc._load_module("d06", "06d_coupling.py")
d08 = seqproc._load_module("d08", "08_targeting_null.py")
CODON = m01.CODON_TABLE

QCD = cfg.FULL_DEPTH_QC
RAW = cfg.OAS_RAW_DIR
WANT_POS = {"56": "51", "63": "55", "66": "58"}       # IMGT -> Kabat name
COLS = ["productive", "v_call", "sequence", "sequence_alignment", "germline_alignment",
        "ANARCI_numbering", "v_germline_start", "cdr3_aa"]


def tr(c):
    return CODON.get(c, None) if all(ch in "ACGT" for ch in c) else None


def anarci_list(s):
    try:
        d = ast.literal_eval(s)
    except Exception:
        return None
    out = []
    for reg in d.values():
        for k, v in reg.items():
            out.append((k.strip(), v))
    return out


def imgt_aa_pairs(seq_aln, germ_aln, vgs, alist, wanted):
    """{imgt_pos: (germ_aa|None, read_aa_from_codon|None, anarci_aa)}, n_checked, n_agree.
    Codons start at frame f; read codons without a gap char are the numbered residues.
    ANARCI may begin numbering 0-4 codons after the alignment's first full codon, so the
    offset is chosen as the shift that best matches ANARCI's residue string."""
    f = (-(int(float(vgs)) - 1)) % 3
    cod = []
    for j in range(f, len(seq_aln) - 2, 3):
        sc, gc = seq_aln[j:j + 3], germ_aln[j:j + 3]
        if "." in sc or "-" in sc:
            continue
        cod.append((sc, gc))
    aas = [tr(sc) for sc, _ in cod]
    best, best_sc = 0, -1
    for sh in range(0, 5):
        sc_ = sum(1 for i in range(min(25, len(alist))) if sh + i < len(aas) and aas[sh + i] == alist[i][1])
        if sc_ > best_sc:
            best, best_sc = sh, sc_
    out, chk, agree = {}, 0, 0
    for i, (pos, a_aa) in enumerate(alist):
        k = best + i
        if k >= len(cod):
            break
        sc, gc = cod[k]
        s_aa = aas[k]
        if s_aa is not None:
            chk += 1
            agree += (s_aa == a_aa)
        if pos in wanted:
            g_aa = tr(gc) if ("." not in gc and "-" not in gc) else None
            out[pos] = (g_aa, s_aa, a_aa)
    return out, chk, agree


def scan_file(args):
    study, stem, prefix, wanted_counters = args
    path = RAW / study / f"{stem}.csv.gz"
    got = {}
    with gzip.open(path, "rt") as fh:
        fh.readline()
        row_counter = 0
        for chunk in pd.read_csv(fh, usecols=COLS, chunksize=20000, dtype=str,
                                 keep_default_na=False, on_bad_lines="skip"):
            prod = chunk[chunk["productive"] == "T"]
            match = prod[prod["v_call"].str.startswith(prefix)]
            match = match[match["sequence"] != ""]
            if match.empty:
                continue
            n = len(match)
            hit = [i for i in range(n) if (row_counter + i) in wanted_counters]
            for i in hit:
                r = match.iloc[i]
                alist = anarci_list(r["ANARCI_numbering"])
                if alist is None or not r["sequence_alignment"]:
                    got[row_counter + i] = None
                    continue
                pairs, chk, agree = imgt_aa_pairs(r["sequence_alignment"], r["germline_alignment"],
                                                  r["v_germline_start"], alist, set(WANT_POS) | {"36", "96"})
                got[row_counter + i] = {"v_call": r["v_call"], "cdr3_aa": r["cdr3_aa"], "pairs": pairs,
                                        "chk": chk, "agree": agree}
            row_counter += n
    return study, stem, prefix, got


def parse_id(rid):
    """study, stem, prefix, counter. Confuser-sample ids end '__<n>__<GENE>' and their
    counter counts only reads whose v_call starts with that gene; others end '__<n>'
    and count every IGHV3- match (oas_adapter.collect_records)."""
    parts = rid.split("__")          # subject names may themselves contain "__"
    if parts[-1].isdigit():
        return parts[0], parts[-2], "IGHV3-", int(parts[-1])
    return parts[0], parts[-3], parts[-1], int(parts[-2])


def fetch(ids):
    by_file = defaultdict(set)
    meta = {}
    for rid in ids:
        study, stem, prefix, cnt = parse_id(rid)
        by_file[(study, stem, prefix)].add(cnt)
        meta[rid] = (study, stem, prefix, cnt)
    jobs = [(s, st, pf, c) for (s, st, pf), c in by_file.items()]
    print(f"  fetching {len(ids)} reads from {len(jobs)} file scans with {cfg.N_WORKERS} workers...", flush=True)
    t0 = time.time()
    res = {}
    with Pool(cfg.N_WORKERS) as pool:
        for k, (study, stem, prefix, got) in enumerate(pool.imap_unordered(scan_file, jobs), 1):
            for cnt, v in got.items():
                res[(study, stem, prefix, cnt)] = v
            if k % 50 == 0:
                print(f"    {k}/{len(jobs)} scans, {time.time() - t0:.0f}s", flush=True)
    print(f"  fetched in {time.time() - t0:.0f}s", flush=True)
    return {rid: res.get(meta[rid]) for rid in ids}


def tok(m, label):
    if not isinstance(m, str) or not m:
        return None
    for t in m.split(","):
        if t[1:-1] == label:
            return (t[0], t[-1])
    return None


def main():
    cfg.ensure_dirs()
    QCD.mkdir(parents=True, exist_ok=True)
    std = pd.read_csv(cfg.RESULT / "standardized_oas.tsv", sep="\t", dtype=str, keep_default_na=False)
    h = std[std.germline_gene.isin(["IGHV3-72", "IGHV3-73"]) & (std.chain == "HC")].copy()
    arm = pd.read_csv(cfg.QC / "oas_arm_a_allele_sensitivity_detail.tsv", sep="\t", dtype=str, keep_default_na=False)
    arm_h = arm[arm.germline_gene.isin(["IGHV3-72", "IGHV3-73"])].copy()
    ids = sorted(set(h["id"]) | set(arm_h["id"]))
    print(f"k=100 OAS table: {len(h)} IGHV3-72/73 reads; Arm A detail: {len(arm_h)} reads; union {len(ids)}")
    fetched = fetch(ids)
    n_none = sum(v is None for v in fetched.values())
    chk = sum(v["chk"] for v in fetched.values() if v)
    agr = sum(v["agree"] for v in fetched.values() if v)
    ok_gene = sum(1 for rid, v in fetched.items() if v and v["v_call"].split(",")[0].split("*")[0] in ("IGHV3-72", "IGHV3-73"))
    print(f"\nid->row recovery: {len(ids) - n_none}/{len(ids)} reads recovered; "
          f"{ok_gene} have an IGHV3-72/73 v_call in the raw file (id-mapping sanity)")
    print(f"anchor check (translated read codon == OAS ANARCI aa): {agr}/{chk} = {agr / max(chk, 1):.4f}")

    # ---------- per-read old vs new calls ----------
    rows = []
    for r in h.itertuples():
        v = fetched.get(r.id)
        row = {"id": r.id, "population": r.population, "gene": r.germline_gene, "allele": r.germline_allele,
               "recovered": v is not None}
        for ip, kn in WANT_POS.items():
            old = tok(r.mutations, kn)
            row[f"old_{kn}"] = old is not None
            row[f"old_{kn}_tok"] = "" if old is None else f"{old[0]}{kn}{old[1]}"
            new = None
            if v is not None and ip in v["pairs"]:
                g, s, a = v["pairs"][ip]
                new = (g is not None and s is not None and g != s)
                row[f"new_{kn}_tok"] = f"{g}{ip}{s}" if new else ""
            row[f"new_{kn}"] = bool(new) if new is not None else np.nan
        rows.append(row)
    R = pd.DataFrame(rows)
    R.to_csv(QCD / "retro_ighv3_72_73_reads.tsv", sep="\t", index=False)
    Rr = R[R.recovered].copy()
    for kn in ("51", "55", "58"):
        Rr[f"new_{kn}"] = Rr[f"new_{kn}"].fillna(False).astype(bool)

    def summarize(sub, label):
        out = {"subset": label, "n_reads": len(sub)}
        for kn in ("51", "55", "58"):
            out[f"old_{kn}"] = int(sub[f"old_{kn}"].sum())
            out[f"new_{kn}"] = int(sub[f"new_{kn}"].sum())
            out[f"old_{kn}_vanish"] = int((sub[f"old_{kn}"] & ~sub[f"new_{kn}"]).sum())
            out[f"new_{kn}_appear"] = int((~sub[f"old_{kn}"] & sub[f"new_{kn}"]).sum())
        for a, b in (("51", "55"), ("51", "58"), ("55", "58")):
            out[f"old_{a}x{b}"] = int((sub[f"old_{a}"] & sub[f"old_{b}"]).sum())
            out[f"new_{a}x{b}"] = int((sub[f"new_{a}"] & sub[f"new_{b}"]).sum())
            out[f"old_{a}x{b}_vanish"] = int((sub[f"old_{a}"] & sub[f"old_{b}"] & ~(sub[f"new_{a}"] & sub[f"new_{b}"])).sum())
        out["old_all3"] = int((Rr.loc[sub.index, "old_51"] & sub["old_55"] & sub["old_58"]).sum())
        out["new_all3"] = int((sub["new_51"] & sub["new_55"] & sub["new_58"]).sum())
        return out

    S = pd.DataFrame([summarize(Rr, "all 72+73"),
                      summarize(Rr[Rr.population == "switched"], "switched 72+73"),
                      summarize(Rr[Rr.population == "unswitched"], "unswitched 72+73"),
                      summarize(Rr[Rr.gene == "IGHV3-72"], "IGHV3-72"),
                      summarize(Rr[Rr.gene == "IGHV3-73"], "IGHV3-73")])
    S.to_csv(QCD / "retro_ighv3_72_73_summary.tsv", sep="\t", index=False)
    print("\n=== old Kabat calls vs IMGT-AIRR calls on the same IGHV3-72/73 reads (k=100 OAS table) ===")
    print(S.T.to_string(header=False))

    # ---------- (a) 362 G->I at 51 ----------
    gi = std[(std.chain == "HC") & std.mutations.str.contains(r"(?:^|,)G51I(?:,|$)", regex=True)]
    print(f"\n[4c] rows with the old token G51I in the whole k=100 HC table: {len(gi)}; "
          f"by gene: {gi.germline_gene.value_counts().head(6).to_dict()}")
    g2 = Rr[Rr.old_51_tok == "G51I"]
    print(f"     among IGHV3-72/73 reads: {len(g2)} old G51I calls; new IMGT-56 call present for "
          f"{int(g2.new_51.sum())} of them ({int((~g2.new_51).sum())} vanish)")
    print(f"     all old 51 calls on 72/73 reads by token: {Rr[Rr.old_51].old_51_tok.value_counts().to_dict()}")

    # ---------- (b) Arm A flips ----------
    apos = pd.read_csv(QCD / "allele_analysis_positions.tsv", sep="\t", dtype=str)
    germ = {(r.allele, r.kabat_name): r.germline_aa for r in apos[apos.chain == "HC"].itertuples()}
    fl = []
    for r in arm_h.itertuples():
        v = fetched.get(r.id)
        if v is None or "66" not in v["pairs"] or r.alt_allele == "":
            continue
        obs = v["pairs"]["66"][2]
        gt, ga = germ.get((r.top_allele, "58")), germ.get((r.alt_allele, "58"))
        if not gt or not ga or obs in (None, "-", "X"):
            continue
        fl.append({"id": r.id, "gene": r.germline_gene, "top": r.top_allele, "alt": r.alt_allele,
                   "old_flip_58": r.has_58_flips == "1", "imgt_flip_66": (obs != gt) != (obs != ga)})
    F = pd.DataFrame(fl)
    F.to_csv(QCD / "retro_armA_flip58.tsv", sep="\t", index=False)
    pair = F[F.alt.str.startswith(("IGHV3-72", "IGHV3-73")) & F.top.str.startswith(("IGHV3-72", "IGHV3-73"))]
    print(f"\n[ArmA] 3-72 vs 3-73 flip at 58: old (Kabat, from the detail file) "
          f"{int(pair.old_flip_58.sum())}/{len(pair)} = {pair.old_flip_58.mean():.3f}; "
          f"IMGT-66 recomputed on the same reads {int(pair.imgt_flip_66.sum())}/{len(pair)} = "
          f"{pair.imgt_flip_66.mean():.3f}")
    print(f"       (Arm A table reports 580/1073 = 0.541 for this pair)")

    # ---------- (c) 4a both-cell ----------
    df = d06.load_oas_standardized_table("switched")
    pop = d08.prepare_tier_pop(df, "HC", "IGHV3-", "donor_clonotype", "inverse_clone")
    w = pop["weight"].to_numpy()
    allc = (pop["has_51"] == 1) & (pop["has_55"] == 1) & (pop["has_58"] == 1)
    full = float(w[allc.to_numpy()].sum())
    print(f"\n[4a] old both-cell (all three, weighted), full IGHV3- switched: {full:.1f}  (file: 1085.85)")
    contrib = pd.DataFrame({"gene": pop["germline_gene"].to_numpy(), "w": w * allc.to_numpy()}).groupby("gene").w.sum()
    conf = ["IGHV3-72", "IGHV3-73", "IGHV3-43", "IGHV3-9"]
    print("     old both-cell weight by dropped gene:", {g: round(float(contrib.get(g, 0)), 1) for g in conf},
          f"-> sum {sum(contrib.get(g, 0) for g in conf):.1f}; remainder {full - sum(contrib.get(g, 0) for g in conf):.1f} "
          f"(file: held 696.6)")
    newmap = Rr.set_index("id")
    pop2 = pop.copy()
    for kn in ("51", "55", "58"):
        newc = pop2["id"].map(newmap[f"new_{kn}"]) if "id" in pop2.columns else None
        if newc is None:
            break
        pop2[f"has_{kn}"] = np.where(newc.notna(), newc.fillna(False).astype(float), pop2[f"has_{kn}"])
    allc2 = (pop2["has_51"] == 1) & (pop2["has_55"] == 1) & (pop2["has_58"] == 1)
    contrib2 = pd.DataFrame({"gene": pop2["germline_gene"].to_numpy(), "w": w * allc2.to_numpy()}).groupby("gene").w.sum()
    print(f"     with IGHV3-72/73 calls replaced by IMGT calls (weights unchanged): both-cell = "
          f"{float(w[allc2.to_numpy()].sum()):.1f}; 72/73 contribution "
          f"{ {g: round(float(contrib2.get(g, 0)), 1) for g in conf[:2]} }")
    print("\nwrote qc/full_depth/retro_ighv3_72_73_{reads,summary}.tsv, retro_armA_flip58.tsv")


if __name__ == "__main__":
    main()
