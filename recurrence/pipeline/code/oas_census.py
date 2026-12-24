"""
oas_census.py -- Checkpoint 3 deliverable (a)/(b): cheap streaming census of
OAS files for the IGHV3-*/IGKV3-* analysis population, BEFORE running the
expensive ANARCI stage.

Key empirical finding (this run, 2026-10-13): OAS's per-record `c_region`
field is NOT a usable isotype label for files that need it. Checked directly:
- Studies with no dedicated per-isotype files at all (Kuri-Cervantes_2020,
  Schultheiss_2020) have Bulk-file c_region values like 'GTAAG'/'GGTAAG' --
  the canonical GT..AG intronic splice-donor consensus immediately after the
  J segment, i.e. genomic DNA reads into the J-C INTRON. That intron is
  isotype-invariant (identical regardless of which downstream C-gene is
  eventually spliced to it), so c_region cannot indicate isotype for these
  two studies at all, by construction, not just due to short-read noise.
- Studies that DO have dedicated per-isotype files (Bernardes_2020,
  Jaffe_2022, Kim_2020, Mor_2021, Montague_2021, Nielsen_2020, Woodruff_2020)
  have Bulk-file c_region values that are either mostly empty/missing, or
  (Nielsen_2020) the SAME genomic-intron pattern as above, or (Montague_2021,
  Bernardes_2020) real cDNA constant-region fragments -- but those studies
  already ship a clean per-isotype split as separate files, so there is no
  reason to reverse-engineer isotype from Bulk's fragment sequence when an
  authoritative, OAS-produced split already exists.

Decision: use OAS's own per-isotype FILENAME as the trustworthy population
label (it's what OAS's own pipeline already classified these into), and do
NOT use Heavy_Bulk files for the switched/unswitched split at all. This
necessarily excludes Kuri-Cervantes_2020 and Schultheiss_2020 (Bulk-only,
200 files) from both heavy populations -- documented below, not hidden; 8
other studies remain. Light stays 100% Bulk (no isotype concept to split on;
confirmed all 175 light files are literally named *_Light_Bulk.csv.gz) and
needs no class filter per Cole's 2026-10-13 instruction.

Scans ONLY v_call + productive per record (no sequence/translation/ANARCI --
this script is the cheap pre-filter). Outputs:
    qc/oas_census_summary.md
    qc/oas_census_detail.tsv   (per study x chain x population x gene counts)
"""
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg

OAS_RAW = cfg.ROOT / "oas_downloads" / "raw"

SWITCHED_SUFFIXES = {"IGHA", "IGHE", "IGHG"}
UNSWITCHED_SUFFIXES = {"IGHD", "IGHM"}
CONFUSER_PAIRS = [("IGHV3-72", "IGHV3-73"), ("IGHV3-43", "IGHV3-9"), ("IGHV3-73", "IGHV4-39")]


def classify_heavy_file(fname):
    """Returns 'switched' / 'unswitched' / None (Bulk or unrecognized)."""
    stem = fname.replace(".csv.gz", "")
    suffix = stem.rsplit("_Heavy_", 1)[-1] if "_Heavy_" in stem else None
    if suffix in SWITCHED_SUFFIXES:
        return "switched"
    if suffix in UNSWITCHED_SUFFIXES:
        return "unswitched"
    return None  # Bulk or anything else -- skipped for the class split


def gene_of(v_call):
    if not isinstance(v_call, str) or not v_call:
        return ""
    return v_call.split(",")[0].split("*")[0]


def census_file(fpath, chain):
    """Returns (n_rows, n_productive, Counter(gene)) for productive rows
    only. Streams in pandas chunks so memory stays bounded.
    """
    gene_counts = Counter()
    n_rows = 0
    n_productive = 0
    with gzip.open(fpath, "rt") as fh:
        fh.readline()  # metadata JSON line, not needed for census
        try:
            for chunk in pd.read_csv(fh, usecols=["v_call", "productive"], chunksize=20000,
                                      dtype=str, keep_default_na=False, on_bad_lines="skip"):
                n_rows += len(chunk)
                prod = chunk[chunk["productive"] == "T"]
                n_productive += len(prod)
                genes = prod["v_call"].map(gene_of)
                gene_counts.update(genes[genes != ""].value_counts().to_dict())
        except (ValueError, pd.errors.EmptyDataError) as e:
            print(f"    WARN: {fpath.name}: {e}")
    return n_rows, n_productive, gene_counts


def main():
    detail_rows = []
    heavy_summary = defaultdict(lambda: {"n_rows": 0, "n_productive": 0, "genes": Counter()})
    light_summary = defaultdict(lambda: {"n_rows": 0, "n_productive": 0, "genes": Counter()})
    skipped_bulk_only_studies = set()

    studies = sorted(d.name for d in OAS_RAW.iterdir() if d.is_dir())
    print(f"studies found: {studies}\n")

    print("=== HEAVY: scanning per-isotype-labeled files only (Bulk excluded, see module docstring) ===")
    for study in studies:
        sdir = OAS_RAW / study
        heavy_files = sorted(sdir.glob("*_Heavy_*.csv.gz"))
        classified_files = [(f, classify_heavy_file(f.name)) for f in heavy_files]
        n_bulk = sum(1 for _, c in classified_files if c is None)
        n_classified = sum(1 for _, c in classified_files if c is not None)
        if n_classified == 0 and n_bulk > 0:
            skipped_bulk_only_studies.add(study)
            print(f"  {study}: {n_bulk} Heavy_Bulk file(s), 0 isotype-labeled files -- "
                  f"SKIPPED (c_region unusable for isotype, see docstring)")
            continue
        for fpath, pop in classified_files:
            if pop is None:
                continue
            n_rows, n_prod, genes = census_file(fpath, "HC")
            heavy_summary[(study, pop)]["n_rows"] += n_rows
            heavy_summary[(study, pop)]["n_productive"] += n_prod
            heavy_summary[(study, pop)]["genes"].update(genes)
        print(f"  {study}: scanned {n_classified} isotype-labeled file(s) "
              f"({n_bulk} Bulk file(s) skipped)")

    print("\n=== LIGHT: scanning all Bulk files (100% Bulk, no class split needed) ===")
    for study in studies:
        sdir = OAS_RAW / study
        light_files = sorted(sdir.glob("*_Light_*.csv.gz"))
        if not light_files:
            continue
        for fpath in light_files:
            n_rows, n_prod, genes = census_file(fpath, "LC")
            light_summary[study]["n_rows"] += n_rows
            light_summary[study]["n_productive"] += n_prod
            light_summary[study]["genes"].update(genes)
        print(f"  {study}: scanned {len(light_files)} light file(s)")

    # ---- aggregate (a): tier counts ----
    def family_count(genes, prefix):
        return sum(n for g, n in genes.items() if g.startswith(prefix))

    def germline_count(genes, gene_name):
        return genes.get(gene_name, 0)

    print("\n" + "=" * 70)
    print("DELIVERABLE (a): tier counts after filtering")
    hc_switched_genes = Counter()
    hc_unswitched_genes = Counter()
    for (study, pop), d in heavy_summary.items():
        if pop == "switched":
            hc_switched_genes.update(d["genes"])
        else:
            hc_unswitched_genes.update(d["genes"])
    lc_genes = Counter()
    for study, d in light_summary.items():
        lc_genes.update(d["genes"])

    hc_switched_family = family_count(hc_switched_genes, "IGHV3-")
    hc_switched_germ = germline_count(hc_switched_genes, "IGHV3-33")
    hc_unswitched_family = family_count(hc_unswitched_genes, "IGHV3-")
    hc_unswitched_germ = germline_count(hc_unswitched_genes, "IGHV3-33")
    lc_family = family_count(lc_genes, "IGKV3-")  # hyphen excludes IGKV3D-*
    lc_germ = germline_count(lc_genes, "IGKV3-20")

    print(f"HC family (IGHV3-*), switched/primary:   {hc_switched_family}")
    print(f"HC germline (IGHV3-33), switched/primary: {hc_switched_germ}")
    print(f"HC family (IGHV3-*), unswitched/sensitivity:   {hc_unswitched_family}")
    print(f"HC germline (IGHV3-33), unswitched/sensitivity: {hc_unswitched_germ}")
    print(f"LC family (IGKV3-*):   {lc_family}")
    print(f"LC germline (IGKV3-20): {lc_germ}")

    print("\n" + "=" * 70)
    print("DELIVERABLE (b): confuser gene-pair representation within IGHV3-* (switched+unswitched pooled)")
    hc_all_genes = hc_switched_genes + hc_unswitched_genes
    for g1, g2 in CONFUSER_PAIRS:
        print(f"  {g1}: {hc_all_genes.get(g1, 0)}   {g2}: {hc_all_genes.get(g2, 0)}")

    print("\nFull IGHV3-* gene breakdown (switched+unswitched pooled):")
    for g, n in sorted({g: n for g, n in hc_all_genes.items() if g.startswith("IGHV3-")}.items(),
                        key=lambda kv: -kv[1]):
        print(f"  {g}: {n}")

    print("\nFull IGKV3-* gene breakdown:")
    for g, n in sorted({g: n for g, n in lc_genes.items() if g.startswith("IGKV3-")}.items(),
                        key=lambda kv: -kv[1]):
        print(f"  {g}: {n}")

    # ---- write detail tsv ----
    for (study, pop), d in heavy_summary.items():
        for g, n in d["genes"].items():
            detail_rows.append({"chain": "HC", "study": study, "population": pop,
                                 "gene": g, "n_productive": n})
    for study, d in light_summary.items():
        for g, n in d["genes"].items():
            detail_rows.append({"chain": "LC", "study": study, "population": "all",
                                 "gene": g, "n_productive": n})
    detail_df = pd.DataFrame(detail_rows)
    detail_path = cfg.QC / "oas_census_detail.tsv"
    detail_df.to_csv(detail_path, sep="\t", index=False)
    print(f"\nwrote: {detail_path} ({len(detail_df)} rows)")

    # ---- write summary md ----
    lines = ["# OAS census summary (Checkpoint 3, deliverables a/b)", "",
             f"Studies scanned: {studies}",
             f"Studies SKIPPED for heavy class-switch split (Bulk-only, c_region isotype-uninformative "
             f"-- confirmed genomic J-C intron splice-donor sequence, see oas_census.py docstring): "
             f"{sorted(skipped_bulk_only_studies)}", "",
             "## (a) Tier counts after filtering", "",
             f"- HC family (IGHV3-*), switched/primary: **{hc_switched_family}**",
             f"- HC germline (IGHV3-33), switched/primary: **{hc_switched_germ}**",
             f"- HC family (IGHV3-*), unswitched/sensitivity: **{hc_unswitched_family}**",
             f"- HC germline (IGHV3-33), unswitched/sensitivity: **{hc_unswitched_germ}**",
             f"- LC family (IGKV3-*): **{lc_family}**",
             f"- LC germline (IGKV3-20): **{lc_germ}**", "",
             "## (b) Confuser gene-pair representation (IGHV3-*, switched+unswitched pooled)", ""]
    for g1, g2 in CONFUSER_PAIRS:
        lines.append(f"- {g1}: {hc_all_genes.get(g1, 0)}, {g2}: {hc_all_genes.get(g2, 0)}")
    lines.append("")
    lines.append("## Full IGHV3-* breakdown (switched+unswitched pooled)")
    lines.append("")
    for g, n in sorted({g: n for g, n in hc_all_genes.items() if g.startswith("IGHV3-")}.items(),
                        key=lambda kv: -kv[1]):
        lines.append(f"- {g}: {n}")
    lines.append("")
    lines.append("## Full IGKV3-* breakdown")
    lines.append("")
    for g, n in sorted({g: n for g, n in lc_genes.items() if g.startswith("IGKV3-")}.items(),
                        key=lambda kv: -kv[1]):
        lines.append(f"- {g}: {n}")
    summary_path = cfg.QC / "oas_census_summary.md"
    summary_path.write_text("\n".join(lines))
    print(f"wrote: {summary_path}")


if __name__ == "__main__":
    main()
