"""
oas_arm_a_allele_robustness.py -- Validation Arm A: allele robustness of the
OAS switched-population HCDR2 coupling result.

Scales the earlier small allele-sensitivity gate (qc_oas_germline_restricted.py,
~90-150 reads) up to several thousand reads, restricted to OAS switched HC
IGHV3-*. Unlike the main Checkpoint 3 build (oas_adapter.py), this DOES run a
fresh IgBLAST pass (via seqproc.run_igblast_airr / run_igblast_hits) because
OAS's own v_call has no ranked second-best allele -- that's the one piece of
information this arm needs that the main build didn't.

Two samples:
  - "general": a representative reservoir sample of switched HC IGHV3-* reads
    (reuses oas_adapter.collect_records verbatim, same settings as the real
    Checkpoint 3 build) -- used for (1) overall flip rates and (2) the
    held-vs-full coupling refit, so its gene composition matches the real
    analysis population rather than being skewed toward rare confuser genes.
  - "confuser-targeted": extra reads specifically from the four genes named
    in the three confuser pairs (IGHV3-72, IGHV3-73, IGHV3-43, IGHV3-9),
    collected separately so the per-pair flip-rate breakdown has adequate N
    even though these genes are a small fraction of the general sample.
    NOT mixed into the coupling refit (would bias gene composition).

Does not modify seqproc.py / oas_adapter.py / 06d_coupling.py.

Outputs:
    qc/oas_arm_a_allele_sensitivity_detail.tsv   per-read flip detail (both samples)
    qc/oas_arm_a_confuser_pair_breakdown.tsv     flip rate per named pair x position
    qc/oas_arm_a_coupling_refit.tsv              full-sample vs held-subset J's
    result/SUMMARY_oas_validation_arms.md        appends an Arm A section
"""
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
import oas_adapter

d06 = seqproc._load_module("d06", "06d_coupling.py")
background_load = d06.background_load
assign_cluster_id = d06.assign_cluster_id
with_weights = d06.with_weights
fit_hcdr2_exact = d06.fit_hcdr2_exact
cluster_bootstrap = d06.cluster_bootstrap
pct_ci = d06.pct_ci
IDX_J12, IDX_J13, IDX_J23, IDX_K = d06.IDX_J12, d06.IDX_J13, d06.IDX_J23, d06.IDX_K
_compute_clonotype_within_donor = d06._compute_clonotype_within_donor

RNG = np.random.default_rng(cfg.RANDOM_SEED)
N_BOOT = cfg.N_BOOTSTRAP

GENERAL_TARGET_N = 4000          # "several thousand", per directive
CONFUSER_GENES = ["IGHV3-72", "IGHV3-73", "IGHV3-43", "IGHV3-9"]
PER_GENE_CAP = 600
BENCHMARK = {"J_51_55": 0.3659, "J_51_58": 0.5768, "J_55_58": 0.4729, "K": -0.8537}

WORKDIR = cfg.QC / "_oas_arm_a_work"


def collect_by_gene_set(chain, population, target_genes, per_gene_cap, studies=None):
    """Sibling of oas_adapter.collect_records, but reservoir-samples PER
    TARGET GENE (not per v_prefix) so each of the confuser genes gets its
    own cap regardless of relative abundance -- IGHV3-9 (1.08M in the true
    population) would otherwise drown out IGHV3-72 (180K) in a single
    v_prefix-wide reservoir. Returns {gene: [records]}.
    """
    import gzip, csv, json
    rng = np.random.default_rng(cfg.RANDOM_SEED + 1)
    buckets = {g: [] for g in target_genes}
    counters = {g: 0 for g in target_genes}
    if studies is None:
        studies = sorted(d.name for d in oas_adapter.OAS_RAW.iterdir() if d.is_dir())
    for study in studies:
        if all(len(buckets[g]) >= per_gene_cap for g in target_genes):
            break
        sdir = oas_adapter.OAS_RAW / study
        files = sorted(sdir.glob("*_Heavy_*.csv.gz"))
        files = [f for f in files if oas_adapter.classify_heavy_file(f.name) == population]
        for fpath in files:
            if all(len(buckets[g]) >= per_gene_cap for g in target_genes):
                break
            with gzip.open(fpath, "rt") as fh:
                meta_line = fh.readline()
                meta = json.loads(next(csv.reader([meta_line]))[0])
                subject = meta.get("Subject", "NA")
                donor_id = f"{study}:{subject}"
                row_counter = 0
                try:
                    for chunk in pd.read_csv(fh, usecols=oas_adapter.NEEDED_COLS, chunksize=20000,
                                              dtype=str, keep_default_na=False, on_bad_lines="skip"):
                        prod = chunk[chunk["productive"] == "T"]
                        genes = prod["v_call"].map(oas_adapter.gene_of)
                        for g in target_genes:
                            if len(buckets[g]) >= per_gene_cap:
                                continue
                            sub = prod[(genes == g) & (prod["sequence"] != "")]
                            for _, row in sub.iterrows():
                                if len(buckets[g]) >= per_gene_cap:
                                    break
                                rid = f"{study}__{subject}__{fpath.stem.split('.')[0]}__{row_counter}__{g}"
                                buckets[g].append({
                                    "id": rid, "donor_id": donor_id, "study": study, "subject": subject,
                                    "sequence": row["sequence"], "rev_comp": row["rev_comp"],
                                    "v_call": row["v_call"], "j_call": row["j_call"],
                                    "cdr3_aa": row["cdr3_aa"],
                                })
                                row_counter += 1
                except (ValueError, pd.errors.EmptyDataError) as e:
                    print(f"    WARN: {fpath.name}: {e}")
    return buckets


def main():
    cfg.ensure_dirs()
    WORKDIR.mkdir(parents=True, exist_ok=True)

    print("=== collecting GENERAL switched HC IGHV3-* sample (reusing oas_adapter.collect_records) ===")
    all_general = oas_adapter.collect_records("HC", "switched", "IGHV3-")
    print(f"  collect_records returned {len(all_general)} candidate records (full reservoir-sampled pool)")
    rng_np = np.random.default_rng(cfg.RANDOM_SEED)
    if len(all_general) > GENERAL_TARGET_N:
        idx = rng_np.choice(len(all_general), size=GENERAL_TARGET_N, replace=False)
        general_records = [all_general[i] for i in idx]
    else:
        general_records = all_general
    print(f"  using {len(general_records)} for Arm A general sample")

    print("\n=== collecting CONFUSER-TARGETED sample (per-gene reservoir) ===")
    buckets = collect_by_gene_set("HC", "switched", CONFUSER_GENES, PER_GENE_CAP)
    for g, recs in buckets.items():
        print(f"  {g}: {len(recs)} records collected (cap={PER_GENE_CAP})")
    confuser_records = [r for recs in buckets.values() for r in recs]

    all_records = general_records + confuser_records
    sample_tag = {r["id"]: "general" for r in general_records}
    sample_tag.update({r["id"]: "confuser" for r in confuser_records})
    print(f"\ntotal records for fresh IgBLAST+ANARCI: {len(all_records)} "
          f"({len(general_records)} general + {len(confuser_records)} confuser-targeted)")

    fasta_path = WORKDIR / "query.fasta"
    with open(fasta_path, "w") as fh:
        for r in all_records:
            fh.write(f">{r['id']}\n{r['sequence']}\n")

    print("\n=== running fresh IgBLAST (AIRR + ranked V-hits) ===")
    airr = seqproc.run_igblast_airr(fasta_path, WORKDIR / "airr.tsv")
    hits_by_id = seqproc.run_igblast_hits(fasta_path, WORKDIR / "hits.txt")
    print(f"  AIRR rows: {len(airr)}, hit-table queries: {len(hits_by_id)}")

    print("\n=== translating + running ANARCI in chunks ===")
    nt_by_id = {r["id"]: r["sequence"] for r in all_records}
    rev_comp_by_id = {r["id"]: r["rev_comp"] for r in all_records}
    airr_idx = airr.set_index("sequence_id")
    aa_by_id = {}
    failed = []
    for rid in nt_by_id:
        if rid not in airr_idx.index:
            failed.append(rid)
            continue
        row = airr_idx.loc[rid]
        anchor = row.get("sequence_aa")
        if not isinstance(anchor, str) or not anchor:
            failed.append(rid)
            continue
        aa = seqproc.full_frame_translation(nt_by_id[rid], anchor, rev_comp_by_id[rid])
        if aa is None:
            failed.append(rid)
            continue
        aa_by_id[rid] = aa
    print(f"  translated {len(aa_by_id)}/{len(all_records)} ({len(failed)} failed)")

    ab_kabat_chain, dropped_ids = oas_adapter.run_anarci_in_chunks(aa_by_id, WORKDIR, "HC")
    print(f"  {len(ab_kabat_chain)} HC domains numbered, {len(dropped_ids)} dropped by ANARCI")

    print("\n=== SHM calling (reused logic, fresh IgBLAST v_call) ===")
    ref_kabat = seqproc.load_germline_refs()
    raw_v_calls = dict(zip(airr["sequence_id"], airr["v_call"].fillna("")))
    ids = [rid for rid in aa_by_id if rid in ab_kabat_chain]
    shm_rows = seqproc.call_shm_for_chain(ids, raw_v_calls, ab_kabat_chain, ref_kabat, "HC")
    shm_by_id = {r["ID"]: r for r in shm_rows}
    print(f"  {len(shm_rows)} SHM-called rows")

    print("\n=== allele-sensitivity QC (ranked V-hits vs primary call) ===")
    qc_rows = seqproc.build_allele_sensitivity_qc(shm_rows, hits_by_id, ab_kabat_chain, ref_kabat, "HC")
    qc_by_id = {r["ID"]: r for r in qc_rows}
    print(f"  {len(qc_rows)} rows with a distinct-gene alternative to test")

    detail_rows = []
    rec_by_id = {r["id"]: r for r in all_records}
    for rid, shm in shm_by_id.items():
        if shm["status"] not in ("ok", "no_allele_fallback"):
            continue
        qc = qc_by_id.get(rid)
        detail_rows.append({
            "id": rid, "sample": sample_tag.get(rid, "?"),
            "germline_gene": shm["germline_gene"], "n_mutations": shm["n_mutations"],
            "mutations": shm["mutations"], "covered_positions": shm["covered_positions"],
            "has_alt": qc is not None,
            "top_allele": qc["top_allele"] if qc else "",
            "alt_allele": qc["alt_allele"] if qc else "",
            "has_51_flips": qc["has_51_flips"] if qc else 0,
            "has_55_flips": qc["has_55_flips"] if qc else 0,
            "has_58_flips": qc["has_58_flips"] if qc else 0,
            "any_flip": bool(qc and (qc["has_51_flips"] or qc["has_55_flips"] or qc["has_58_flips"])),
            "donor_id": rec_by_id[rid]["donor_id"], "j_call": rec_by_id[rid]["j_call"],
            "cdr3_aa": rec_by_id[rid]["cdr3_aa"],
        })
    detail_df = pd.DataFrame(detail_rows)
    out_detail = cfg.QC / "oas_arm_a_allele_sensitivity_detail.tsv"
    detail_df.to_csv(out_detail, sep="\t", index=False)
    print(f"\nwrote: {out_detail} ({len(detail_df)} rows)")

    # ---- confuser-pair breakdown (both samples pooled, restricted to rows
    # actually in one of the 3 named pairs) ----
    pairs_named = [("IGHV3-72", "IGHV3-73"), ("IGHV3-43", "IGHV3-9"), ("IGHV3-73", "IGHV4-39")]
    breakdown_rows = []
    for pos in ["51", "55", "58"]:
        for g1, g2 in pairs_named:
            mask = (detail_df["has_alt"]) & (
                ((detail_df["top_allele"].str.split("*").str[0] == g1) &
                 (detail_df["alt_allele"].str.split("*").str[0] == g2)) |
                ((detail_df["top_allele"].str.split("*").str[0] == g2) &
                 (detail_df["alt_allele"].str.split("*").str[0] == g1)))
            sub = detail_df[mask]
            n_flip = int(sub[f"has_{pos}_flips"].sum())
            n_tot = len(sub)
            breakdown_rows.append({
                "position": pos, "gene_pair": f"{g1} vs {g2}", "n_flips": n_flip, "n_total": n_tot,
                "flip_rate": n_flip / n_tot if n_tot else float("nan"),
            })
    breakdown_df = pd.DataFrame(breakdown_rows)
    out_breakdown = cfg.QC / "oas_arm_a_confuser_pair_breakdown.tsv"
    breakdown_df.to_csv(out_breakdown, sep="\t", index=False)
    print(f"\nwrote: {out_breakdown}")
    print(breakdown_df.to_string(index=False))

    # ================================================= held-vs-full refit ==
    print("\n=== held-vs-full coupling refit (GENERAL sample only) ===")
    gen_df = detail_df[detail_df["sample"] == "general"].copy()
    gen_df = gen_df[gen_df["germline_gene"].str.startswith("IGHV3-")]
    print(f"general sample, family tier, status ok/no_allele_fallback: n={len(gen_df)}")

    def has_pos(mutations, pos):
        return int(seqproc.has_any_at_position(mutations, pos))

    gen_df["has_51"] = gen_df["mutations"].apply(lambda m: has_pos(m, "51"))
    gen_df["has_55"] = gen_df["mutations"].apply(lambda m: has_pos(m, "55"))
    gen_df["has_58"] = gen_df["mutations"].apply(lambda m: has_pos(m, "58"))
    gen_df = gen_df.rename(columns={"donor_id": "donor", "j_call": "j_gene_raw_full"})
    gen_df["j_gene_raw"] = gen_df["j_gene_raw_full"].apply(lambda s: s.split(",")[0].split("*")[0] if s else "")
    gen_df["chain"] = "HC"
    gen_df["clonotype"] = _compute_clonotype_within_donor(gen_df)

    def fit_and_bootstrap(sub_df, label):
        work = sub_df.copy()
        work["L"] = background_load(work["n_mutations"], work["has_51"], work["has_55"], work["has_58"])
        cid = assign_cluster_id(work, "donor_clonotype")
        work, weight = with_weights(work, cid, "inverse_clone", ["has_51", "has_55", "has_58"], "L")
        work["weight"] = weight
        x51, x55, x58 = work["has_51"].to_numpy(), work["has_55"].to_numpy(), work["has_58"].to_numpy()
        L = work["L"].to_numpy()
        w = work["weight"].to_numpy()
        cell_both = float(w[(x51 == 1) & (x55 == 1) & (x58 == 1)].sum())
        firth = cell_both < cfg.MIN_CELL
        res = fit_hcdr2_exact(x51, x55, x58, L, w, firth)
        theta = res["theta_sat"]

        def boot_fit(sub):
            xs = (sub["has_51"].to_numpy(), sub["has_55"].to_numpy(), sub["has_58"].to_numpy())
            Lb = sub["L"].to_numpy()
            wb = sub["weight"].to_numpy()
            cb = float(wb[(xs[0] == 1) & (xs[1] == 1) & (xs[2] == 1)].sum())
            r = fit_hcdr2_exact(*xs, Lb, wb, firth=(cb < cfg.MIN_CELL))
            return {"J12": r["theta_sat"][IDX_J12], "J13": r["theta_sat"][IDX_J13],
                    "J23": r["theta_sat"][IDX_J23], "K": r["theta_sat"][IDX_K]}

        boot, n_failed = cluster_bootstrap(work, "cluster_id", RNG, N_BOOT, boot_fit)
        out = {"label": label, "n": len(work), "n_clusters": work["cluster_id"].nunique(),
               "n_weighted": float(w.sum()), "cell_both_weighted": cell_both, "firth_applied": firth}
        for name, idx, key in [("J_51_55", IDX_J12, "J12"), ("J_51_58", IDX_J13, "J13"),
                                ("J_55_58", IDX_J23, "J23"), ("K", IDX_K, "K")]:
            bv = boot.get(key, np.array([]))
            ci = pct_ci(bv) if len(bv) else (np.nan, np.nan)
            out[name] = theta[idx]
            out[f"{name}_ci_low"] = ci[0]
            out[f"{name}_ci_high"] = ci[1]
        return out

    full_result = fit_and_bootstrap(gen_df, "full_general_sample")
    print(f"FULL refit: n={full_result['n']}, J_51_55={full_result['J_51_55']:.4f} "
          f"[{full_result['J_51_55_ci_low']:.4f},{full_result['J_51_55_ci_high']:.4f}], "
          f"J_51_58={full_result['J_51_58']:.4f} [{full_result['J_51_58_ci_low']:.4f},{full_result['J_51_58_ci_high']:.4f}], "
          f"J_55_58={full_result['J_55_58']:.4f} [{full_result['J_55_58_ci_low']:.4f},{full_result['J_55_58_ci_high']:.4f}], "
          f"K={full_result['K']:.4f} [{full_result['K_ci_low']:.4f},{full_result['K_ci_high']:.4f}]")
    print(f"  (benchmark on the real analysis pop: J_51_55={BENCHMARK['J_51_55']}, "
          f"J_51_58={BENCHMARK['J_51_58']}, J_55_58={BENCHMARK['J_55_58']}, K={BENCHMARK['K']})")

    held_df = gen_df[~gen_df["any_flip"]].copy()
    print(f"\nheld (allele-robust) subset: {len(held_df)} / {len(gen_df)} "
          f"({len(gen_df) - len(held_df)} dropped for a flip at 51/55/58 under the 2nd-best allele)")
    held_result = fit_and_bootstrap(held_df, "held_allele_robust_subset")
    print(f"HELD refit: n={held_result['n']}, J_51_55={held_result['J_51_55']:.4f} "
          f"[{held_result['J_51_55_ci_low']:.4f},{held_result['J_51_55_ci_high']:.4f}], "
          f"J_51_58={held_result['J_51_58']:.4f} [{held_result['J_51_58_ci_low']:.4f},{held_result['J_51_58_ci_high']:.4f}], "
          f"J_55_58={held_result['J_55_58']:.4f} [{held_result['J_55_58_ci_low']:.4f},{held_result['J_55_58_ci_high']:.4f}], "
          f"K={held_result['K']:.4f} [{held_result['K_ci_low']:.4f},{held_result['K_ci_high']:.4f}]")

    refit_df = pd.DataFrame([full_result, held_result])
    out_refit = cfg.QC / "oas_arm_a_coupling_refit.tsv"
    refit_df.to_csv(out_refit, sep="\t", index=False)
    print(f"\nwrote: {out_refit}")

    # verdict
    bench_j58 = BENCHMARK["J_51_58"]
    close = abs(full_result["J_51_58"] - bench_j58) < 0.25
    held_close = abs(held_result["J_51_58"] - full_result["J_51_58"]) < 0.3
    verdict = ("HOLDS UP -- full-sample refit reproduces the benchmark and the allele-robust "
               "held subset gives a similar J_51_58" if (close and held_close) else
               "CAUTION -- either the full-sample refit doesn't reproduce the benchmark, or the "
               "held subset moves J_51_58 substantially; investigate before trusting the magnitude")
    print(f"\nVERDICT (Arm A): {verdict}")

    summary_path = cfg.RESULT / "SUMMARY_oas_validation_arms.md"
    lines = ["", "## Arm A -- allele robustness", "",
             f"General sample n={len(gen_df)} (family tier, IGHV3-*); confuser-targeted sample "
             f"collected separately per gene (cap {PER_GENE_CAP}/gene).", "",
             "### Confuser-pair flip rates", "",
             breakdown_df.to_markdown(index=False) if hasattr(breakdown_df, "to_markdown") else breakdown_df.to_string(index=False),
             "", "### Held-vs-full refit", "",
             f"- Full general-sample refit: J_51_55={full_result['J_51_55']:.4f}, "
             f"J_51_58={full_result['J_51_58']:.4f}, J_55_58={full_result['J_55_58']:.4f}, "
             f"K={full_result['K']:.4f}  (benchmark: {BENCHMARK})",
             f"- Held (allele-robust, n={held_result['n']}/{full_result['n']}) refit: "
             f"J_51_55={held_result['J_51_55']:.4f}, J_51_58={held_result['J_51_58']:.4f}, "
             f"J_55_58={held_result['J_55_58']:.4f}, K={held_result['K']:.4f}",
             f"- **VERDICT: {verdict}**", ""]
    with open(summary_path, "a") as fh:
        fh.write("\n".join(lines))
    print(f"appended Arm A section to: {summary_path}")


if __name__ == "__main__":
    main()
