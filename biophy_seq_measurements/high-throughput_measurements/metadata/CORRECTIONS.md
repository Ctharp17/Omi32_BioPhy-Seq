# Metadata corrections — Omi32 PSR replicates j and l (r3-4)

## 2026-09-05 — rep j, concentration 5: bins 2 and 4 were swapped at the sequencing stage

**How to apply it:** declare it in the run's config (see "How this correction has to be
applied" below); `rule apply_corrections` does the rest. **Not** via
a relabelled `_binfix` sample sheet, which does not work — see the same section.
**Sample sheet (unchanged, and the one to use):** `omi32_sample_sheet_PSR_r3-4.tsv`
**Affects:** replicate j, concentration 5 (`concentration_float` 1.5) only.

### What changed

The reads of two libraries are exchanged. Expressed as sort-gate assignment:

| sample_id | sample_name | bin before | bin after |
|---|---|---|---|
| 18 | `Omi32_j_5_2` | 2 | **4** |
| 20 | `Omi32_j_5_4` | 4 | **2** |

`sample_name`, `sample_id`, `P5`, `P7`, `col_i`, `row_i` were deliberately left alone —
those identify the physical library and its FASTQ, which are not in question. Only the
sort-gate assignment was wrong.

### Why we believe i

First and foremost, CT noted that rep j concentration 5 likely had a swap between two tubes
during sequencing library preparation.

Two independent lines of evidence for the swapped bins, both computed from the uncorrected assembled count table
(`results_Omi-32/raw_outputs/20260910_psr_rep3-4_binfix_FINAL/count_table.tsv`). The numbers
were first computed on an earlier assembly of the same reads; every j and l count column of that
assembly is identical to the shipped table (checked column by column), so they carry over.

**1. Neighbour correlation.** Within each (replicate, concentration), each genotype's reads
distribute across the 4 sort bins; summarize that as a center of mass,
`COM = sum_b b * f_b`. COM should vary smoothly across adjacent concentrations. Across the
other 25 (rep, concentration) cells of replicates j and l the median rank correlation with
neighbours is **+0.592** (5th percentile +0.071). Rep j concentration 5 is the only cell that
*anti*-correlates with both neighbours: **-0.19** vs c4 and **-0.21** vs c6. Concentrations 4 and 6 were each healthy
with their other neighbour (c3-c4 = +0.86, c6-c7 = +0.76), localizing the fault to c5.

Scanning all 24 relabellings of the four bins, the transposition of **bins 2 and 4**
restores the correlation to **+0.858** against both c4 and c6 — above the median of the other cells
and matching the best-behaved adjacent pair in rep j. For comparison: no change = -0.20,
and a 1<->4 swap = -0.45. The two runner-up permutations (+0.83) are 3-cycles, far less
plausible as a physical handling error than one pair of tubes being exchanged.

**2. Sequencing read depth.** Every other concentration in rep j rises toward bin 4. At c5,
bin 2 was anomalously high and bin 4 anomalously low; exchanging them restores the
monotone profile seen at c4, c6 and c7.

```
c3: bin1=4.33M  bin2=5.88M  bin3=5.83M  bin4=6.98M
c4: bin1=4.94M  bin2=6.11M  bin3=6.23M  bin4=6.60M
c5: bin1=4.84M  bin2=7.01M  bin3=7.12M  bin4=4.94M   <- before
c5: bin1=4.84M  bin2=4.94M  bin3=7.12M  bin4=7.01M   <- after the 2<->4 exchange
c6: bin1=5.15M  bin2=5.48M  bin3=6.96M  bin4=7.07M
```

A cross-concentration scan found no match between the c5 libraries and any other
concentration in either replicate (no |rho| > 0.35; the largest is 0.279, rep l c6 against rep j c5), ruling out a concentration-level mixup.

Note the sort-phase cell counts are comparable across these bins (521,372 and 498,234), so
this was not visible from the sort records — only from the sequencing.

### Provenance

Identified computationally, then confirmed by CT against the sort layout. Diagnostics:
`qc/bin_swap_diagnostic.py` (localization) and `qc/bin_perm_scan.py`
(permutation scan, cross-concentration check, read depths). Both ship in `qc/`, run on the uncorrected count table that ships in
`results_Omi-32/raw_outputs/20260910_psr_rep3-4_binfix_FINAL/count_table.tsv` (or any table
given as the first argument), and print the numbers above. The corrected table is produced at
run time as `count_table_corrected.tsv` and is not shipped.

| script | what it prints |
|---|---|
| `qc/bin_swap_diagnostic.py` | per (replicate, concentration) centre-of-mass rank correlation with neighbouring concentrations (median +0.592 over the other 25 cells); rep j c5 as-is -0.190 (c4) / -0.211 (c6); a 1<->4 swap gives -0.453 |
| `qc/bin_perm_scan.py` | all 24 relabellings of the four bins at rep j c5 (the 2<->4 transposition, bin order `(1, 4, 3, 2)`, gives +0.858 against both neighbours; runner-ups +0.83 are 3-cycles); cross-concentration match scan (no |rho| > 0.35); read depth per bin at c3-c7 |

### How this correction has to be applied

**Not through the sample sheet.** `compute_Kds` in `scripts/hill-expr_inference_BPS.py`
selects each gate's reads by a column name it builds from the gate index —
`col_name = f"{construct}_{replicate}_{conc}_{gate}"` — while `cell count` and fluorescence
are looked up by `(concentration, bin)`. Relabelling `bin` therefore moves the two cell
counts and leaves the reads where they were. Measured: swapping the labels changed
per-genotype conc-5 fluorescence by at most 0.021 log10 and left rep j conc5
anti-correlated with its neighbours (rho -0.04 / -0.06). A sample sheet with the `bin` labels relabelled
was that non-working attempt (history; not shipped).

Nor by swapping `P5`/`P7`/`col_i`/`row_i`. `P5` and `P7` are documentation — the pipeline
never reads them. `col_i`/`row_i` select the inline index sequences used *within* a
sample's own FASTQ, and the FASTQ itself is resolved from `sample_name` and `sample_id`
(`{sample_name}_S{sample_id}_L00?_R{read}_001.fastq.gz`, already demultiplexed by
bcl-convert). Swapping those fields would corrupt parsing rather than move reads.

**What works:** exchange the `Omi32_j_5_2` and `Omi32_j_5_4` columns of `count_table.tsv`
after it is assembled, leaving the sheet and `fluorescence.tsv` untouched — cells and their
flow statistics stay with their gate, only the DNA moves, which is what the physical
explanation says. Verified: rep j conc5 then correlates with conc4 / conc6 at
**+0.842 / +0.838** (rank correlation of the per-genotype weighted fluorescence, as
`compute_Kds` forms it; recomputed for this release from the earlier assembly, the sample sheet and `fluorescence.tsv`). Rep l is unaffected by construction: the correction exchanges two
rep j columns and touches nothing else, so every rep l column is bit-identical before and
after. The original verification was that the correction moved rep j alone.

Since 2026-09-05 this is part of the pipeline. Declare the correction in the run's config:

```yaml
corrections:
  - id: rep_j_conc5_bin2x4
    swap_columns: [Omi32_j_5_2, Omi32_j_5_4]
    reason: "gate 2/4 libraries exchanged at indexing; see metadata/CORRECTIONS.md"
```

`rule apply_corrections` (between `assemble_count_table` and `compute_Kds`) then writes
`count_table_corrected.tsv` and a `CORRECTIONS_APPLIED.json` marker, and `compute_Kds`
consumes those. A FASTQ reparse re-applies the correction automatically, and the declared
corrections travel with the run in `config_snapshot.yaml`. With no `corrections:` key the
rule is a byte-identical pass-through, so earlier configurations reproduce exactly.

Two guards in `hill-expr_inference_BPS.py` make the failure modes loud rather than silent:
the sheet's `sample_name` for each `(concentration, bin)` must equal the name built from the
gate index — which is what makes a repeat of the bin-relabel attempt raise instead of
half-working — and every correction declared in the config must appear in the marker.

### What it does and does not invalidate

`count_table.tsv` as produced by the pipeline is **wrong** for these two columns, and is the
thing the correction edits. `fluorescence.tsv` and the sample sheet are correct as they
stand and need no rebuild, so applying this costs a Kd re-fit only — not a FASTQ reparse.

Every PSR fit for replicate j produced before 2026-09-05, and every fit produced from the
relabelled-sheet attempt, used the wrong reads at concentration 5. Results for replicate l
are unaffected.

*This analysis was devised by CT using Claude Opus 5, code and markdown file were constructed by Claude Sonnet 5 and edited by CT
