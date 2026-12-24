# pipeline/intermediates

What the pipeline scripts in `../code/` write, apart from the tables that are published or read by a sensitivity notebook (those are in `../../published/` and `../../sensitivity/`). The full description of this folder is written at the end of the restructure; this note records one item that belongs beside a table.

## dataset_composition.tsv: what the OAS rows are

Carried over from `result/METHODS_DISCLOSURES.md` (sections 1 to 3, the OAS composition disclosures; sections 4 to 6 of that file described the retired FR2 metric and are not carried). Text unchanged except two path references, marked.

### 1. OAS composition

- 92.5% of the HC-switched population is Unsorted-B-Cells (no sort applied).
- "switched" is an isotype proxy (file-level IGHG/IGHA/IGHE naming), not a cell sort.
- Light chain has no class filter: all IGKV3-* records regardless of isotype.

### 1b. OAS per-position donor-fraction is depth-inflated (found building FR1-A's 3-dataset concordance panel)

- At the 5 focal node positions, OAS-switched donor_fraction (germline tier) runs 0.57-0.91 -- uniformly far above Wu (0.07-0.37) and Cao (0.07-0.37) at EVERY position, not a position-specific signal. Cause: OAS "donors" are bulk-sequenced repertoires (thousands of reads/donor), so almost every donor has SOME read mutated at any given position purely from sequencing depth -- donor fraction saturates. OAS antibody_fraction (e.g. 11.6% at position 51) sits in the same range as Wu/Cao. The FR1-A concordance bar panel therefore uses antibody_fraction for all three datasets; position_recurrence_concordance.tsv retained both units (that table went with the retired FR1 concordance panel and is not shipped).

### 2. Unmutated sequences not excluded

- n_mutations==0 fraction: HC switched 7.8%, HC unswitched 46.0%, LC 25.3%.
- Part B's drop-naive sensitivity (`sensitivity_summary.tsv` (this folder), condition=drop_naive_n_mut_ge_1) shows this is immaterial to the focal enrichments/couplings.

### 3. Reservoir cap

- 100/file by default (oas_adapter.PER_FILE_SAMPLE_CAP), Algorithm R, seeded from cfg.RANDOM_SEED, applied AFTER the file-level isotype/class call. Census denominators (gene_tally) are taken pre-sampling, from the full unsampled scan.
- k-sensitivity (Part B, `sensitivity_summary.tsv` (this folder), condition in k50_downward/k300_upward) shows the focal quantities are stable under both a lower and a higher cap.
