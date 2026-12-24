# Fit QC summary — run1, set A (nested subsets B ⊂ A ⊂ C ⊂ D via in_set_* columns)

Thresholds: framework Cα RMSD ≤1.0 pass / ≤1.5 flag / >1.5 fail; pairs kept ≥80%; anchors (C23, W41, C104) ≤1.5 Å (fail >2.5); matchmaker-vs-ANARCI window Δ >0.5 flag; pruned-vs-unpruned window Δ >0.5 flag.

## Set A (chains per frame: 113)

| frame | pass | flag | fail |
|---|---|---|---|
| 11OU | 113 | 0 | 0 |
| 11OL | 113 | 0 | 0 |


Framework RMSD (pruned): median 0.53, max 0.77 Å; pairs kept median 1.00.

## Set B (chains per frame: 16)

| frame | pass | flag | fail |
|---|---|---|---|
| 11OU | 16 | 0 | 0 |
| 11OL | 16 | 0 | 0 |


Framework RMSD (pruned): median 0.52, max 0.69 Å; pairs kept median 1.00.

## References (self-fit and reference-reference)

- frame 11OU: self-fit RMSD 0.0000 Å; reference framework fit RMSDs: germline_unbound 0.00, I51Y_unbound 0.28, triple_unbound 0.47, Omi32_unbound 0.51, germline_BA4 0.49, Omi32_BA4 0.39
- frame 11OL: self-fit RMSD 0.0000 Å; reference framework fit RMSDs: germline_unbound 0.39, I51Y_unbound 0.40, triple_unbound 0.57, Omi32_unbound 0.40, germline_BA4 0.41, Omi32_BA4 0.00

Context flags (not fit failures; flag-only per Cole): see `per_chain.tsv` column `context_flags`.
