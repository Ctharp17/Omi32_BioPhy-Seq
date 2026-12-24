# Isogenic clone expression and copy number

Surface expression (anti-myc FITC) of the isogenic clones, the bead calibration that converts FITC signal to IgG copies per cell, and the reference copy number of clone 5173 that anchors every absolute-copy-number figure.

## Runs

batch_2 runs `r1` and `r2` are the two calibrated runs used in the paper. batch_1 is the first set of clones, read from the FITC channel of the PSR titration plates (`../polyreactivity/runs/r1` and `r2`).

## Layout

- `runs/batch_2/clones.csv`: the nine clones (name, genotype, `number`). `number` is the plate column of the clone's well and must not be renumbered.
- `runs/batch_2/{r1,r2}/`: `flow_data/heklps/` (row A, Miltenyi anti-myc FITC, wells A3-A11), `flow_data/beads/`, `run-list.csv`, `run-list_beads.csv`.
- `analysis/`: all tables. The full-precision originals are `reference_copy_number*.csv` (the published panels are drawn from them) and the batch_2 `r2` bead and PMT tables (`copy_number_r2_beads_*`, `copy_number_r2_pmt-*`). The other tables are written by the notebooks at 10 significant digits: `copy_number_r{1,2}.csv`, `copy_number_r1_beads_*`, `copy_number_r1_pmt-*` and `copy_number_r{1,2}_extrapolation-comparison.csv`. `copy_number.ipynb` and `reference_copy_number.ipynb` reproduce the originals to <= 1e-9 relative; re-running them overwrites the full-precision files with 10-digit versions that shift the ODR-line panels by a pixel, so run them in a copy. `copy_number_r1.csv` and `copy_number_r2.csv` hold wells A3-A11; they reproduce the values the reference was computed from to <= 4.3e-10 relative and no panel reads them. `copy_number_r{1,2}_extrapolation-comparison.csv` is the worked example behind the choice of the lots 2-4 fit.
- `cn_scale.py`: the display helper every absolute-copy-number panel imports; reads `analysis/reference_copy_number.csv`.
- `copy_number/`: the calibration and reference notebooks and the figure-rerun tool.

## Run order

1. `expression_batch_1.ipynb` -> `analysis/expression_batch_1.csv`
2. `expression_batch_2.ipynb` -> `analysis/expression_batch_2_r{1,2}.csv`
3. `copy_number/copy_number.ipynb`, once with `RUN = 'r1'` and once with `RUN = 'r2'` -> `analysis/copy_number_r{1,2}.csv`, the bead tables `copy_number_r{1,2}_beads_*.csv` and the PMT-linearity tables `copy_number_r{1,2}_pmt-*.csv`
4. `copy_number/reference_copy_number.ipynb` -> `analysis/reference_copy_number{,_per_run}.csv`
5. `expression_delta_vs_5173.ipynb` -> `analysis/expression_delta_vs_5173_{points,stats}.csv` (needs the cleaned high-throughput expression table from `../../high-throughput_measurements/results_Omi-32/cleaned_datasets/`)
6. After a change to the reference, `python copy_number/rerun_copy_number_figures.py` reruns the absolute-copy-number figures and rewrites `copy_number/ANCHOR_REPORT.md`.

## Units and method

- `abc` is anti-myc antibodies bound per cell; `igg_copies` = `abc / 2` (two myc tags per displayed IgG) is the reported number of IgGs per cell.
- Copy number everywhere in this repository is assigned from the bead fit to lots 2-4 (`INFER_LOTS = 2,3,4`, `DIRECTION = signal_on_copies`) at the voltage the cells were run at. The chain is `igg_copies` in `copy_number_r{1,2}.csv` -> `reference_copy_number.csv` -> `cn_scale.py` -> every absolute-copy-number panel. Lot 1 is background-dominated and excluded; the four-lot fit only draws the limit of detection.
- The anchor is the geometric mean of the 5173 `igg_copies` of batch_2 r1 and r2.
- Expression: raw FITC floored at 100, log10, median per well; Δ expression is a difference of two well medians. One well per clone per run.
- The `expression_delta_vs_5173_*` tables are written at 12 decimals (deterministic across environments); the copy-number tables are kept at their shipped precision (see above).
